#include "dsp/oversampling/Oversampler.h"

#include "dsp/oversampling/FirHalfband.h"
#include "dsp/oversampling/OversamplingDesign.h"
#include "dsp/oversampling/StereoHalfband.h"

#include <algorithm>
#include <cassert>
#include <stdexcept>

namespace analog::shared {
namespace {

// The up stages ping-pong between the chunk's top-rate region and stageTemp_, so stageTemp_ only
// needs chunk x N/2 floats instead of a full block at every intermediate rate.
constexpr int upsampleChunk = 64;

} // namespace

// HIIR's <NC> is the coefficient count, so each stage is its own type.
// Over-aligned with the SIMD backends: only ever created by make_unique (aligned new).
struct Oversampler::HalfbandFilters {
    StereoHalfband<stageCoefficientCounts[0]> stage0;
    StereoHalfband<stageCoefficientCounts[1]> stage1;

    template <class Visitor> void visit(int stage, Visitor &&visitor) noexcept {
        switch (stage) {
        case 0:
            visitor(stage0);
            break;
        case 1:
            visitor(stage1);
            break;
        default:
            break;
        }
    }

    void setCoefficients(OversamplingFactor factor) noexcept {
        for (int stage = 0; stage < stageCount(factor); ++stage) {
            const std::span<const double> coefs = stageCoefficients(factor, stage);
            assert(static_cast<int>(coefs.size()) ==
                   stageCoefficientCounts[static_cast<std::size_t>(stage)]);
            visit(stage, [coefs](auto &filter) noexcept { filter.setCoefficients(coefs.data()); });
        }
    }

    void clear() noexcept {
        for (int stage = 0; stage < maxStageCount; ++stage) {
            visit(stage, [](auto &filter) noexcept { filter.clear(); });
        }
    }
};

// Plan shared/oversampling-phase-modes T06 (D-048): one FIR up/down pair per stage.
struct Oversampler::LinearChannelFilters {
    std::array<FirHalfbandUp, maxStageCount> up;
    std::array<FirHalfbandDown, maxStageCount> down;

    // Up stage s gets one upsample chunk at 2^s x the base rate; down stage s writes a whole block
    // at 2^s x the base rate (the FIR stages bound their own buffers).
    void prepare(OversamplingFactor factor, int chunk, int blockSize) {
        for (int stage = 0; stage < stageCount(factor); ++stage) {
            const std::span<const double> taps = linearPhaseStageTaps(factor, stage);
            const auto index = static_cast<std::size_t>(stage);
            up[index].prepare(taps, chunk << stage);
            down[index].prepare(taps, blockSize << stage);
        }
    }

    void clear() noexcept {
        for (auto &stage : up) {
            stage.reset();
        }
        for (auto &stage : down) {
            stage.reset();
        }
    }
};

Oversampler::Oversampler() = default;
Oversampler::~Oversampler() = default;
Oversampler::Oversampler(Oversampler &&) noexcept = default;
Oversampler &Oversampler::operator=(Oversampler &&) noexcept = default;

void Oversampler::prepare(OversamplingFactor factor, int maxBlockSize, int numChannels,
                          int deviceLatencyAtFactorSamples,
                          std::span<float> sharedHighRateScratch) {
    prepare(factor, OversamplingPhase::ZeroLatency, maxBlockSize, numChannels,
            deviceLatencyAtFactorSamples, sharedHighRateScratch);
}

void Oversampler::prepare(OversamplingFactor factor, OversamplingPhase phase, int maxBlockSize,
                          int numChannels, int deviceLatencyAtFactorSamples,
                          std::span<float> sharedHighRateScratch) {
    const int blockSize = std::max(maxBlockSize, 1);
    const int channels = std::clamp(numChannels, 1, maxChannels);
    const std::size_t regionSize = requiredScratchSize(factor, blockSize, 1);
    if (sharedHighRateScratch.size() < regionSize * static_cast<std::size_t>(channels)) {
        throw std::invalid_argument("Oversampler: shared high-rate scratch is too small");
    }

    factor_ = factor;
    phase_ = phase;
    factorValue_ = factorValue(factor);
    stages_ = stageCount(factor);
    maxBlockSize_ = blockSize;
    numChannels_ = channels;

    // Plan "Latency: rounding and measurement rule".
    const FactorLatency latency = computeFactorLatency(factor, phase, deviceLatencyAtFactorSamples);
    topRatePad_ = latency.topRatePadSamples;
    latency_ = latency.baseSamples;

    const std::size_t chunk = static_cast<std::size_t>(std::min(blockSize, upsampleChunk));
    const std::size_t tempSize =
        stages_ >= 2 ? chunk * static_cast<std::size_t>(factorValue_ / 2) : 0;
    stageTemp_.assign(tempSize * static_cast<std::size_t>(channels), 0.0f);

    const bool linear = phase == OversamplingPhase::LinearPhase;
    channelPointers_ = {};
    stageTempPointers_ = {};
    if (linear) {
        filters_.reset();
    } else {
        if (!filters_) {
            filters_ = std::make_unique<HalfbandFilters>();
        }
        filters_->setCoefficients(factor);
    }
    for (int channel = 0; channel < maxChannels; ++channel) {
        auto &linearFilters = linearFilters_[static_cast<std::size_t>(channel)];
        if (channel < channels && linear) {
            linearFilters = std::make_unique<LinearChannelFilters>();
            linearFilters->prepare(factor, static_cast<int>(chunk), blockSize);
        } else {
            linearFilters.reset();
        }
        if (channel < channels) {
            channelPointers_[static_cast<std::size_t>(channel)] =
                sharedHighRateScratch.data() + regionSize * static_cast<std::size_t>(channel);
            stageTempPointers_[static_cast<std::size_t>(channel)] =
                stageTemp_.data() + tempSize * static_cast<std::size_t>(channel);
        }
    }
    reset();
}

void Oversampler::reset() noexcept {
    if (filters_) {
        filters_->clear();
    }
    for (auto &filters : linearFilters_) {
        if (filters) {
            filters->clear();
        }
    }
    for (auto &state : padState_) {
        state.fill(0.0f);
    }
}

std::span<float *const> Oversampler::upsample(const float *const *in, int numChannels,
                                              int numSamples) noexcept {
    const int channels = clampChannels(numChannels);
    const int samples = clampSamples(numSamples);
    if (stages_ == 0) {
        for (int channel = 0; channel < channels; ++channel) {
            std::copy_n(in[channel], samples, channelPointers_[static_cast<std::size_t>(channel)]);
        }
    } else {
        upsampleStages(in, channels, samples);
    }
    return {channelPointers_.data(), static_cast<std::size_t>(channels)};
}

void Oversampler::downsample(float *const *out, int numChannels, int numSamples) noexcept {
    const int channels = clampChannels(numChannels);
    const int samples = clampSamples(numSamples);
    if (stages_ == 0) {
        for (int channel = 0; channel < channels; ++channel) {
            std::copy_n(channelPointers_[static_cast<std::size_t>(channel)], samples, out[channel]);
        }
    } else if (samples > 0) {
        downsampleStages(out, channels, samples);
    }
}

int Oversampler::clampChannels(int numChannels) const noexcept {
    return std::clamp(numChannels, 0, numChannels_);
}

int Oversampler::clampSamples(int numSamples) const noexcept {
    return std::clamp(numSamples, 0, maxBlockSize_);
}

// HIIR's upsamplers cannot work in place, so within each chunk the stages alternate between the
// chunk's own top-rate region and stageTemp_, arranged so the last stage lands in the region.
void Oversampler::upsampleStages(const float *const *in, int numChannels, int numSamples) noexcept {
    for (int start = 0; start < numSamples; start += upsampleChunk) {
        std::array<const float *, maxChannels> source{};
        std::array<float *, maxChannels> chunkTop{};
        for (int channel = 0; channel < numChannels; ++channel) {
            const auto index = static_cast<std::size_t>(channel);
            source[index] = in[channel] + start;
            chunkTop[index] =
                channelPointers_[index] + static_cast<std::ptrdiff_t>(start) * factorValue_;
        }
        int sourceSamples = std::min(upsampleChunk, numSamples - start);
        for (int stage = 0; stage < stages_; ++stage) {
            const bool toTop = (stages_ - 1 - stage) % 2 == 0;
            const auto &destination = toTop ? chunkTop : stageTempPointers_;
            upStage(stage, destination.data(), source.data(), numChannels, sourceSamples);
            std::copy(destination.begin(), destination.end(), source.begin());
            sourceSamples *= 2;
        }
    }
}

// Plan "Latency": delays the top-rate signal by topRatePad_ (< N) samples. count = numSamples x N
// >= N whenever it is non-zero, so the last topRatePad_ samples always come from this block.
void Oversampler::applyTopRatePad(int channel, float *data, int count) noexcept {
    const int pad = topRatePad_;
    if (pad == 0 || count == 0) {
        return;
    }
    auto &state = padState_[static_cast<std::size_t>(channel)];
    std::array<float, maxFactor> next{};
    std::copy(data + (count - pad), data + count, next.begin());
    std::copy_backward(data, data + (count - pad), data + count);
    std::copy_n(state.begin(), pad, data);
    std::copy_n(next.begin(), pad, state.begin());
}

// HIIR's downsamplers may write in place over the start of their input.
void Oversampler::downsampleStages(float *const *out, int numChannels, int numSamples) noexcept {
    int outSamples = numSamples * factorValue_;
    for (int channel = 0; channel < numChannels; ++channel) {
        applyTopRatePad(channel, channelPointers_[static_cast<std::size_t>(channel)], outSamples);
    }
    for (int stage = stages_ - 1; stage >= 0; --stage) {
        outSamples /= 2;
        downStage(stage, stage == 0 ? out : channelPointers_.data(), channelPointers_.data(),
                  numChannels, outSamples);
    }
}

void Oversampler::upStage(int stage, float *const *out, const float *const *in, int numChannels,
                          int inSamples) noexcept {
    if (phase_ == OversamplingPhase::ZeroLatency) {
        filters_->visit(stage,
                        [=](auto &filter) noexcept { filter.up(out, in, numChannels, inSamples); });
        return;
    }
    for (int channel = 0; channel < numChannels; ++channel) {
        linearFilters_[static_cast<std::size_t>(channel)]
            ->up[static_cast<std::size_t>(stage)]
            .process(out[channel], in[channel], inSamples);
    }
}

void Oversampler::downStage(int stage, float *const *out, const float *const *in, int numChannels,
                            int outSamples) noexcept {
    if (phase_ == OversamplingPhase::ZeroLatency) {
        filters_->visit(
            stage, [=](auto &filter) noexcept { filter.down(out, in, numChannels, outSamples); });
        return;
    }
    for (int channel = 0; channel < numChannels; ++channel) {
        linearFilters_[static_cast<std::size_t>(channel)]
            ->down[static_cast<std::size_t>(stage)]
            .process(out[channel], in[channel], outSamples);
    }
}

} // namespace analog::shared
