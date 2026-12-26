// FET 76 - a FET compressor for the MPC, by lolfireball.
//
// SPDX-License-Identifier: AGPL-3.0-only
//
// Built on ASP 1976 1.0.0 by ClouDSP (https://github.com/cloudsp-audio/asp-1976). The circuit model
// and the oversampling filters are ClouDSP's, in src/devices, src/dsp and src/components, cut down
// to what this plugin uses and made faster for the MPC (README.md lists the changes).
//
// Signal flow:
//   in -> 2x up -> [ Input -> FET gain cell -> preamp -> Output -> transformer ] -> 2x down -> out
//                              ^--- detector, Attack, Release, Ratio ---'
//   Both sides are always turned down by the same amount, so the stereo image stays still.

#include "mpc_plugin.h"

#include "SampleChecks.h"
#include "VuNeedle.h"
#include "devices/1976/FetLimiter.h"
#include "devices/1976/LimiterParameters.h"
#include "dsp/oversampling/Oversampler.h"
#include "dsp/oversampling/OversamplingDesign.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <exception>
#include <numbers>
#include <string>
#include <vector>

namespace {

namespace asp = analog::asp_1976;
namespace shared = analog::shared;

// The order is permanent once a project uses the plugin. New parameters go at the end.
enum ParamIndex
{
    kOutput = 0,   // OUTPUT dial, as minus the printed position: 0 = fully clockwise, -48 = muted
    kInput,        // INPUT dial, same scale. More input = more compression
    kAttack,       // 1 (slowest) to 7 (fastest)
    kRelease,      // 1 (slowest) to 7 (fastest)
    kRatio,        // 4:1, 8:1, 12:1, 20:1, all buttons in
    kMeter,        // what the needle shows: gain reduction, output (+4 or +8), nothing
    kVu,           // the needle itself. The plugin moves it; it changes no sound
    kNumParams
};

enum MeterMode { kMeterGr = 0, kMeterPlus4, kMeterPlus8, kMeterOff };

constexpr auto kOversampling = shared::OversamplingFactor::x2;

// Dial positions as printed on the panel: one unit per dB down to -36, then two, then muted.
constexpr float kLastEvenMark = 36.0f;
constexpr float kMutedPosition = 48.0f;

// Attack and release at marks 1, 1.5 ... 7: measured on this model at 4:1 with a 20 dB jump, to 63 %
// of the change. Higher ratios are faster, and long loud passages release more slowly.
constexpr std::array<float, 13> kAttackMicroseconds{2271, 2089, 1906, 1724, 1536, 1354, 1172,
                                                    1021, 833,  651,  464,  286,  141};
constexpr std::array<float, 13> kReleaseMilliseconds{1137, 1107, 1076, 961, 839, 777, 714,
                                                     545,  369,  239,  106, 89,  72};

float atMark(const std::array<float, 13>& table, float mark)
{
    const float position = mpc::clamp((mark - 1.0f) * 2.0f, 0.0f, 12.0f);
    const int lower = std::min((int)position, 11);
    return table[(size_t)lower] + (position - (float)lower) * (table[(size_t)lower + 1] - table[(size_t)lower]);
}

// Samples until the oversampling filters have rung down to exact zeros. Each filter section with
// coefficient a loses |a| per sample; from +120 dBFS to below the smallest normal number.
int ringSamples()
{
    double slowest = 0.0;
    for (const double a : shared::stageCoefficients(kOversampling, 0)) slowest = std::max(slowest, std::abs(a));
    const double decayNepers = 146.0 * std::numbers::ln2;   // 2^20 down to 2^-126
    return (int)std::ceil(1.25 * decayNepers / -std::log(slowest));   // 1.25: up and down share their poles
}

} // namespace

class FET76 : public mpc::Plugin
{
public:
    FET76() : mpc::Plugin(makeInfo())
    {
        // formatValue() writes the values with their units.
        addParam(mpc::floatParam ("output",  "Output",  -48.0f, 0.0f, -8.3f,  "", 1));
        addParam(mpc::floatParam ("input",   "Input",   -48.0f, 0.0f, -46.4f, "", 1));
        addParam(mpc::floatParam ("attack",  "Attack",  1.0f,   7.0f, 3.0f,   "",   1));
        addParam(mpc::floatParam ("release", "Release", 1.0f,   7.0f, 4.0f,   "",   1));
        addParam(mpc::choiceParam("ratio",   "Ratio",   {"4:1", "8:1", "12:1", "20:1", "All"}, 0));
        addParam(mpc::choiceParam("meter",   "Meter",   {"GR", "+4", "+8", "Off"}, kMeterGr));
        mpc::Param vu = mpc::floatParam("vu", "VU", 0.0f, 1.0f, VuNeedle::kZeroVu, "", 2);
        vu.automatable = false;   // keeps the moving needle out of automation recordings
        addParam(vu);
        if (numParams() != kNumParams) mpc::log("FET 76: parameter count mismatch");
    }

    void prepare(double sampleRate, int maxBlockSize) override
    {
        maxBlock_ = std::max(maxBlockSize, 1);
        ring_ = ringSamples();
        ready_ = false;
        try
        {
            scratch_.assign(shared::Oversampler::requiredScratchSize(kOversampling, maxBlock_, kChannels), 0.0f);
            oversampler_.prepare(kOversampling, maxBlock_, kChannels, 0, scratch_);
            pushParameters();
            limiter_.prepare(sampleRate * shared::factorValue(kOversampling));
            needle_.prepare(sampleRate);
            ready_ = true;
        }
        catch (const std::exception&) {}   // a sample rate the model cannot run at: the audio passes unchanged
    }

    void reset() override
    {
        if (!ready_) return;
        pushParameters();
        oversampler_.reset();
        limiter_.reset();
        silentSamples_ = 0;
    }

    void process(mpc::ProcessContext& ctx) override
    {
        if (ctx.numOutputs < kChannels) return;
        for (int ch = 0; ch < kChannels; ++ch)   // usually the same buffers, then nothing to copy
        {
            const float* in = ctx.inputs != nullptr && ch < ctx.numInputs ? ctx.inputs[ch] : nullptr;
            if (in == nullptr) std::fill_n(ctx.outputs[ch], ctx.numFrames, 0.0f);
            else if (in != ctx.outputs[ch]) std::copy_n(in, ctx.numFrames, ctx.outputs[ch]);
        }
        if (!ready_) return;

        pushParameters();
        for (int start = 0; start < ctx.numFrames; start += maxBlock_)
        {
            float* io[kChannels] = {ctx.outputs[0] + start, ctx.outputs[1] + start};
            processChunk(io, std::min(maxBlock_, ctx.numFrames - start));
        }
        moveNeedle(ctx.outputs, ctx.numFrames);
    }

    bool formatValue(int index, float plain, std::string& out) override
    {
        char text[16];
        if (index == kInput || index == kOutput)
        {
            const float position = -plain;
            if (position >= kMutedPosition - 0.05f) { out = "-inf dB"; return true; }
            const float mark = position <= kLastEvenMark ? position : kLastEvenMark + 2.0f * (position - kLastEvenMark);
            std::snprintf(text, sizeof(text), "%.1f dB", mark < 0.05f ? 0.0 : -(double)mark);
        }
        else if (index == kAttack)
        {
            const float us = atMark(kAttackMicroseconds, plain);
            if (us < 995.0f) std::snprintf(text, sizeof(text), "%d us", 10 * (int)std::lround(us / 10.0f));
            else             std::snprintf(text, sizeof(text), "%.1f ms", (double)us / 1000.0);
        }
        else if (index == kRelease)
        {
            const float ms = atMark(kReleaseMilliseconds, plain);
            std::snprintf(text, sizeof(text), "%d ms", ms < 100.0f ? (int)std::lround(ms) : 10 * (int)std::lround(ms / 10.0f));
        }
        else return false;
        out = text;
        return true;
    }

private:
    static constexpr int kChannels = 2;

    static mpc::PluginInfo makeInfo()
    {
        mpc::PluginInfo info;
        info.name           = "FET 76";
        info.vendor         = "lolfireball";                   // == plugin.json "manufacturer"
        info.uniqueId       = MPC_FOURCC('L', 'H', 'A', '4');  // == plugin.json "uid"
        info.version        = 1000;
        info.isInstrument   = false;
        info.numInputs      = kChannels;
        info.numOutputs     = kChannels;
        info.latencySamples = shared::computeFactorLatency(kOversampling, 0).baseSamples;
        info.tailSamples    = 0;   // the transformers' low end rings out for a moment
        return info;
    }

    void pushParameters() noexcept
    {
        limiter_.setParameter(asp::inputLevel,  -get(kInput));
        limiter_.setParameter(asp::outputLevel, -get(kOutput));
        limiter_.setParameter(asp::attackTime,  get(kAttack));
        limiter_.setParameter(asp::releaseTime, get(kRelease));
        limiter_.setParameter(asp::ratioMode,   getInt(kRatio));
    }

    void processChunk(float* const* io, int count) noexcept
    {
        // Once silence has lasted until the oversampling filters hold exact zeros, they only turn
        // silence into silence, and the limiter knows a shorter way through it.
        if (!isSilent(io[0], count) || !isSilent(io[1], count)) silentSamples_ = 0;
        else if (silentSamples_ < ring_) silentSamples_ += count;
        else if (limiter_.passSilence(count * shared::factorValue(kOversampling)))
        {
            for (int ch = 0; ch < kChannels; ++ch) std::fill_n(io[ch], count, 0.0f);   // -0.0 too
            return;
        }

        // A broken sample (NaN, or absurdly large) would stay in the filters for ever.
        for (int ch = 0; ch < kChannels; ++ch) zeroBrokenSamples(io[ch], count);
        const auto high = oversampler_.upsample(io, kChannels, count);
        limiter_.process(high[0], high[1], count * shared::factorValue(kOversampling));
        oversampler_.downsample(io, kChannels, count);
        if (isFinite(io[0], count) && isFinite(io[1], count)) return;
        oversampler_.reset();
        for (int ch = 0; ch < kChannels; ++ch) std::fill_n(io[ch], count, 0.0f);
    }

    // The MPC has no level feed for a plugin's screen: the needle is a parameter that the plugin
    // moves. The host hears about it at most 30 times a second, and only when the picture changes.
    void moveNeedle(const float* const* io, int count) noexcept
    {
        const int mode = getInt(kMeter);
        double target = 0.0;   // Off: the needle falls to its left stop and stays there
        if (mode == kMeterGr) target = VuNeedle::forGainReduction(limiter_.getGainReductionDb());
        else if (mode != kMeterOff) target = needle_.forOutput(io[0], io[1], count, mode == kMeterPlus4 ? 4.0 : 8.0);
        const float shown = needle_.follow(target, count);

        sinceNeedleMoved_ = std::min(sinceNeedleMoved_ + count, 1 << 20);
        if (sinceNeedleMoved_ * 30.0 < sampleRate() || shown == getNormalised(kVu)) return;
        sinceNeedleMoved_ = 0;
        setNormalised(kVu, shown);
        notifyHostParameterChanged(kVu);
    }

    asp::FetLimiter limiter_;
    shared::Oversampler oversampler_;
    std::vector<float> scratch_;
    VuNeedle needle_;
    int maxBlock_ = 1;
    int ring_ = 0;
    int silentSamples_ = 0;
    int sinceNeedleMoved_ = 0;
    bool ready_ = false;
};

MPC_PLUGIN_ENTRY(FET76)
