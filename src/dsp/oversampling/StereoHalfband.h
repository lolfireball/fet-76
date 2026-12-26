// Modified by lolfireball, 2026-12-24, for FET 76; the original is by ClouDSP. See README.md.
#pragma once

// One 2x up/down pair for up to two channels. HIIR's SSE classes use two of a register's four
// lanes; here the second channel runs in the other two, so stereo costs what one channel did and
// every sample stays bit-identical. Other backends and odd coefficient counts run one HIIR object
// per channel.
//
// WARNING: over-aligned like the HIIR classes, see HalfbandBackend.h.

#include "dsp/oversampling/HalfbandBackend.h"

#include <array>
#include <cstddef>

#if defined(ANALOG_HALFBAND_BACKEND_SSE)
#include "hiir/StageDataSse.h"
#include "hiir/StageProcSseV2.h"
#endif

namespace analog::shared {

template <int NC> class PerChannelHalfband {
  public:
    void setCoefficients(const double *coefs) noexcept {
        for (auto &filter : up_) {
            filter.set_coefs(coefs);
        }
        for (auto &filter : down_) {
            filter.set_coefs(coefs);
        }
    }

    void clear() noexcept {
        for (auto &filter : up_) {
            filter.clear_buffers();
        }
        for (auto &filter : down_) {
            filter.clear_buffers();
        }
    }

    void up(float *const *out, const float *const *in, int channels, int inSamples) noexcept {
        for (int channel = 0; channel < channels; ++channel) {
            up_[static_cast<std::size_t>(channel)].process_block(out[channel], in[channel],
                                                                 static_cast<long>(inSamples));
        }
    }

    void down(float *const *out, const float *const *in, int channels, int outSamples) noexcept {
        for (int channel = 0; channel < channels; ++channel) {
            down_[static_cast<std::size_t>(channel)].process_block(out[channel], in[channel],
                                                                   static_cast<long>(outSamples));
        }
    }

  private:
    std::array<HalfbandUp<NC>, 2> up_;
    std::array<HalfbandDown<NC>, 2> down_;
};

#if defined(ANALOG_HALFBAND_BACKEND_SSE)

template <int NC> class PackedStereoHalfband {
    static_assert(halfbandUsesSimd<NC>);

  public:
    PackedStereoHalfband() noexcept { clear(); }

    void setCoefficients(const double *coefs) noexcept {
        for (int i = 0; i < NC; ++i) {
            const auto stage = static_cast<std::size_t>(i / 2 + 1);
            const int lane = (i ^ 1) & 1;
            for (Filter *filter : {&up_, &down_}) {
                (*filter)[stage]._coef[lane] = static_cast<float>(coefs[i]);
                (*filter)[stage]._coef[lane + 2] = static_cast<float>(coefs[i]);
            }
        }
    }

    void clear() noexcept {
        for (Filter *filter : {&up_, &down_}) {
            for (auto &stage : *filter) {
                _mm_store_ps(stage._mem, _mm_setzero_ps());
            }
        }
    }

    void up(float *const *out, const float *const *in, int channels, int inSamples) noexcept {
        if (channels == 2) {
            upBlock<2>(out, in, inSamples);
        } else if (channels == 1) {
            const Filter before = up_;
            upBlock<1>(out, in, inSamples);
            keepSecondChannel(up_, before);
        }
    }

    // out[c] may be the start of in[c].
    void down(float *const *out, const float *const *in, int channels, int outSamples) noexcept {
        if (channels == 2) {
            downBlock<2>(out, in, outSamples);
        } else if (channels == 1) {
            const Filter before = down_;
            downBlock<1>(out, in, outSamples);
            keepSecondChannel(down_, before);
        }
    }

  private:
    static constexpr int stages = NC / 2;
    using Filter = std::array<hiir::StageDataSse, stages + 1>; // entry 0: input memory only

    // A channel that is not processed keeps its state, as with one filter per channel.
    static void keepSecondChannel(Filter &filter, const Filter &before) noexcept {
        for (std::size_t stage = 0; stage < filter.size(); ++stage) {
            filter[stage]._mem[2] = before[stage]._mem[2];
            filter[stage]._mem[3] = before[stage]._mem[3];
        }
    }

    template <int Channels>
    void upBlock(float *const *out, const float *const *in, int inSamples) noexcept {
        for (int i = 0; i < inSamples; ++i) {
            const __m128 left = _mm_load_ss(in[0] + i);
            const __m128 right = Channels == 2 ? _mm_load_ss(in[1] + i) : _mm_setzero_ps();
            __m128 x = _mm_shuffle_ps(left, right, _MM_SHUFFLE(0, 0, 0, 0));
            hiir::StageProcSseV2<stages>::process_sample_pos(x, up_.data());
            x = _mm_shuffle_ps(x, x, _MM_SHUFFLE(2, 3, 0, 1));
            _mm_storel_pi(reinterpret_cast<__m64 *>(out[0] + 2 * i), x);
            if constexpr (Channels == 2) {
                _mm_storeh_pi(reinterpret_cast<__m64 *>(out[1] + 2 * i), x);
            }
        }
    }

    template <int Channels>
    void downBlock(float *const *out, const float *const *in, int outSamples) noexcept {
        const __m128 half = _mm_set1_ps(0.5f);
        for (int i = 0; i < outSamples; ++i) {
            __m128 x =
                _mm_loadl_pi(_mm_setzero_ps(), reinterpret_cast<const __m64 *>(in[0] + 2 * i));
            if constexpr (Channels == 2) {
                x = _mm_loadh_pi(x, reinterpret_cast<const __m64 *>(in[1] + 2 * i));
            }
            hiir::StageProcSseV2<stages>::process_sample_pos(x, down_.data());
            x = _mm_mul_ps(_mm_add_ps(x, _mm_shuffle_ps(x, x, _MM_SHUFFLE(2, 3, 0, 1))), half);
            _mm_store_ss(out[0] + i, x);
            if constexpr (Channels == 2) {
                _mm_store_ss(out[1] + i, _mm_movehl_ps(x, x));
            }
        }
    }

    Filter up_;
    Filter down_;
};

template <int NC>
using StereoHalfband =
    std::conditional_t<halfbandUsesSimd<NC>, PackedStereoHalfband<NC>, PerChannelHalfband<NC>>;

#elif defined(ANALOG_HALFBAND_BACKEND_NEON) // FET 76: the same packing for 64-bit ARM

// Lanes 0 and 1 are the first channel, 2 and 3 the second. The filter memory is copied to locals for
// the length of a block, so it lives in registers. Every sample is bit-identical to one HIIR object
// per channel.
template <int NC> class PackedStereoHalfband {
    static_assert(halfbandUsesSimd<NC>);

  public:
    PackedStereoHalfband() noexcept { clear(); }

    void setCoefficients(const double *coefs) noexcept {
        for (int i = 0; i < NC; ++i) {
            const auto stage = static_cast<std::size_t>(i / 2);
            const auto lane = static_cast<std::size_t>((i ^ 1) & 1);
            coefs_[stage][lane] = coefs_[stage][lane + 2] = static_cast<float>(coefs[i]);
        }
    }

    void clear() noexcept { up_ = down_ = Memory{}; }

    void up(float *const *out, const float *const *in, int channels, int inSamples) noexcept {
        if (channels == 2) {
            upBlock<2>(out, in, inSamples);
        } else if (channels == 1) {
            const Memory before = up_;
            upBlock<1>(out, in, inSamples);
            keepSecondChannel(up_, before);
        }
    }

    // out[c] may be the start of in[c].
    void down(float *const *out, const float *const *in, int channels, int outSamples) noexcept {
        if (channels == 2) {
            downBlock<2>(out, in, outSamples);
        } else if (channels == 1) {
            const Memory before = down_;
            downBlock<1>(out, in, outSamples);
            keepSecondChannel(down_, before);
        }
    }

  private:
    static constexpr std::size_t stages = NC / 2;
    using Memory = std::array<std::array<float, 4>, stages + 1>; // entry 0: input memory only

    struct Registers {
        float32x4_t memory[stages + 1];
        float32x4_t coef[stages];

        template <std::size_t Stage = 0> inline float32x4_t run(float32x4_t x) noexcept {
            if constexpr (Stage == stages) {
                memory[stages] = x;
                return x;
            } else {
                const float32x4_t before = memory[Stage];
                memory[Stage] = x;
                return run<Stage + 1>(vaddq_f32(
                    before, vmulq_f32(vsubq_f32(x, memory[Stage + 1]), coef[Stage])));
            }
        }
    };

    Registers load(const Memory &memory) const noexcept {
        Registers r;
        for (std::size_t i = 0; i <= stages; ++i) r.memory[i] = vld1q_f32(memory[i].data());
        for (std::size_t i = 0; i < stages; ++i) r.coef[i] = vld1q_f32(coefs_[i].data());
        return r;
    }
    static void store(Memory &memory, const Registers &r) noexcept {
        for (std::size_t i = 0; i <= stages; ++i) vst1q_f32(memory[i].data(), r.memory[i]);
    }

    // A channel that is not processed keeps its state, as with one filter per channel.
    static void keepSecondChannel(Memory &memory, const Memory &before) noexcept {
        for (std::size_t stage = 0; stage < memory.size(); ++stage) {
            memory[stage][2] = before[stage][2];
            memory[stage][3] = before[stage][3];
        }
    }

    template <int Channels>
    void upBlock(float *const *out, const float *const *in, int inSamples) noexcept {
        Registers r = load(up_);
        const float *const in0 = in[0], *const in1 = Channels == 2 ? in[1] : nullptr;
        float *const out0 = out[0], *const out1 = Channels == 2 ? out[1] : nullptr;
        for (int i = 0; i < inSamples; ++i) {
            const float32x2_t second = Channels == 2 ? vld1_dup_f32(in1 + i) : vdup_n_f32(0.0f);
            const float32x4_t x = vrev64q_f32(r.run(vcombine_f32(vld1_dup_f32(in0 + i), second)));
            vst1_f32(out0 + 2 * i, vget_low_f32(x));
            if constexpr (Channels == 2) {
                vst1_f32(out1 + 2 * i, vget_high_f32(x));
            }
        }
        store(up_, r);
    }

    template <int Channels>
    void downBlock(float *const *out, const float *const *in, int outSamples) noexcept {
        Registers r = load(down_);
        const float *const in0 = in[0], *const in1 = Channels == 2 ? in[1] : nullptr;
        float *const out0 = out[0], *const out1 = Channels == 2 ? out[1] : nullptr;
        const float32x2_t half = vdup_n_f32(0.5f);
        for (int i = 0; i < outSamples; ++i) {
            const float32x2_t second = Channels == 2 ? vld1_f32(in1 + 2 * i) : vdup_n_f32(0.0f);
            const float32x4_t x = r.run(vcombine_f32(vld1_f32(in0 + 2 * i), second));
            const float32x2_t sums = vmul_f32(vpadd_f32(vget_low_f32(x), vget_high_f32(x)), half);
            vst1_lane_f32(out0 + i, sums, 0);
            if constexpr (Channels == 2) {
                vst1_lane_f32(out1 + i, sums, 1);
            }
        }
        store(down_, r);
    }

    Memory up_{};
    Memory down_{};
    std::array<std::array<float, 4>, stages> coefs_{};
};

template <int NC>
using StereoHalfband =
    std::conditional_t<halfbandUsesSimd<NC>, PackedStereoHalfband<NC>, PerChannelHalfband<NC>>;

#else

template <int NC> using StereoHalfband = PerChannelHalfband<NC>;

#endif

} // namespace analog::shared
