// Modified by lolfireball, 2026-12-24, for FET 76; the original is by ClouDSP. See README.md.
#pragma once

#include <cstdint>
#include <limits>

// Two doubles (left, right) processed as one SSE2 register on x64, one NEON register on 64-bit ARM
// (added for FET 76), as two scalars elsewhere.
// Every operation is the IEEE operation the scalar code uses (add, mul, div, sqrt are correctly
// rounded in both forms), so each lane is bit-identical to the scalar expression written in the
// same order. Never let the compiler contract a * b + c into FMA here (no /fp:fast, -ffast-math).

#if defined(_M_X64) || defined(__x86_64__)
#include <emmintrin.h>
#define ANALOG_DOUBLE_PAIR_SSE2 1
#elif defined(__aarch64__)
#include <arm_neon.h>
#define ANALOG_DOUBLE_PAIR_NEON 1
#else
#include <cmath>
#endif

namespace analog::math {

#if defined(ANALOG_DOUBLE_PAIR_SSE2)

struct DoublePair {
    __m128d v;
};

inline DoublePair pairOf(double left, double right) noexcept { return {_mm_set_pd(right, left)}; }
inline DoublePair splat(double value) noexcept { return {_mm_set1_pd(value)}; }
inline double leftOf(DoublePair a) noexcept { return _mm_cvtsd_f64(a.v); }
inline double rightOf(DoublePair a) noexcept { return _mm_cvtsd_f64(_mm_unpackhi_pd(a.v, a.v)); }

inline DoublePair operator+(DoublePair a, DoublePair b) noexcept { return {_mm_add_pd(a.v, b.v)}; }
inline DoublePair operator-(DoublePair a, DoublePair b) noexcept { return {_mm_sub_pd(a.v, b.v)}; }
inline DoublePair operator*(DoublePair a, DoublePair b) noexcept { return {_mm_mul_pd(a.v, b.v)}; }
inline DoublePair operator/(DoublePair a, DoublePair b) noexcept { return {_mm_div_pd(a.v, b.v)}; }
inline DoublePair sqrt(DoublePair a) noexcept { return {_mm_sqrt_pd(a.v)}; }
inline DoublePair abs(DoublePair a) noexcept { return {_mm_andnot_pd(_mm_set1_pd(-0.0), a.v)}; }

// Lane masks: all bits set where true.
struct PairMask {
    __m128d v;
};
inline PairMask operator<(DoublePair a, DoublePair b) noexcept { return {_mm_cmplt_pd(a.v, b.v)}; }
inline PairMask operator>(DoublePair a, DoublePair b) noexcept { return {_mm_cmpgt_pd(a.v, b.v)}; }
inline PairMask operator<=(DoublePair a, DoublePair b) noexcept { return {_mm_cmple_pd(a.v, b.v)}; }
inline PairMask operator&(PairMask a, PairMask b) noexcept { return {_mm_and_pd(a.v, b.v)}; }
inline PairMask operator|(PairMask a, PairMask b) noexcept { return {_mm_or_pd(a.v, b.v)}; }
inline PairMask operator~(PairMask a) noexcept {
    return {_mm_xor_pd(a.v, _mm_castsi128_pd(_mm_set1_epi32(-1)))};
}
// Bit 0 = left lane, bit 1 = right lane.
inline int bitsOf(PairMask m) noexcept { return _mm_movemask_pd(m.v); }
inline PairMask maskOf(int bits) noexcept {
    return {_mm_castsi128_pd(_mm_set_epi64x((bits & 2) ? -1 : 0, (bits & 1) ? -1 : 0))};
}
// m ? a : b per lane.
inline DoublePair select(PairMask m, DoublePair a, DoublePair b) noexcept {
    return {_mm_or_pd(_mm_and_pd(m.v, a.v), _mm_andnot_pd(m.v, b.v))};
}

#elif defined(ANALOG_DOUBLE_PAIR_NEON) // FET 76: one NEON register on 64-bit ARM

struct DoublePair {
    float64x2_t v;
};

inline DoublePair pairOf(double left, double right) noexcept {
    return {vcombine_f64(vdup_n_f64(left), vdup_n_f64(right))};
}
inline DoublePair splat(double value) noexcept { return {vdupq_n_f64(value)}; }
inline double leftOf(DoublePair a) noexcept { return vgetq_lane_f64(a.v, 0); }
inline double rightOf(DoublePair a) noexcept { return vgetq_lane_f64(a.v, 1); }

inline DoublePair operator+(DoublePair a, DoublePair b) noexcept { return {vaddq_f64(a.v, b.v)}; }
inline DoublePair operator-(DoublePair a, DoublePair b) noexcept { return {vsubq_f64(a.v, b.v)}; }
inline DoublePair operator*(DoublePair a, DoublePair b) noexcept { return {vmulq_f64(a.v, b.v)}; }
inline DoublePair operator/(DoublePair a, DoublePair b) noexcept { return {vdivq_f64(a.v, b.v)}; }
inline DoublePair sqrt(DoublePair a) noexcept { return {vsqrtq_f64(a.v)}; }
inline DoublePair abs(DoublePair a) noexcept { return {vabsq_f64(a.v)}; }

// Lane masks: all bits set where true.
struct PairMask {
    uint64x2_t v;
};
inline PairMask operator<(DoublePair a, DoublePair b) noexcept { return {vcltq_f64(a.v, b.v)}; }
inline PairMask operator>(DoublePair a, DoublePair b) noexcept { return {vcgtq_f64(a.v, b.v)}; }
inline PairMask operator<=(DoublePair a, DoublePair b) noexcept { return {vcleq_f64(a.v, b.v)}; }
inline PairMask operator&(PairMask a, PairMask b) noexcept { return {vandq_u64(a.v, b.v)}; }
inline PairMask operator|(PairMask a, PairMask b) noexcept { return {vorrq_u64(a.v, b.v)}; }
inline PairMask operator~(PairMask a) noexcept {
    return {vreinterpretq_u64_u32(vmvnq_u32(vreinterpretq_u32_u64(a.v)))};
}
// Bit 0 = left lane, bit 1 = right lane.
inline int bitsOf(PairMask m) noexcept {
    const std::uint64_t lanes = vget_lane_u64(vreinterpret_u64_u32(vmovn_u64(m.v)), 0);
    return static_cast<int>((lanes & 1) | ((lanes >> 62) & 2));
}
inline PairMask maskOf(int bits) noexcept {
    return {vcombine_u64(vdup_n_u64((bits & 1) ? ~std::uint64_t{0} : 0),
                         vdup_n_u64((bits & 2) ? ~std::uint64_t{0} : 0))};
}
// m ? a : b per lane.
inline DoublePair select(PairMask m, DoublePair a, DoublePair b) noexcept {
    return {vbslq_f64(m.v, a.v, b.v)};
}

#else

struct DoublePair {
    double l;
    double r;
};

inline DoublePair pairOf(double left, double right) noexcept { return {left, right}; }
inline DoublePair splat(double value) noexcept { return {value, value}; }
inline double leftOf(DoublePair a) noexcept { return a.l; }
inline double rightOf(DoublePair a) noexcept { return a.r; }

inline DoublePair operator+(DoublePair a, DoublePair b) noexcept { return {a.l + b.l, a.r + b.r}; }
inline DoublePair operator-(DoublePair a, DoublePair b) noexcept { return {a.l - b.l, a.r - b.r}; }
inline DoublePair operator*(DoublePair a, DoublePair b) noexcept { return {a.l * b.l, a.r * b.r}; }
inline DoublePair operator/(DoublePair a, DoublePair b) noexcept { return {a.l / b.l, a.r / b.r}; }
inline DoublePair sqrt(DoublePair a) noexcept { return {std::sqrt(a.l), std::sqrt(a.r)}; }
inline DoublePair abs(DoublePair a) noexcept { return {std::abs(a.l), std::abs(a.r)}; }

struct PairMask {
    bool l;
    bool r;
};
inline PairMask operator<(DoublePair a, DoublePair b) noexcept { return {a.l < b.l, a.r < b.r}; }
inline PairMask operator>(DoublePair a, DoublePair b) noexcept { return {a.l > b.l, a.r > b.r}; }
inline PairMask operator<=(DoublePair a, DoublePair b) noexcept { return {a.l <= b.l, a.r <= b.r}; }
inline PairMask operator&(PairMask a, PairMask b) noexcept { return {a.l && b.l, a.r && b.r}; }
inline PairMask operator|(PairMask a, PairMask b) noexcept { return {a.l || b.l, a.r || b.r}; }
inline PairMask operator~(PairMask a) noexcept { return {!a.l, !a.r}; }
inline int bitsOf(PairMask m) noexcept { return (m.l ? 1 : 0) | (m.r ? 2 : 0); }
inline PairMask maskOf(int bits) noexcept { return {(bits & 1) != 0, (bits & 2) != 0}; }
inline DoublePair select(PairMask m, DoublePair a, DoublePair b) noexcept {
    return {m.l ? a.l : b.l, m.r ? a.r : b.r};
}

#endif

// std::clamp(v, lo, hi) exactly: v < lo ? lo : (hi < v ? hi : v).
inline DoublePair clampPair(DoublePair v, DoublePair lo, DoublePair hi) noexcept {
    return select(v < lo, lo, select(hi < v, hi, v));
}
// std::max(a, b) exactly: a < b ? b : a.
inline DoublePair maxPair(DoublePair a, DoublePair b) noexcept { return select(a < b, b, a); }
// std::min(a, b) exactly: b < a ? b : a.
inline DoublePair minPair(DoublePair a, DoublePair b) noexcept { return select(b < a, b, a); }

// FET 76: a[i] = 1 / sqrt(a[i]) for N values that do not depend on each other, a[i] >= 1.
template <int N> inline void inverseRoots(DoublePair *a) noexcept {
#if defined(ANALOG_DOUBLE_PAIR_NEON)
    // An 8-bit estimate and three Newton steps (16, 32, then full precision to an ulp or two).
    float64x2_t r[N];
    for (int i = 0; i < N; ++i)
        r[i] = vrsqrteq_f64(a[i].v);
    for (int step = 0; step < 3; ++step)
        for (int i = 0; i < N; ++i)
            r[i] = vmulq_f64(r[i], vrsqrtsq_f64(vmulq_f64(a[i].v, r[i]), r[i]));
    for (int i = 0; i < N; ++i)
        a[i].v = r[i];
#else
    for (int i = 0; i < N; ++i)
        a[i] = splat(1.0) / sqrt(a[i]);
#endif
}

// FET 76: two channels of samples to frames times scale. Non-finite samples read as 0, others are
// held within +-limit.
inline void loadFrames(DoublePair *frames, const float *left, const float *right, int count,
                       float limit, double scale) noexcept {
    int i = 0;
#if defined(ANALOG_DOUBLE_PAIR_NEON)
    const float32x4_t largest = vdupq_n_f32(std::numeric_limits<float>::max());
    const float32x4_t high = vdupq_n_f32(limit);
    const float32x4_t low = vdupq_n_f32(-limit);
    const auto clean = [&](float32x4_t x) {
        const uint32x4_t finite = vcleq_f32(vabsq_f32(x), largest);
        x = vreinterpretq_f32_u32(vandq_u32(vreinterpretq_u32_f32(x), finite));
        return vmaxq_f32(vminq_f32(x, high), low);
    };
    for (; i + 4 <= count; i += 4) {
        const float32x4_t l = clean(vld1q_f32(left + i));
        const float32x4_t r = clean(vld1q_f32(right + i));
        const float32x4_t a = vzip1q_f32(l, r);
        const float32x4_t b = vzip2q_f32(l, r);
        frames[i].v = vmulq_n_f64(vcvt_f64_f32(vget_low_f32(a)), scale);
        frames[i + 1].v = vmulq_n_f64(vcvt_high_f64_f32(a), scale);
        frames[i + 2].v = vmulq_n_f64(vcvt_f64_f32(vget_low_f32(b)), scale);
        frames[i + 3].v = vmulq_n_f64(vcvt_high_f64_f32(b), scale);
    }
#endif
    const auto one = [&](float x) {
        const float size = x < 0.0f ? -x : x;
        if (!(size <= std::numeric_limits<float>::max()))
            return 0.0;
        return static_cast<double>(x < -limit ? -limit : (limit < x ? limit : x)) * scale;
    };
    for (; i < count; ++i)
        frames[i] = pairOf(one(left[i]), one(right[i]));
}

// FET 76: frames times scale to two channels of samples.
inline void storeFrames(const DoublePair *frames, float *left, float *right, int count,
                        double scale) noexcept {
    int i = 0;
#if defined(ANALOG_DOUBLE_PAIR_NEON)
    for (; i + 4 <= count; i += 4) {
        const float32x4_t a = vcvt_high_f32_f64(vcvt_f32_f64(vmulq_n_f64(frames[i].v, scale)),
                                                vmulq_n_f64(frames[i + 1].v, scale));
        const float32x4_t b = vcvt_high_f32_f64(vcvt_f32_f64(vmulq_n_f64(frames[i + 2].v, scale)),
                                                vmulq_n_f64(frames[i + 3].v, scale));
        vst1q_f32(left + i, vuzp1q_f32(a, b));
        vst1q_f32(right + i, vuzp2q_f32(a, b));
    }
#endif
    for (; i < count; ++i) {
        const DoublePair out = frames[i] * splat(scale);
        left[i] = static_cast<float>(leftOf(out));
        right[i] = static_cast<float>(rightOf(out));
    }
}

} // namespace analog::math
