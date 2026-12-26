// SPDX-License-Identifier: AGPL-3.0-only
//
// Quick checks on a block of samples, four at a time where the processor can. The idea and the limits
// are from ClouDSP's OversampledDevice (ASP 1976).
#pragma once

#include <cmath>
#include <limits>

#if defined(__aarch64__)
#include <arm_neon.h>
#endif

// False for a block with a NaN.
inline bool allWithin(const float* x, int count, float limit) noexcept
{
    int i = 0;
#if defined(__aarch64__)
    const float32x4_t limits = vdupq_n_f32(limit);
    uint32x4_t within = vdupq_n_u32(~0u);
    for (; i + 4 <= count; i += 4) within = vandq_u32(within, vcleq_f32(vabsq_f32(vld1q_f32(x + i)), limits));
    if (vminvq_u32(within) == 0) return false;
#endif
    for (; i < count; ++i)
        if (!(std::abs(x[i]) <= limit)) return false;
    return true;
}

inline bool isFinite(const float* x, int count) noexcept { return allWithin(x, count, std::numeric_limits<float>::max()); }

// Sound is told from silence by its first sample, nearly always.
inline bool isSilent(const float* x, int count) noexcept { return count < 1 || (x[0] == 0.0f && allWithin(x, count, 0.0f)); }

// Far above any real audio (+600 dBFS), far below what overflows the oversampling filters.
inline void zeroBrokenSamples(float* x, int count) noexcept
{
    constexpr float limit = 1.0e30f;
    if (allWithin(x, count, limit)) return;
    for (int i = 0; i < count; ++i)
        if (!(std::abs(x[i]) <= limit)) x[i] = 0.0f;   // NaN too
}
