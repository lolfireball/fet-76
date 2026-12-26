// Modified by lolfireball, 2026-12-24, for FET 76; the original is by ClouDSP. See README.md.
#pragma once

#include "components/math/DoublePair.h"
#include "devices/1976/LimiterValues.h"

namespace analog::asp_1976 {

// First-order TPT (zero-delay feedback) section; one channel per lane, the caller
// keeps the state.
class FirstOrderSection {
  public:
    void prepare(double cornerHz, double sampleRate) noexcept;
    [[nodiscard]] math::DoublePair lowPass(math::DoublePair input,
                                           math::DoublePair &state) const noexcept {
        const math::DoublePair v = (input - state) * math::splat(gain_);
        const math::DoublePair output = v + state;
        state = output + v;
        return output;
    }
    [[nodiscard]] math::DoublePair highPass(math::DoublePair input,
                                            math::DoublePair &state) const noexcept {
        return input - lowPass(input, state);
    }

    // FET 76: with d = input - state, the high-pass is (1 - gain) d, the low-pass state + gain d, and
    // the state moves on by 2 gain d.
    [[nodiscard]] double gain() const noexcept { return gain_; }

  private:
    double gain_ = 0.0;
};

// FET 76: frames in place through high-pass -> scale -> [high-pass] -> [low-pass]. Each filter works
// on the frame after the one the next filter is on, so they run side by side instead of waiting.
template <bool SecondHighPass, bool LowPass>
inline void filterRun(math::DoublePair *frames, int count, double scale, double g1,
                      math::DoublePair &state1, double g2, math::DoublePair *state2, double g3,
                      math::DoublePair &state3) noexcept {
    using math::DoublePair;
    using math::splat;
    constexpr int second = 1;
    constexpr int third = SecondHighPass ? 2 : 1;
    constexpr int delay = (SecondHighPass ? 1 : 0) + (LowPass ? 1 : 0);
    const DoublePair out1 = splat(scale * (1.0 - g1));
    const DoublePair move1 = splat(2.0 * g1);
    const DoublePair out2 = splat(1.0 - g2);
    const DoublePair move2 = splat(2.0 * g2);
    const DoublePair out3 = splat(g3);
    const DoublePair move3 = splat(2.0 * g3);
    DoublePair s1 = state1;
    DoublePair s2 = SecondHighPass ? *state2 : splat(0.0);
    DoublePair s3 = state3;
    DoublePair a = splat(0.0); // after the first high-pass and the scale
    DoublePair b = splat(0.0); // after the last high-pass
    const auto step = [&](int t, bool all) {
        if constexpr (LowPass) {
            if (all || (t >= third && t - third < count)) {
                const DoublePair d = b - s3;
                frames[t - third] = s3 + out3 * d;
                s3 = s3 + move3 * d;
            }
        }
        if constexpr (SecondHighPass) {
            if (all || (t >= second && t - second < count)) {
                const DoublePair d = a - s2;
                b = out2 * d;
                s2 = s2 + move2 * d;
                if constexpr (!LowPass)
                    frames[t - second] = b;
            }
        }
        if (all || t < count) {
            const DoublePair d = frames[t] - s1;
            a = out1 * d;
            s1 = s1 + move1 * d;
            if constexpr (!SecondHighPass) {
                b = a;
                if constexpr (!LowPass)
                    frames[t] = b;
            }
        }
    };
    int t = 0;
    for (; t < delay; ++t)
        step(t, false);
    for (; t < count; ++t)
        step(t, true);
    for (; t < count + delay; ++t)
        step(t, false);
    state1 = s1;
    if constexpr (SecondHighPass)
        *state2 = s2;
    state3 = s3;
}

// T1 and T2 placeholder corners (spec S1, S6; values in LimiterValues.h).
class TransformerCorners {
  public:
    struct State {
        math::DoublePair highPass = math::splat(0.0);
        math::DoublePair lowPass = math::splat(0.0);
    };

    // False when the low-pass corner is too close to Nyquist and is left out.
    [[nodiscard]] static bool lowPassRunsAt(double sampleRate) noexcept;

    void prepare(double sampleRate) noexcept;
    [[nodiscard]] math::DoublePair process(math::DoublePair volts, State &state) const noexcept {
        const math::DoublePair high = highPass_.highPass(volts, state.highPass);
        return lowPassActive_ ? lowPass_.lowPass(high, state.lowPass) : high;
    }

    // FET 76, for filterRun().
    [[nodiscard]] double highPassGain() const noexcept { return highPass_.gain(); }
    [[nodiscard]] double lowPassGain() const noexcept { return lowPass_.gain(); }
    [[nodiscard]] bool lowPassActive() const noexcept { return lowPassActive_; }

  private:
    FirstOrderSection highPass_;
    FirstOrderSection lowPass_;
    bool lowPassActive_ = false;
};

// spec S1: input pad as a gain into T1, then a FITTED curve that bends the two halves unevenly.
class InputStage {
  public:
    using State = TransformerCorners::State;

    void prepare(double sampleRate) noexcept;
    [[nodiscard]] math::DoublePair process(math::DoublePair volts, double padGain,
                                           State &state) const noexcept {
        const math::DoublePair p = t1_.process(volts * math::splat(padGain), state);
        const math::DoublePair q = p / math::splat(values::inputEvenKneeVolts);
        return p +
               math::splat(values::inputEvenPerVolt) * p * p / math::sqrt(math::splat(1.0) + q * q);
    }

    // FET 76: process() for a run of frames in place. The curve's division and square root are one
    // reciprocal root per frame, refined to double precision, that overlap from frame to frame.
    // The frames come with the pad gain applied.
    void processBlock(math::DoublePair *frames, int count, State &state) const noexcept {
        (t1_.lowPassActive() ? filterRun<false, true> : filterRun<false, false>)(
            frames, count, 1.0, t1_.highPassGain(), state.highPass, 0.0, nullptr,
            t1_.lowPassGain(), state.lowPass);
        constexpr double inverseKnee = 1.0 / values::inputEvenKneeVolts;
        const math::DoublePair one = math::splat(1.0);
        const math::DoublePair bend = math::splat(values::inputEvenPerVolt);
        const math::DoublePair scale = math::splat(inverseKnee * inverseKnee);
        int i = 0;
        for (; i + 4 <= count; i += 4) {
            math::DoublePair square[4];
            math::DoublePair root[4];
            for (int k = 0; k < 4; ++k)
                square[k] = frames[i + k] * frames[i + k];
            for (int k = 0; k < 4; ++k)
                root[k] = one + square[k] * scale;
            math::inverseRoots<4>(root);
            for (int k = 0; k < 4; ++k)
                frames[i + k] = frames[i + k] + bend * square[k] * root[k];
        }
        for (; i < count; ++i) {
            const math::DoublePair square = frames[i] * frames[i];
            math::DoublePair root[1] = {one + square * scale};
            math::inverseRoots<1>(root);
            frames[i] = frames[i] + bend * square * root[0];
        }
    }

  private:
    TransformerCorners t1_;
};

} // namespace analog::asp_1976
