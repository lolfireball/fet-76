// Modified by lolfireball, 2026-12-24, for FET 76; the original is by ClouDSP. See README.md.
#pragma once

#include "devices/1976/InputStage.h"

namespace analog::asp_1976 {

// spec S4 to S6: C9 into the output pot, line amp gain, T2.
class LineAmp {
  public:
    struct State {
        math::DoublePair coupling = math::splat(0.0);
        TransformerCorners::State t2;
    };

    void prepare(double sampleRate) noexcept;
    // outputGain: S4 pot as a linear gain.
    [[nodiscard]] math::DoublePair process(math::DoublePair preampVolts, double outputGain,
                                           State &state) const noexcept {
        const math::DoublePair potVolts =
            math::splat(outputGain) * coupling_.highPass(preampVolts, state.coupling);
        return t2_.process(math::splat(gain_) * potVolts, state.t2);
    }

    // FET 76: process() for a run of frames in place.
    void processBlock(math::DoublePair *frames, int count, double outputGain,
                      State &state) const noexcept {
        (t2_.lowPassActive() ? filterRun<true, true> : filterRun<true, false>)(
            frames, count, outputGain * gain_, coupling_.gain(), state.coupling,
            t2_.highPassGain(), &state.t2.highPass, t2_.lowPassGain(), state.t2.lowPass);
    }

  private:
    FirstOrderSection coupling_;
    TransformerCorners t2_;
    double gain_ = 1.0;
};

} // namespace analog::asp_1976
