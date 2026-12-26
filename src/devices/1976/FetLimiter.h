// Modified by lolfireball, 2026-12-24, for FET 76; the original is by ClouDSP. See README.md.
#pragma once

#include "components/math/DoublePair.h"
#include "devices/1976/FastLoop.h"
#include "devices/1976/GainCell.h"
#include "devices/1976/InputStage.h"
#include "devices/1976/LimiterConfig.h"
#include "devices/1976/LimiterParameters.h"
#include "devices/1976/LineAmp.h"
#include "devices/1976/Preamp.h"
#include "devices/1976/SideChain.h"

#include <array>
#include <atomic>
#include <cstddef>

namespace analog::asp_1976 {

// Spec V1 FET limiter, spec §2: S1 (InputStage), S2 (GainCell), S3 (Preamp), S4 to S6 (LineAmp),
// SC1 and SC3 (SideChain) closing the feedback loop from the preamp output to the gain cell.
//
// FET 76: stereo only and always linked, both sides are turned down by the same amount. ClouDSP's
// also has mono, independent channels, attack off and ratio none.
class FetLimiter final {
  public:
    // Throws std::invalid_argument if the config is out of range.
    explicit FetLimiter(const LimiterConfig &config = {});

    // sampleRate 44100..12288000. Throws std::invalid_argument outside that range.
    void prepare(double sampleRate);
    void reset() noexcept;
    // Two channels in place, any numSamples.
    void process(float *left, float *right, int numSamples) noexcept;
    // numSamples of digital silence in. True if the output is exact silence too: the audio filters
    // have rung out and only the release has gone on. False if process() is needed as usual.
    [[nodiscard]] bool passSilence(int numSamples) noexcept;
    // Units: LimiterParameters.h. Values are clamped. Safe from any thread.
    void setParameter(Parameter parameter, double value) noexcept;

    // >= 0, at the end of the last block. Audio thread.
    [[nodiscard]] double getGainReductionDb() const noexcept;

  private:
    // Left and right channel in the two lanes.
    using Frame = math::DoublePair;

    struct State {
        InputStage::State input;
        LineAmp::State line;
        SideChain::State hold;
    };

    using Dials = std::array<double, parameterCount>;

    // "Points settled" 8: what each control moves, smoothed per sample.
    struct Controls {
        bool operator==(const Controls &) const = default;

        double padGain = 1.0;
        double outputGain = 1.0;
        SideChain::Controls sideChain;
    };

    // The control each dial asks for, worked out again only when a dial has moved.
    void readTargets() noexcept;
    [[nodiscard]] static Controls controlsFor(const Dials &dials) noexcept;
    void advanceControls() noexcept;
    void advanceGains() noexcept;
    void advanceSlowLaw(const SideChain::Controls &targets) noexcept;

    static constexpr int runLength = 64;
    // Up to runLength frames in place, stage by stage, while the side chain's controls stand still.
    void processRun(Frame *frames, int count) noexcept;
    void processFrame(Frame &volts) noexcept;
    // A channel that went non-finite restarts from silence.
    void repair(Frame *frames, int count) noexcept;

    LimiterConfig config_;
    InputStage input_;
    GainCell cell_;
    Preamp preamp_;
    LineAmp line_;
    SideChain sideChain_;
    State state_;
    std::array<std::atomic<double>, parameterCount> targets_;
    Dials dials_{};           // the targets_ that controlTargets_ was worked out from
    Controls controlTargets_; // audio thread
    Controls controls_;
    bool settled_ = false;  // nothing glides
    bool released_ = false; // in silence, and the hold node has come to rest
    double smoothingStep_ = 1.0;
    double perFullScaleVolt_ = 1.0;
};

} // namespace analog::asp_1976
