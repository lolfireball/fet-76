// Modified by lolfireball, 2026-12-24, for FET 76; the original is by ClouDSP. See README.md.
#pragma once

#include "devices/1976/LimiterValues.h"

#include <algorithm>
#include <cmath>

namespace analog::asp_1976 {

// spec SC1: full-wave detector with a gain and threshold per ratio -> one hold node -> control
// volts, a mix of the hold voltage and a slow follower of it. With all buttons in, the follower
// also lowers the threshold and slows the release. All values FITTED (LimiterValues.h). Implicit
// (backward Euler) per-sample update, closed form per conduction state.
//
// FET 76: always linked (SC3), so there is one node for both channels, with twice the capacitance,
// both detectors and both release resistors ("Points settled" 9). FastLoop.h runs it.
class SideChain {
  public:
    struct State {
        double holdVolts = 0.0;
        double slowVolts = 0.0;
    };

    struct Controls {
        bool operator==(const Controls &) const = default;

        double detectorGain = 0.0;
        double thresholdVolts = 1.0;
        double attackSeconds = 1.0;
        double releaseSeconds = 1.0;
        double releasePullVolts = 0.0;
        double slowShare = 0.0;
        double slowRiseRatePerSecond = 1.0;
        double slowFallRatePerSecond = 1.0;
        double releaseStretchPerVolt = 0.0;
        double thresholdDropPerVolt = 0.0;
        double thresholdDropPerVoltSquared = 0.0;
        double detectorSaturationPerVolt = 0.0; // rectified e becomes e / (1 + s e)
        double deepestControlVolts = 1.0;       // the hold stops charging at these control volts
    };

    void prepare(double sampleRate) noexcept;
    void setControls(const Controls &controls) noexcept;
    void changeControls(const Controls &from, const Controls &to) noexcept;

    // What the hold node needs for one sample. While the slow follower stretches the release by u,
    // kept, step and the two inverses carry that factor, which saves dividing by it.
    struct Node {
        double threshold;
        double released; // hold voltage one sample on without any charge
        double kept;     // (hold voltage less the release pull) * u
        double step;     // u * charge step of one detector
        double one;      // u / (u (1 + step) + release): one detector conducts
        double both;     // the same for two detectors
        double deepest;  // deepest GR's control volts less the slow follower's part
        double slowPart; // the slow follower's part of the control volts
        double stretch;  // u
    };

    [[nodiscard]] Node nodeFor(double holdVolts, double slowVolts) const noexcept {
        Node node;
        node.slowPart = slowShare_ * slowVolts;
        node.deepest = deepestControlVolts_ - node.slowPart;
        if (!slowActs_) {
            node.threshold = restThresholdVolts_;
            node.kept = holdVolts - restPullVolts_;
            node.released = std::max(node.kept * releaseInverse_, 0.0);
            node.step = 0.5 * chargeStep_;
            node.one = oneInverse_;
            node.both = bothInverse_;
            node.stretch = 1.0;
            return node;
        }
        node.stretch = 1.0 + releaseStretch_ * slowVolts;
        const double drop = 1.0 + slowVolts * (thresholdDrop_ + slowVolts * thresholdDropSquared_);
        const double release = node.stretch + restRelease_;
        const double inverse = 1.0 / (release * drop);
        node.threshold = restThresholdVolts_ * release * inverse;
        node.kept = holdVolts * node.stretch - restPullVolts_;
        node.released = std::max(node.kept * drop * inverse, 0.0);
        node.step = node.stretch * 0.5 * chargeStep_;
        node.one = node.both = 0.0; // prepareCharge()
        return node;
    }

    // The inverses, needed only by a sample that charges.
    void prepareCharge(Node &node) const noexcept {
        if (!slowActs_)
            return;
        const double one = node.stretch + node.step + restRelease_;
        const double both = one + node.step;
        const double inverse = 1.0 / (one * both);
        node.one = both * inverse;
        node.both = one * inverse;
    }

    // The constants of the release-only path; anything that charges goes through the functions here.
    struct Constants {
        double detectorGain, threshold, pull, release, releaseInverse;
        double stretch, drop, dropSquared;
        double holdShare, slowShare;
        double cornerRest, cornerQuarter, saturation;
        double riseStep, riseInverse, fallStep, fallInverse;
        double charge, cornerSquared, deepest, holdShareInverse;
    };
    [[nodiscard]] Constants constants() const noexcept {
        return {detectorGain_, restThresholdVolts_, restPullVolts_, restRelease_, releaseInverse_,
                releaseStretch_, thresholdDrop_, thresholdDropSquared_, holdShare_, slowShare_,
                cornerRestVolts_, cornerQuarter_, detectorSaturation_, slowRiseStep_,
                slowRiseInverse_, slowFallStep_, slowFallInverse_, chargeStep_,
                cornerSquared_, deepestControlVolts_, holdShareInverse_};
    }
    [[nodiscard]] bool slowActs() const noexcept { return slowActs_; }
    [[nodiscard]] double detectorGain() const noexcept { return detectorGain_; }
    [[nodiscard]] double holdShare() const noexcept { return holdShare_; }

    // Detector volts over the threshold, before the soft corner.
    [[nodiscard]] double detectorVolts(const Node &node, double picked) const noexcept {
        return detectorGain_ * picked - node.threshold;
    }

    // rectified(x).volts > holdVolts, solved for x: no square root, no division.
    [[nodiscard]] bool conducts(double x, double holdVolts) const noexcept {
        if (detectorSaturation_ == 0.0) {
            const double p = holdVolts + cornerRestVolts_;
            return p * (p - x) < cornerQuarter_;
        }
        const double d = 1.0 - detectorSaturation_ * holdVolts;
        const double p = holdVolts + cornerRestVolts_ * d;
        return d > 0.0 && p * (p - x * d) < cornerQuarter_ * d * d;
    }

    struct Rectified {
        double volts;
        double x;
        double root;
        double saturation;
    };
    [[nodiscard]] Rectified rectified(double x) const noexcept {
        const double root = std::sqrt(x * x + cornerSquared_);
        const double volts = 0.5 * (x + root) - cornerRestVolts_;
        if (detectorSaturation_ == 0.0)
            return {volts, x, root, 1.0};
        const double saturation = 1.0 + detectorSaturation_ * std::max(volts, 0.0);
        return {volts / saturation, x, root, saturation};
    }
    // Change of the rectified volts with x.
    [[nodiscard]] static double slope(const Rectified &r) noexcept {
        return 0.5 * (r.x + r.root) / (r.root * r.saturation * r.saturation);
    }

    [[nodiscard]] double limited(const Node &node, double holdVolts) const noexcept {
        if (holdVolts * holdShare_ < 0.999 * node.deepest)
            return std::max(holdVolts, 0.0);
        return std::max(std::min(holdVolts, node.deepest * holdShareInverse_), 0.0);
    }

  private:
    void setThreshold(const Controls &controls) noexcept;
    void setTimes(const Controls &controls) noexcept;
    void setSlowFollower(const Controls &controls) noexcept;

    double sampleSeconds_ = 1.0 / 48000.0;
    double detectorGain_ = 0.0;
    double cornerSquared_ = 0.0;
    double cornerRestVolts_ = 0.0; // soft corner at zero signal, taken off so silence gives 0
    double chargeStep_ = 0.0;      // T / attack seconds
    // With the slow follower at zero.
    double restThresholdVolts_ = 1.0;
    double restRelease_ = 0.0;
    double restPullVolts_ = 0.0;
    double releaseStretch_ = 0.0;
    double thresholdDrop_ = 0.0;
    double thresholdDropSquared_ = 0.0;
    bool slowActs_ = false;
    double slowShare_ = 0.0;
    double slowRiseStep_ = 0.0; // T * slow rate
    double slowFallStep_ = 0.0;
    double detectorSaturation_ = 0.0;
    double deepestControlVolts_ = 1.0;
    // FET 76: worked out once per control change.
    double releaseInverse_ = 1.0;
    double oneInverse_ = 1.0;
    double bothInverse_ = 1.0;
    double holdShare_ = 1.0;
    double holdShareInverse_ = 1.0;
    double slowRiseInverse_ = 1.0;
    double slowFallInverse_ = 1.0;
    double cornerRestFraction_ = 0.0;
    double cornerQuarter_ = 0.0; // a hair under a quarter of cornerSquared_, so silence never conducts
};

} // namespace analog::asp_1976
