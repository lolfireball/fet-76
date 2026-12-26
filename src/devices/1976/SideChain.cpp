// Modified by lolfireball, 2026-12-24, for FET 76; the original is by ClouDSP. See README.md.
// spec §4 SC1 detector, attack and release; SC3 stereo link.
#include "devices/1976/SideChain.h"

#include <cmath>

namespace analog::asp_1976 {

void SideChain::prepare(double sampleRate) noexcept {
    sampleSeconds_ = 1.0 / sampleRate;
    // 0.5 (sqrt(threshold^2 + corner^2) - threshold), the corner being a fixed part of the
    // threshold; written so that nothing cancels.
    constexpr double squared = values::detectorCornerFraction * values::detectorCornerFraction;
    cornerRestFraction_ = 0.5 * squared / (std::sqrt(1.0 + squared) + 1.0);
    setControls({});
}

void SideChain::setControls(const Controls &controls) noexcept {
    setThreshold(controls);
    setTimes(controls);
    setSlowFollower(controls);
}

// FET 76: a gliding control needs its own divisions only, not everyone's.
void SideChain::changeControls(const Controls &from, const Controls &to) noexcept {
    if (from == to)
        return;
    if (from.detectorGain != to.detectorGain || from.thresholdVolts != to.thresholdVolts ||
        from.detectorSaturationPerVolt != to.detectorSaturationPerVolt ||
        from.deepestControlVolts != to.deepestControlVolts)
        setThreshold(to);
    if (from.attackSeconds != to.attackSeconds || from.releaseSeconds != to.releaseSeconds ||
        from.releasePullVolts != to.releasePullVolts)
        setTimes(to);
    if (from.slowShare != to.slowShare || from.slowRiseRatePerSecond != to.slowRiseRatePerSecond ||
        from.slowFallRatePerSecond != to.slowFallRatePerSecond ||
        from.releaseStretchPerVolt != to.releaseStretchPerVolt ||
        from.thresholdDropPerVolt != to.thresholdDropPerVolt ||
        from.thresholdDropPerVoltSquared != to.thresholdDropPerVoltSquared)
        setSlowFollower(to);
}

void SideChain::setThreshold(const Controls &controls) noexcept {
    detectorGain_ = controls.detectorGain;
    const double threshold = controls.thresholdVolts;
    const double cornerVolts = values::detectorCornerFraction * threshold;
    cornerSquared_ = cornerVolts * cornerVolts;
    cornerRestVolts_ = cornerRestFraction_ * threshold;
    cornerQuarter_ = 0.25 * (1.0 - 1.0e-12) * cornerSquared_;
    restThresholdVolts_ = threshold;
    detectorSaturation_ = controls.detectorSaturationPerVolt;
    deepestControlVolts_ = controls.deepestControlVolts;
}

void SideChain::setTimes(const Controls &controls) noexcept {
    const double perSecond = sampleSeconds_ / (controls.attackSeconds * controls.releaseSeconds);
    chargeStep_ = perSecond * controls.releaseSeconds;
    restRelease_ = perSecond * controls.attackSeconds;
    restPullVolts_ = restRelease_ * controls.releasePullVolts;
    // 1 / (1 + release), and the same with half and all of the charge step, for one division.
    const double none = 1.0 + restRelease_;
    const double one = none + 0.5 * chargeStep_;
    const double both = none + chargeStep_;
    const double inverse = 1.0 / (none * one * both);
    releaseInverse_ = inverse * one * both;
    oneInverse_ = inverse * none * both;
    bothInverse_ = inverse * none * one;
}

void SideChain::setSlowFollower(const Controls &controls) noexcept {
    releaseStretch_ = controls.releaseStretchPerVolt;
    thresholdDrop_ = controls.thresholdDropPerVolt;
    thresholdDropSquared_ = controls.thresholdDropPerVoltSquared;
    slowActs_ = releaseStretch_ != 0.0 || thresholdDrop_ != 0.0 || thresholdDropSquared_ != 0.0;
    slowShare_ = controls.slowShare;
    slowRiseStep_ = sampleSeconds_ * controls.slowRiseRatePerSecond;
    slowFallStep_ = sampleSeconds_ * controls.slowFallRatePerSecond;
    holdShare_ = 1.0 - slowShare_;
    holdShareInverse_ = 1.0 / holdShare_;
    slowRiseInverse_ = 1.0 / (1.0 + slowRiseStep_);
    slowFallInverse_ = 1.0 / (1.0 + slowFallStep_);
}

} // namespace analog::asp_1976
