// Modified by lolfireball, 2026-12-24, for FET 76; the original is by ClouDSP. See README.md.
// spec §2 signal flow, §3 controls, §4 S1 to S6, SC1, SC2 getter, SC3.
#include "devices/1976/FetLimiter.h"

#include "components/realtime/ScopedDenormalFlush.h"
#include "devices/1976/LimiterValues.h"
#include "devices/1976/Tapers.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace analog::asp_1976 {

namespace {

constexpr int bothLanes = 3; // math::bitsOf

// +60 dBFS: a broken huge sample would otherwise hold the slow transformer filters for 20 s.
constexpr double inputLimit = 1000.0;
// 16x oversampling at the highest host rate, 768 kHz.
constexpr double highestSampleRate = 12288000.0;

// A gain gliding to a muted dial snaps to exact zero below this (-140 dB).
constexpr double muteSnapGain = 1.0e-7;

// Threshold drop per volt this close to its target jumps there.
constexpr double slowLawSnap = 1.0e-3;

// One glide step for two values, which land on their targets once within -200 dB of them.
void glide(double &a, double &b, double targetA, double targetB, double step) noexcept {
    const math::DoublePair target = math::pairOf(targetA, targetB);
    math::DoublePair value = math::pairOf(a, b);
    value = value + math::splat(step) * (target - value);
    const math::PairMask lands = math::abs(target - value) <=
                                 math::splat(1.0e-10) * math::abs(target) + math::splat(1.0e-12);
    value = math::select(lands, target, value);
    a = math::leftOf(value);
    b = math::rightOf(value);
}

double fromDb(double db) noexcept { return std::pow(10.0, db / 20.0); }

// The soft all-buttons loop gets shallower as attack / release grows; this makes up for it, and is
// 1 at marks 4 / 4.
double allButtonsDrive(double attack, double release) noexcept {
    constexpr double q = values::allButtonsDepthCompensation;
    constexpr double atMark4 =
        1.0 + q * values::allButtonsAttackSeconds[3] / values::allButtonsReleaseSeconds[3];
    return (1.0 + q * attack / release) / atMark4;
}

} // namespace

FetLimiter::FetLimiter(const LimiterConfig &config) : config_(config) {
    if (!(std::isfinite(config.fullScaleVolts) && config.fullScaleVolts > 0.0))
        throw std::invalid_argument("FetLimiter: config value out of range");
    for (std::size_t i = 0; i < parameterCount; ++i)
        targets_[i].store(parameterInfo[i].defaultValue);
}

void FetLimiter::prepare(double sampleRate) {
    if (!(sampleRate >= 44100.0 && sampleRate <= highestSampleRate))
        throw std::invalid_argument("FetLimiter: prepare argument out of range");
    perFullScaleVolt_ = 1.0 / config_.fullScaleVolts;
    smoothingStep_ = 1.0 - std::exp(-1.0 / (values::controlSmoothingSeconds * sampleRate));
    input_.prepare(sampleRate);
    cell_.prepare();
    preamp_.prepare();
    line_.prepare(sampleRate);
    sideChain_.prepare(sampleRate);
    reset();
}

void FetLimiter::reset() noexcept {
    state_ = {};
    readTargets();
    controls_ = controlTargets_;
    sideChain_.setControls(controls_.sideChain);
    settled_ = true;
    released_ = false;
}

void FetLimiter::setParameter(Parameter parameter, double value) noexcept {
    const ParameterInfo &info = parameterInfo[parameter];
    if (std::isfinite(value))
        targets_[parameter].store(std::clamp(value, info.minimum, info.maximum));
}

void FetLimiter::readTargets() noexcept {
    Dials dials{};
    for (std::size_t i = 0; i < parameterCount; ++i)
        dials[i] = targets_[i].load();
    if (dials == dials_)
        return;
    dials_ = dials;
    controlTargets_ = controlsFor(dials);
    settled_ = false;
    released_ = false;
}

// spec §3: dial values to what each control moves.
FetLimiter::Controls FetLimiter::controlsFor(const Dials &dials) noexcept {
    const auto mode = static_cast<std::size_t>(std::lround(dials[ratioMode]));
    const values::RatioValues &ratio = values::ratios[mode];
    const double attackDial = dials[attackTime];
    const double releaseDial = dials[releaseTime];
    double attack = ratio.attackScale * secondsAtDial(values::attackSeconds, attackDial);
    double release = ratio.releaseScale * secondsAtDial(values::releaseSeconds, releaseDial);
    double drive = 1.0;
    double threshold = ratio.thresholdVolts;
    if (mode == values::allButtonsMode) {
        attack = secondsAtDial(values::allButtonsAttackSeconds, attackDial);
        release = secondsAtDial(values::allButtonsReleaseSeconds, releaseDial);
        drive = allButtonsDrive(attack, release);
        threshold *= drive * secondsAtDial(values::allButtonsThresholdScale, attackDial);
    }
    return {panelAttenuationGain(dials[inputLevel], PanelDial::input),
            panelAttenuationGain(dials[outputLevel], PanelDial::output) *
                fromDb(ratio.outputGainDb),
            {ratio.detectorGain * drive, threshold, attack, release,
             ratio.releasePullVolts, ratio.slowShare, ratio.slowRiseRatePerSecond,
             ratio.slowFallRatePerSecond, ratio.releaseStretchPerVolt, ratio.thresholdDropPerVolt,
             ratio.thresholdDropPerVoltSquared, ratio.detectorSaturationPerVolt,
             GainCell::controlVolts(ratio.deepestReductionDb)}};
}

void FetLimiter::advanceGains() noexcept {
    glide(controls_.padGain, controls_.outputGain, controlTargets_.padGain,
          controlTargets_.outputGain, smoothingStep_);
    // The glide alone is slow to reach the mute end's exact zero.
    if (controlTargets_.padGain == 0.0 && controls_.padGain < muteSnapGain)
        controls_.padGain = 0.0;
    if (controlTargets_.outputGain == 0.0 && controls_.outputGain < muteSnapGain)
        controls_.outputGain = 0.0;
}

void FetLimiter::advanceControls() noexcept {
    advanceGains();
    SideChain::Controls &chain = controls_.sideChain;
    const SideChain::Controls &target = controlTargets_.sideChain;
    const SideChain::Controls before = chain;
    glide(chain.detectorGain, chain.thresholdVolts, target.detectorGain, target.thresholdVolts,
          smoothingStep_);
    glide(chain.attackSeconds, chain.releaseSeconds, target.attackSeconds, target.releaseSeconds,
          smoothingStep_);
    glide(chain.releasePullVolts, chain.slowShare, target.releasePullVolts, target.slowShare,
          smoothingStep_);
    glide(chain.detectorSaturationPerVolt, chain.deepestControlVolts,
          target.detectorSaturationPerVolt, target.deepestControlVolts, smoothingStep_);
    if (chain.thresholdDropPerVolt != target.thresholdDropPerVolt)
        advanceSlowLaw(target);
    sideChain_.changeControls(before, chain);
    settled_ = controls_ == controlTargets_;
}

// Only all buttons differs from the other ratios here, and always in the threshold drop. The slow
// follower keeps its volts over that switch: it follows the hold voltage on both sides, so it is
// already near its new settled value. Emptying it leaves the level too loud for over a second.
void FetLimiter::advanceSlowLaw(const SideChain::Controls &targets) noexcept {
    SideChain::Controls &chain = controls_.sideChain;
    const bool arrived =
        std::abs(targets.thresholdDropPerVolt - chain.thresholdDropPerVolt) < slowLawSnap;
    const double step = arrived ? 1.0 : smoothingStep_;
    const auto glide = [step](double &value, double target) {
        value = step == 1.0 ? target : value + step * (target - value);
    };
    glide(chain.slowRiseRatePerSecond, targets.slowRiseRatePerSecond);
    glide(chain.slowFallRatePerSecond, targets.slowFallRatePerSecond);
    glide(chain.releaseStretchPerVolt, targets.releaseStretchPerVolt);
    glide(chain.thresholdDropPerVolt, targets.thresholdDropPerVolt);
    glide(chain.thresholdDropPerVoltSquared, targets.thresholdDropPerVoltSquared);
}

void FetLimiter::processRun(Frame *frames, int count) noexcept {
    double outputGains[runLength];
    const bool gliding = !settled_;
    if (gliding) {
        for (int i = 0; i < count; ++i) {
            advanceGains();
            frames[i] = frames[i] * math::splat(controls_.padGain);
            outputGains[i] = controls_.outputGain;
        }
        settled_ = controls_ == controlTargets_;
    }
    input_.processBlock(frames, count, state_.input);
    // S2 then S3: the preamp output is the ladder top the side-chain taps.
    fast::runMode<false>({sideChain_, cell_}, preamp_.gain(), frames, count, state_.hold);
    if (gliding) {
        for (int i = 0; i < count; ++i)
            frames[i] = line_.process(frames[i], outputGains[i], state_.line);
    } else {
        line_.processBlock(frames, count, controls_.outputGain, state_.line);
    }
    repair(frames, count);
}

void FetLimiter::processFrame(Frame &volts) noexcept {
    advanceControls();
    volts = input_.process(volts, controls_.padGain, state_.input);
    fast::runMode<false>({sideChain_, cell_}, preamp_.gain(), &volts, 1, state_.hold);
    volts = line_.process(volts, controls_.outputGain, state_.line);
    repair(&volts, 1);
}

void FetLimiter::repair(Frame *frames, int count) noexcept {
    const Frame largest = math::splat(std::numeric_limits<double>::max());
    math::PairMask fine = math::splat(std::abs(state_.hold.holdVolts)) <= largest;
    for (int i = 0; i < count; ++i)
        fine = fine & (math::abs(frames[i]) <= largest);
    if (math::bitsOf(fine) == bothLanes)
        return;
    const auto keep = [fine](Frame &value) {
        value = math::select(fine, value, math::splat(0.0));
    };
    keep(state_.input.highPass);
    keep(state_.input.lowPass);
    keep(state_.line.coupling);
    keep(state_.line.t2.highPass);
    keep(state_.line.t2.lowPass);
    state_.hold = {};
    for (int i = 0; i < count; ++i)
        keep(frames[i]);
}

void FetLimiter::process(float *left, float *right, int numSamples) noexcept {
    const analog::realtime::ScopedDenormalFlush denormalGuard;
    readTargets();
    released_ = false;
    Frame frames[runLength];
    for (int i = 0; i < numSamples;) {
        // While only the pad and output gains glide, or nothing does, whole runs go stage by stage.
        const bool run = settled_ || controls_.sideChain == controlTargets_.sideChain;
        const int count = run ? std::min(runLength, numSamples - i) : 1;
        math::loadFrames(frames, left + i, right + i, count, static_cast<float>(inputLimit),
                         config_.fullScaleVolts * (settled_ ? controls_.padGain : 1.0));
        if (run)
            processRun(frames, count);
        else
            processFrame(frames[0]);
        math::storeFrames(frames, left + i, right + i, count, perFullScaleVolt_);
        i += count;
    }
}

bool FetLimiter::passSilence(int numSamples) noexcept {
    const analog::realtime::ScopedDenormalFlush denormalGuard;
    readTargets();
    if (!settled_)
        return false;
    // Far below the last bit of any converter, whatever the gain that follows.
    const Frame quiet = math::splat(1.0e-10);
    const math::PairMask rungOut =
        (math::abs(state_.input.highPass) <= quiet) & (math::abs(state_.input.lowPass) <= quiet) &
        (math::abs(state_.line.coupling) <= quiet) & (math::abs(state_.line.t2.highPass) <= quiet) &
        (math::abs(state_.line.t2.lowPass) <= quiet);
    if (math::bitsOf(rungOut) != bothLanes)
        return false;
    state_.input = {};
    state_.line = {};
    if (released_)
        return true;
    const SideChain::State before = state_.hold;
    fast::runMode<true>({sideChain_, cell_}, preamp_.gain(), nullptr, numSamples, state_.hold);
    // Once a block moves the node by less than this, all that is left to come is inaudible too.
    constexpr double still = 1.0e-10;
    released_ = std::abs(state_.hold.holdVolts - before.holdVolts) <= still &&
                std::abs(state_.hold.slowVolts - before.slowVolts) <= still;
    return true;
}

double FetLimiter::getGainReductionDb() const noexcept {
    const double share = controls_.sideChain.slowShare;
    const double reduction = GainCell::reductionDb((1.0 - share) * state_.hold.holdVolts +
                                                   share * state_.hold.slowVolts);
    return std::isfinite(reduction) ? std::max(reduction, 0.0) : 0.0;
}

} // namespace analog::asp_1976
