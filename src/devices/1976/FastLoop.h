#pragma once

// FET 76 addition: ClouDSP's limiter loop (detectors, hold node, gain cell, preamp) with less
// arithmetic. Same model, same constants, same tolerance; see "Changes to ClouDSP's code" in the README.
//
//  * Whether a detector conducts is decided without its square root and division, so a sample that
//    only releases needs neither.
//  * A charging sample starts from the released voltage, where the loop is evaluated anyway, and
//    uses Newton's method with the exact slope: two evaluations instead of five or more.
//  * run() keeps everything in registers over a run of samples, in a version for each mode.
//
// run() is the way in. It hands a charging sample to solveCharging(), which hands the rare one that
// does not settle to solve(), a slower solver that cannot fail.

#include "components/math/DoublePair.h"
#include "devices/1976/ClipCurve.h"
#include "devices/1976/GainCell.h"
#include "devices/1976/LimiterValues.h"
#include "devices/1976/SideChain.h"

#include <algorithm>
#include <cmath>
#include <utility>

namespace analog::asp_1976::fast {

inline constexpr int maxSteps = 12;
inline constexpr double tolerance = 1.0e-9;
inline constexpr double kneeVolts = 0.99 * values::hardKneeOnsetFraction * values::preampCeilingVolts;

// What the loop needs besides the hold node.
struct Circuit {
    const SideChain &chain;
    const GainCell &cell;
};

// ClipCurve.h for one channel, with the slope if asked for.
inline double clipped(double volts, double *slope = nullptr) noexcept {
    constexpr double knee = values::hardKneeOnsetFraction;
    constexpr double ceiling = values::preampCeilingVolts;
    const double x = std::abs(volts) * (1.0 / ceiling);
    if (slope != nullptr)
        *slope = 1.0;
    if (x <= knee)
        return volts;
    const double over = x - knee;
    const bool flat = x >= 2.0 - knee;
    if (slope != nullptr)
        *slope = flat ? 0.0 : 1.0 - over * (0.5 / (1.0 - knee));
    return std::copysign(ceiling * (flat ? 1.0 : x - over * over * (0.25 / (1.0 - knee))), volts);
}

// What the full-wave detector picks up from the preamp volts (before its gain and threshold).
inline double picked(double volts) noexcept {
    return std::abs(volts) + values::detectorLean * volts;
}

// One channel's preamp drive: the preamp volts at a gain cell gain of 1.
struct Lane {
    double drive;
    double pick; // picked(drive)

    explicit Lane(double volts) noexcept : drive(volts), pick(picked(volts)) {}

    // The detector's pick at a gain, and how it grows with the gain.
    double at(double gain, bool clean, double &growth) const noexcept {
        if (clean) {
            growth = pick;
            return pick * gain;
        }
        double slope;
        const double volts = clipped(drive * gain, &slope);
        growth = pick * slope;
        return picked(volts);
    }
};

// Hold voltage one sample on, for what the two detectors pick up. Backward Euler on
// dV/dt = (e - V) / attack [conducting] - (V + pull) / release. A diode conducts only if its volts e
// stay above the new hold voltage.
inline double holdAfter(const SideChain &chain, SideChain::Node &node, double pickA,
                        double pickB) noexcept {
    if (pickB > pickA)
        std::swap(pickA, pickB);
    const double high = chain.detectorVolts(node, pickA);
    if (!chain.conducts(high, node.released))
        return node.released;
    chain.prepareCharge(node);
    const double highVolts = chain.rectified(high).volts;
    const double one = chain.limited(node, (node.kept + node.step * highVolts) * node.one);
    const double low = chain.detectorVolts(node, pickB);
    if (!chain.conducts(low, one))
        return one;
    return chain.limited(
        node, (node.kept + node.step * (highVolts + chain.rectified(low).volts)) * node.both);
}

struct Solution {
    double hold;
    double gain; // of the gain cell at that hold voltage
};

// Solves V = F(V), F non-increasing: more control, less signal at the detectors.
inline Solution solve(const Circuit &circuit, SideChain::Node &node, const Lane &a,
                      const Lane &b) noexcept {
    const SideChain &chain = circuit.chain;
    const double slowPart = node.slowPart;
    const double holdPart = chain.holdShare();

    struct Point {
        double hold, gain, gainSlope;
        double after;
        double slope;
    };
    const double loudest = std::max(std::abs(a.drive), std::abs(b.drive));

    Point p;
    p.hold = node.released;
    p.gain = GainCell::gainFrom(circuit.cell.table(), holdPart * p.hold + slowPart, &p.gainSlope);
    // Less gain further on, so a clean start stays clean for every point tried.
    const bool clean = loudest * p.gain < kneeVolts;

    // First the cheap question: does any detector conduct at the released voltage?
    double growA, growB = 0.0;
    double pickA = a.at(p.gain, clean, growA);
    double pickB = 0.0;
    const auto order = [&] {
        pickB = b.at(p.gain, clean, growB);
        if (pickB > pickA) {
            std::swap(pickA, pickB);
            std::swap(growA, growB);
        }
    };
    order();
    if (!chain.conducts(chain.detectorVolts(node, pickA), node.released))
        return {node.released, p.gain};
    chain.prepareCharge(node);

    // F at p, and its slope when wanted.
    const auto evaluate = [&](bool wantSlope) {
        const double high = chain.detectorVolts(node, pickA);
        p.slope = 0.0;
        if (!chain.conducts(high, node.released)) {
            p.after = node.released;
            return;
        }
        const SideChain::Rectified highVolts = chain.rectified(high);
        double open = (node.kept + node.step * highVolts.volts) * node.one;
        p.after = chain.limited(node, open);
        double lowSlope = 0.0;
        double divider = node.one;
        const double low = chain.detectorVolts(node, pickB);
        if (chain.conducts(low, p.after)) {
            const SideChain::Rectified lowVolts = chain.rectified(low);
            open = (node.kept + node.step * (highVolts.volts + lowVolts.volts)) * node.both;
            p.after = chain.limited(node, open);
            divider = node.both;
            if (wantSlope)
                lowSlope = chain.slope(lowVolts) * growB;
        }
        if (wantSlope && p.after == open)
            p.slope = node.step * divider * chain.detectorGain() * holdPart * p.gainSlope *
                      (chain.slope(highVolts) * growA + lowSlope);
    };
    evaluate(true);
    double low = p.hold;
    double high = p.after;
    if (!(high > low))
        return {node.released, p.gain};

    double newton = 1.0 / (1.0 - p.slope);
    double next = p.hold + (p.after - p.hold) * newton;
    for (int i = 0; i < maxSteps; ++i) {
        p.hold = next;
        p.gain = GainCell::gainFrom(circuit.cell.table(), holdPart * p.hold + slowPart, &p.gainSlope);
        pickA = a.at(p.gain, clean, growA);
        order();
        evaluate(false);
        const double residual = p.hold - p.after;
        const double allowed = tolerance * (1.0 + std::abs(p.hold));
        if (std::abs(residual) <= allowed)
            break;
        (residual < 0.0 ? low : high) = p.hold;
        evaluate(true);
        newton = 1.0 / (1.0 - p.slope);
        next = p.hold - residual * newton;
        if (!(next > low && next < high))
            next = 0.5 * (low + high);
    }
    return {p.hold, p.gain};
}

// The charging samples of run(): the same solution as solve(), for one division in all.
//
// With e the rectified volts, S = 1 + s e their saturation and D the divider of the hold node,
// F(V) = V reads (kept S + step e) - V S D = 0, which needs no division to test. Newton's step on it
// has the one division; the next step can reuse its slope. The clamp at the deepest gain reduction
// comes last, because F only falls with V. Anything unusual is left to solve().
template <bool SlowActs>
[[gnu::noinline]] Solution solveCharging(const Circuit &circuit, double released, double threshold,
                                         double kept, double stretch, double slow, double driveA,
                                         double driveB) noexcept {
    const SideChain &chain = circuit.chain;
    const SideChain::Constants k = chain.constants();
    const double *const gains = circuit.cell.table();
    const double holdPart = k.holdShare;
    const double slowPart = k.slowShare * slow;
    const double step = stretch * 0.5 * k.charge;
    const double one = stretch + step + k.release;
    const double both = one + step;
    Lane a(driveA);
    Lane b(driveB);

    double hold = released;
    double slope;
    double gain = GainCell::gainFrom(gains, holdPart * hold + slowPart, &slope);
    const double loudest = std::max(std::abs(driveA), std::abs(driveB));
    const bool clean = loudest * gain < kneeVolts;
    if (clean && b.pick > a.pick)
        std::swap(a, b); // the louder one first

    struct Detected {
        double volts, root, growth, saturation;
    };
    const auto detect = [&](double picked, double grows) {
        const double x = k.detectorGain * picked - threshold;
        const double root = std::sqrt(x * x + k.cornerSquared);
        const double volts = 0.5 * (x + root) - k.cornerRest;
        return Detected{volts, root, (x + root) * grows,
                        SlowActs ? 1.0 + k.saturation * std::max(volts, 0.0) : 1.0};
    };
    // The equation at a hold voltage, times its dividers: what is left over, those dividers, and
    // the two halves of Newton's factor.
    double rest, divider, over, under;
    const auto evaluate = [&] {
        double growA, growB = 0.0;
        double pickA = a.at(gain, clean, growA);
        double pickB = 0.0;
        pickB = b.at(gain, clean, growB);
        if (!clean && pickB > pickA) {
            std::swap(pickA, pickB);
            std::swap(growA, growB);
        }
        const Detected p = detect(pickA, growA);
        const double push = 0.5 * step * k.detectorGain * holdPart * slope;
        // The quieter side's diode conducts too if its volts are above what the louder one alone
        // leaves on the node, which is at least the released voltage.
        if (chain.conducts(k.detectorGain * pickB - threshold, released)) {
            const Detected q = detect(pickB, growB);
            if (q.volts * p.saturation * one > q.saturation * (kept * p.saturation + step * p.volts)) {
                divider = p.saturation * q.saturation * both;
                rest = kept * p.saturation * q.saturation +
                       step * (p.volts * q.saturation + q.volts * p.saturation) - hold * divider;
                const double pr = p.root * p.saturation;
                const double qr = q.root * q.saturation;
                over = pr * qr;
                under = over * divider -
                        push * (p.growth * qr * q.saturation + q.growth * pr * p.saturation);
                return;
            }
        }
        divider = p.saturation * one;
        rest = kept * p.saturation + step * p.volts - hold * divider;
        over = p.root * p.saturation;
        under = over * divider - push * p.growth;
    };

    evaluate();
    double factor = over / under;
    double moved = rest * factor;
    for (int i = 0; i < 4; ++i) {
        hold += moved;
        if (!(hold >= released))
            break;
        gain = GainCell::gainFrom(gains, holdPart * hold + slowPart, &slope);
        evaluate();
        const double allowed = tolerance * (1.0 + hold);
        const bool there = std::abs(rest) <= allowed * divider;
        const double next = rest * factor;
        // The step uses the slope of the point before. With the slope of this one (over / under) it
        // would be next * (over / under) / factor; accept it when the two agree to the tolerance.
        if (there || std::abs(next * (over - factor * under)) <= allowed * over) {
            if (!there)
                hold += next;
            const double held = hold * k.holdShare < 0.999 * (k.deepest - k.slowShare * slow)
                                    ? hold
                                    : std::min(hold, (k.deepest - k.slowShare * slow) * k.holdShareInverse);
            if (there && held == hold)
                return {hold, gain};
            return {held, GainCell::gainFrom(gains, holdPart * held + slowPart)};
        }
        factor = over / under;
        moved = rest * factor;
    }

    SideChain::Node node;
    node.threshold = threshold;
    node.released = released;
    node.kept = kept;
    node.step = step;
    node.one = 1.0 / one;
    node.both = 1.0 / both;
    node.slowPart = k.slowShare * slow;
    node.deepest = k.deepest - node.slowPart;
    node.stretch = stretch;
    return solve(circuit, node, Lane(driveA), Lane(driveB));
}

[[gnu::noinline]] inline double listenCharging(const SideChain &chain, double hold, double slow,
                                               double pickA, double pickB) noexcept {
    SideChain::Node node = chain.nodeFor(hold, slow);
    return holdAfter(chain, node, pickA, pickB);
}

// A run of frames through the loop with settled controls: padded volts in, preamp volts out.
// SlowActs: all buttons in, where the slow follower moves the threshold and the release.
// Silent: the frames are all zero, before and after; they are neither read nor written.
template <bool SlowActs, bool Silent>
void run(const Circuit &circuit, double preampGain, math::DoublePair *frames, int count,
         SideChain::State &state) noexcept {
    using math::DoublePair;
    using math::splat;
    const SideChain::Constants k = circuit.chain.constants();
    const double *const gains = circuit.cell.table();
    double hold = state.holdVolts;
    double slow = state.slowVolts;

    for (int i = 0; i < count; ++i) {
        // The hold node one sample on without charge (SideChain::nodeFor()).
        double threshold = k.threshold;
        double released;
        double kept;
        double stretch = 1.0;
        if constexpr (SlowActs) {
            stretch = 1.0 + k.stretch * slow;
            const double drop = 1.0 + slow * (k.drop + slow * k.dropSquared);
            const double release = stretch + k.release;
            const double inverse = 1.0 / (release * drop);
            threshold = k.threshold * release * inverse;
            kept = hold * stretch - k.pull;
            released = std::max(kept * drop * inverse, 0.0);
        } else {
            kept = hold - k.pull;
            released = std::max(kept * k.releaseInverse, 0.0);
        }
        // SideChain::conducts() for the louder side's pick.
        const auto conducts = [&](double picked) {
            const double x = k.detectorGain * picked - threshold;
            if constexpr (SlowActs) {
                const double d = 1.0 - k.saturation * released;
                const double p = released + k.cornerRest * d;
                return p * (p - x * d) < k.cornerQuarter * d * d;
            }
            const double p = released + k.cornerRest;
            return p * (p - x) < k.cornerQuarter;
        };

        double next = released;
        if constexpr (Silent) {
            // With a fixed threshold silence never conducts.
            if constexpr (SlowActs) {
                if (conducts(0.0)) {
                    SideChain::Node node = circuit.chain.nodeFor(hold, slow);
                    next = holdAfter(circuit.chain, node, 0.0, 0.0);
                }
            }
        } else {
            const DoublePair drive = frames[i] * splat(preampGain);
            const DoublePair size = math::abs(drive);
            double gain = GainCell::gainFrom(gains, k.holdShare * released + k.slowShare * slow);
            const double loudest = std::max(math::leftOf(size), math::rightOf(size));
            // Less gain further on, so a clean start stays clean for the solution.
            const bool clean = loudest * gain < kneeVolts;
            DoublePair volts;
            if (clean) [[likely]] {
                volts = size + splat(values::detectorLean) * drive;
            } else {
                volts = clip(drive * splat(gain), values::preampCeilingVolts);
                volts = math::abs(volts) + splat(values::detectorLean) * volts;
            }
            const double pick = std::max(math::leftOf(volts), math::rightOf(volts));
            if (conducts(clean ? pick * gain : pick)) {
                const Solution s = solveCharging<SlowActs>(circuit, released, threshold, kept,
                                                           stretch, slow, math::leftOf(drive),
                                                           math::rightOf(drive));
                next = s.hold;
                gain = s.gain;
            }
            frames[i] = clean ? drive * splat(gain)
                              : clip(drive * splat(gain), values::preampCeilingVolts);
        }

        const bool rises = next > slow;
        slow = (slow + (rises ? k.riseStep : k.fallStep) * next) *
               (rises ? k.riseInverse : k.fallInverse);
        hold = next;
    }
    state = {hold, slow};
}

// run() for the mode in use.
template <bool Silent>
void runMode(const Circuit &circuit, double preampGain, math::DoublePair *frames, int count,
             SideChain::State &state) noexcept {
    (circuit.chain.slowActs() ? run<true, Silent> : run<false, Silent>)(circuit, preampGain, frames,
                                                                        count, state);
}

} // namespace analog::asp_1976::fast
