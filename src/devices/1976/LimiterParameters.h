// Modified by lolfireball, 2026-12-24, for FET 76; the original is by ClouDSP. See README.md.
#pragma once

#include <array>
#include <cstddef>
#include <string_view>

// spec §8 parameter IDs (PROPOSED, not frozen).
namespace analog::asp_1976 {

enum Parameter : std::size_t {
    inputLevel,
    outputLevel,
    attackTime,
    releaseTime,
    ratioMode,
    parameterCount
};

struct ParameterInfo {
    std::string_view id;
    double minimum;
    double maximum;
    double defaultValue;
};

// input_level and output_level as knob marks 0 (fully clockwise) to 48, Tapers.h gives the dB
// (input range ASSUMED, Q1.3); attack and release as dial marks 1 (slowest) to 7; ratio_mode 0..4 =
// 4, 8, 12, 20, all. FET 76 leaves out ratio none, attack off, the stereo link switch (always
// linked) and the meter mode (the plugin's own).
inline constexpr std::array<ParameterInfo, parameterCount> parameterInfo{{
    {"input_level", 0.0, 48.0, 39.0},
    {"output_level", 0.0, 48.0, 11.0},
    {"attack_time", 1.0, 7.0, 4.0},
    {"release_time", 1.0, 7.0, 5.0},
    {"ratio_mode", 0.0, 4.0, 0.0},
}};

} // namespace analog::asp_1976
