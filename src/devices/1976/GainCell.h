// Modified by lolfireball, 2026-12-24, for FET 76; the original is by ClouDSP. See README.md.
#pragma once

#include "devices/1976/LimiterValues.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>

namespace analog::asp_1976 {

// spec S2: control volts to gain, FITTED law (LimiterValues.h). GR in dB is
// (sqrt(k^2 + 4 b u) - k) / (2 b), held at the deepest GR.
class GainCell {
  public:
    // Builds the table on the first call in the process; every instance reads the same one.
    void prepare() noexcept;
    // Control volts that give a GR in dB; the inverse of reductionDb.
    [[nodiscard]] static constexpr double controlVolts(double reductionDb) noexcept {
        return reductionDb *
               (values::controlVoltsPerDb + values::controlBendVoltsPerDb2 * reductionDb);
    }
    [[nodiscard]] static double reductionDb(double controlVolts) noexcept;

    // Linear gain including the loss at rest; controlVolts >= 0. Straight lines between entries, with
    // their slope (per control volt) if asked for. FET 76: works on the table itself, for a loop that
    // keeps the address in a register.
    [[nodiscard]] const double *table() const noexcept { return gains_; }
    [[nodiscard]] static double gainFrom(const double *gains, double controlVolts,
                                         double *slope = nullptr) noexcept {
        const double position = std::min(static_cast<double>(steps), controlVolts * stepsPerVolt);
        const auto lower = std::min(static_cast<std::int64_t>(position), static_cast<std::int64_t>(steps - 1));
        const double t = position - static_cast<double>(lower);
        const double rise = gains[lower + 1] - gains[lower];
        if (slope != nullptr)
            *slope = rise * stepsPerVolt;
        return gains[lower] + t * rise;
    }

  private:
    static constexpr std::size_t steps = 4096;

    static constexpr double stepsPerVolt =
        static_cast<double>(steps) /
        (values::deepestReductionDb *
         (values::controlVoltsPerDb + values::controlBendVoltsPerDb2 * values::deepestReductionDb));
    using Table = std::array<double, steps + 1>; // 0 V to the voltage of the deepest GR

    [[nodiscard]] static Table makeTable() noexcept;

    const double *gains_ = nullptr;
};

} // namespace analog::asp_1976
