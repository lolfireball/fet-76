// Modified by lolfireball, 2026-12-24, for FET 76; the original is by ClouDSP. See README.md.
#pragma once

namespace analog::asp_1976 {

// spec S3: fixed gain behind the gain cell, in front of the unit's only clip (Q3.2, ClipCurve.h).
class Preamp {
  public:
    void prepare() noexcept;
    [[nodiscard]] double gain() const noexcept { return gain_; }

  private:
    double gain_ = 1.0;
};

} // namespace analog::asp_1976
