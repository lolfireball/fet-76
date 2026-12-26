// Modified by lolfireball, 2026-12-24, for FET 76; the original is by ClouDSP. See README.md.
// spec §4 S3 preamp.
#include "devices/1976/Preamp.h"

#include "devices/1976/LimiterValues.h"

#include <cmath>

namespace analog::asp_1976 {

void Preamp::prepare() noexcept { gain_ = std::pow(10.0, values::preampGainDb / 20.0); }

} // namespace analog::asp_1976
