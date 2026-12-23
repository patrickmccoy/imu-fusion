// The interface every attitude filter implements, checked at compile time.
#pragma once

#include <concepts>

#include "fusion/types.hpp"

namespace fusion {

template <typename F>
concept AttitudeFilter = requires(F f, const F cf, ImuSample imu, MagSample mag) {
    typename F::Config;
    { f.reset() } -> std::same_as<void>;
    { f.update_imu(imu) } -> std::same_as<Status>;
    { f.update_mag(mag) } -> std::same_as<Status>;
    { cf.state() } -> std::same_as<AttitudeState>;
};

}  // namespace fusion
