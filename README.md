# imu-fusion

[![CI](https://github.com/patrickmccoy/imu-fusion/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/patrickmccoy/imu-fusion/actions/workflows/ci.yml)

Attitude and altitude estimation from 9-DoF IMU and barometer samples, in C++20 for a Cortex-M4F
and the host alike.

## Filters

Both implement the `AttitudeFilter` concept (`update_imu`, `update_mag`, `state`, `reset`) and
return the same `AttitudeState`:

- **Mahony** (`fusion/attitude/mahony.hpp`): complementary filter with fixed gains and an integral
  gyro bias. About 8 µs per update on the STM32F411 at 100 MHz.
- **MEKF** (`fusion/attitude/mekf.hpp`): multiplicative extended Kalman filter over the attitude
  error and gyro bias (6×6 covariance), with gravity-direction and heading-only magnetometer
  updates in the Joseph form, an innovation gate that rejects magnetic disturbances, and 1σ tilt,
  heading and bias uncertainties in `AttitudeState`. About 45 µs per update on the same board.

## Altitude

- **VerticalKf** (`fusion/altitude/vertical_kf.hpp`): Kalman filter over height, vertical speed and
  vertical accelerometer bias. Each IMU sample, rotated into the level frame by an attitude
  filter's `q_nb` (use the MEKF), drives the prediction; each barometer reading (`BaroSample`,
  converted to height with the hypsometric equation at the barometer's temperature) corrects it.
  Readings far from the prediction are rejected unless the disagreement lasts 1 s, after which
  height and speed are pulled back. A fourth state is the barometer's error: the reference
  pressure moving with weather, doors and ventilation.
- **Rest-aware** (default, `rest_aware`): a barometer cannot tell weather from height, so a board
  left still overnight followed the pressure by 70 m. The filter detects rest itself (gyro under
  3°/s and |accel| within 0.2 m/s² of g for 0.3 s). At rest it applies a zero-velocity update,
  which holds the height and learns the accelerometer bias, and lets the barometer error move,
  so pressure changes go to the reference; while moving, pressure changes are height. Simulated
  night of falling pressure: 0.04 m against 69 m. Its limit: smooth travel at constant speed with
  no rotation (an elevator) looks like rest. Without it, `baro_wander_m` makes the barometer error
  an optional Gauss-Markov process instead.
- `AltitudeState` carries height, speed, bias, barometer error, at-rest and 1σ uncertainties.
  About 2 KB of code on the Cortex-M4F.

How they compare on recorded data: `docs/filter-results.md` (attitude) and
`docs/altitude-results.md` (altitude) in the firmware repo. Design: https://claude.ai/artifact/62ZP9DbpHviS4WkPcK8oR8. Consumed by the
`nucleo-imu-filter` firmware.

Rules for library code: `float` only (built with `-Wdouble-promotion`), no heap, no exceptions or
RTTI, no I/O or globals, each filter owns its state. SI units, NED navigation frame, FRD body frame,
`uint32_t` microsecond timestamps.

## Build and test (host)

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build && ./build/fusion_tests
cmake -S . -B build-asan -G Ninja -DFUSION_SANITIZE=ON && cmake --build build-asan && ./build-asan/fusion_tests
tools/ci/coverage.sh        # Clang source-based coverage; fails below 95 % of lines; HTML in build-cov/html
tools/ci/check_arm.sh       # compiles the library for the Cortex-M4F with the firmware's flags, -Werror
```

Catch2 is fetched only when this is the top-level project. `-DFUSION_WERROR=ON` makes the
library's warnings errors.

The tests run each filter on a simulator (`tests/sim.hpp`: a known trajectory with the ICM-20948's
measured noise) and check accuracy, bias estimation, start-up, reset, gating and rejected input;
`test_attitude_common.cpp` runs the shared behaviour against both attitude filters. Coverage is
99 % of lines and 90 % of branches.

**CI** (`.github/workflows/ci.yml`, on pushes to `main` and on pull requests): the tests with GCC
and Clang (library warnings as errors), the tests under AddressSanitizer and UBSan, coverage
(summary on the run page, HTML as an artifact) and the Cortex-M4F build.

## Replay a recorded log

Logs come from the firmware repo: `uv run tools/imu.py record` there writes `logs/<name>_imu_cal.csv`
and `_mag_cal.csv` (calibrated, gyro bias removed).

```sh
./build/fusion-replay --mag-norm 47.9 ../nucleo-imu-filter/logs/ref_still   # -> ..._mahony.csv
./build/fusion-replay --filter mekf --mag-norm 47.9 ../nucleo-imu-filter/logs/ref_still  # -> ..._mekf.csv
uv run tools/scripts/plot.py ../nucleo-imu-filter/logs/ref_still_mahony.csv  # -> .png
```

`--kp`, `--ki`, `--kp-mag`, `--ki-mag` set the Mahony gains; `--gyro-noise`, `--bias-walk`,
`--scale-noise`, `--accel-noise`, `--mag-noise`, `--mag-gate-sigma` and `--init-bias-sigma` the
MEKF's noise model (units as in `Mekf::Config`). `--no-mag` ignores the magnetometer. The output
CSV ends with the filter's 1σ tilt, heading and z bias uncertainty (0 for Mahony).

`--alt` also reads `<log>_baro.csv` and runs `VerticalKf` on the attitude filter's output, writing
`<log>_alt.csv` (height, vertical speed, bias, barometer height, 1σ, status, at rest; `--alt-out`
to rename). `--no-rest` turns rest detection off.
`--alt-accel-noise`, `--alt-bias-walk`, `--baro-noise`, `--baro-wander`, `--baro-tau`,
`--baro-gate-sigma` set `VerticalKf::Config`; `--air-temp C` fixes the air temperature instead of
using the barometer's.

## Layout

| Path | Contents |
| --- | --- |
| `include/fusion/math.hpp` | `Vec3`, `Quat` (Hamilton, `q_nb`), `Mat3`, ZYX Euler |
| `include/fusion/types.hpp` | `ImuSample`, `MagSample`, `BaroSample`, `AttitudeState`, `AltitudeState`, `Status` |
| `include/fusion/attitude/` | `AttitudeFilter` concept, Mahony filter, MEKF |
| `include/fusion/altitude/` | `VerticalKf` |
| `src/` | Out-of-line implementations |
| `tests/` | Catch2 tests; `sim.hpp` generates noisy IMU data from a known trajectory |
| `tools/replay/` | `fusion-replay`: runs a filter over a log |
| `tools/scripts/plot.py` | Plots replay output |
