# imu-fusion

Attitude (and later altitude) estimation from 9-DoF IMU samples, in C++20 for a Cortex-M4F and the
host alike. Design: https://claude.ai/artifact/62ZP9DbpHviS4WkPcK8oR8. Consumed by the
`nucleo-imu-filter` firmware.

Rules for library code: `float` only (built with `-Wdouble-promotion`), no heap, no exceptions or
RTTI, no I/O or globals, each filter owns its state. SI units, NED navigation frame, FRD body frame,
`uint32_t` microsecond timestamps.

## Build and test (host)

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build && ./build/fusion_tests
cmake -S . -B build-asan -G Ninja -DFUSION_SANITIZE=ON && cmake --build build-asan && ./build-asan/fusion_tests
```

Catch2 is fetched only when this is the top-level project.

## Replay a recorded log

Logs come from the firmware repo: `uv run tools/imu.py record` there writes `logs/<name>_imu_cal.csv`
and `_mag_cal.csv` (calibrated, gyro bias removed).

```sh
./build/fusion-replay --mag-norm 47.9 ../nucleo-imu-filter/logs/ref_still   # -> ..._mahony.csv
uv run tools/scripts/plot.py ../nucleo-imu-filter/logs/ref_still_mahony.csv  # -> .png
```

`--kp`, `--ki`, `--kp-mag`, `--ki-mag` set the Mahony gains, `--no-mag` ignores the magnetometer.

## Layout

| Path | Contents |
| --- | --- |
| `include/fusion/math.hpp` | `Vec3`, `Quat` (Hamilton, `q_nb`), `Mat3`, ZYX Euler |
| `include/fusion/types.hpp` | `ImuSample`, `MagSample`, `AttitudeState`, `Status` |
| `include/fusion/attitude/` | `AttitudeFilter` concept, Mahony filter |
| `src/` | Out-of-line implementations |
| `tests/` | Catch2 tests; `sim.hpp` generates noisy IMU data from a known trajectory |
| `tools/replay/` | `fusion-replay`: runs a filter over a log |
| `tools/scripts/plot.py` | Plots replay output |
