// Samples in and states out. SI units; body frame FRD, navigation frame NED; time in
// microseconds from a free-running 32-bit counter (intervals use unsigned subtraction).
#pragma once

#include <cstdint>

#include "fusion/math.hpp"

namespace fusion {

struct ImuSample {
    uint32_t t_us = 0;
    Vec3 accel_mps2;  // specific force, calibrated, body frame (about (0, 0, -9.81) level at rest)
    Vec3 gyro_rps;    // calibrated, body frame
};

struct MagSample {
    uint32_t t_us = 0;
    Vec3 mag_uT;  // calibrated, body frame
};

struct AttitudeState {
    uint32_t t_us = 0;        // time of the last sample applied
    Quat q_nb;                // body -> NED
    Vec3 gyro_bias_rps;       // estimated; subtracted from the gyro
    Vec3 rate_rps;            // bias-corrected body rates
    bool initialized = false;   // roll and pitch set from the accelerometer
    bool heading_valid = false; // yaw set from the magnetometer (else yaw is relative to start)
    // 1-sigma uncertainties, from filters that keep a covariance (0 from those that do not):
    float tilt_sigma_rad = 0.0f;     // of the down axis, about the horizontal axes combined
    float heading_sigma_rad = 0.0f;  // about the vertical (nav z)
    Vec3 gyro_bias_sigma_rps;
};

struct BaroSample {
    uint32_t t_us = 0;
    float pressure_pa = 0.0f;
    float temp_c = 15.0f;  // the barometer's own temperature, used as the air temperature
};

struct AltitudeState {
    uint32_t t_us = 0;          // time of the last sample applied
    float height_m = 0.0f;      // up, relative to where the filter started
    float vz_mps = 0.0f;        // vertical speed, up positive
    float accel_bias_mps2 = 0.0f;  // estimated vertical accelerometer bias (up)
    float baro_error_m = 0.0f;  // estimated slow barometer error (room pressure wander)
    float baro_height_m = 0.0f; // the last barometer reading as height, before fusion
    float height_sigma_m = 0.0f;
    float vz_sigma_mps = 0.0f;
    bool initialized = false;   // reference pressure set from the first barometer samples
    bool at_rest = false;       // rest detected: height held, pressure changes go to baro_error_m
};

enum class Status : uint8_t {
    Ok,
    Initialized,     // first usable sample: attitude set from it, no propagation
    NotInitialized,  // waiting for a usable accelerometer sample (|a| near 1 g)
    BadInput,        // non-finite values: sample rejected
    BadDt,           // time step zero, backwards or too long: sample rejected, clock restarted
    Gated,           // measurement disagrees with the model (e.g. accelerating): correction skipped
};

const char* to_string(Status s);

}  // namespace fusion
