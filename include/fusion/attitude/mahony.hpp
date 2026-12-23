// Mahony complementary filter (Mahony, Hamel, Pflimlin 2008, explicit complementary filter).
//
// The gyro is integrated with the exact quaternion exponential. Two corrections steer it:
//   - accelerometer: the angle between measured and predicted gravity drives roll and pitch,
//     only while |a| is within accel_gate of 1 g (so linear acceleration is not taken as tilt);
//   - magnetometer: yaw only. The field is rotated into NED and its horizontal part compared
//     with magnetic north, so the dip angle and magnetic disturbances never tilt the estimate.
// Each correction is a rotation rate kp * error; ki and ki_mag integrate the errors into a gyro
// bias, only while the board turns slower than bias_freeze_rps.
// Start-up: the average of the first accel_init_samples usable accelerometer samples sets roll and
// pitch, then the average of the next mag_init_samples magnetometer samples sets yaw. Averaging
// matters: one AK09916 sample is ~+-4 deg of heading noise, and with a 64 deg dip angle a tilt
// error turns into about twice that heading error.
#pragma once

#include <cstdint>

#include "fusion/attitude/concepts.hpp"
#include "fusion/types.hpp"

namespace fusion {

class Mahony {
public:
    struct Config {
        float kp_accel = 1.0f;         // rad/s per unit error (sin of the tilt error); ~1 s time constant
        float kp_mag = 0.5f;           // rad/s per unit heading error; ~2 s time constant
        float ki = 0.05f;              // 1/s^2: gyro bias integration from the accelerometer error
        float ki_mag = 0.005f;         // 1/s^2: the same from the magnetometer (yaw) error; smaller,
                                       // because local field distortion would read as gyro bias
        float bias_freeze_rps = 0.17f; // no bias learning while |rate| exceeds this (10 deg/s): during
                                       // turns the errors reflect sensor scale and field distortion
        float accel_gate = 0.15f;      // use the accelerometer while ||a| - g| <= gate * g
        float mag_norm_uT = 0.0f;      // expected |m| (calibrated field); 0 disables the gate
        float mag_gate = 0.2f;         // use the magnetometer while ||m| - norm| <= gate * norm
        float declination_rad = 0.0f;  // magnetic declination, east positive; 0 = magnetic north
        float max_bias_rps = 0.1f;     // clamp on each bias component (5.7 deg/s)
        float max_dt_s = 0.05f;        // longer gaps restart the clock instead of integrating
        uint8_t accel_init_samples = 50;  // accelerometer samples averaged for the starting tilt
        uint8_t mag_init_samples = 10;    // magnetometer samples averaged for the starting heading
        Mat3 mag_to_body = Mat3::identity();  // magnetometer axes -> body axes
    };

    Mahony() : Mahony(Config{}) {}
    explicit Mahony(const Config& cfg) : cfg_(cfg) {}

    void reset();
    Status update_imu(const ImuSample& s);
    Status update_mag(const MagSample& s);
    AttitudeState state() const { return st_; }
    const Config& config() const { return cfg_; }

private:
    void init_from_accel(const Vec3& a);
    void set_heading(const Vec3& m_ned);
    void learn_bias(const Vec3& error, float ki, float dt);
    Vec3 heading_error_body(const Vec3& m_body) const;

    Config cfg_;
    AttitudeState st_{};
    Vec3 integral_;      // ki * integral of the correction errors; the bias estimate is -integral_
    uint32_t last_mag_t_us_ = 0;
    bool have_mag_t_ = false;
    Vec3 accel_init_sum_;  // accelerometer samples summed while waiting to set the tilt
    uint8_t accel_init_n_ = 0;
    Vec3 mag_init_sum_;  // magnetometer samples summed in NED while waiting to set the heading
    uint8_t mag_init_n_ = 0;
};

static_assert(AttitudeFilter<Mahony>);

}  // namespace fusion
