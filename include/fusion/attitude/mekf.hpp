// Multiplicative extended Kalman filter (MEKF) for attitude and gyro bias
// (Lefferts, Markley, Shuster 1982; Markley 2003).
//
// The attitude is kept as a reference quaternion q_nb. The filter estimates a small rotation
// error d_theta about the body axes (true = q_nb * exp(d_theta)) and the gyro bias, six error
// states with a 6x6 covariance stored as three 3x3 blocks. After every update the error is folded
// back into q_nb and the bias, so the error state is always zero between samples.
//
//   - Propagation at the IMU rate integrates the bias-corrected gyro exactly, and grows the
//     covariance by the gyro noise (angle random walk) and the bias random walk.
//   - Accelerometer: the measured gravity direction, as three scalar updates. Used while |a| is
//     within accel_gate of 1 g, with its noise inflated by how far |a| is from g.
//   - Magnetometer: heading only, one scalar update, so the dip angle and field distortion never
//     tilt the estimate. An update whose innovation is more than mag_innovation_gate standard
//     deviations from the prediction is rejected; if they keep disagreeing for mag_reject_reset_s,
//     the heading variance is reopened so the magnetometer can pull the estimate back.
// Every update uses the Joseph form, P = (I - K H) P (I - K H)^T + K R K^T (expanded element by
// element, see scalar_update), which keeps P symmetric and positive definite in float arithmetic.
//
// Start-up is the same as Mahony's: averaged accelerometer samples set roll and pitch, then
// averaged magnetometer samples set the heading.
#pragma once

#include <cstdint>

#include "fusion/attitude/concepts.hpp"
#include "fusion/types.hpp"

namespace fusion {

class Mekf {
public:
    struct Config {
        // Process noise. gyro_noise is larger than the ICM-20948's white noise (~1e-4) to cover
        // scale-factor and misalignment errors; it sets how fast the measurements pull (~1 s tilt).
        float gyro_noise = 1.0e-3f;       // rad/s/sqrt(Hz): angle random walk
        float gyro_bias_walk = 2.0e-5f;   // rad/s^2/sqrt(Hz): how fast the true bias may wander
        // Scale-factor and misalignment error, as a fraction of the rate: grows the attitude
        // uncertainty while turning, so a disagreement after a turn moves the attitude rather than
        // being read as gyro bias (which only a constant offset explains).
        // Without it the 90 deg reference turn (gyro 92 deg, magnetometer 103 deg on the desk) left
        // -0.56 deg/s of false z bias; 0.01-0.1 all bring that under 0.02.
        float gyro_scale_noise = 0.03f;   // 1/sqrt(Hz): adds (this * |omega|)^2 to gyro_noise^2
        // Measurement noise.
        float accel_noise = 0.03f;        // gravity direction, rad (unit vector), at |a| = g
        float mag_heading_noise = 0.05f;  // heading, rad (~3 deg): sensor noise plus local distortion
        float mag_innovation_gate = 3.0f; // reject heading updates further than this many sigma off
        float mag_reject_reset_s = 5.0f;  // reopen the heading variance after this long rejected
        // Gates and limits, as Mahony.
        float accel_gate = 0.15f;      // use the accelerometer while ||a| - g| <= gate * g
        float mag_norm_uT = 0.0f;      // expected |m| (calibrated field); 0 disables the gate
        float mag_gate = 0.2f;         // use the magnetometer while ||m| - norm| <= gate * norm
        float declination_rad = 0.0f;  // magnetic declination, east positive
        float max_bias_rps = 0.1f;     // clamp on each bias component
        float max_dt_s = 0.05f;        // longer gaps restart the clock instead of integrating
        // Initial uncertainty.
        float init_tilt_sigma = 2.0f * kDegToRad;
        float init_heading_sigma = 5.0f * kDegToRad;  // once the magnetometer has set it
        float init_bias_sigma = 0.1f * kDegToRad;     // rad/s; the boot calibration leaves ~0.02 deg/s
        uint8_t accel_init_samples = 50;
        uint8_t mag_init_samples = 10;
        Mat3 mag_to_body = Mat3::identity();
    };

    Mekf() : Mekf(Config{}) {}
    explicit Mekf(const Config& cfg) : cfg_(cfg) {}

    void reset();
    Status update_imu(const ImuSample& s);
    Status update_mag(const MagSample& s);
    AttitudeState state() const;
    const Config& config() const { return cfg_; }

    // Covariance blocks (attitude error in body axes, bias), for tests and tools.
    const Mat3& p_att() const { return p11_; }
    const Mat3& p_att_bias() const { return p12_; }
    const Mat3& p_bias() const { return p22_; }

private:
    struct Correction {
        Vec3 att;
        Vec3 bias;
    };

    void init_from_accel(const Vec3& a);
    void set_heading(const Vec3& m_ned);
    void propagate(const Vec3& omega, float dt);
    // One scalar measurement with H = [h, 0]: innovation y, noise variance r.
    void scalar_update(const Vec3& h, float y, float r, Correction& dx);
    void apply(const Correction& dx);
    // Replaces the heading part of the attitude covariance (nav z) with variance var.
    void set_heading_variance(float var);
    Mat3 nav_att_cov() const;

    Config cfg_;
    AttitudeState st_{};
    Mat3 p11_ = Mat3::zero();  // attitude error
    Mat3 p12_ = Mat3::zero();  // attitude error x bias
    Mat3 p22_ = Mat3::zero();  // bias
    uint32_t mag_reject_since_us_ = 0;
    bool mag_rejecting_ = false;
    Vec3 accel_init_sum_;
    uint8_t accel_init_n_ = 0;
    Vec3 mag_init_sum_;
    uint8_t mag_init_n_ = 0;
};

static_assert(AttitudeFilter<Mekf>);

}  // namespace fusion
