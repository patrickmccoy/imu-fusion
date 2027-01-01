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
//     within accel_gate of 1 g, with its noise inflated by how far |a| is from g and by the
//     rotation rate (turning moves the sensor, so it feels centripetal and tangential acceleration
//     even when |a| happens to be near 1 g).
//   - Magnetometer: heading only, one scalar update, so the dip angle and field distortion never
//     tilt the estimate. An update whose innovation is more than mag_innovation_gate standard
//     deviations from the prediction is rejected. If the rejected samples keep disagreeing by about
//     the same amount (within mag_reject_spread) for mag_reject_reset_s, the estimate has drifted:
//     the heading variance is reopened and the filter pulled to their average disagreement. A run
//     of rejections restarts when the samples disagree among themselves (motion, not drift) or
//     stop arriving for mag_reject_gap_s, so one odd sample after a pause can't reopen it.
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
        // Added to the gravity direction's noise per rad/s of rotation. Without it, the fast hand
        // motion in the phase 3 reference logs put the heading ~65 deg off for seconds (accelerometer
        // updates during turns, taken while the scale-noise term had widened the attitude
        // uncertainty); 0.2 keeps it within 11 deg (95th percentile) of Mahony's there.
        float accel_rate_noise = 0.2f;    // rad per rad/s
        float mag_heading_noise = 0.05f;  // heading, rad (~3 deg): sensor noise plus local distortion
        float mag_innovation_gate = 3.0f; // reject heading updates further than this many sigma off
        float mag_reject_reset_s = 5.0f;  // reopen the heading after this long consistently rejected
        float mag_reject_spread = 0.2f;   // rad (~11 deg): how closely rejected samples must agree
        float mag_reject_gap_s = 0.5f;    // a run of rejections restarts after a longer gap
        uint8_t mag_reject_min_samples = 10;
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
    // The current run of rejected magnetometer samples: when it started, its last sample, and the
    // sums of sin and cos of their innovations (their circular mean and spread).
    void start_reject_run(uint32_t t_us);
    uint32_t mag_reject_since_us_ = 0;
    uint32_t mag_reject_last_us_ = 0;
    float mag_reject_sin_ = 0.0f;
    float mag_reject_cos_ = 0.0f;
    uint16_t mag_reject_n_ = 0;
    bool mag_rejecting_ = false;
    Vec3 accel_init_sum_;
    uint8_t accel_init_n_ = 0;
    Vec3 mag_init_sum_;
    uint8_t mag_init_n_ = 0;
};

static_assert(AttitudeFilter<Mekf>);

}  // namespace fusion
