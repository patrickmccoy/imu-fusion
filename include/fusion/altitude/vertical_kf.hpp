// Vertical channel: height and vertical speed from the accelerometer (rotated into the level frame
// by an attitude filter) and a barometer.
//
// A 4-state Kalman filter, all along the up axis:
//   h   height above the starting point (m)
//   v   vertical speed (m/s)
//   ba  accelerometer bias along up (m/s^2): tilt error, calibration and gravity mismatch end up here
//   bp  barometer error (m): the reference pressure moving (weather, doors, ventilation). In
//       rest-aware mode (below) a random walk that moves only while the board is still. Without
//       it, an optional first-order Gauss-Markov process (baro_wander_m, off by default): on the
//       ICM-20948 reference logs the accelerometer drifts about as much over a minute as the room
//       pressure wanders, so motion alone could not separate them.
// The accelerometer drives the prediction at the IMU rate; each barometer reading corrects it.
//
// Rest-aware mode (on by default): a barometer cannot tell weather from height, so a board left
// on a desk overnight would follow the pressure by tens of metres. The filter therefore detects
// rest itself (gyro and accelerometer quiet for rest_window_s) and while at rest:
//   - applies a zero-velocity update (v = 0), which holds the height and teaches ba quickly, and
//   - lets bp move as a random walk (baro_drift_rest), so any pressure change is read as the
//     reference moving, not the board.
// While moving, bp barely moves (baro_drift_moving) and pressure changes are height, as before.
// The limit: travel at constant speed with no rotation (a smooth elevator) looks like rest.
// Barometer pressure becomes height with the hypsometric equation at the barometer's temperature,
// so a warm room does not shrink every height change (the standard atmosphere assumes ~5 C air at
// 1600 m and reads 6-7 % short in a 23 C room).
//
// Float only, no heap; the 4x4 covariance is kept symmetric explicitly.
#pragma once

#include <cmath>
#include <cstdint>

#include "fusion/math.hpp"
#include "fusion/types.hpp"

namespace fusion {

class VerticalKf {
public:
    struct Config {
        // Accelerometer noise along up, as a white-noise density (m/s^2/sqrt(Hz)). Larger than the
        // sensor's own (~0.0014) to cover tilt error and vibration while carried. Tuned on the
        // reference logs: as quiet at rest as a 1 s barometer average, with no lag.
        float accel_noise = 0.01f;
        float accel_bias_walk = 0.0005f;   // m/s^2/sqrt(s)
        float baro_noise_m = 0.2f;         // per reading (measured 0.20 m at 50 Hz)
        float baro_wander_m = 0.0f;        // without rest_aware: steady-state sigma of a Gauss-Markov
        float baro_wander_tau_s = 30.0f;   // bp, 0 disables the state (try 0.4); its correlation time
        // Rest-aware mode (see above). The rest test is the one tools/bench.py and the viewer use.
        bool rest_aware = true;
        float rest_gyro_dps = 3.0f;          // |gyro| below this...
        float rest_accel_mps2 = 0.2f;        // ...and | |accel| - g | below this...
        float rest_window_s = 0.3f;          // ...for this long
        float zupt_noise_mps = 0.005f;       // zero-velocity measurement sigma
        float zupt_interval_s = 0.02f;       // applied at most this often (50 Hz)
        float baro_drift_rest = 0.05f;       // bp random walk at rest, m/sqrt(s)
        float baro_drift_moving = 0.001f;    // ...and while moving (weather: ~0.003 m/s at most)
        float baro_gate_sigma = 5.0f;      // reject readings this many sigma from the prediction...
        float baro_reject_reset_s = 1.0f;  // ...unless they persist this long (then accept again)
        float air_temp_c = NAN;            // fixed air temperature; NAN = use the barometer's
        float gravity = kGravity;
        uint32_t init_baro_samples = 25;   // averaged for the reference pressure (0.5 s at 50 Hz)
        float init_bias_sigma = 0.1f;      // m/s^2
        float max_dt_s = 0.1f;
    };

    VerticalKf() : VerticalKf(Config{}) {}
    explicit VerticalKf(const Config& cfg) : cfg_(cfg) { reset(); }

    void reset();
    // Every IMU sample, with the attitude estimate that goes with it (q_nb: body -> NED).
    Status update_imu(const ImuSample& s, const Quat& q_nb);
    // Every barometer reading.
    Status update_baro(const BaroSample& s);
    // True while the last IMU samples passed the rest test (rest-aware mode).
    bool at_rest() const { return at_rest_; }

    AltitudeState state() const;
    float reference_pressure_pa() const { return p0_; }
    const Config& config() const { return cfg_; }

    // Height of pressure p above reference pressure p0 at air temperature temp_c.
    static float pressure_to_height(float p_pa, float p0_pa, float temp_c);

private:
    static constexpr int N = 4;
    enum : int { H = 0, V = 1, BA = 2, BP = 3 };

    float wander_var() const { return cfg_.baro_wander_m * cfg_.baro_wander_m; }
    // Scalar measurement y = z - h.x with measurement matrix row h and noise variance r.
    void scalar_update(const float h[N], float y, float r);
    void detect_rest(const ImuSample& s);

    Config cfg_;
    float x_[N] = {};
    float P_[N][N] = {};
    float p0_ = 0.0f;
    double p_sum_ = 0.0;
    float t_sum_ = 0.0f;
    uint32_t p_count_ = 0;
    bool initialized_ = false;
    bool have_imu_t_ = false;
    uint32_t last_imu_us_ = 0;
    uint32_t last_t_us_ = 0;
    float last_baro_h_ = 0.0f;
    bool rejecting_ = false;
    uint32_t reject_since_us_ = 0;
    bool at_rest_ = false;
    bool have_moving_t_ = false;
    uint32_t last_moving_us_ = 0;
    uint32_t last_zupt_us_ = 0;
};

}  // namespace fusion
