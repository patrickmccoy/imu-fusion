#include "fusion/altitude/vertical_kf.hpp"

#include <cmath>

namespace fusion {

namespace {
constexpr float kGasConstantDryAir = 287.05f;  // J/(kg K)
constexpr float kZeroCelsius = 273.15f;
}  // namespace

float VerticalKf::pressure_to_height(float p_pa, float p0_pa, float temp_c) {
    return kGasConstantDryAir * (temp_c + kZeroCelsius) / kGravity * std::log(p0_pa / p_pa);
}

void VerticalKf::reset() {
    for (int i = 0; i < N; ++i) {
        x_[i] = 0.0f;
        for (int j = 0; j < N; ++j) {
            P_[i][j] = 0.0f;
        }
    }
    p0_ = 0.0f;
    p_sum_ = 0.0;
    t_sum_ = 0.0f;
    p_count_ = 0;
    initialized_ = false;
    have_imu_t_ = false;
    rejecting_ = false;
    at_rest_ = false;
    have_moving_t_ = false;
}

void VerticalKf::detect_rest(const ImuSample& s) {
    const float g = norm(s.gyro_rps) * kRadToDeg;
    const float a = std::fabs(norm(s.accel_mps2) - cfg_.gravity);
    if (!have_moving_t_ || g >= cfg_.rest_gyro_dps || a >= cfg_.rest_accel_mps2) {
        have_moving_t_ = true;
        last_moving_us_ = s.t_us;
    }
    at_rest_ = static_cast<float>(s.t_us - last_moving_us_) * 1e-6f >= cfg_.rest_window_s;
}

void VerticalKf::scalar_update(const float h[N], float y, float r) {
    float PHt[N];
    for (int i = 0; i < N; ++i) {
        PHt[i] = 0.0f;
        for (int j = 0; j < N; ++j) {
            PHt[i] += P_[i][j] * h[j];
        }
    }
    float S = r;
    for (int i = 0; i < N; ++i) {
        S += h[i] * PHt[i];
    }
    float K[N];
    for (int i = 0; i < N; ++i) {
        K[i] = PHt[i] / S;
        x_[i] += K[i] * y;
    }
    // Joseph form expanded for a scalar measurement: P -= K w^T + w K^T - S K K^T, with w = P H^T.
    for (int i = 0; i < N; ++i) {
        for (int j = i; j < N; ++j) {
            const float d = K[i] * PHt[j] + PHt[i] * K[j] - S * K[i] * K[j];
            P_[i][j] -= d;
            if (j != i) {
                P_[j][i] = P_[i][j];
            }
        }
    }
}

Status VerticalKf::update_imu(const ImuSample& s, const Quat& q_nb) {
    if (!is_finite(s.accel_mps2) || !is_finite(s.gyro_rps) || !std::isfinite(q_nb.w)) {
        return Status::BadInput;
    }
    if (!initialized_) {
        return Status::NotInitialized;
    }
    if (!have_imu_t_) {
        have_imu_t_ = true;
        last_imu_us_ = last_t_us_ = s.t_us;
        return Status::Ok;
    }
    const float dt = static_cast<float>(s.t_us - last_imu_us_) * 1e-6f;
    if (dt <= 0.0f || dt > cfg_.max_dt_s) {
        last_imu_us_ = s.t_us;
        return Status::BadDt;
    }
    last_imu_us_ = last_t_us_ = s.t_us;
    if (cfg_.rest_aware) {
        detect_rest(s);
    }

    // Specific force in NED; at rest it is (0, 0, -g). Up acceleration = -(f_down + g).
    const float a_up = -(q_nb.rotate(s.accel_mps2).z + cfg_.gravity) - x_[BA];

    x_[H] += x_[V] * dt + 0.5f * a_up * dt * dt;
    x_[V] += a_up * dt;
    // bp: a random walk in rest-aware mode, else Gauss-Markov (or off).
    float phi = 0.0f;
    float q_bp = 0.0f;
    if (cfg_.rest_aware) {
        phi = 1.0f;
        const float drift = at_rest_ ? cfg_.baro_drift_rest : cfg_.baro_drift_moving;
        q_bp = drift * drift * dt;
    } else if (cfg_.baro_wander_m > 0.0f) {
        phi = std::exp(-dt / cfg_.baro_wander_tau_s);
        q_bp = wander_var() * (1.0f - phi * phi);
    }
    x_[BP] *= phi;

    // P = F P F^T + Q with F = [[1, dt, -dt^2/2, 0], [0, 1, -dt, 0], [0, 0, 1, 0], [0, 0, 0, phi]].
    const float f02 = -0.5f * dt * dt;
    const float f12 = -dt;
    float FP[N][N];
    for (int j = 0; j < N; ++j) {
        FP[H][j] = P_[H][j] + dt * P_[V][j] + f02 * P_[BA][j];
        FP[V][j] = P_[V][j] + f12 * P_[BA][j];
        FP[BA][j] = P_[BA][j];
        FP[BP][j] = phi * P_[BP][j];
    }
    for (int i = 0; i < N; ++i) {
        P_[i][H] = FP[i][H] + dt * FP[i][V] + f02 * FP[i][BA];
        P_[i][V] = FP[i][V] + f12 * FP[i][BA];
        P_[i][BA] = FP[i][BA];
        P_[i][BP] = phi * FP[i][BP];
    }
    // White acceleration noise into (h, v); random walk on ba; Gauss-Markov on bp.
    const float qa = cfg_.accel_noise * cfg_.accel_noise;
    P_[H][H] += qa * dt * dt * dt / 3.0f;
    P_[H][V] += qa * dt * dt / 2.0f;
    P_[V][H] += qa * dt * dt / 2.0f;
    P_[V][V] += qa * dt;
    P_[BA][BA] += cfg_.accel_bias_walk * cfg_.accel_bias_walk * dt;
    P_[BP][BP] += q_bp;
    for (int i = 0; i < N; ++i) {
        for (int j = i + 1; j < N; ++j) {
            const float m = 0.5f * (P_[i][j] + P_[j][i]);
            P_[i][j] = P_[j][i] = m;
        }
    }

    // At rest the board is not moving: v = 0.
    if (at_rest_ && static_cast<float>(s.t_us - last_zupt_us_) * 1e-6f >= cfg_.zupt_interval_s) {
        last_zupt_us_ = s.t_us;
        const float h[N] = {0.0f, 1.0f, 0.0f, 0.0f};
        scalar_update(h, -x_[V], cfg_.zupt_noise_mps * cfg_.zupt_noise_mps);
    }
    return Status::Ok;
}

Status VerticalKf::update_baro(const BaroSample& s) {
    if (!std::isfinite(s.pressure_pa) || s.pressure_pa <= 0.0f || !std::isfinite(s.temp_c)) {
        return Status::BadInput;
    }
    const float temp = std::isnan(cfg_.air_temp_c) ? s.temp_c : cfg_.air_temp_c;
    if (!initialized_) {
        p_sum_ += static_cast<double>(s.pressure_pa);
        t_sum_ += temp;
        if (++p_count_ < cfg_.init_baro_samples) {
            return Status::NotInitialized;
        }
        p0_ = static_cast<float>(p_sum_ / static_cast<double>(p_count_));
        for (int i = 0; i < N; ++i) {
            x_[i] = 0.0f;
        }
        P_[H][H] = cfg_.baro_noise_m * cfg_.baro_noise_m / static_cast<float>(p_count_);
        P_[V][V] = 0.01f;  // started at rest, roughly
        P_[BA][BA] = cfg_.init_bias_sigma * cfg_.init_bias_sigma;
        // h starts at 0 by definition, so the start-up wander sits in bp: they are fully
        // anti-correlated until the accelerometer separates them.
        P_[BP][BP] = cfg_.rest_aware ? 0.0f : wander_var();
        initialized_ = true;
        last_t_us_ = s.t_us;
        return Status::Initialized;
    }

    const float z = pressure_to_height(s.pressure_pa, p0_, temp);
    last_baro_h_ = z;
    // z = h + bp + noise: H = [1, 0, 0, 1].
    float PHt[N];
    for (int i = 0; i < N; ++i) {
        PHt[i] = P_[i][H] + P_[i][BP];
    }
    const float r = cfg_.baro_noise_m * cfg_.baro_noise_m;
    const float S = PHt[H] + PHt[BP] + r;
    const float y = z - (x_[H] + x_[BP]);
    if (y * y > cfg_.baro_gate_sigma * cfg_.baro_gate_sigma * S) {
        if (!rejecting_) {
            rejecting_ = true;
            reject_since_us_ = s.t_us;
        }
        if (static_cast<float>(s.t_us - reject_since_us_) * 1e-6f < cfg_.baro_reject_reset_s) {
            return Status::Gated;
        }
        // A lasting disagreement: the model is wrong. Either the pressure really moved, or the
        // prediction ran away (an attitude error after a hard swing leaks gravity into the
        // vertical acceleration). Widen the height uncertainty so this reading pulls the estimate
        // across, and the vertical speed's by the rate it would take to build that error over the
        // rejection time, so the speed is corrected too and the drift does not simply resume.
        // The bias may have learned the false acceleration: reopen its uncertainty so it can
        // relearn quickly once the cause is gone.
        // At rest the board cannot have moved: the reference pressure did, so only bp opens.
        if (at_rest_) {
            P_[BP][BP] += y * y;
        } else {
            const float vel = y / cfg_.baro_reject_reset_s;
            P_[H][H] += y * y;
            P_[V][V] += vel * vel;
            const float b2 = cfg_.init_bias_sigma * cfg_.init_bias_sigma;
            if (P_[BA][BA] < b2) {
                P_[BA][BA] = b2;
            }
        }
        rejecting_ = false;
        return update_baro(s);
    }
    rejecting_ = false;

    const float hrow[N] = {1.0f, 0.0f, 0.0f, 1.0f};
    scalar_update(hrow, y, r);
    last_t_us_ = s.t_us;
    return Status::Ok;
}

AltitudeState VerticalKf::state() const {
    AltitudeState a;
    a.t_us = last_t_us_;
    a.height_m = x_[H];
    a.vz_mps = x_[V];
    a.accel_bias_mps2 = x_[BA];
    a.baro_error_m = x_[BP];
    a.baro_height_m = last_baro_h_;
    a.height_sigma_m = std::sqrt(P_[H][H] > 0.0f ? P_[H][H] : 0.0f);
    a.vz_sigma_mps = std::sqrt(P_[V][V] > 0.0f ? P_[V][V] : 0.0f);
    a.initialized = initialized_;
    a.at_rest = at_rest_;
    return a;
}

}  // namespace fusion
