// Synthetic IMU: integrates a true attitude from commanded body rates and produces the ideal
// accelerometer, gyro and magnetometer readings for it, plus white noise and a constant gyro
// bias. Noise defaults are the ICM-20948 at the firmware's settings (562.5 Hz, ~120 Hz DLPF).
#pragma once

#include <cstdint>
#include <optional>
#include <random>

#include "fusion/math.hpp"
#include "fusion/types.hpp"

namespace sim {

using fusion::Quat;
using fusion::Vec3;

struct Config {
    float rate_hz = 562.5f;
    float mag_rate_hz = 100.0f;
    // Measured on the board at rest (2026-12-23): gyro 0.12-0.14 deg/s, accel 0.021-0.023 m/s^2,
    // magnetometer 0.7-0.8 uT RMS per axis.
    float gyro_noise_rps = 0.0024f;
    float accel_noise_mps2 = 0.023f;
    float mag_noise_uT = 0.8f;
    Vec3 gyro_bias_rps{};
    float field_uT = 48.0f;
    float dip_rad = 63.6f * fusion::kDegToRad;  // field points down this far below north
    uint32_t t0_us = 0;
    unsigned seed = 1;
};

struct Step {
    fusion::ImuSample imu;
    std::optional<fusion::MagSample> mag;
};

class Imu {
public:
    explicit Imu(const Config& cfg, const Quat& q0 = Quat::identity())
        : cfg_(cfg), q_(q0), t_us_(cfg.t0_us), rng_(cfg.seed) {}

    // Advances one IMU period at body rate `omega` (rad/s) with extra specific force
    // `linear_accel` (body frame, m/s^2) and returns what the sensors read.
    Step step(const Vec3& omega, const Vec3& linear_accel = {}) {
        const float dt = 1.0f / cfg_.rate_hz;
        q_ = (q_ * Quat::exp(omega * dt)).normalized();  // exact for constant omega
        elapsed_s_ += dt;
        t_us_ = cfg_.t0_us + static_cast<uint32_t>(elapsed_s_ * 1e6f + 0.5f);

        Step out;
        out.imu.t_us = t_us_;
        out.imu.gyro_rps = omega + cfg_.gyro_bias_rps + noise(cfg_.gyro_noise_rps);
        out.imu.accel_mps2 = q_.rotate_inverse(Vec3{0.0f, 0.0f, -fusion::kGravity}) + linear_accel +
                             noise(cfg_.accel_noise_mps2);
        mag_phase_ += cfg_.mag_rate_hz * dt;
        if (mag_phase_ >= 1.0f) {
            mag_phase_ -= 1.0f;
            const Vec3 field_n{cfg_.field_uT * std::cos(cfg_.dip_rad), 0.0f, cfg_.field_uT * std::sin(cfg_.dip_rad)};
            out.mag = fusion::MagSample{t_us_, q_.rotate_inverse(field_n) + noise(cfg_.mag_noise_uT)};
        }
        return out;
    }

    const Quat& truth() const { return q_; }
    float elapsed_s() const { return elapsed_s_; }

private:
    Vec3 noise(float sigma) {
        std::normal_distribution<float> n(0.0f, sigma);
        return {n(rng_), n(rng_), n(rng_)};
    }

    Config cfg_;
    Quat q_;
    uint32_t t_us_;
    float elapsed_s_ = 0.0f;
    float mag_phase_ = 0.0f;
    std::mt19937 rng_;
};

}  // namespace sim
