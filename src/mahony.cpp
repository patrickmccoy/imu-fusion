#include "fusion/attitude/mahony.hpp"

#include <cmath>

namespace fusion {

namespace {

constexpr Vec3 kUpNed{0.0f, 0.0f, -1.0f};  // specific force at rest points up

float clampf(float v, float lim) { return v > lim ? lim : (v < -lim ? -lim : v); }

bool accel_usable(const Vec3& a, float gate) {
    return std::fabs(norm(a) - kGravity) <= gate * kGravity;
}

}  // namespace

void Mahony::reset() {
    st_ = AttitudeState{};
    integral_ = Vec3{};
    have_mag_t_ = false;
    mag_init_sum_ = Vec3{};
    mag_init_n_ = 0;
    accel_init_sum_ = Vec3{};
    accel_init_n_ = 0;
}

void Mahony::init_from_accel(const Vec3& a) {
    // Level when the specific force is (0, 0, -g): roll and pitch from its direction, yaw 0.
    Euler e;
    e.roll = std::atan2(-a.y, -a.z);
    e.pitch = std::atan2(a.x, std::sqrt(a.y * a.y + a.z * a.z));
    st_.q_nb = Quat::from_euler(e);
    st_.initialized = true;
    st_.heading_valid = false;
    mag_init_sum_ = Vec3{};
    mag_init_n_ = 0;
}

// Horizontal field direction in NED, with declination removed: should point north.
Vec3 Mahony::heading_error_body(const Vec3& m_body) const {
    const Vec3 m_n = st_.q_nb.rotate(m_body);
    const float c = std::cos(cfg_.declination_rad), s = std::sin(cfg_.declination_rad);
    const Vec3 h{c * m_n.x + s * m_n.y, -s * m_n.x + c * m_n.y, 0.0f};  // rotate by -declination
    const float hn = norm(h);
    if (hn < 1e-3f) {
        return {};
    }
    // measured x predicted, with predicted = north: only a z (yaw) component.
    const Vec3 e_n{0.0f, 0.0f, -h.y / hn};
    return st_.q_nb.rotate_inverse(e_n);
}

void Mahony::set_heading(const Vec3& m_n) {
    const float heading = std::atan2(m_n.y, m_n.x) - cfg_.declination_rad;  // where north appears
    // Rotate the estimate about nav z by -heading so the field's horizontal part points north.
    const Quat yaw_fix = Quat::exp(Vec3{0.0f, 0.0f, -heading});
    st_.q_nb = (yaw_fix * st_.q_nb).normalized();
    st_.heading_valid = true;
}

void Mahony::learn_bias(const Vec3& error, float ki, float dt) {
    if (ki <= 0.0f || norm(st_.rate_rps) > cfg_.bias_freeze_rps) {
        return;
    }
    integral_ += error * (ki * dt);
    integral_ = {clampf(integral_.x, cfg_.max_bias_rps), clampf(integral_.y, cfg_.max_bias_rps),
                 clampf(integral_.z, cfg_.max_bias_rps)};
    st_.gyro_bias_rps = -integral_;
}

Status Mahony::update_imu(const ImuSample& s) {
    if (!is_finite(s.accel_mps2) || !is_finite(s.gyro_rps)) {
        return Status::BadInput;
    }
    if (!st_.initialized) {
        if (!accel_usable(s.accel_mps2, cfg_.accel_gate)) {
            accel_init_sum_ = Vec3{};  // moving: start the average again
            accel_init_n_ = 0;
            return Status::NotInitialized;
        }
        accel_init_sum_ += s.accel_mps2;
        if (++accel_init_n_ < (cfg_.accel_init_samples > 0 ? cfg_.accel_init_samples : 1)) {
            return Status::NotInitialized;
        }
        init_from_accel(accel_init_sum_);
        st_.t_us = s.t_us;
        st_.rate_rps = s.gyro_rps - st_.gyro_bias_rps;
        return Status::Initialized;
    }

    const uint32_t dt_us = s.t_us - st_.t_us;
    const float dt = static_cast<float>(dt_us) * 1e-6f;
    if (dt_us == 0 || dt > cfg_.max_dt_s) {
        st_.t_us = s.t_us;  // restart the clock; attitude and bias unchanged
        return Status::BadDt;
    }
    st_.t_us = s.t_us;

    Status status = Status::Ok;
    Vec3 error{};
    if (accel_usable(s.accel_mps2, cfg_.accel_gate)) {
        const Vec3 measured = normalized(s.accel_mps2);
        const Vec3 predicted = st_.q_nb.rotate_inverse(kUpNed);
        error = cross(measured, predicted);
    } else {
        status = Status::Gated;
    }

    st_.rate_rps = s.gyro_rps - st_.gyro_bias_rps;
    learn_bias(error, cfg_.ki, dt);
    st_.rate_rps = s.gyro_rps - st_.gyro_bias_rps;

    const Vec3 omega = st_.rate_rps + error * cfg_.kp_accel;
    st_.q_nb = (st_.q_nb * Quat::exp(omega * dt)).normalized();
    return status;
}

Status Mahony::update_mag(const MagSample& s) {
    if (!is_finite(s.mag_uT)) {
        return Status::BadInput;
    }
    if (!st_.initialized) {
        return Status::NotInitialized;
    }
    const Vec3 m = cfg_.mag_to_body * s.mag_uT;
    const uint32_t prev_t = last_mag_t_us_;
    if (cfg_.mag_norm_uT > 0.0f && std::fabs(norm(m) - cfg_.mag_norm_uT) > cfg_.mag_gate * cfg_.mag_norm_uT) {
        return Status::Gated;
    }
    last_mag_t_us_ = s.t_us;
    if (!st_.heading_valid) {
        // Sum in NED (the current yaw is arbitrary but steady), so a slowly turning board still
        // averages consistently; set the heading once enough samples are in.
        mag_init_sum_ += st_.q_nb.rotate(m);
        have_mag_t_ = true;
        if (++mag_init_n_ < (cfg_.mag_init_samples > 0 ? cfg_.mag_init_samples : 1)) {
            return Status::NotInitialized;
        }
        set_heading(mag_init_sum_);
        return Status::Initialized;
    }

    // The correction acts as a rotation rate over the time since the previous magnetometer sample.
    const uint32_t dt_us = have_mag_t_ ? s.t_us - prev_t : 0;
    have_mag_t_ = true;
    const float dt = static_cast<float>(dt_us) * 1e-6f;
    if (dt_us == 0 || dt > cfg_.max_dt_s * 4.0f) {
        return Status::BadDt;
    }

    // With the field nearly vertical in this attitude its horizontal part is mostly noise and
    // tilt error, yet the correction below has full strength in its direction: skip it (as the
    // MEKF does).
    const Vec3 m_n = st_.q_nb.rotate(m);
    if (std::sqrt(m_n.x * m_n.x + m_n.y * m_n.y) < 0.1f * norm(m)) {
        return Status::Gated;
    }
    const Vec3 error = heading_error_body(m);
    learn_bias(error, cfg_.ki_mag, dt);
    st_.q_nb = (st_.q_nb * Quat::exp(error * (cfg_.kp_mag * dt))).normalized();
    return Status::Ok;
}

}  // namespace fusion
