#include "fusion/attitude/mekf.hpp"

#include <cmath>

namespace fusion {

namespace {

constexpr Vec3 kUpNed{0.0f, 0.0f, -1.0f};  // specific force at rest points up

float clampf(float v, float lim) { return v > lim ? lim : (v < -lim ? -lim : v); }

Mat3 symmetric(const Mat3& p) { return (p + p.transposed()) * 0.5f; }  // for the rare resets

}  // namespace

void Mekf::reset() {
    st_ = AttitudeState{};
    p11_ = p12_ = p22_ = Mat3::zero();
    mag_rejecting_ = false;
    accel_init_sum_ = mag_init_sum_ = Vec3{};
    accel_init_n_ = mag_init_n_ = 0;
}

Mat3 Mekf::nav_att_cov() const {
    const Mat3 r = st_.q_nb.to_matrix();
    return r * p11_ * r.transposed();
}

AttitudeState Mekf::state() const {
    AttitudeState s = st_;
    if (s.initialized) {
        const Mat3 c = nav_att_cov();
        s.tilt_sigma_rad = std::sqrt(std::fmax(0.0f, c.m[0][0] + c.m[1][1]));
        s.heading_sigma_rad = std::sqrt(std::fmax(0.0f, c.m[2][2]));
        s.gyro_bias_sigma_rps = {std::sqrt(std::fmax(0.0f, p22_.m[0][0])), std::sqrt(std::fmax(0.0f, p22_.m[1][1])),
                                 std::sqrt(std::fmax(0.0f, p22_.m[2][2]))};
    }
    return s;
}

void Mekf::init_from_accel(const Vec3& a) {
    Euler e;
    e.roll = std::atan2(-a.y, -a.z);
    e.pitch = std::atan2(a.x, std::sqrt(a.y * a.y + a.z * a.z));
    st_.q_nb = Quat::from_euler(e);
    st_.initialized = true;
    st_.heading_valid = false;
    // Tilt known to init_tilt_sigma, bias to init_bias_sigma. Yaw is relative to the start until
    // the magnetometer sets it, so it starts as certain as the tilt. (A huge yaw variance here lets
    // the accelerometer updates swing yaw by ~10 deg while the starting heading is being averaged.)
    const float t2 = cfg_.init_tilt_sigma * cfg_.init_tilt_sigma;
    p11_ = Mat3::diag(t2, t2, t2);
    p12_ = Mat3::zero();
    const float b2 = cfg_.init_bias_sigma * cfg_.init_bias_sigma;
    p22_ = Mat3::diag(b2, b2, b2);
    mag_init_sum_ = Vec3{};
    mag_init_n_ = 0;
    mag_rejecting_ = false;
}

void Mekf::start_reject_run(uint32_t t_us) {
    mag_rejecting_ = true;
    mag_reject_since_us_ = t_us;
    mag_reject_sin_ = mag_reject_cos_ = 0.0f;
    mag_reject_n_ = 0;
}

void Mekf::set_heading_variance(float var) {
    // In nav axes, zero the heading row and column (and its correlation with the bias), then
    // put var on the diagonal.
    const Mat3 r = st_.q_nb.to_matrix();
    const Mat3 rt = r.transposed();
    Mat3 c = r * p11_ * rt;
    c.m[0][2] = c.m[2][0] = c.m[1][2] = c.m[2][1] = 0.0f;
    c.m[2][2] = var;
    p11_ = symmetric(rt * c * r);
    Mat3 n = r * p12_;
    n.m[2][0] = n.m[2][1] = n.m[2][2] = 0.0f;
    p12_ = rt * n;
}

void Mekf::set_heading(const Vec3& m_n) {
    const float heading = std::atan2(m_n.y, m_n.x) - cfg_.declination_rad;
    st_.q_nb = (Quat::exp(Vec3{0.0f, 0.0f, -heading}) * st_.q_nb).normalized();
    st_.heading_valid = true;
    set_heading_variance(cfg_.init_heading_sigma * cfg_.init_heading_sigma);
}

// The covariance arithmetic below works on the blocks' raw arrays, without Mat3 temporaries:
// on the Cortex-M4 the temporaries' zero-fill (newlib-nano's byte-wise memset) and the full 3x3
// products cost ~230 us per sample; this form costs a fraction of that.

void Mekf::propagate(const Vec3& omega, float dt) {
    st_.q_nb = (st_.q_nb * Quat::exp(omega * dt)).normalized();

    // Error dynamics: d_theta' = -omega x d_theta - d_bias + noise, d_bias' = noise. Discretised
    // as Phi = [[A, -dt I], [0, I]] with A = exp(-[omega dt]x):
    //   P11 <- A P11 A^T - dt (A P12 + (A P12)^T) + dt^2 P22 + Q11
    //   P12 <- A P12 - dt P22 + Q12
    //   P22 <- P22 + Q22
    const Mat3 a = Quat::exp(omega * -dt).to_matrix();
    float ap11[3][3], ap12[3][3];
    for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < 3; ++c) {
            ap11[r][c] = a.m[r][0] * p11_.m[0][c] + a.m[r][1] * p11_.m[1][c] + a.m[r][2] * p11_.m[2][c];
            ap12[r][c] = a.m[r][0] * p12_.m[0][c] + a.m[r][1] * p12_.m[1][c] + a.m[r][2] * p12_.m[2][c];
        }
    }
    const float scale = cfg_.gyro_scale_noise * norm(omega);
    const float qg = cfg_.gyro_noise * cfg_.gyro_noise + scale * scale;
    const float qb = cfg_.gyro_bias_walk * cfg_.gyro_bias_walk;
    const float q11 = qg * dt + qb * dt * dt * dt / 3.0f;
    const float q12 = -qb * dt * dt / 2.0f;
    const float q22 = qb * dt;
    const float dt2 = dt * dt;
    for (int r = 0; r < 3; ++r) {
        for (int c = r; c < 3; ++c) {
            float v = ap11[r][0] * a.m[c][0] + ap11[r][1] * a.m[c][1] + ap11[r][2] * a.m[c][2] -
                      dt * (ap12[r][c] + ap12[c][r]) + dt2 * p22_.m[r][c];
            if (r == c) {
                v += q11;
            }
            p11_.m[r][c] = p11_.m[c][r] = v;
        }
    }
    for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < 3; ++c) {
            p12_.m[r][c] = ap12[r][c] - dt * p22_.m[r][c] + (r == c ? q12 : 0.0f);
        }
        p22_.m[r][r] += q22;
    }
}

// One scalar measurement with H = [h, 0] (attitude only), in the Joseph form expanded element by
// element: P <- P - K w^T - w K^T + s K K^T, with w = P H^T, s = H w + r, K = w / s. This equals
// (I - K H) P (I - K H)^T + K r K^T and keeps its first-order insensitivity to rounding in K
// (unlike the shorter P - K w^T), while touching each of the 21 distinct entries once.
void Mekf::scalar_update(const Vec3& h, float y, float r, Correction& dx) {
    const float hv[3] = {h.x, h.y, h.z};
    float u[3], v[3];  // w = [u; v]: attitude rows, bias rows
    for (int i = 0; i < 3; ++i) {
        u[i] = p11_.m[i][0] * hv[0] + p11_.m[i][1] * hv[1] + p11_.m[i][2] * hv[2];
        v[i] = p12_.m[0][i] * hv[0] + p12_.m[1][i] * hv[1] + p12_.m[2][i] * hv[2];
    }
    const float s = u[0] * hv[0] + u[1] * hv[1] + u[2] * hv[2] + r;
    if (!(s > 0.0f)) {
        return;
    }
    const float inv = 1.0f / s;
    const float k1[3] = {u[0] * inv, u[1] * inv, u[2] * inv};
    const float k2[3] = {v[0] * inv, v[1] * inv, v[2] * inv};
    const float innov = y - dot(h, dx.att);  // against the corrections already made this sample
    dx.att += Vec3{k1[0], k1[1], k1[2]} * innov;
    dx.bias += Vec3{k2[0], k2[1], k2[2]} * innov;

    for (int i = 0; i < 3; ++i) {
        for (int j = i; j < 3; ++j) {
            p11_.m[i][j] = p11_.m[j][i] = p11_.m[i][j] - k1[i] * u[j] - u[i] * k1[j] + s * k1[i] * k1[j];
            p22_.m[i][j] = p22_.m[j][i] = p22_.m[i][j] - k2[i] * v[j] - v[i] * k2[j] + s * k2[i] * k2[j];
        }
        for (int j = 0; j < 3; ++j) {
            p12_.m[i][j] += -k1[i] * v[j] - u[i] * k2[j] + s * k1[i] * k2[j];
        }
    }
}

void Mekf::apply(const Correction& dx) {
    st_.q_nb = (st_.q_nb * Quat::exp(dx.att)).normalized();
    const Vec3 b = st_.gyro_bias_rps + dx.bias;
    st_.gyro_bias_rps = {clampf(b.x, cfg_.max_bias_rps), clampf(b.y, cfg_.max_bias_rps),
                         clampf(b.z, cfg_.max_bias_rps)};
}

Status Mekf::update_imu(const ImuSample& s) {
    if (!is_finite(s.accel_mps2) || !is_finite(s.gyro_rps)) {
        return Status::BadInput;
    }
    const float a_err = std::fabs(norm(s.accel_mps2) - kGravity);
    const bool accel_ok = a_err <= cfg_.accel_gate * kGravity;
    if (!st_.initialized) {
        if (!accel_ok) {
            accel_init_sum_ = Vec3{};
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
        st_.t_us = s.t_us;
        return Status::BadDt;
    }
    st_.t_us = s.t_us;

    // Propagate with the bias as it was, then correct.
    propagate(s.gyro_rps - st_.gyro_bias_rps, dt);

    Status status = Status::Gated;
    if (accel_ok) {
        const Vec3 measured = normalized(s.accel_mps2);
        const Vec3 predicted = st_.q_nb.rotate_inverse(kUpNed);
        const Vec3 y = measured - predicted;
        // predicted(true) = predicted + predicted x d_theta, so H = [predicted]x.
        const Mat3 h = Mat3::skew(predicted);
        const float rel = a_err / kGravity;  // linear acceleration makes the direction less reliable
        const float turn = cfg_.accel_rate_noise * norm(s.gyro_rps - st_.gyro_bias_rps);  // and so does turning
        const float r = cfg_.accel_noise * cfg_.accel_noise + rel * rel + turn * turn;
        Correction dx{};
        scalar_update(h.row(0), y.x, r, dx);
        scalar_update(h.row(1), y.y, r, dx);
        scalar_update(h.row(2), y.z, r, dx);
        apply(dx);
        status = Status::Ok;
    }
    st_.rate_rps = s.gyro_rps - st_.gyro_bias_rps;
    return status;
}

Status Mekf::update_mag(const MagSample& s) {
    if (!is_finite(s.mag_uT)) {
        return Status::BadInput;
    }
    if (!st_.initialized) {
        return Status::NotInitialized;
    }
    const Vec3 m = cfg_.mag_to_body * s.mag_uT;
    const float mn = norm(m);
    if (cfg_.mag_norm_uT > 0.0f && std::fabs(mn - cfg_.mag_norm_uT) > cfg_.mag_gate * cfg_.mag_norm_uT) {
        return Status::Gated;
    }
    if (!st_.heading_valid) {
        mag_init_sum_ += st_.q_nb.rotate(m);
        if (++mag_init_n_ < (cfg_.mag_init_samples > 0 ? cfg_.mag_init_samples : 1)) {
            return Status::NotInitialized;
        }
        set_heading(mag_init_sum_);
        return Status::Initialized;
    }

    // Heading of the horizontal field in NED, declination removed: north should be at 0.
    const Vec3 m_n = st_.q_nb.rotate(m);
    const float c = std::cos(cfg_.declination_rad), sn = std::sin(cfg_.declination_rad);
    const float hx = c * m_n.x + sn * m_n.y;
    const float hy = -sn * m_n.x + c * m_n.y;
    if (std::sqrt(hx * hx + hy * hy) < 0.1f * mn) {
        return Status::Gated;  // field nearly vertical in this attitude: no heading information
    }
    float y = -std::atan2(hy, hx);
    // A body-axis error d_theta turns the heading by (R d_theta).z: H = third row of R.
    const Vec3 h = st_.q_nb.to_matrix().row(2);
    const float r = cfg_.mag_heading_noise * cfg_.mag_heading_noise;
    const float s_var = dot(h, p11_ * h) + r;
    const float gate = cfg_.mag_innovation_gate;
    if (gate > 0.0f && y * y > gate * gate * s_var) {
        if (!mag_rejecting_ || static_cast<float>(s.t_us - mag_reject_last_us_) * 1e-6f > cfg_.mag_reject_gap_s) {
            start_reject_run(s.t_us);
        }
        mag_reject_last_us_ = s.t_us;
        mag_reject_sin_ += std::sin(y);
        mag_reject_cos_ += std::cos(y);
        ++mag_reject_n_;
        if (static_cast<float>(s.t_us - mag_reject_since_us_) * 1e-6f < cfg_.mag_reject_reset_s ||
            mag_reject_n_ < cfg_.mag_reject_min_samples) {
            return Status::Gated;
        }
        // Circular mean and spread of the run's innovations: R = |mean unit vector|, and the
        // spread sqrt(-2 ln R) is within mag_reject_spread when R >= exp(-spread^2 / 2).
        const float n = static_cast<float>(mag_reject_n_);
        const float rbar = std::sqrt(mag_reject_sin_ * mag_reject_sin_ + mag_reject_cos_ * mag_reject_cos_) / n;
        if (rbar < std::exp(-0.5f * cfg_.mag_reject_spread * cfg_.mag_reject_spread)) {
            // Disagreeing, but not consistently: motion or disturbance, not drift. Start over.
            start_reject_run(s.t_us);
            mag_reject_last_us_ = s.t_us;
            mag_reject_sin_ = std::sin(y);
            mag_reject_cos_ = std::cos(y);
            mag_reject_n_ = 1;
            return Status::Gated;
        }
        // Disagreeing by the same amount for mag_reject_reset_s: the estimate has drifted. Reopen
        // the heading variance to the size of the disagreement and pull it to the run's mean.
        y = std::atan2(mag_reject_sin_, mag_reject_cos_);
        set_heading_variance(y * y);
    }
    mag_rejecting_ = false;
    Correction dx{};
    scalar_update(h, y, r, dx);
    apply(dx);
    return Status::Ok;
}

}  // namespace fusion
