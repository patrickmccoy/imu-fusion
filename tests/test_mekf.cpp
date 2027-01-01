#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <functional>
#include <limits>

#include "fusion/attitude/mekf.hpp"
#include "sim.hpp"

using namespace fusion;

namespace {

constexpr float kDps = kDegToRad;

struct RunResult {
    float max_error_deg = 0.0f;
    float final_error_deg = 0.0f;
    long mag_gated = 0;
};

using MagHook = std::function<MagSample(float, const MagSample&, const Quat&)>;

// As in test_mahony.cpp, plus a hook that may alter each magnetometer sample (disturbances).
RunResult run(Mekf& f, sim::Imu& imu, float seconds, float settle_s,
              const std::function<Vec3(float)>& omega = [](float) { return Vec3{}; },
              const std::function<Vec3(float)>& lin = [](float) { return Vec3{}; }, const MagHook& mag = {}) {
    RunResult r;
    const float start = imu.elapsed_s();
    while (imu.elapsed_s() - start < seconds) {
        const float t = imu.elapsed_s() - start;
        const sim::Step s = imu.step(omega(t), lin(t));
        f.update_imu(s.imu);
        if (s.mag) {
            const MagSample m = mag ? mag(t, *s.mag, imu.truth()) : *s.mag;
            if (f.update_mag(m) == Status::Gated) {
                ++r.mag_gated;
            }
        }
        const float err = angle_between(f.state().q_nb, imu.truth()) * kRadToDeg;
        if (t >= settle_s) {
            r.max_error_deg = std::fmax(r.max_error_deg, err);
        }
        r.final_error_deg = err;
    }
    return r;
}

const std::function<Vec3(float)> still = [](float) { return Vec3{}; };

Mekf::Config cfg48() {
    Mekf::Config c;
    c.mag_norm_uT = 48.0f;
    return c;
}

// The field as the sensor would see it if it were turned by `deg` about the vertical.
MagHook turned_field(float deg, float from_s, float to_s) {
    return [=](float t, const MagSample& m, const Quat& truth) {
        if (t < from_s || t >= to_s) {
            return m;
        }
        const Quat turn = Quat::exp(Vec3{0, 0, deg * kDps});
        return MagSample{m.t_us, truth.rotate_inverse(turn.rotate(truth.rotate(m.mag_uT)))};
    };
}

float heading_error_deg(const Mekf& f, const sim::Imu& imu) {
    float d = f.state().q_nb.to_euler().yaw - imu.truth().to_euler().yaw;
    d = std::atan2(std::sin(d), std::cos(d));
    return d * kRadToDeg;
}

bool covariance_ok(const Mekf& f) {
    const Mat3* blocks[] = {&f.p_att(), &f.p_bias()};
    for (const Mat3* p : blocks) {
        for (int i = 0; i < 3; ++i) {
            if (!(p->m[i][i] > 0.0f) || !std::isfinite(p->m[i][i])) return false;
            for (int j = 0; j < 3; ++j) {
                if (std::fabs(p->m[i][j] - p->m[j][i]) > 1e-6f * std::fabs(p->m[i][i])) return false;
                // Each 2x2 principal minor positive (necessary for positive definite).
                if (p->m[i][j] * p->m[i][j] >= p->m[i][i] * p->m[j][j] && i != j) return false;
            }
        }
    }
    return true;
}

}  // namespace

TEST_CASE("MEKF: first samples set roll, pitch and heading") {
    const Quat q0 = Quat::from_euler(Euler{20 * kDps, -10 * kDps, 135 * kDps});
    sim::Imu imu(sim::Config{}, q0);
    Mekf f(cfg48());
    while (!f.state().heading_valid) {
        const sim::Step s = imu.step(Vec3{});
        f.update_imu(s.imu);
        if (s.mag) {
            f.update_mag(*s.mag);
        }
    }
    REQUIRE(imu.elapsed_s() < 0.25f);
    const Euler e = f.state().q_nb.to_euler(), t = imu.truth().to_euler();
    INFO("roll " << (e.roll - t.roll) * kRadToDeg << " pitch " << (e.pitch - t.pitch) * kRadToDeg << " yaw "
                 << (e.yaw - t.yaw) * kRadToDeg);
    REQUIRE(angle_between(f.state().q_nb, imu.truth()) * kRadToDeg < 2.0f);
    REQUIRE(f.state().heading_sigma_rad * kRadToDeg > 4.0f);  // init_heading_sigma, not yet refined
}

TEST_CASE("MEKF: static board stays within 1 degree and the uncertainty shrinks") {
    sim::Imu imu(sim::Config{}, Quat::from_euler(Euler{5 * kDps, 3 * kDps, -60 * kDps}));
    Mekf f(cfg48());
    const RunResult r = run(f, imu, 60.0f, 5.0f);
    REQUIRE(r.max_error_deg < 1.0f);
    const AttitudeState st = f.state();
    INFO("tilt " << st.tilt_sigma_rad * kRadToDeg << " heading " << st.heading_sigma_rad * kRadToDeg);
    REQUIRE(st.tilt_sigma_rad * kRadToDeg < 0.5f);
    REQUIRE(st.heading_sigma_rad * kRadToDeg < 2.0f);
    REQUIRE(covariance_ok(f));
}

TEST_CASE("MEKF: tracks rotations within 3 degrees") {
    sim::Imu imu(sim::Config{});
    Mekf f(cfg48());
    const auto omega = [](float t) {
        if (t < 2.0f) return Vec3{};
        if (t < 10.0f) return Vec3{0, 0, 45 * kDps};
        if (t < 18.0f) return Vec3{30 * kDps, 0, 0};
        return Vec3{10 * kDps, -20 * kDps, 15 * kDps};
    };
    const RunResult r = run(f, imu, 26.0f, 2.0f, omega);
    REQUIRE(r.max_error_deg < 3.0f);
    REQUIRE(covariance_ok(f));
}

TEST_CASE("MEKF: estimates an injected gyro bias faster than Mahony") {
    sim::Config c;
    c.gyro_bias_rps = Vec3{0.8f * kDps, -0.5f * kDps, 1.0f * kDps};
    sim::Imu imu(c, Quat::from_euler(Euler{10 * kDps, -5 * kDps, 30 * kDps}));
    Mekf f(cfg48());
    // Mahony needs 300 s for 0.1 deg/s; the MEKF weighs each axis by how well it is known.
    run(f, imu, 60.0f, 0.0f);
    const Vec3 err = f.state().gyro_bias_rps - c.gyro_bias_rps;
    INFO("bias error deg/s: " << err.x * kRadToDeg << " " << err.y * kRadToDeg << " " << err.z * kRadToDeg);
    REQUIRE(norm(err) * kRadToDeg < 0.1f);
    REQUIRE(angle_between(f.state().q_nb, imu.truth()) * kRadToDeg < 1.0f);
    // The reported uncertainty covers the actual error.
    const Vec3 sb = f.state().gyro_bias_sigma_rps;
    REQUIRE(std::fabs(err.z) < 3.0f * sb.z);
}

TEST_CASE("MEKF: without the magnetometer the heading uncertainty grows") {
    sim::Imu imu(sim::Config{});
    Mekf f(cfg48());
    run(f, imu, 10.0f, 0.0f);
    const float h0 = f.state().heading_sigma_rad;
    // Feed the IMU only for 60 s.
    for (int i = 0; i < 60 * 562; ++i) {
        f.update_imu(imu.step(Vec3{}).imu);
    }
    REQUIRE(f.state().heading_sigma_rad > 1.5f * h0);
    REQUIRE(f.state().tilt_sigma_rad * kRadToDeg < 0.5f);
    REQUIRE(covariance_ok(f));
}

TEST_CASE("MEKF: linear acceleration is not taken as tilt") {
    sim::Imu imu(sim::Config{});
    Mekf f(cfg48());
    run(f, imu, 5.0f, 0.0f);
    const RunResult r = run(f, imu, 2.0f, 0.0f, [](float) { return Vec3{}; },
                            [](float) { return Vec3{kGravity, 0, 0}; });
    REQUIRE(r.max_error_deg < 1.0f);
}

TEST_CASE("MEKF: a brief magnetic disturbance is rejected") {
    sim::Imu imu(sim::Config{}, Quat::from_euler(Euler{0, 0, 40 * kDps}));
    Mekf f(cfg48());
    run(f, imu, 20.0f, 0.0f);
    // A magnet near the sensor turns the field by 30 deg for 3 s (same magnitude, so the norm
    // gate cannot see it). The innovation gate rejects it and the heading holds.
    const RunResult r = run(f, imu, 6.0f, 0.0f, still, still, turned_field(30.0f, 1.0f, 4.0f));
    INFO("gated " << r.mag_gated << " max error " << r.max_error_deg);
    REQUIRE(r.mag_gated > 250);
    REQUIRE(r.max_error_deg < 1.5f);
}

TEST_CASE("MEKF: a lasting disagreement is accepted after mag_reject_reset_s") {
    sim::Imu imu(sim::Config{}, Quat::from_euler(Euler{0, 0, 40 * kDps}));
    Mekf f(cfg48());
    run(f, imu, 20.0f, 0.0f);
    // The field turns 30 deg for good (the board moved to a new spot): after 5 s of rejections the
    // filter follows the magnetometer, which now reads 30 deg off the true heading.
    run(f, imu, 20.0f, 0.0f, still, still, turned_field(30.0f, 0.0f, 1e9f));
    INFO("heading error " << heading_error_deg(f, imu));
    REQUIRE(std::fabs(heading_error_deg(f, imu) + 30.0f) < 2.0f);
    REQUIRE(covariance_ok(f));
}

TEST_CASE("MEKF: one odd sample after a pause can't reopen the heading") {
    // What the phase 3 axes log did: rejections start while the board tips over, the field then
    // fails the norm gate for 6 s (no heading evaluated), and the first sample back is 110 deg off.
    // A 5 s timer counting through the pause reopened on that one sample and snapped the heading
    // 110 deg the wrong way; a run of rejections now restarts after the pause.
    sim::Imu imu(sim::Config{}, Quat::from_euler(Euler{0, 0, 40 * kDps}));
    Mekf f(cfg48());
    run(f, imu, 20.0f, 0.0f);
    const MagHook hook = [](float t, const MagSample& m, const Quat& truth) {
        if (t < 1.0f) {
            return turned_field(60.0f, 0.0f, 1.0f)(t, m, truth);       // disagreeing: rejected
        }
        if (t < 7.0f) {
            return MagSample{m.t_us, m.mag_uT * 2.0f};                 // outside the norm gate
        }
        if (t < 7.02f) {
            return turned_field(110.0f, 7.0f, 7.02f)(t, m, truth);     // one odd sample
        }
        return m;
    };
    const RunResult r = run(f, imu, 12.0f, 0.0f, still, still, hook);
    INFO("max error " << r.max_error_deg);
    REQUIRE(r.max_error_deg < 2.0f);
}

TEST_CASE("MEKF: disagreement that varies from sample to sample doesn't reopen the heading") {
    // Motion or a changing disturbance, not drift: each sample is turned a different way, +-40 deg.
    // The old timer reopened after 5 s on whichever sample came next.
    sim::Imu imu(sim::Config{}, Quat::from_euler(Euler{0, 0, 40 * kDps}));
    Mekf f(cfg48());
    run(f, imu, 20.0f, 0.0f);
    int k = 0;
    const MagHook hook = [&k](float t, const MagSample& m, const Quat& truth) {
        ++k;
        const float deg = (k % 2 ? 40.0f : -40.0f) * (1.0f + 0.5f * std::sin(static_cast<float>(k)));
        return turned_field(deg, 0.0f, 8.0f)(t, m, truth);
    };
    const RunResult r = run(f, imu, 10.0f, 0.0f, still, still, hook);
    INFO("max error " << r.max_error_deg);
    REQUIRE(r.max_error_deg < 2.0f);
}

TEST_CASE("MEKF: turning makes the accelerometer count for less") {
    // Turning moves the sensor, so the accelerometer feels centripetal and tangential
    // acceleration even when |a| is near 1 g. From the same settled state, one sample whose
    // gravity direction is 5 deg off moves the tilt far less when taken at 3 rad/s than at rest.
    // (In the phase 3 freeform log this kept the heading within 11 deg of Mahony's, 95th
    // percentile, where it had drifted 65 deg off.)
    float moved[2];
    for (int i = 0; i < 2; ++i) {
        sim::Imu imu(sim::Config{});
        Mekf f(cfg48());
        run(f, imu, 10.0f, 0.0f);
        const Quat before = f.state().q_nb;
        const float rate = i == 0 ? 0.0f : 3.0f;
        const float off = 5.0f * kDps;
        const ImuSample s{f.state().t_us + 1778,
                          Vec3{kGravity * std::sin(off), 0, -kGravity * std::cos(off)}, Vec3{0, 0, rate}};
        REQUIRE(f.update_imu(s) == Status::Ok);
        const Vec3 d0 = before.rotate_inverse(Vec3{0, 0, 1});
        const Vec3 d1 = f.state().q_nb.rotate_inverse(Vec3{0, 0, 1});
        moved[i] = std::asin(std::fmin(1.0f, norm(cross(d0, d1)))) * kRadToDeg;  // exact for small angles
    }
    INFO("tilt moved at rest " << moved[0] << " deg, turning " << moved[1] << " deg");
    REQUIRE(moved[0] > 0.0f);
    REQUIRE(moved[1] < 0.1f * moved[0]);
}

TEST_CASE("MEKF: rejected samples leave the state unchanged") {
    sim::Imu imu(sim::Config{});
    Mekf f(cfg48());
    run(f, imu, 2.0f, 0.0f);
    const AttitudeState before = f.state();
    const float nan = std::numeric_limits<float>::quiet_NaN();
    REQUIRE(f.update_imu(ImuSample{before.t_us + 1780, Vec3{0, 0, -kGravity}, Vec3{nan, 0, 0}}) == Status::BadInput);
    REQUIRE(f.update_mag(MagSample{before.t_us, Vec3{nan, 1, 1}}) == Status::BadInput);
    REQUIRE(f.update_imu(ImuSample{before.t_us, Vec3{0, 0, -kGravity}, Vec3{1, 1, 1}}) == Status::BadDt);
    REQUIRE(f.update_imu(ImuSample{before.t_us + 10'000'000, Vec3{0, 0, -kGravity}, Vec3{1, 1, 1}}) ==
            Status::BadDt);
    const AttitudeState after = f.state();
    REQUIRE(after.q_nb.w == before.q_nb.w);
    REQUIRE(after.q_nb.x == before.q_nb.x);
    REQUIRE(after.q_nb.y == before.q_nb.y);
    REQUIRE(after.q_nb.z == before.q_nb.z);
    REQUIRE(after.gyro_bias_rps == before.gyro_bias_rps);
}

TEST_CASE("MEKF: timestamps wrap at 2^32 us") {
    sim::Config c;
    c.t0_us = 0xFFFFFFFFu - 500'000;
    sim::Imu imu(c, Quat::from_euler(Euler{0, 0, 90 * kDps}));
    Mekf f(cfg48());
    const RunResult r = run(f, imu, 3.0f, 0.5f, [](float) { return Vec3{0, 0, 20 * kDps}; });
    REQUIRE(r.max_error_deg < 2.0f);
}
