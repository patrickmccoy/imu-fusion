#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <functional>
#include <limits>

#include "fusion/attitude/mahony.hpp"
#include "sim.hpp"

using namespace fusion;
using Catch::Approx;

namespace {

constexpr float kDps = kDegToRad;

struct RunResult {
    float max_error_deg = 0.0f;  // over the scored part of the run
    float final_error_deg = 0.0f;
};

// Runs the filter on the simulator for `seconds`, scoring attitude error after `settle_s`.
RunResult run(Mahony& f, sim::Imu& imu, float seconds, float settle_s,
              const std::function<Vec3(float)>& omega = [](float) { return Vec3{}; },
              const std::function<Vec3(float)>& lin = [](float) { return Vec3{}; }) {
    RunResult r;
    const float start = imu.elapsed_s();
    while (imu.elapsed_s() - start < seconds) {
        const float t = imu.elapsed_s() - start;
        const sim::Step s = imu.step(omega(t), lin(t));
        f.update_imu(s.imu);
        if (s.mag) {
            f.update_mag(*s.mag);
        }
        const float err = angle_between(f.state().q_nb, imu.truth()) * kRadToDeg;
        if (t >= settle_s) {
            r.max_error_deg = std::fmax(r.max_error_deg, err);
        }
        r.final_error_deg = err;
    }
    return r;
}

Mahony::Config cfg48() {
    Mahony::Config c;
    c.mag_norm_uT = 48.0f;
    return c;
}

}  // namespace

TEST_CASE("first samples set roll, pitch and heading") {
    const Quat q0 = Quat::from_euler(Euler{20 * kDps, -10 * kDps, 135 * kDps});
    sim::Imu imu(sim::Config{}, q0);
    Mahony f(cfg48());
    REQUIRE_FALSE(f.state().initialized);
    // Feed until the first magnetometer sample has been applied.
    while (!f.state().heading_valid) {
        const sim::Step s = imu.step(Vec3{});
        f.update_imu(s.imu);
        if (s.mag) {
            f.update_mag(*s.mag);
        }
    }
    REQUIRE(f.state().initialized);
    REQUIRE(imu.elapsed_s() < 0.25f);  // 50 accel samples (0.09 s), then 10 magnetometer samples at 100 Hz
    REQUIRE(angle_between(f.state().q_nb, imu.truth()) * kRadToDeg < 2.0f);
}

TEST_CASE("static board stays within 1 degree") {
    sim::Imu imu(sim::Config{}, Quat::from_euler(Euler{5 * kDps, 3 * kDps, -60 * kDps}));
    Mahony f(cfg48());
    const RunResult r = run(f, imu, 60.0f, 5.0f);
    REQUIRE(r.max_error_deg < 1.0f);
}

TEST_CASE("tracks rotations within 3 degrees") {
    sim::Imu imu(sim::Config{});
    Mahony f(cfg48());
    // Yaw at 45 deg/s, then roll at 30 deg/s, then a mix, each for 8 s.
    const auto omega = [](float t) {
        if (t < 2.0f) return Vec3{};
        if (t < 10.0f) return Vec3{0, 0, 45 * kDps};
        if (t < 18.0f) return Vec3{30 * kDps, 0, 0};
        return Vec3{10 * kDps, -20 * kDps, 15 * kDps};
    };
    const RunResult r = run(f, imu, 26.0f, 2.0f, omega);
    REQUIRE(r.max_error_deg < 3.0f);
}

TEST_CASE("estimates an injected gyro bias") {
    sim::Config c;
    c.gyro_bias_rps = Vec3{0.8f * kDps, -0.5f * kDps, 1.0f * kDps};
    sim::Imu imu(c, Quat::from_euler(Euler{10 * kDps, -5 * kDps, 30 * kDps}));
    Mahony f(cfg48());
    // x and y come from the accelerometer (time constant kp/ki = 20 s); z only from the
    // magnetometer, deliberately slower (kp_mag/ki_mag = 100 s) so field distortion is not taken as
    // bias. On the board the boot calibration leaves ~0.02 deg/s; this injects 50x that.
    run(f, imu, 300.0f, 0.0f);
    const Vec3 err = f.state().gyro_bias_rps - c.gyro_bias_rps;
    INFO("bias error deg/s: " << err.x * kRadToDeg << " " << err.y * kRadToDeg << " " << err.z * kRadToDeg);
    REQUIRE(norm(err) * kRadToDeg < 0.1f);
    REQUIRE(angle_between(f.state().q_nb, imu.truth()) * kRadToDeg < 1.0f);
}

TEST_CASE("linear acceleration is not taken as tilt") {
    sim::Imu imu(sim::Config{});
    Mahony f(cfg48());
    run(f, imu, 5.0f, 0.0f);
    // 1 g forward for 2 s while the board stays level: |a| = 1.41 g, outside the 15% gate, so the
    // accelerometer is ignored and the gyro carries the attitude.
    const RunResult r = run(f, imu, 2.0f, 0.0f, [](float) { return Vec3{}; },
                            [](float) { return Vec3{kGravity, 0, 0}; });
    REQUIRE(r.max_error_deg < 1.0f);
}

TEST_CASE("sustained acceleration inside the gate tilts the estimate (known limit)") {
    // 0.5 g sideways only raises |a| by 11.8%, inside the gate: the filter takes it as a tilt of
    // atan(0.5) = 26.6 deg and converges there with its ~1 s time constant. Documents the limit of
    // magnitude gating; the MEKF does not fix this either, only a motion model would.
    sim::Imu imu(sim::Config{});
    Mahony f(cfg48());
    run(f, imu, 5.0f, 0.0f);
    const RunResult r = run(f, imu, 2.0f, 0.0f, [](float) { return Vec3{}; },
                            [](float) { return Vec3{0.5f * kGravity, 0, 0}; });
    REQUIRE(r.final_error_deg > 15.0f);
    REQUIRE(r.final_error_deg < 26.6f);
}

TEST_CASE("rejected samples leave the state unchanged") {
    sim::Imu imu(sim::Config{});
    Mahony f(cfg48());
    run(f, imu, 2.0f, 0.0f);
    const AttitudeState before = f.state();
    const float nan = std::numeric_limits<float>::quiet_NaN();

    ImuSample bad{before.t_us + 1780, Vec3{0, 0, -kGravity}, Vec3{nan, 0, 0}};
    REQUIRE(f.update_imu(bad) == Status::BadInput);
    REQUIRE(f.update_mag(MagSample{before.t_us, Vec3{nan, 1, 1}}) == Status::BadInput);

    ImuSample same_time{before.t_us, Vec3{0, 0, -kGravity}, Vec3{1, 1, 1}};
    REQUIRE(f.update_imu(same_time) == Status::BadDt);

    ImuSample after_gap{before.t_us + 10'000'000, Vec3{0, 0, -kGravity}, Vec3{1, 1, 1}};
    REQUIRE(f.update_imu(after_gap) == Status::BadDt);

    const AttitudeState after = f.state();
    REQUIRE(after.q_nb.w == before.q_nb.w);
    REQUIRE(after.q_nb.x == before.q_nb.x);
    REQUIRE(after.q_nb.y == before.q_nb.y);
    REQUIRE(after.q_nb.z == before.q_nb.z);
    REQUIRE(after.gyro_bias_rps == before.gyro_bias_rps);
    REQUIRE(std::isfinite(after.q_nb.w));
}

TEST_CASE("timestamps wrap at 2^32 us") {
    sim::Config c;
    c.t0_us = 0xFFFFFFFFu - 500'000;  // wraps half a second in
    sim::Imu imu(c, Quat::from_euler(Euler{0, 0, 90 * kDps}));
    Mahony f(cfg48());
    const RunResult r = run(f, imu, 3.0f, 0.5f, [](float) { return Vec3{0, 0, 20 * kDps}; });
    REQUIRE(r.max_error_deg < 2.0f);
}
