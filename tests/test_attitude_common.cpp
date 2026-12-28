// Behaviour every attitude filter shares, run against each one: the interface, start-up,
// reset, and how rejected or unusable samples are reported.

#include <catch2/catch_approx.hpp>
#include <catch2/catch_template_test_macros.hpp>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <cstring>
#include <limits>
#include <set>
#include <string>

#include "fusion/attitude/concepts.hpp"
#include "fusion/attitude/mahony.hpp"
#include "fusion/attitude/mekf.hpp"
#include "sim.hpp"

using namespace fusion;

static_assert(AttitudeFilter<Mahony>);
static_assert(AttitudeFilter<Mekf>);

namespace {

constexpr float kNan = std::numeric_limits<float>::quiet_NaN();

template <typename F>
typename F::Config cfg48() {
    typename F::Config c;
    c.mag_norm_uT = 48.0f;
    return c;
}

// Feeds the simulator at rest until both tilt and heading are set; returns the simulator.
template <typename F>
void settle(F& f, sim::Imu& imu, float seconds = 2.0f) {
    while (imu.elapsed_s() < seconds) {
        const sim::Step s = imu.step(Vec3{});
        f.update_imu(s.imu);
        if (s.mag) {
            f.update_mag(*s.mag);
        }
    }
}

}  // namespace

TEMPLATE_TEST_CASE("default construction uses the default config", "[attitude]", Mahony, Mekf) {
    TestType f;
    const typename TestType::Config def;
    CHECK(f.config().mag_norm_uT == def.mag_norm_uT);
    CHECK(f.config().accel_init_samples == def.accel_init_samples);
    CHECK_FALSE(f.state().initialized);
    CHECK_FALSE(f.state().heading_valid);
}

TEMPLATE_TEST_CASE("the magnetometer is ignored until the tilt is set", "[attitude]", Mahony, Mekf) {
    TestType f(cfg48<TestType>());
    CHECK(f.update_mag(MagSample{1000, Vec3{20, 0, 40}}) == Status::NotInitialized);
    CHECK(f.update_mag(MagSample{1000, Vec3{kNan, 0, 40}}) == Status::BadInput);
    CHECK_FALSE(f.state().initialized);
}

TEMPLATE_TEST_CASE("moving during start-up restarts the tilt average", "[attitude]", Mahony, Mekf) {
    TestType f(cfg48<TestType>());
    const int n = static_cast<int>(f.config().accel_init_samples);
    REQUIRE(n > 2);
    uint32_t t = 1000;
    // Most of an average at rest, then one shaken sample (|a| = 1.5 g)...
    for (int i = 0; i < n - 1; ++i, t += 1778) {
        CHECK(f.update_imu(ImuSample{t, Vec3{0, 0, -kGravity}, Vec3{}}) == Status::NotInitialized);
    }
    CHECK(f.update_imu(ImuSample{t, Vec3{0, 0, -1.5f * kGravity}, Vec3{}}) == Status::NotInitialized);
    t += 1778;
    // ...so a full set of good samples is needed again.
    for (int i = 0; i < n - 1; ++i, t += 1778) {
        CHECK(f.update_imu(ImuSample{t, Vec3{0, 0, -kGravity}, Vec3{}}) == Status::NotInitialized);
    }
    CHECK(f.update_imu(ImuSample{t, Vec3{0, 0, -kGravity}, Vec3{}}) == Status::Initialized);
    CHECK(f.state().initialized);
}

TEMPLATE_TEST_CASE("reset returns to the start-up state", "[attitude]", Mahony, Mekf) {
    sim::Config c;
    c.gyro_bias_rps = Vec3{0.0f, 0.0f, 0.01f};
    sim::Imu imu(c, Quat::from_euler(Euler{0.2f, -0.1f, 1.0f}));
    TestType f(cfg48<TestType>());
    settle(f, imu, 5.0f);
    REQUIRE(f.state().initialized);
    REQUIRE(f.state().heading_valid);

    f.reset();
    const AttitudeState s = f.state();
    CHECK_FALSE(s.initialized);
    CHECK_FALSE(s.heading_valid);
    CHECK(s.gyro_bias_rps == Vec3{});
    CHECK(s.q_nb.w == 1.0f);

    // And starts again from the next samples, to the same attitude.
    settle(f, imu, 8.0f);
    CHECK(f.state().initialized);
    CHECK(f.state().heading_valid);
    CHECK(angle_between(f.state().q_nb, imu.truth()) * kRadToDeg < 2.0f);
}

TEMPLATE_TEST_CASE("a field of the wrong strength is gated", "[attitude]", Mahony, Mekf) {
    sim::Imu imu(sim::Config{});
    TestType f(cfg48<TestType>());
    settle(f, imu);
    REQUIRE(f.state().heading_valid);
    const uint32_t t = f.state().t_us;
    // 48 uT expected; 70 uT is beyond the gate (a magnet nearby).
    CHECK(f.update_mag(MagSample{t, Vec3{70.0f, 0.0f, 0.0f}}) == Status::Gated);
}

TEMPLATE_TEST_CASE("a heading is not set from a field the gate rejects", "[attitude]", Mahony, Mekf) {
    sim::Imu imu(sim::Config{});
    TestType f(cfg48<TestType>());
    for (int i = 0; i < 2000; ++i) {
        const sim::Step s = imu.step(Vec3{});
        f.update_imu(s.imu);
        if (s.mag) {
            f.update_mag(MagSample{s.mag->t_us, s.mag->mag_uT * 2.0f});  // 96 uT: always gated
        }
    }
    CHECK(f.state().initialized);
    CHECK_FALSE(f.state().heading_valid);
}

TEST_CASE("Mahony: two magnetometer samples at the same time are rejected") {
    sim::Imu imu(sim::Config{});
    Mahony f(cfg48<Mahony>());
    settle(f, imu);
    REQUIRE(f.state().heading_valid);
    const sim::Step s = imu.step(Vec3{});
    const MagSample m{s.imu.t_us, Vec3{21.3f, 0.0f, 43.0f}};
    f.update_mag(m);
    CHECK(f.update_mag(m) == Status::BadDt);
}

TEST_CASE("MEKF: a vertical field gives no heading and is gated") {
    sim::Imu imu(sim::Config{});
    Mekf f(cfg48<Mekf>());
    settle(f, imu);
    REQUIRE(f.state().heading_valid);
    // Level board, field straight down: no horizontal component to steer by.
    CHECK(f.update_mag(MagSample{f.state().t_us, Vec3{0.0f, 0.0f, 48.0f}}) == Status::Gated);
}

TEST_CASE("MEKF: the attitude-bias covariance block is available and finite") {
    sim::Imu imu(sim::Config{});
    Mekf f(cfg48<Mekf>());
    settle(f, imu);
    const Mat3& c = f.p_att_bias();
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) CHECK(std::isfinite(c.m[i][j]));
}

TEST_CASE("every status has its own name") {
    const Status all[] = {Status::Ok, Status::Initialized, Status::NotInitialized,
                          Status::BadInput, Status::BadDt, Status::Gated};
    std::set<std::string> names;
    for (const Status s : all) {
        const std::string n = to_string(s);
        CHECK(n != "?");
        names.insert(n);
    }
    CHECK(names.size() == std::size(all));
    CHECK(std::strcmp(to_string(static_cast<Status>(200)), "?") == 0);
}

TEST_CASE("Mahony: a vertical field leaves the heading alone") {
    sim::Imu imu(sim::Config{});
    Mahony f(cfg48<Mahony>());
    settle(f, imu);
    REQUIRE(f.state().heading_valid);
    const float yaw0 = f.state().q_nb.to_euler().yaw;
    uint32_t t = f.state().t_us;
    // Field straight down, so no horizontal component (only the tilt error's sliver): no yaw
    // correction, however long. Before this was gated, the sliver steered yaw by 21 degrees.
    for (int i = 0; i < 200; ++i) {
        t += 10'000;
        const Status st = f.update_mag(MagSample{t, Vec3{0.0f, 0.0f, 48.0f}});
        if (i > 0) CHECK(st == Status::Gated);
    }
    CHECK(std::fabs(f.state().q_nb.to_euler().yaw - yaw0) < 1e-4f);
}
