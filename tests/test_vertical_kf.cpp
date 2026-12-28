// Vertical Kalman filter on a simulated board held level: true height h(t), the accelerometer
// reading for it plus noise and bias, and a 50 Hz barometer with noise and optional slow wander.

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <functional>
#include <random>

#include "fusion/altitude/vertical_kf.hpp"

using fusion::BaroSample;
using fusion::ImuSample;
using fusion::Quat;
using fusion::Status;
using fusion::VerticalKf;

namespace {

constexpr float kP0 = 83300.0f;
constexpr float kTemp = 23.0f;

float height_to_pressure(float h, float temp_c = kTemp) {
    return kP0 * std::exp(-fusion::kGravity * h / (287.05f * (temp_c + 273.15f)));
}

struct VSim {
    float rate_hz = 562.5f;
    float accel_noise = 0.023f;  // RMS per sample, as measured at rest
    float accel_bias = 0.0f;     // up
    float baro_noise_m = 0.2f;
    std::function<float(float)> wander = [](float) { return 0.0f; };  // baro error (m) at time t
    std::function<float(float)> h = [](float) { return 0.0f; };       // true height (m) at time t
    std::mt19937 rng{7};
    std::normal_distribution<float> n01{0.0f, 1.0f};

    // Runs the filter for `seconds` from `t0`; calls `each(t, truth)` after every IMU sample.
    void run(VerticalKf& kf, float t0, float seconds, const std::function<void(float, float)>& each = {}) {
        const float dt = 1.0f / rate_hz;
        const int n = static_cast<int>(seconds * rate_hz);
        float baro_phase = 0.0f;
        for (int i = 1; i <= n; ++i) {
            // Time in double, so long runs keep their resolution; the microsecond clock wraps
            // like the board's.
            const double td = static_cast<double>(t0) + static_cast<double>(i) / static_cast<double>(rate_hz);
            const float t = static_cast<float>(td);
            const auto t_us = static_cast<uint32_t>(static_cast<uint64_t>(td * 1e6));
            const float e = 1e-3f;  // numerical second derivative of h
            const float a_up = (h(t + e) - 2.0f * h(t) + h(t - e)) / (e * e);
            ImuSample s{t_us, {0.0f, 0.0f, -(a_up + fusion::kGravity) - accel_bias + accel_noise * n01(rng)}, {}};
            kf.update_imu(s, Quat::identity());
            baro_phase += 50.0f * dt;
            if (baro_phase >= 1.0f) {
                baro_phase -= 1.0f;
                const float hm = h(t) + wander(t) + baro_noise_m * n01(rng);
                kf.update_baro(BaroSample{t_us, height_to_pressure(hm), kTemp});
            }
            if (each) {
                each(t, h(t));
            }
        }
    }
};

// Feeds the start-up barometer samples at rest.
void start(VerticalKf& kf, VSim& sim) { sim.run(kf, 0.0f, 1.0f); }

}  // namespace

TEST_CASE("pressure_to_height inverts the hypsometric equation") {
    for (const float h : {-10.0f, 0.0f, 0.914f, 2.559f, 100.0f}) {
        CHECK(VerticalKf::pressure_to_height(height_to_pressure(h), kP0, kTemp) == Catch::Approx(h).margin(2e-3));
    }
    // Warmer air is less dense: the same pressure drop is a larger height.
    CHECK(VerticalKf::pressure_to_height(height_to_pressure(1.0f), kP0, 40.0f) > 1.0f);
}

TEST_CASE("starts from averaged barometer samples") {
    VerticalKf kf;
    CHECK(kf.update_imu(ImuSample{1000, {0, 0, -fusion::kGravity}, {}}, Quat::identity()) == Status::NotInitialized);
    Status last = Status::Ok;
    for (uint32_t i = 0; i < 25; ++i) {
        last = kf.update_baro(BaroSample{2000 + i * 20000, kP0, kTemp});
        if (i < 24) {
            CHECK(last == Status::NotInitialized);
        }
    }
    CHECK(last == Status::Initialized);
    CHECK(kf.state().initialized);
    CHECK(kf.reference_pressure_pa() == Catch::Approx(kP0));
    CHECK(kf.state().height_m == 0.0f);
}

TEST_CASE("at rest the estimate is quieter than the barometer") {
    VerticalKf kf;
    VSim sim;
    start(kf, sim);
    double sum = 0, sq = 0, vsq = 0;
    long n = 0;
    sim.run(kf, 1.0f, 60.0f, [&](float t, float) {
        if (t < 11.0f) return;
        const auto s = kf.state();
        sum += static_cast<double>(s.height_m);
        sq += static_cast<double>(s.height_m * s.height_m);
        vsq += static_cast<double>(s.vz_mps * s.vz_mps);
        ++n;
    });
    const double mean = sum / n;
    const double sd = std::sqrt(sq / n - mean * mean);
    CHECK(std::abs(mean) < 0.15);
    CHECK(sd < 0.08);  // the barometer alone: 0.2
    CHECK(std::sqrt(vsq / n) < 0.05);
    CHECK(kf.state().height_sigma_m > 0.0f);
}

TEST_CASE("follows a 0.914 m lift and back") {
    VerticalKf kf;
    VSim sim;
    // Smooth 2 s moves: up at 10 s, down at 25 s.
    auto ramp = [](float t, float t0) {
        if (t <= t0) return 0.0f;
        if (t >= t0 + 2.0f) return 1.0f;
        return 0.5f - 0.5f * std::cos(fusion::kPi * (t - t0) / 2.0f);
    };
    sim.h = [&](float t) { return 0.914f * (ramp(t, 10.0f) - ramp(t, 25.0f)); };
    start(kf, sim);
    float worst_moving = 0, worst_held = 0;
    sim.run(kf, 1.0f, 39.0f, [&](float t, float truth) {
        const float err = std::abs(kf.state().height_m - truth);
        if ((t > 10.0f && t < 12.0f) || (t > 25.0f && t < 27.0f)) worst_moving = std::max(worst_moving, err);
        if ((t > 15.0f && t < 25.0f) || t > 30.0f) worst_held = std::max(worst_held, err);
    });
    CHECK(worst_moving < 0.15f);
    CHECK(worst_held < 0.25f);
}

TEST_CASE("estimates a constant accelerometer bias") {
    VerticalKf kf;
    VSim sim;
    sim.accel_bias = 0.05f;
    start(kf, sim);
    sim.run(kf, 1.0f, 90.0f);
    const auto s = kf.state();
    CHECK(s.accel_bias_mps2 == Catch::Approx(0.05f).margin(0.015f));
    CHECK(std::abs(s.height_m) < 0.3f);
    CHECK(std::abs(s.vz_mps) < 0.05f);
}

TEST_CASE("separates slow barometer wander from height") {
    // The room's pressure swings by 0.5 m over a minute; the board does not move. The filter is
    // told the simulator's true accelerometer noise (0.023 m/s^2 RMS at 562.5 Hz ~ 0.0014/sqrt(Hz)),
    // so it can trust the accelerometer over the tens of seconds the wander takes.
    auto run = [](float wander_m) {
        VerticalKf::Config c;
        c.rest_aware = false;  // the Gauss-Markov state on its own
        c.accel_noise = 0.002f;
        c.accel_bias_walk = 2e-5f;
        c.baro_wander_m = wander_m;
        VerticalKf kf(c);
        VSim sim;
        sim.wander = [](float t) { return 0.5f * std::sin(2.0f * fusion::kPi * t / 60.0f); };
        start(kf, sim);
        double sq = 0;
        long n = 0;
        sim.run(kf, 1.0f, 180.0f, [&](float t, float truth) {
            if (t < 30.0f) return;
            const double e = static_cast<double>(kf.state().height_m - truth);
            sq += e * e;
            ++n;
        });
        return std::sqrt(sq / n);
    };
    const double with_wander = run(0.4f);
    const double without = run(0.0f);
    CHECK(with_wander < 0.9 * without);  // ~20 % better: over a minute even a good accelerometer drifts
    CHECK(without > 0.25);  // a 3-state filter follows the room (0.35 m RMS wander)
}

TEST_CASE("a brief pressure spike is gated, a lasting change accepted") {
    VerticalKf kf;
    VSim sim;
    start(kf, sim);
    sim.run(kf, 1.0f, 10.0f);
    const float h0 = kf.state().height_m;
    // One reading 5 m off (a door slam).
    CHECK(kf.update_baro(BaroSample{11'100'000, height_to_pressure(5.0f), kTemp}) == Status::Gated);
    CHECK(std::abs(kf.state().height_m - h0) < 1e-6f);

    // The barometer then reads 3 m higher for good (the board did not move): accepted after 2 s.
    sim.wander = [](float t) { return t > 12.0f ? 3.0f : 0.0f; };
    sim.run(kf, 11.2f, 20.0f);
    const auto s = kf.state();
    CHECK(s.height_m + s.baro_error_m == Catch::Approx(3.0f).margin(0.3f));
    // At rest the jump goes to the reference, not the height.
    CHECK(s.at_rest);
    CHECK(std::abs(s.height_m) < 0.1f);
}

TEST_CASE("at rest, weather does not move the height") {
    // Pressure falling as a front comes in: 8.6 m of pressure height an hour (about 1 hPa/h),
    // plus the indoor wander seen on ref_baro_still. The board sits still for a night (8 h; the
    // board left on a counter overnight read +71 m before this mode).
    auto run = [](bool rest_aware) {
        VerticalKf::Config c;
        c.rest_aware = rest_aware;
        VerticalKf kf(c);
        VSim sim;
        sim.wander = [](float t) { return 0.0024f * t + 0.5f * std::sin(2.0f * fusion::kPi * t / 90.0f); };
        start(kf, sim);
        float worst = 0.0f;
        float worst_t = 0.0f;
        sim.run(kf, 1.0f, 8.0f * 3600.0f, [&](float t, float) {
            if (t > 5.0f && std::abs(kf.state().height_m) > worst) {
                worst = std::abs(kf.state().height_m);
                worst_t = t;
            }
        });
        INFO("rest_aware " << rest_aware << ": worst " << worst << " m at " << worst_t << " s");
        return worst;
    };
    CHECK(run(true) < 0.1f);    // 0.04 m
    CHECK(run(false) > 60.0f);  // the barometer alone follows the weather: 69 m
}

TEST_CASE("rest-aware: a lift between still periods is measured while the weather drifts") {
    VerticalKf kf;
    VSim sim;
    auto ramp = [](float t, float t0) {
        if (t <= t0) return 0.0f;
        if (t >= t0 + 2.0f) return 1.0f;
        return 0.5f - 0.5f * std::cos(fusion::kPi * (t - t0) / 2.0f);
    };
    // Up at 60 s, down at 180 s; the pressure falls the whole time (0.01 m/s, a fast front).
    sim.h = [&](float t) { return 0.914f * (ramp(t, 60.0f) - ramp(t, 180.0f)); };
    sim.wander = [](float t) { return 0.01f * t; };
    start(kf, sim);
    float before = 0, top = 0, after = 0;
    bool moved_rest = false;
    sim.run(kf, 1.0f, 300.0f, [&](float t, float) {
        const auto s = kf.state();
        if (t > 60.3f && t < 61.7f && s.at_rest) moved_rest = true;
        if (t > 59.0f && t < 59.5f) before = s.height_m;
        if (t > 179.0f && t < 179.5f) top = s.height_m;
        if (t > 299.0f) after = s.height_m;
    });
    CHECK_FALSE(moved_rest);  // the lift is seen as motion
    CHECK(top - before == Catch::Approx(0.914f).margin(0.1f));
    CHECK(after - top == Catch::Approx(-0.914f).margin(0.1f));
    CHECK(std::abs(after - before) < 0.1f);  // 3 m of weather in between, not in the height
}

TEST_CASE("rest detection follows the gyro and accelerometer") {
    VerticalKf kf;
    VSim sim;
    start(kf, sim);
    sim.run(kf, 1.0f, 1.0f);
    CHECK(kf.at_rest());
    // A turn in place: no vertical motion, but rotation.
    const uint32_t t0 = 2'000'000;
    for (int i = 1; i <= 100; ++i) {
        kf.update_imu(ImuSample{t0 + static_cast<uint32_t>(i) * 1778, {0, 0, -fusion::kGravity},
                                {0, 0, 10.0f * fusion::kDegToRad}}, Quat::identity());
    }
    CHECK_FALSE(kf.at_rest());
    CHECK_FALSE(kf.state().at_rest);
    VerticalKf::Config c;
    c.rest_aware = false;
    VerticalKf off(c);
    start(off, sim);
    sim.run(off, 1.0f, 2.0f);
    CHECK_FALSE(off.at_rest());
}

TEST_CASE("bad input and time steps are rejected") {
    VerticalKf kf;
    VSim sim;
    start(kf, sim);
    sim.run(kf, 1.0f, 2.0f);
    const auto before = kf.state();
    CHECK(kf.update_baro(BaroSample{3'100'000, NAN, kTemp}) == Status::BadInput);
    CHECK(kf.update_baro(BaroSample{3'100'000, -1.0f, kTemp}) == Status::BadInput);
    CHECK(kf.update_imu(ImuSample{3'101'000, {NAN, 0, 0}, {}}, Quat::identity()) == Status::BadInput);
    CHECK(kf.update_imu(ImuSample{3'101'000 + 500'000, {0, 0, -fusion::kGravity}, {}}, Quat::identity()) == Status::BadDt);
    CHECK(kf.state().height_m == before.height_m);
}

TEST_CASE("covariance stays symmetric and positive through a long run") {
    // Slow, smooth motion with no rotation (0.09 m/s^2 at most): the IMU cannot tell it from rest,
    // so this runs without rest detection. A real board carried by hand rotates and trips it.
    VerticalKf::Config c;
    c.rest_aware = false;
    VerticalKf kf(c);
    VSim sim;
    sim.h = [](float t) { return 1.5f * std::sin(t / 4.0f); };
    start(kf, sim);
    sim.run(kf, 1.0f, 300.0f);
    const auto s = kf.state();
    CHECK(std::isfinite(s.height_m));
    CHECK(s.height_sigma_m > 0.0f);
    CHECK(s.height_sigma_m < 0.5f);  // dominated by the barometer wander it cannot rule out
    CHECK(s.vz_sigma_mps > 0.0f);
    CHECK(std::abs(s.height_m - 1.5f * std::sin(301.0f / 4.0f)) < 0.3f);
}

TEST_CASE("recovers when a tilt error leaks gravity into the vertical") {
    // The attitude filter is 15 degrees off for 8 s (as Mahony can be after a hard swing): the
    // filter sees 0.33 m/s^2 of false vertical acceleration while the board sits still. Without
    // rest detection (which would hold the height), as while the board is carried.
    VerticalKf::Config cfg;
    cfg.rest_aware = false;
    VerticalKf kf(cfg);
    VSim sim;
    start(kf, sim);
    sim.run(kf, 1.0f, 10.0f);
    const Quat wrong = Quat::exp(fusion::Vec3{15.0f * fusion::kDegToRad, 0.0f, 0.0f});
    std::mt19937 rng{3};
    std::normal_distribution<float> n01{0.0f, 1.0f};
    float worst = 0.0f;
    const float dt = 1.0f / 562.5f;
    float phase = 0.0f;
    for (int i = 1; i <= static_cast<int>(8.0f * 562.5f); ++i) {
        const float t = 11.0f + static_cast<float>(i) * dt;
        const auto t_us = static_cast<uint32_t>(t * 1e6f);
        kf.update_imu(ImuSample{t_us, {0.0f, 0.0f, -fusion::kGravity + 0.023f * n01(rng)}, {}}, wrong);
        phase += 50.0f * dt;
        if (phase >= 1.0f) {
            phase -= 1.0f;
            kf.update_baro(BaroSample{t_us, height_to_pressure(0.2f * n01(rng)), kTemp});
        }
        worst = std::max(worst, std::abs(kf.state().height_m));
    }
    CHECK(worst < 1.5f);  // without the speed reset it runs away by metres
    // Attitude right again. The bias state absorbed part of the false acceleration and unlearns
    // it at the bias walk's pace: about 25 s (vertical speed is 0.4 m/s off at first).
    sim.run(kf, 19.0f, 30.0f);
    CHECK(std::abs(kf.state().height_m) < 0.2f);
    CHECK(std::abs(kf.state().vz_mps) < 0.12f);
}

TEST_CASE("rest-aware: a tilt error while held still is absorbed without moving the height") {
    VerticalKf kf;
    VSim sim;
    start(kf, sim);
    sim.run(kf, 1.0f, 10.0f);
    const Quat wrong = Quat::exp(fusion::Vec3{15.0f * fusion::kDegToRad, 0.0f, 0.0f});
    std::mt19937 rng{3};
    std::normal_distribution<float> n01{0.0f, 1.0f};
    const float dt = 1.0f / 562.5f;
    float phase = 0.0f;
    float worst = 0.0f;
    for (int i = 1; i <= static_cast<int>(8.0f * 562.5f); ++i) {
        const float t = 11.0f + static_cast<float>(i) * dt;
        const auto t_us = static_cast<uint32_t>(t * 1e6f);
        kf.update_imu(ImuSample{t_us, {0.0f, 0.0f, -fusion::kGravity + 0.023f * n01(rng)}, {}}, wrong);
        phase += 50.0f * dt;
        if (phase >= 1.0f) {
            phase -= 1.0f;
            kf.update_baro(BaroSample{t_us, height_to_pressure(0.2f * n01(rng)), kTemp});
        }
        worst = std::max(worst, std::abs(kf.state().height_m));
    }
    CHECK(kf.state().at_rest);
    CHECK(worst < 0.1f);  // the zero-velocity update holds it; the bias takes the false acceleration
}

TEST_CASE("a lasting disagreement while moving pulls height and speed to the barometer") {
    // The board turns slowly in place (rest detection sees motion) while the barometer jumps 2 m
    // and stays: after baro_reject_reset_s the reading is accepted into the height.
    VerticalKf kf;
    VSim sim;
    start(kf, sim);
    sim.run(kf, 1.0f, 5.0f);
    std::mt19937 rng{5};
    std::normal_distribution<float> n01{0.0f, 1.0f};
    const float dt = 1.0f / 562.5f;
    float phase = 0.0f;
    bool gated = false;
    for (int i = 1; i <= static_cast<int>(6.0f * 562.5f); ++i) {
        const float t = 6.0f + static_cast<float>(i) * dt;
        const auto t_us = static_cast<uint32_t>(t * 1e6f);
        kf.update_imu(ImuSample{t_us, {0.0f, 0.0f, -fusion::kGravity + 0.023f * n01(rng)},
                                {0.0f, 0.0f, 20.0f * fusion::kDegToRad}}, Quat::identity());
        phase += 50.0f * dt;
        if (phase >= 1.0f) {
            phase -= 1.0f;
            gated |= kf.update_baro(BaroSample{t_us, height_to_pressure(2.0f + 0.2f * n01(rng)), kTemp}) ==
                     Status::Gated;
        }
    }
    CHECK(gated);  // at first
    CHECK_FALSE(kf.state().at_rest);
    CHECK(kf.state().height_m == Catch::Approx(2.0f).margin(0.3f));
}

TEST_CASE("reset, config and a fixed air temperature") {
    VerticalKf::Config c;
    c.air_temp_c = 40.0f;  // the barometer says 23 C; the filter is told to use 40 C
    VerticalKf kf(c);
    CHECK(kf.config().air_temp_c == 40.0f);
    VSim sim;
    sim.h = [](float t) {  // a smooth 2 s lift of 1 m at 5 s
        if (t <= 5.0f) return 0.0f;
        if (t >= 7.0f) return 1.0f;
        return 0.5f - 0.5f * std::cos(fusion::kPi * (t - 5.0f) / 2.0f);
    };
    start(kf, sim);
    sim.run(kf, 1.0f, 25.0f);
    // Warmer air: the same pressure drop reads as more height (40 C against the true 23 C).
    const float expected = (40.0f + 273.15f) / (23.0f + 273.15f);
    CHECK(kf.state().baro_height_m == Catch::Approx(expected).margin(0.6f));
    CHECK(kf.state().height_m == Catch::Approx(expected).margin(0.15f));

    kf.reset();
    CHECK_FALSE(kf.state().initialized);
    CHECK_FALSE(kf.state().at_rest);
    CHECK(kf.state().height_m == 0.0f);
    CHECK(kf.update_imu(ImuSample{30'000'000, {0, 0, -fusion::kGravity}, {}}, Quat::identity()) ==
          Status::NotInitialized);
    VerticalKf d;
    CHECK(d.config().rest_aware);
}
