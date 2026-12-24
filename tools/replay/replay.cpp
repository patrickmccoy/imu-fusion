// fusion-replay: runs an attitude filter over a recorded log and writes its estimates.
//
//   fusion-replay [options] LOG
//
// LOG is the path of a decoded nucleo-imu-filter recording without its suffix: the tool reads
// LOG_imu_cal.csv and LOG_mag_cal.csv (calibrated, body frame) and writes LOG_<filter>.csv with
// one row per IMU sample: t_us, quaternion, roll/pitch/yaw in degrees, gyro bias in deg/s, status,
// then the filter's 1-sigma tilt, heading and z bias uncertainty (0 for Mahony).
//
// Options:
//   --filter mahony|mekf   filter to run
//   --kp X --ki X --kp-mag X --ki-mag X   Mahony gains
//   --gyro-noise X --bias-walk X --scale-noise X --accel-noise X --mag-noise X
//   --mag-gate-sigma X --init-bias-sigma X   MEKF noise (rad, rad/s, as Mekf::Config)
//   --mag-norm X           expected |m| in uT for the magnetometer gate (0 = no gate)
//   --no-mag               ignore the magnetometer
//   --out FILE             output path instead of LOG_<filter>.csv
//
// Host-only: uses the heap and iostreams freely.

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "fusion/attitude/mahony.hpp"
#include "fusion/attitude/mekf.hpp"

using namespace fusion;

namespace {

struct Row {
    uint32_t t_us;
    bool is_mag;
    Vec3 a, g, m;
};

bool read_csv(const std::string& path, bool is_mag, std::vector<Row>& rows) {
    std::ifstream in(path);
    if (!in) {
        std::fprintf(stderr, "cannot open %s\n", path.c_str());
        return false;
    }
    std::string line;
    std::getline(in, line);  // header
    while (std::getline(in, line)) {
        std::vector<float> v;
        std::stringstream ss(line);
        std::string cell;
        while (std::getline(ss, cell, ',')) {
            v.push_back(std::strtof(cell.c_str(), nullptr));
        }
        Row r{};
        r.t_us = static_cast<uint32_t>(std::strtoull(line.c_str(), nullptr, 10));
        r.is_mag = is_mag;
        if (is_mag && v.size() >= 4) {
            r.m = {v[1], v[2], v[3]};
        } else if (!is_mag && v.size() >= 7) {
            r.a = {v[1], v[2], v[3]};
            r.g = {v[4], v[5], v[6]};
        } else {
            continue;
        }
        rows.push_back(r);
    }
    return true;
}

struct Stats {
    double sum = 0, sq = 0;
    long n = 0;
    void add(double x) { sum += x; sq += x * x; ++n; }
    double mean() const { return n ? sum / static_cast<double>(n) : 0.0; }
    double std() const { return n ? std::sqrt(std::fmax(0.0, sq / static_cast<double>(n) - mean() * mean())) : 0.0; }
};

int usage() {
    std::fprintf(stderr, "usage: fusion-replay [--filter mahony|mekf] [--kp X] [--ki X] [--kp-mag X] [--ki-mag X] "
                         "[--gyro-noise X] [--bias-walk X] [--scale-noise X] [--accel-noise X] [--mag-noise X] "
                         "[--init-bias-sigma X] "
                         "[--mag-gate-sigma X] [--mag-norm uT] [--no-mag] [--out FILE] LOG\n");
    return 2;
}

template <AttitudeFilter F>
int run(F& f, const std::vector<Row>& rows, const std::string& log, const std::string& out, bool use_mag);

}  // namespace

int main(int argc, char** argv) {
    Mahony::Config cfg;
    Mekf::Config kcfg;
    std::string filter = "mahony", log, out;
    bool use_mag = true;
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        auto next = [&]() -> const char* { return i + 1 < argc ? argv[++i] : nullptr; };
        const char* v = nullptr;
        if (a == "--filter" && (v = next())) filter = v;
        else if (a == "--kp" && (v = next())) cfg.kp_accel = std::strtof(v, nullptr);
        else if (a == "--ki" && (v = next())) cfg.ki = std::strtof(v, nullptr);
        else if (a == "--kp-mag" && (v = next())) cfg.kp_mag = std::strtof(v, nullptr);
        else if (a == "--ki-mag" && (v = next())) cfg.ki_mag = std::strtof(v, nullptr);
        else if (a == "--gyro-noise" && (v = next())) kcfg.gyro_noise = std::strtof(v, nullptr);
        else if (a == "--bias-walk" && (v = next())) kcfg.gyro_bias_walk = std::strtof(v, nullptr);
        else if (a == "--scale-noise" && (v = next())) kcfg.gyro_scale_noise = std::strtof(v, nullptr);
        else if (a == "--init-bias-sigma" && (v = next())) kcfg.init_bias_sigma = std::strtof(v, nullptr);
        else if (a == "--accel-noise" && (v = next())) kcfg.accel_noise = std::strtof(v, nullptr);
        else if (a == "--mag-noise" && (v = next())) kcfg.mag_heading_noise = std::strtof(v, nullptr);
        else if (a == "--mag-gate-sigma" && (v = next())) kcfg.mag_innovation_gate = std::strtof(v, nullptr);
        else if (a == "--mag-norm" && (v = next())) cfg.mag_norm_uT = kcfg.mag_norm_uT = std::strtof(v, nullptr);
        else if (a == "--out" && (v = next())) out = v;
        else if (a == "--no-mag") use_mag = false;
        else if (!a.empty() && a[0] != '-' && log.empty()) log = a;
        else return usage();
    }
    if (log.empty() || (filter != "mahony" && filter != "mekf")) {
        return usage();
    }
    if (out.empty()) {
        out = log + "_" + filter + ".csv";
    }

    std::vector<Row> rows;
    if (!read_csv(log + "_imu_cal.csv", false, rows) || (use_mag && !read_csv(log + "_mag_cal.csv", true, rows))) {
        return 1;
    }
    // Merge by time; at equal times the IMU sample goes first (the mag sample arrived with it).
    std::stable_sort(rows.begin(), rows.end(), [](const Row& x, const Row& y) {
        return x.t_us != y.t_us ? x.t_us < y.t_us : (!x.is_mag && y.is_mag);
    });

    if (filter == "mekf") {
        Mekf f(kcfg);
        return run(f, rows, log, out, use_mag);
    }
    Mahony f(cfg);
    return run(f, rows, log, out, use_mag);
}

namespace {

template <AttitudeFilter F>
int run(F& f, const std::vector<Row>& rows, const std::string& log, const std::string& out, bool use_mag) {
    std::FILE* o = std::fopen(out.c_str(), "w");
    if (!o) {
        std::fprintf(stderr, "cannot write %s\n", out.c_str());
        return 1;
    }
    std::fprintf(o, "t_us,qw,qx,qy,qz,roll_deg,pitch_deg,yaw_deg,bias_x_dps,bias_y_dps,bias_z_dps,status,tilt_sigma_deg,heading_sigma_deg,bias_sigma_z_dps\n");

    std::map<std::string, long> imu_status, mag_status;
    const uint32_t t_end = rows.empty() ? 0 : rows.back().t_us;
    Stats roll, pitch, yaw;  // over the last 10 s
    double update_ns = 0;
    long imu_n = 0;
    float yaw_first = NAN, yaw_last = NAN;
    for (const Row& r : rows) {
        if (r.is_mag) {
            mag_status[to_string(f.update_mag(MagSample{r.t_us, r.m}))]++;
            continue;
        }
        const auto t0 = std::chrono::steady_clock::now();
        const Status s = f.update_imu(ImuSample{r.t_us, r.a, r.g});
        update_ns += static_cast<double>(std::chrono::duration_cast<std::chrono::nanoseconds>(
                                             std::chrono::steady_clock::now() - t0).count());
        ++imu_n;
        imu_status[to_string(s)]++;
        const AttitudeState st = f.state();
        const Euler e = st.q_nb.to_euler();
        std::fprintf(o, "%u,%.7f,%.7f,%.7f,%.7f,%.4f,%.4f,%.4f,%.5f,%.5f,%.5f,%s,%.4f,%.4f,%.5f\n", r.t_us,
                     st.q_nb.w, st.q_nb.x, st.q_nb.y, st.q_nb.z, e.roll * kRadToDeg, e.pitch * kRadToDeg,
                     e.yaw * kRadToDeg, st.gyro_bias_rps.x * kRadToDeg, st.gyro_bias_rps.y * kRadToDeg,
                     st.gyro_bias_rps.z * kRadToDeg, to_string(s), st.tilt_sigma_rad * kRadToDeg,
                     st.heading_sigma_rad * kRadToDeg, st.gyro_bias_sigma_rps.z * kRadToDeg);
        if (st.initialized && std::isnan(yaw_first) && st.heading_valid == use_mag) {
            yaw_first = e.yaw * kRadToDeg;
        }
        yaw_last = e.yaw * kRadToDeg;
        if (t_end - r.t_us <= 10'000'000) {
            roll.add(e.roll * kRadToDeg);
            pitch.add(e.pitch * kRadToDeg);
            yaw.add(e.yaw * kRadToDeg);
        }
    }
    std::fclose(o);

    const AttitudeState st = f.state();
    std::printf("%s: %ld IMU samples, %.1f s -> %s\n", log.c_str(), imu_n,
                rows.empty() ? 0.0 : (rows.back().t_us - rows.front().t_us) * 1e-6, out.c_str());
    std::printf("  imu:");
    for (const auto& [k, n] : imu_status) std::printf(" %s %ld,", k.c_str(), n);
    std::printf("\n  mag:");
    for (const auto& [k, n] : mag_status) std::printf(" %s %ld,", k.c_str(), n);
    std::printf("\n  last 10 s: roll %.2f +- %.3f, pitch %.2f +- %.3f, yaw %.2f +- %.3f deg\n", roll.mean(),
                roll.std(), pitch.mean(), pitch.std(), yaw.mean(), yaw.std());
    std::printf("  yaw first %.2f, last %.2f deg | gyro bias %.3f %.3f %.3f deg/s\n", yaw_first, yaw_last,
                st.gyro_bias_rps.x * kRadToDeg, st.gyro_bias_rps.y * kRadToDeg, st.gyro_bias_rps.z * kRadToDeg);
    std::printf("  host time per IMU update: %.0f ns\n", imu_n ? update_ns / static_cast<double>(imu_n) : 0.0);
    return 0;
}

}  // namespace
