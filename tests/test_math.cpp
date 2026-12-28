#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "fusion/math.hpp"

using namespace fusion;
using Catch::Approx;

namespace {
void require_vec(const Vec3& a, const Vec3& b, float eps = 1e-5f) {
    REQUIRE(a.x == Approx(b.x).margin(eps));
    REQUIRE(a.y == Approx(b.y).margin(eps));
    REQUIRE(a.z == Approx(b.z).margin(eps));
}
}  // namespace

TEST_CASE("vector basics") {
    REQUIRE(dot(Vec3{1, 2, 3}, Vec3{4, 5, 6}) == Approx(32.0f));
    require_vec(cross(Vec3{1, 0, 0}, Vec3{0, 1, 0}), Vec3{0, 0, 1});
    REQUIRE(norm(Vec3{3, 4, 0}) == Approx(5.0f));
    require_vec(normalized(Vec3{}), Vec3{});
}

TEST_CASE("quaternion rotation") {
    const Quat qz = Quat::exp(Vec3{0, 0, kPi / 2});  // 90 deg about z
    require_vec(qz.rotate(Vec3{1, 0, 0}), Vec3{0, 1, 0});
    require_vec(qz.rotate_inverse(Vec3{0, 1, 0}), Vec3{1, 0, 0});
    // Composition: q1 * q2 applies q2 first.
    const Quat qx = Quat::exp(Vec3{kPi / 2, 0, 0});
    require_vec((qz * qx).rotate(Vec3{0, 1, 0}), qz.rotate(qx.rotate(Vec3{0, 1, 0})));
    // Half-turn and tiny angles.
    require_vec(Quat::exp(Vec3{kPi, 0, 0}).rotate(Vec3{0, 1, 0}), Vec3{0, -1, 0});
    REQUIRE(angle_between(Quat::exp(Vec3{1e-7f, 0, 0}), Quat::identity()) == Approx(1e-7f).margin(1e-8f));
}

TEST_CASE("euler round trip, ZYX") {
    for (const Euler e : {Euler{0.3f, -0.2f, 2.5f}, Euler{-1.0f, 0.7f, -3.0f}, Euler{0, 0, 0}}) {
        const Euler r = Quat::from_euler(e).to_euler();
        REQUIRE(r.roll == Approx(e.roll).margin(1e-5f));
        REQUIRE(r.pitch == Approx(e.pitch).margin(1e-5f));
        REQUIRE(r.yaw == Approx(e.yaw).margin(1e-5f));
    }
    // Yaw +90 deg points body x east (NED y).
    require_vec(Quat::from_euler(Euler{0, 0, kPi / 2}).rotate(Vec3{1, 0, 0}), Vec3{0, 1, 0});
    // Pitch up +30 deg: body x tilts up, i.e. negative NED z.
    REQUIRE(Quat::from_euler(Euler{0, 30 * kDegToRad, 0}).rotate(Vec3{1, 0, 0}).z == Approx(-0.5f));
}

TEST_CASE("normalized keeps w non-negative") {
    const Quat q = Quat{-0.5f, 0.5f, 0.5f, 0.5f}.normalized();
    REQUIRE(q.w >= 0.0f);
    REQUIRE(q.norm() == Approx(1.0f));
}

TEST_CASE("Mat3 helpers agree with the vector operations") {
    const Quat q = Quat::from_euler(Euler{0.3f, -0.7f, 2.1f});
    const Vec3 v{0.4f, -1.2f, 2.5f}, w{-0.9f, 0.1f, 0.6f};
    const Mat3 r = q.to_matrix();
    const Vec3 a = r * v, b = q.rotate(v);
    REQUIRE(norm(a - b) < 1e-5f);
    REQUIRE(norm(Mat3::skew(w) * v - cross(w, v)) < 1e-6f);
    const Mat3 i = r * r.transposed();
    for (int x = 0; x < 3; ++x)
        for (int y = 0; y < 3; ++y) REQUIRE(std::fabs(i.m[x][y] - (x == y ? 1.0f : 0.0f)) < 1e-5f);
    REQUIRE(norm(Mat3::outer(v, w) * v - v * dot(w, v)) < 1e-5f);
    REQUIRE(norm((r - r) * v) == 0.0f);
}

TEST_CASE("degenerate quaternions and compound assignment") {
    // A zero quaternion has no rotation to normalise: identity, not NaN.
    const Quat z = Quat{0, 0, 0, 0}.normalized();
    REQUIRE(z.w == 1.0f);
    REQUIRE(z.x == 0.0f);
    const Quat n = Quat{std::nanf(""), 0, 0, 0}.normalized();
    REQUIRE(n.w == 1.0f);
    Vec3 v{1, 2, 3};
    v -= Vec3{1, 1, 1};
    require_vec(v, Vec3{0, 1, 2});
    v += Vec3{1, 1, 1};
    require_vec(v, Vec3{1, 2, 3});
    // exp of a zero rotation is the identity.
    REQUIRE(Quat::exp(Vec3{}).w == 1.0f);
}
