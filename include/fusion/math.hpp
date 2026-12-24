// Small fixed-size math types: Vec3, Quat, Mat3. Float only, no heap, header-only.
//
// Quaternions are Hamilton (w, x, y, z). q_nb rotates body-frame vectors into the navigation
// frame: v_n = q_nb.rotate(v_b). Euler angles are the aerospace ZYX sequence (yaw, then pitch,
// then roll), used for display only.
#pragma once

#include <cmath>

namespace fusion {

inline constexpr float kPi = 3.14159265358979f;
inline constexpr float kDegToRad = kPi / 180.0f;
inline constexpr float kRadToDeg = 180.0f / kPi;
inline constexpr float kGravity = 9.80665f;

struct Vec3 {
    float x = 0.0f;
    float y = 0.0f;
    float z = 0.0f;

    constexpr Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    constexpr Vec3 operator-(const Vec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    constexpr Vec3 operator-() const { return {-x, -y, -z}; }
    constexpr Vec3 operator*(float s) const { return {x * s, y * s, z * s}; }
    constexpr Vec3 operator/(float s) const { return {x / s, y / s, z / s}; }
    constexpr Vec3& operator+=(const Vec3& o) { x += o.x; y += o.y; z += o.z; return *this; }
    constexpr Vec3& operator-=(const Vec3& o) { x -= o.x; y -= o.y; z -= o.z; return *this; }
    constexpr bool operator==(const Vec3&) const = default;
};

constexpr Vec3 operator*(float s, const Vec3& v) { return v * s; }
constexpr float dot(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
constexpr Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline float norm(const Vec3& v) { return std::sqrt(dot(v, v)); }
inline bool is_finite(const Vec3& v) { return std::isfinite(v.x) && std::isfinite(v.y) && std::isfinite(v.z); }
// Unit vector; the zero vector stays zero.
inline Vec3 normalized(const Vec3& v) {
    const float n = norm(v);
    return n > 0.0f ? v / n : Vec3{};
}

struct Mat3 {
    // Row-major: m[row][col].
    float m[3][3] = {{1.0f, 0.0f, 0.0f}, {0.0f, 1.0f, 0.0f}, {0.0f, 0.0f, 1.0f}};

    static constexpr Mat3 identity() { return Mat3{}; }
    constexpr Vec3 operator*(const Vec3& v) const {
        return {m[0][0] * v.x + m[0][1] * v.y + m[0][2] * v.z, m[1][0] * v.x + m[1][1] * v.y + m[1][2] * v.z,
                m[2][0] * v.x + m[2][1] * v.y + m[2][2] * v.z};
    }
    constexpr Mat3 transposed() const {
        Mat3 t;
        for (int r = 0; r < 3; ++r) {
            for (int c = 0; c < 3; ++c) {
                t.m[r][c] = m[c][r];
            }
        }
        return t;
    }
    constexpr Mat3 operator*(const Mat3& o) const {
        Mat3 p = zero();
        for (int r = 0; r < 3; ++r) {
            for (int c = 0; c < 3; ++c) {
                p.m[r][c] = m[r][0] * o.m[0][c] + m[r][1] * o.m[1][c] + m[r][2] * o.m[2][c];
            }
        }
        return p;
    }
    constexpr Mat3 operator+(const Mat3& o) const {
        Mat3 p;
        for (int r = 0; r < 3; ++r) {
            for (int c = 0; c < 3; ++c) {
                p.m[r][c] = m[r][c] + o.m[r][c];
            }
        }
        return p;
    }
    constexpr Mat3 operator-(const Mat3& o) const { return *this + o * -1.0f; }
    constexpr Mat3 operator*(float s) const {
        Mat3 p;
        for (int r = 0; r < 3; ++r) {
            for (int c = 0; c < 3; ++c) {
                p.m[r][c] = m[r][c] * s;
            }
        }
        return p;
    }
    constexpr Vec3 row(int r) const { return {m[r][0], m[r][1], m[r][2]}; }

    static constexpr Mat3 zero() { return {{{0.0f, 0.0f, 0.0f}, {0.0f, 0.0f, 0.0f}, {0.0f, 0.0f, 0.0f}}}; }
    static constexpr Mat3 diag(float a, float b, float c) {
        return {{{a, 0.0f, 0.0f}, {0.0f, b, 0.0f}, {0.0f, 0.0f, c}}};
    }
    // skew(v) * u == cross(v, u)
    static constexpr Mat3 skew(const Vec3& v) {
        return {{{0.0f, -v.z, v.y}, {v.z, 0.0f, -v.x}, {-v.y, v.x, 0.0f}}};
    }
    // a * b^T
    static constexpr Mat3 outer(const Vec3& a, const Vec3& b) {
        return {{{a.x * b.x, a.x * b.y, a.x * b.z}, {a.y * b.x, a.y * b.y, a.y * b.z}, {a.z * b.x, a.z * b.y, a.z * b.z}}};
    }
};

struct Euler {
    float roll = 0.0f;   // rad, about body x
    float pitch = 0.0f;  // rad, about body y
    float yaw = 0.0f;    // rad, about nav z (down): 0 = north, +pi/2 = east
};

struct Quat {
    float w = 1.0f;
    float x = 0.0f;
    float y = 0.0f;
    float z = 0.0f;

    static constexpr Quat identity() { return Quat{}; }

    constexpr Quat operator*(const Quat& o) const {
        return {w * o.w - x * o.x - y * o.y - z * o.z, w * o.x + x * o.w + y * o.z - z * o.y,
                w * o.y - x * o.z + y * o.w + z * o.x, w * o.z + x * o.y - y * o.x + z * o.w};
    }
    constexpr Quat conjugate() const { return {w, -x, -y, -z}; }
    float norm() const { return std::sqrt(w * w + x * x + y * y + z * z); }

    // Unit length, w >= 0 (q and -q are the same rotation).
    Quat normalized() const {
        const float n = norm();
        if (!(n > 0.0f)) {
            return identity();
        }
        const float s = (w < 0.0f ? -1.0f : 1.0f) / n;
        return {w * s, x * s, y * s, z * s};
    }

    // Rotates v by this quaternion (v' = q v q*), via the cross-product form.
    constexpr Vec3 rotate(const Vec3& v) const {
        const Vec3 u{x, y, z};
        const Vec3 t = 2.0f * cross(u, v);
        return v + w * t + cross(u, t);
    }
    // Rotates v by the inverse: for q_nb, nav -> body.
    constexpr Vec3 rotate_inverse(const Vec3& v) const { return conjugate().rotate(v); }

    // The rotation matrix of a unit quaternion: to_matrix() * v == rotate(v).
    constexpr Mat3 to_matrix() const {
        return {{{1.0f - 2.0f * (y * y + z * z), 2.0f * (x * y - w * z), 2.0f * (x * z + w * y)},
                 {2.0f * (x * y + w * z), 1.0f - 2.0f * (x * x + z * z), 2.0f * (y * z - w * x)},
                 {2.0f * (x * z - w * y), 2.0f * (y * z + w * x), 1.0f - 2.0f * (x * x + y * y)}}};
    }

    // Rotation by the rotation vector r (axis * angle, rad). Exact for any angle.
    static Quat exp(const Vec3& r) {
        const float angle = fusion::norm(r);
        if (angle < 1e-6f) {
            // sin(a/2)/a ~ 1/2 - a^2/48: second-order accurate, avoids 0/0.
            const Quat q{1.0f - angle * angle / 8.0f, 0.5f * r.x, 0.5f * r.y, 0.5f * r.z};
            return q.normalized();
        }
        const float s = std::sin(0.5f * angle) / angle;
        return {std::cos(0.5f * angle), r.x * s, r.y * s, r.z * s};
    }

    static Quat from_euler(const Euler& e) {
        const float cr = std::cos(0.5f * e.roll), sr = std::sin(0.5f * e.roll);
        const float cp = std::cos(0.5f * e.pitch), sp = std::sin(0.5f * e.pitch);
        const float cy = std::cos(0.5f * e.yaw), sy = std::sin(0.5f * e.yaw);
        return Quat{cr * cp * cy + sr * sp * sy, sr * cp * cy - cr * sp * sy, cr * sp * cy + sr * cp * sy,
                    cr * cp * sy - sr * sp * cy}
            .normalized();
    }

    Euler to_euler() const {
        Euler e;
        e.roll = std::atan2(2.0f * (w * x + y * z), 1.0f - 2.0f * (x * x + y * y));
        const float sp = 2.0f * (w * y - z * x);
        e.pitch = std::fabs(sp) >= 1.0f ? std::copysign(0.5f * kPi, sp) : std::asin(sp);
        e.yaw = std::atan2(2.0f * (w * z + x * y), 1.0f - 2.0f * (y * y + z * z));
        return e;
    }
};

// Angle of the rotation between two attitudes, rad, in [0, pi].
inline float angle_between(const Quat& a, const Quat& b) {
    const Quat d = a.conjugate() * b;
    const float v = std::sqrt(d.x * d.x + d.y * d.y + d.z * d.z);
    return 2.0f * std::atan2(v, std::fabs(d.w));
}

}  // namespace fusion
