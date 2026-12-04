// CySkalyr versus - LibLyah.cpp
// lyah (Atalante Studio): SSE vectors, row-major matrices used with row vectors (v * M), so the
// rows of a lyah matrix are the columns of the logical column-vector matrix. Quaternions are
// stored (w, x, y, z). Its quaternion-to-matrix constructor uses the other convention (see putR).
// lyah has no quaternion-vector rotation and no slerp; its trigonometric functions work on vectors
// only (SVML on MSVC): no scalar section.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include "Suite.h"

#if defined(__GLIBCXX__)
// lyah calls std::sinf, std::fabsf... which libstdc++ 13 does not declare (only the C names in
// <math.h>): give them to it, the only change needed to build lyah with GCC or Clang on Linux.
#include <math.h>
namespace std {
using ::ceilf, ::ceill, ::cosf, ::cosl, ::fabsf, ::fabsl, ::floorf, ::floorl, ::powf, ::powl, ::sinf, ::sinl,
    ::sqrtf, ::sqrtl, ::tanf, ::tanl;
} // namespace std
#endif

#include <lyah/lyah.hpp>

namespace {

using V3T = lyah::vec<3, float>;
using V4T = lyah::vec<4, float>;
using QT = lyah::quat<float>;
using MT = lyah::mat<4, 4, float>;

struct Lyah {
    using V3 = V3T;
    using V4 = V4T;
    using Q = QT;
    using M = MT;
    using R = MT;

    static V3 v3(vs::F3 v) { return V3(v.x, v.y, v.z); }
    static V4 v4(vs::F4 v) { return V4(v.x, v.y, v.z, v.w); }
    static Q q(vs::F4 v) { return Q(v.w, v.x, v.y, v.z); }
    static M m(vs::M4 a) {
        M r;
        for (int row = 0; row < 4; ++row) { // lyah row i = logical column i
            r[row] = V4(a.m[row * 4], a.m[row * 4 + 1], a.m[row * 4 + 2], a.m[row * 4 + 3]);
        }
        return r;
    }

    static void putV3(const V3& v, float* p) {
        p[0] = v[0];
        p[1] = v[1];
        p[2] = v[2];
    }
    static void putV4(const V4& v, float* p) {
        p[0] = v[0];
        p[1] = v[1];
        p[2] = v[2];
        p[3] = v[3];
    }
    static void putQ(const Q& v, float* p) {
        p[0] = v[1];
        p[1] = v[2];
        p[2] = v[3];
        p[3] = v[0];
    }
    static void putM(const M& m, float* p) {
        for (int row = 0; row < 4; ++row) {
            putV4(m[row], p + row * 4);
        }
    }
    // lyah's mat(quat) is written for column vectors (row r of the lyah matrix = logical row r),
    // unlike rotation(), translation() and v * M, which use row vectors: read it transposed.
    static void putR(const R& m, float* p) {
        for (int row = 0; row < 3; ++row) {
            for (int c = 0; c < 3; ++c) {
                p[c * 3 + row] = m[row][c];
            }
        }
    }

    static float dot(V3 a, V3 b) { return lyah::dot(a, b); }
    static V3 cross(V3 a, V3 b) { return lyah::cross(a, b); }
    static V3 normalize(V3 a) { return lyah::normalized(a); }
    static Q qmul(Q a, Q b) { return a * b; }
    static R toMatrix(Q q) { return R(q); }
    static M mmul(const M& a, const M& b) { return b * a; }
    static V4 mulVec4(const M& m, V4 v) { return v * m; }
    static M inverse(const M& m) { return lyah::inverse(m); }
    using Pl = V4;
    using Sph = V4;
    static Pl pl(vs::F4 v) { return V4(v.x, v.y, v.z, v.w); }
    static Sph sph(vs::F4 v) { return V4(v.x, v.y, v.z, v.w); }
    static bool visible(const Pl* planes, V4 s) {
        const V3 c(s[0], s[1], s[2]);
        bool in = true;
        for (int k = 0; k < 6; ++k) {
            in = in && lyah::dot(V3(planes[k][0], planes[k][1], planes[k][2]), c) + planes[k][3] >= -s[3];
        }
        return in;
    }
    static V3 transformPoint(const M& m, V3 p) {
        const V4 r = V4(p[0], p[1], p[2], 1.0f) * m;
        return V3(r.m);
    }
};

} // namespace

int main(int argc, char** argv) {
    vs::Session s("lyah", argc, argv);
    s.setNote("SSE3");
    vs::runSuite<Lyah>(s);
    return s.finish();
}
