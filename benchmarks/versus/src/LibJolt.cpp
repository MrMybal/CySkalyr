// CySkalyr versus - LibJolt.cpp
// The math of Jolt Physics (header part only: no Jolt library is linked). With VS_JOLT_DET=1 it is
// compiled with JPH_CROSS_PLATFORM_DETERMINISTIC and the options Jolt's CMake uses for it.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include "Suite.h"

#include <Jolt/Jolt.h>

#include <Jolt/Math/Mat44.h>
#include <Jolt/Math/Quat.h>
#include <Jolt/Math/Trigonometry.h>
#include <Jolt/Math/Vec3.h>
#include <Jolt/Math/Vec4.h>

namespace {

struct Jolt {
    using V3 = JPH::Vec3;
    using V4 = JPH::Vec4;
    using Q = JPH::Quat;
    using M = JPH::Mat44;
    using R = JPH::Mat44;
    using S = float;

    static V3 v3(vs::F3 v) { return V3(v.x, v.y, v.z); }
    static V4 v4(vs::F4 v) { return V4(v.x, v.y, v.z, v.w); }
    static Q q(vs::F4 v) { return Q(v.x, v.y, v.z, v.w); }
    static M m(vs::M4 a) { // column-major, column vectors: as is
        return M(V4(a.m[0], a.m[1], a.m[2], a.m[3]), V4(a.m[4], a.m[5], a.m[6], a.m[7]),
                 V4(a.m[8], a.m[9], a.m[10], a.m[11]), V4(a.m[12], a.m[13], a.m[14], a.m[15]));
    }
    static float s(float x) { return x; }

    static void putV3(const V3& v, float* p) {
        p[0] = v.GetX();
        p[1] = v.GetY();
        p[2] = v.GetZ();
    }
    static void putV4(const V4& v, float* p) {
        p[0] = v.GetX();
        p[1] = v.GetY();
        p[2] = v.GetZ();
        p[3] = v.GetW();
    }
    static void putQ(const Q& v, float* p) {
        p[0] = v.GetX();
        p[1] = v.GetY();
        p[2] = v.GetZ();
        p[3] = v.GetW();
    }
    static void putM(const M& m, float* p) {
        for (JPH::uint c = 0; c < 4; ++c) {
            putV4(m.GetColumn4(c), p + c * 4);
        }
    }
    static void putR(const R& m, float* p) {
        for (JPH::uint c = 0; c < 3; ++c) {
            putV3(m.GetColumn3(c), p + c * 3);
        }
    }

    static float dot(V3 a, V3 b) { return a.Dot(b); }
    static V3 cross(V3 a, V3 b) { return a.Cross(b); }
    static V3 normalize(V3 a) { return a.Normalized(); }
    static Q qmul(Q a, Q b) { return a * b; }
    static V3 rotate(Q q, V3 v) { return q * v; }
    static Q slerp(Q a, Q b, float t) { return a.SLERP(b, t); }
    static R toMatrix(Q q) { return M::sRotation(q); }
    static M mmul(const M& a, const M& b) { return a * b; }
    static V4 mulVec4(const M& m, V4 v) { return m * v; }
    static M inverse(const M& m) { return m.Inversed(); }
    static V3 transformPoint(const M& m, V3 p) { return m * p; }

    using Pl = V4;
    using Sph = V4;
    static Pl pl(vs::F4 v) { return V4(v.x, v.y, v.z, v.w); }
    static Sph sph(vs::F4 v) { return V4(v.x, v.y, v.z, v.w); }
    static bool visible(const Pl* planes, V4 s) {
        const V3 c(s);
        bool in = true;
        for (int k = 0; k < 6; ++k) {
            in = in && V3(planes[k]).Dot(c) + planes[k].GetW() >= -s.GetW();
        }
        return in;
    }

    static void arraySin(const float* in, float* out, std::size_t n) {
        for (std::size_t i = 0; i < n; i += 4) {
            V4 sine, cosine;
            V4::sLoadFloat4(reinterpret_cast<const JPH::Float4*>(in + i)).SinCos(sine, cosine);
            sine.StoreFloat4(reinterpret_cast<JPH::Float4*>(out + i));
        }
    }
    static void arrayCos(const float* in, float* out, std::size_t n) {
        for (std::size_t i = 0; i < n; i += 4) {
            V4 sine, cosine;
            V4::sLoadFloat4(reinterpret_cast<const JPH::Float4*>(in + i)).SinCos(sine, cosine);
            cosine.StoreFloat4(reinterpret_cast<JPH::Float4*>(out + i));
        }
    }

    static float sin(float x) { return JPH::Sin(x); }
    static float cos(float x) { return JPH::Cos(x); }
    static float atan2(float y, float x) { return JPH::ATan2(y, x); }
};

} // namespace

int main(int argc, char** argv) {
#if defined(VS_JOLT_DET)
    vs::Session s("Jolt det", argc, argv);
    s.setNote("JPH_CROSS_PLATFORM_DETERMINISTIC");
#else
    vs::Session s("Jolt", argc, argv);
    s.setNote("default configuration");
#endif
    vs::runSuite<Jolt>(s);
    return s.finish();
}
