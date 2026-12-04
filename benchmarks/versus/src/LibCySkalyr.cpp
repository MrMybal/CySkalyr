// CySkalyr versus - LibCySkalyr.cpp
// CySkalyr three ways:
//   "CySkalyr"       the defaults: exact (same bits everywhere), batch kernel for transformPoints
//   "CySkalyr loop"  transformPoints as a loop over the inline one-element function
//   "CySkalyr fast"  the explicit fast choices: cyskalyr::fast (the C library) and the Fused kernels
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include "Suite.h"

#include "cyskalyr/CySkalyr.h"

namespace {

using namespace cyskalyr;

#if __has_include("cyskalyr/batch/ArrayMath.h")
#define CYSKALYR_VS_ARRAY_MATH 1
#else
#define CYSKALYR_VS_ARRAY_MATH 0
#endif

struct Common {
    using V3 = Vec3;
    using V4 = Vec4;
    using Q = Quat;
    using M = Mat4;
    using R = Mat3;
    using S = float;

    static V3 v3(vs::F3 v) { return {v.x, v.y, v.z}; }
    static V4 v4(vs::F4 v) { return {v.x, v.y, v.z, v.w}; }
    static Q q(vs::F4 v) { return {v.x, v.y, v.z, v.w}; }
    static M m(vs::M4 a) {
        return Mat4::fromColumns({a.m[0], a.m[1], a.m[2], a.m[3]}, {a.m[4], a.m[5], a.m[6], a.m[7]},
                                 {a.m[8], a.m[9], a.m[10], a.m[11]}, {a.m[12], a.m[13], a.m[14], a.m[15]});
    }
    static float s(float x) { return x; }

    static void putV3(const V3& v, float* p) {
        p[0] = v.x;
        p[1] = v.y;
        p[2] = v.z;
    }
    static void putV4(const V4& v, float* p) {
        p[0] = v.x;
        p[1] = v.y;
        p[2] = v.z;
        p[3] = v.w;
    }
    static void putQ(const Q& v, float* p) {
        p[0] = v.x;
        p[1] = v.y;
        p[2] = v.z;
        p[3] = v.w;
    }
    static void putM(const M& m, float* p) {
        putV4(m.c0, p);
        putV4(m.c1, p + 4);
        putV4(m.c2, p + 8);
        putV4(m.c3, p + 12);
    }
    static void putR(const R& m, float* p) {
        putV3(m.c0, p);
        putV3(m.c1, p + 3);
        putV3(m.c2, p + 6);
    }
};

/// CySkalyr's culling kernel: spheres in separate x / y / z / radius arrays (its batch layout),
/// one visibility bit per sphere.
inline void cullWithKernel(vs::Session& s, KernelArithmetic arithmetic) {
    const vs::Data& d = vs::data();
    Frustum frustum;
    for (int k = 0; k < 6; ++k) {
        const vs::F4& p = d.planes[k];
        frustum.planes[k] = Plane{Vec3{p.x, p.y, p.z}, p.w};
    }
    std::vector<f32> x, y, z, r;
    for (const vs::F4& sp : d.spheres) {
        x.push_back(sp.x);
        y.push_back(sp.y);
        z.push_back(sp.z);
        r.push_back(sp.w);
    }
    const ConstSphereSoa spheres{x.data(), y.data(), z.data(), r.data()};
    const std::size_t n = d.spheres.size();
    std::vector<u64> bits(visibilityWordCount(n));
    s.time("cull.spheres", [&] { (void)cullSpheres(frustum, spheres, bits.data(), n, arithmetic); });
    std::vector<float> out(n);
    for (std::size_t i = 0; i < n; ++i) {
        out[i] = isVisible(bits.data(), i) ? 1.0f : 0.0f;
    }
    s.result("cull.spheres", out);
}

struct Exact : Common {
    static float dot(const V3& a, const V3& b) { return cyskalyr::dot(a, b); }
    static V3 cross(const V3& a, const V3& b) { return cyskalyr::cross(a, b); }
    static V3 normalize(const V3& a) { return cyskalyr::normalize(a); }
    static Q qmul(const Q& a, const Q& b) { return a * b; }
    static V3 rotate(const Q& q, const V3& v) { return cyskalyr::rotate(q, v); }
    static Q slerp(const Q& a, const Q& b, float t) { return cyskalyr::slerp(a, b, t); }
    static R toMatrix(const Q& q) { return Mat3::fromQuat(q); }
    static M mmul(const M& a, const M& b) { return a * b; }
    static V4 mulVec4(const M& m, const V4& v) { return m * v; }
    static M inverse(const M& m) { return cyskalyr::inverse(m); }
    static V3 transformPoint(const M& m, const V3& p) { return cyskalyr::transformPoint(m, p); }
    static void transformPoints(const M& m, const V3* in, V3* out, std::size_t count) {
        cyskalyr::transformPoints(m, in, out, count, KernelArithmetic::Exact);
    }
    static void mmulArray(const M* a, const M* b, M* out, std::size_t count) {
        cyskalyr::multiply(a, b, out, count, KernelArithmetic::Exact);
    }
    static void cullSpheresBench(vs::Session& s) { cullWithKernel(s, KernelArithmetic::Exact); }
    // The array functions of batch/ArrayMath.h (0.11); before them, a loop over the one-element function.
#if CYSKALYR_VS_ARRAY_MATH
    static void arraySin(const float* in, float* out, std::size_t n) { cyskalyr::sin(in, out, n); }
    static void arrayCos(const float* in, float* out, std::size_t n) { cyskalyr::cos(in, out, n); }
    static void arrayExp(const float* in, float* out, std::size_t n) { cyskalyr::exp(in, out, n); }
    static void arrayLog(const float* in, float* out, std::size_t n) { cyskalyr::log(in, out, n); }
#else
    static void arraySin(const float* in, float* out, std::size_t n) {
        for (std::size_t i = 0; i < n; ++i) {
            out[i] = cyskalyr::sin(in[i]);
        }
    }
    static void arrayCos(const float* in, float* out, std::size_t n) {
        for (std::size_t i = 0; i < n; ++i) {
            out[i] = cyskalyr::cos(in[i]);
        }
    }
    static void arrayExp(const float* in, float* out, std::size_t n) {
        for (std::size_t i = 0; i < n; ++i) {
            out[i] = cyskalyr::exp(in[i]);
        }
    }
    static void arrayLog(const float* in, float* out, std::size_t n) {
        for (std::size_t i = 0; i < n; ++i) {
            out[i] = cyskalyr::log(in[i]);
        }
    }
#endif

    static float sin(float x) { return cyskalyr::sin(x); }
    static float cos(float x) { return cyskalyr::cos(x); }
    static float atan2(float y, float x) { return cyskalyr::atan2(y, x); }
    static float exp(float x) { return cyskalyr::exp(x); }
    static float log(float x) { return cyskalyr::log(x); }
    static float sqrt(float x) { return cyskalyr::sqrt(x); }
    static float pow(float b, float e) { return cyskalyr::pow(b, e); }
};

/// transformPoints and the matrix product as loops over the inline functions.
struct Loop : Common {
    static V3 transformPoint(const M& m, const V3& p) { return cyskalyr::transformPoint(m, p); }
    static M mmul(const M& a, const M& b) { return a * b; }
};

/// The explicit fast choices.
struct Fast : Common {
    static V3 normalize(const V3& a) { return cyskalyr::fast::normalize(a); }
    static Q qmul(const Q& a, const Q& b) { return cyskalyr::fast::multiply(a, b); }
    static V3 rotate(const Q& q, const V3& v) { return cyskalyr::fast::rotate(q, v); }
    static V4 mulVec4(const M& m, const V4& v) { return cyskalyr::fast::multiply(m, v); }
    static Q slerp(const Q& a, const Q& b, float t) { return cyskalyr::fast::slerp(a, b, t); }
    static M inverse(const M& m) { return cyskalyr::fast::inverse(m); }
    static V3 transformPoint(const M& m, const V3& p) { return cyskalyr::transformPoint(m, p); }
    static void transformPoints(const M& m, const V3* in, V3* out, std::size_t count) {
        cyskalyr::transformPoints(m, in, out, count, KernelArithmetic::Fused);
    }
    static M mmul(const M& a, const M& b) { return a * b; }
    static void mmulArray(const M* a, const M* b, M* out, std::size_t count) {
        cyskalyr::multiply(a, b, out, count, KernelArithmetic::Fused);
    }
    static void cullSpheresBench(vs::Session& s) { cullWithKernel(s, KernelArithmetic::Fused); }
#if CYSKALYR_VS_ARRAY_MATH
    static void arraySin(const float* in, float* out, std::size_t n) { cyskalyr::fast::sin(in, out, n); }
    static void arrayCos(const float* in, float* out, std::size_t n) { cyskalyr::fast::cos(in, out, n); }
    static void arrayExp(const float* in, float* out, std::size_t n) { cyskalyr::fast::exp(in, out, n); }
    static void arrayLog(const float* in, float* out, std::size_t n) { cyskalyr::fast::log(in, out, n); }
#else
    static void arraySin(const float* in, float* out, std::size_t n) {
        for (std::size_t i = 0; i < n; ++i) {
            out[i] = cyskalyr::fast::sin(in[i]);
        }
    }
    static void arrayCos(const float* in, float* out, std::size_t n) {
        for (std::size_t i = 0; i < n; ++i) {
            out[i] = cyskalyr::fast::cos(in[i]);
        }
    }
    static void arrayExp(const float* in, float* out, std::size_t n) {
        for (std::size_t i = 0; i < n; ++i) {
            out[i] = cyskalyr::fast::exp(in[i]);
        }
    }
    static void arrayLog(const float* in, float* out, std::size_t n) {
        for (std::size_t i = 0; i < n; ++i) {
            out[i] = cyskalyr::fast::log(in[i]);
        }
    }
#endif
    static float sin(float x) { return cyskalyr::fast::sin(x); }
    static float cos(float x) { return cyskalyr::fast::cos(x); }
    static float atan2(float y, float x) { return cyskalyr::fast::atan2(y, x); }
    static float exp(float x) { return cyskalyr::fast::exp(x); }
    static float log(float x) { return cyskalyr::fast::log(x); }
    static float pow(float b, float e) { return cyskalyr::fast::pow(b, e); }
};

} // namespace

int main(int argc, char** argv) {
    vs::Session s("CySkalyr", argc, argv);
    s.setNote("exact; batch kernel for transformPoints");
    vs::runSuite<Exact>(s);
    s.setLibrary("CySkalyr loop");
    s.setNote("inline transformPoint in a loop");
    vs::runSuite<Loop>(s);
    s.setLibrary("CySkalyr fast");
    s.setNote("cyskalyr::fast and KernelArithmetic::Fused");
    vs::runSuite<Fast>(s);
    return s.finish();
}
