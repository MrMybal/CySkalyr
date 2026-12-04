// CySkalyr versus - LibEigen.cpp
// Eigen 3.4 fixed-size types (Vector3f, Vector4f, Quaternionf, Matrix4f, Matrix3f). Eigen's scalar
// functions are those of the C library: no scalar section.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include "Suite.h"

#include <Eigen/Dense>
#include <Eigen/Geometry>

namespace {

struct Eig {
    using V3 = Eigen::Vector3f;
    using V4 = Eigen::Vector4f;
    using Q = Eigen::Quaternionf;
    using M = Eigen::Matrix4f;
    using R = Eigen::Matrix3f;

    static V3 v3(vs::F3 v) { return V3(v.x, v.y, v.z); }
    static V4 v4(vs::F4 v) { return V4(v.x, v.y, v.z, v.w); }
    static Q q(vs::F4 v) { return Q(v.w, v.x, v.y, v.z); }
    static M m(vs::M4 a) { return Eigen::Map<const M>(a.m); } // column-major: as is

    static void putV3(const V3& v, float* p) {
        p[0] = v.x();
        p[1] = v.y();
        p[2] = v.z();
    }
    static void putV4(const V4& v, float* p) { Eigen::Map<V4>{p} = v; }
    static void putQ(const Q& v, float* p) {
        p[0] = v.x();
        p[1] = v.y();
        p[2] = v.z();
        p[3] = v.w();
    }
    static void putM(const M& m, float* p) { Eigen::Map<M>{p} = m; }
    static void putR(const R& m, float* p) { Eigen::Map<R>{p} = m; }

    static float dot(const V3& a, const V3& b) { return a.dot(b); }
    static V3 cross(const V3& a, const V3& b) { return a.cross(b); }
    static V3 normalize(const V3& a) { return a.normalized(); }
    static Q qmul(const Q& a, const Q& b) { return a * b; }
    static V3 rotate(const Q& q, const V3& v) { return q * v; }
    static Q slerp(const Q& a, const Q& b, float t) { return a.slerp(t, b); }
    static R toMatrix(const Q& q) { return q.toRotationMatrix(); }
    static M mmul(const M& a, const M& b) { return a * b; }
    static V4 mulVec4(const M& m, const V4& v) { return m * v; }
    static M inverse(const M& m) { return m.inverse(); }
    static V3 transformPoint(const M& m, const V3& p) { return (m * p.homogeneous()).head<3>(); }

    using Pl = Eigen::Vector4f;
    using Sph = Eigen::Vector4f;
    static Pl pl(vs::F4 v) { return Pl(v.x, v.y, v.z, v.w); }
    static Sph sph(vs::F4 v) { return Sph(v.x, v.y, v.z, v.w); }
    static bool visible(const Pl* planes, const Sph& s) {
        bool in = true;
        for (int k = 0; k < 6; ++k) {
            in = in && planes[k].head<3>().dot(s.head<3>()) + planes[k].w() >= -s.w();
        }
        return in;
    }

    // Eigen's vectorised array functions (SSE / AVX / AVX-512 packets).
    using Arr = Eigen::Array<float, Eigen::Dynamic, 1>;
    static void arraySin(const float* in, float* out, std::size_t n) {
        Eigen::Map<Arr>(out, static_cast<Eigen::Index>(n)) = Eigen::Map<const Arr>(in, static_cast<Eigen::Index>(n)).sin();
    }
    static void arrayCos(const float* in, float* out, std::size_t n) {
        Eigen::Map<Arr>(out, static_cast<Eigen::Index>(n)) = Eigen::Map<const Arr>(in, static_cast<Eigen::Index>(n)).cos();
    }
    static void arrayExp(const float* in, float* out, std::size_t n) {
        Eigen::Map<Arr>(out, static_cast<Eigen::Index>(n)) = Eigen::Map<const Arr>(in, static_cast<Eigen::Index>(n)).exp();
    }
    static void arrayLog(const float* in, float* out, std::size_t n) {
        Eigen::Map<Arr>(out, static_cast<Eigen::Index>(n)) = Eigen::Map<const Arr>(in, static_cast<Eigen::Index>(n)).log();
    }
};

} // namespace

int main(int argc, char** argv) {
    vs::Session s("Eigen", argc, argv);
    s.setNote("fixed-size types");
    vs::runSuite<Eig>(s);
    return s.finish();
}
