// CySkalyr versus - LibGlm.cpp
// GLM, in its default configuration (portable C++), or with VS_GLM_SIMD=1 with its SIMD code
// paths (GLM_FORCE_INTRINSICS + GLM_FORCE_DEFAULT_ALIGNED_GENTYPES: aligned vec4 / mat4 / quat).
// GLM's scalar functions are those of the C library: no scalar section.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include "Suite.h"

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>
#include <glm/gtc/type_ptr.hpp>

namespace {

struct Glm {
    using V3 = glm::vec3;
    using V4 = glm::vec4;
    using Q = glm::quat;
    using M = glm::mat4;
    using R = glm::mat3;

    static V3 v3(vs::F3 v) { return {v.x, v.y, v.z}; }
    static V4 v4(vs::F4 v) { return {v.x, v.y, v.z, v.w}; }
    static Q q(vs::F4 v) { return glm::quat::wxyz(v.w, v.x, v.y, v.z); }
    static M m(vs::M4 a) { return glm::make_mat4(a.m); } // column-major, column vectors: as is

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
        for (int c = 0; c < 4; ++c) {
            putV4(m[c], p + c * 4);
        }
    }
    static void putR(const R& m, float* p) {
        for (int c = 0; c < 3; ++c) {
            putV3(m[c], p + c * 3);
        }
    }

    static float dot(const V3& a, const V3& b) { return glm::dot(a, b); }
    static V3 cross(const V3& a, const V3& b) { return glm::cross(a, b); }
    static V3 normalize(const V3& a) { return glm::normalize(a); }
    static Q qmul(const Q& a, const Q& b) { return a * b; }
    static V3 rotate(const Q& q, const V3& v) { return q * v; }
    static Q slerp(const Q& a, const Q& b, float t) { return glm::slerp(a, b, t); }
    static R toMatrix(const Q& q) { return glm::mat3_cast(q); }
    static M mmul(const M& a, const M& b) { return a * b; }
    static V4 mulVec4(const M& m, const V4& v) { return m * v; }
    static M inverse(const M& m) { return glm::inverse(m); }
    static V3 transformPoint(const M& m, const V3& p) { return V3(m * V4(p, 1.0f)); }

    using Pl = glm::vec4;
    using Sph = glm::vec4;
    static Pl pl(vs::F4 v) { return {v.x, v.y, v.z, v.w}; }
    static Sph sph(vs::F4 v) { return {v.x, v.y, v.z, v.w}; }
    static bool visible(const Pl* planes, const Sph& s) {
        bool in = true;
        for (int k = 0; k < 6; ++k) {
            in = in && glm::dot(V3(planes[k]), V3(s)) + planes[k].w >= -s.w;
        }
        return in;
    }
};

} // namespace

int main(int argc, char** argv) {
#if defined(VS_GLM_SIMD)
    vs::Session s("GLM simd", argc, argv);
    s.setNote("GLM_FORCE_INTRINSICS + GLM_FORCE_DEFAULT_ALIGNED_GENTYPES");
#else
    vs::Session s("GLM", argc, argv);
    s.setNote("default configuration");
#endif
    vs::runSuite<Glm>(s);
    return s.finish();
}
