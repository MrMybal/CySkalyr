// CySkalyr versus - LibRtm.cpp
// Realtime Math (rtm, used by the Animation Compression Library). Row vectors: matrix axes are
// the columns of the logical column-vector matrix. quat_mul(lhs, rhs) is lhs then rhs, i.e. the
// Hamilton product rhs * lhs.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include "Suite.h"

#include <rtm/matrix3x3f.h>
#include <rtm/matrix4x4f.h>
#include <rtm/quatf.h>
#include <rtm/scalarf.h>
#include <rtm/vector4f.h>

namespace {

using namespace rtm;

struct Rtm {
    using V3 = vector4f;
    using V4 = vector4f;
    using Q = quatf;
    using M = matrix4x4f;
    using R = matrix3x3f;
    using S = float;

    static V3 v3(vs::F3 v) { return vector_set(v.x, v.y, v.z, 0.0f); }
    static V4 v4(vs::F4 v) { return vector_set(v.x, v.y, v.z, v.w); }
    static Q q(vs::F4 v) { return quat_set(v.x, v.y, v.z, v.w); }
    static M m(vs::M4 a) {
        return matrix_set(vector_load(a.m), vector_load(a.m + 4), vector_load(a.m + 8), vector_load(a.m + 12));
    }
    static float s(float x) { return x; }

    static void putV3(const V3& v, float* p) {
        p[0] = vector_get_x(v);
        p[1] = vector_get_y(v);
        p[2] = vector_get_z(v);
    }
    static void putV4(const V4& v, float* p) { vector_store(v, p); }
    static void putQ(const Q& v, float* p) { quat_store(v, p); }
    static void putM(const M& m, float* p) {
        vector_store(m.x_axis, p);
        vector_store(m.y_axis, p + 4);
        vector_store(m.z_axis, p + 8);
        vector_store(m.w_axis, p + 12);
    }
    static void putR(const R& m, float* p) {
        putV3(m.x_axis, p);
        putV3(m.y_axis, p + 3);
        putV3(m.z_axis, p + 6);
    }

    static float dot(vector4f_arg0 a, vector4f_arg1 b) { return vector_dot3(a, b); }
    static V3 cross(vector4f_arg0 a, vector4f_arg1 b) { return vector_cross3(a, b); }
    static V3 normalize(vector4f_arg0 a) { return vector_normalize3(a); }
    static Q qmul(quatf_arg0 a, quatf_arg1 b) { return quat_mul(b, a); }
    static V3 rotate(quatf_arg0 q, vector4f_arg1 v) { return quat_mul_vector3(v, q); }
    static Q slerp(quatf_arg0 a, quatf_arg1 b, float t) { return quat_slerp(a, b, t); }
    static R toMatrix(quatf_arg0 q) { return matrix_from_quat(q); }
    static M mmul(matrix4x4f_arg0 a, matrix4x4f_arg1 b) { return matrix_mul(b, a); }
    static V4 mulVec4(matrix4x4f_arg0 m, vector4f_arg1 v) { return matrix_mul_vector(v, m); }
    static M inverse(matrix4x4f_arg0 m) { return matrix_inverse(m); }
    static V3 transformPoint(matrix4x4f_arg0 m, vector4f_arg1 p) { return matrix_mul_vector(vector_set_w(p, 1.0f), m); }

    using Pl = vector4f;
    using Sph = vector4f;
    static Pl pl(vs::F4 v) { return vector_set(v.x, v.y, v.z, v.w); }
    static Sph sph(vs::F4 v) { return vector_set(v.x, v.y, v.z, v.w); }
    static bool visible(const Pl* planes, vector4f_arg0 s) {
        const float minusRadius = -vector_get_w(s);
        bool in = true;
        for (int k = 0; k < 6; ++k) {
            in = in && float(vector_dot3(planes[k], s)) + vector_get_w(planes[k]) >= minusRadius;
        }
        return in;
    }

    template <typename F> static void array4(const float* in, float* out, std::size_t n, F f) {
        for (std::size_t i = 0; i < n; i += 4) {
            vector_store(f(vector_load(in + i)), out + i);
        }
    }
    static void arraySin(const float* in, float* out, std::size_t n) {
        array4(in, out, n, [](vector4f_arg0 v) { return vector_sin(v); });
    }
    static void arrayCos(const float* in, float* out, std::size_t n) {
        array4(in, out, n, [](vector4f_arg0 v) { return vector_cos(v); });
    }
    static void arrayExp(const float* in, float* out, std::size_t n) {
        array4(in, out, n, [](vector4f_arg0 v) { return vector_exp(v); });
    }
    static void arrayLog(const float* in, float* out, std::size_t n) {
        array4(in, out, n, [](vector4f_arg0 v) { return vector_log(v); });
    }

    static float sin(float x) { return scalar_sin(x); }
    static float cos(float x) { return scalar_cos(x); }
    static float atan2(float y, float x) { return scalar_atan2(y, x); }
    static float exp(float x) { return scalar_exp(x); }
    static float log(float x) { return scalar_log(x); }
    static float sqrt(float x) { return scalar_sqrt(x); }
};

} // namespace

int main(int argc, char** argv) {
    vs::Session s("rtm", argc, argv);
    s.setNote("vector4f / quatf / matrix4x4f");
    vs::runSuite<Rtm>(s);
    return s.finish();
}
