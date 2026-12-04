// CySkalyr versus - LibDirectXMath.cpp
// DirectXMath: row vectors (v * M), so a DirectXMath matrix is the transpose of the logical
// column-vector matrix; its memory is the same as our column-major layout. XMQuaternionMultiply
// (Q1, Q2) is the rotation Q1 then Q2, i.e. the Hamilton product Q2 * Q1.
// Scalar section: XMScalarSin / XMScalarCos only (the other functions exist only on XMVECTOR).
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include "Suite.h"

#include <DirectXMath.h>

namespace {

using namespace DirectX;

struct Dxm {
    using V3 = XMVECTOR;
    using V4 = XMVECTOR;
    using Q = XMVECTOR;
    using M = XMMATRIX;
    using R = XMMATRIX;
    using S = float;

    static V3 v3(vs::F3 v) { return XMVectorSet(v.x, v.y, v.z, 0.0f); }
    static V4 v4(vs::F4 v) { return XMVectorSet(v.x, v.y, v.z, v.w); }
    static Q q(vs::F4 v) { return XMVectorSet(v.x, v.y, v.z, v.w); }
    static M m(vs::M4 a) { return XMLoadFloat4x4(reinterpret_cast<const XMFLOAT4X4*>(a.m)); }
    static float s(float x) { return x; }

    static void putV3(const V3& v, float* p) {
        XMFLOAT3 f;
        XMStoreFloat3(&f, v);
        p[0] = f.x;
        p[1] = f.y;
        p[2] = f.z;
    }
    static void putV4(const V4& v, float* p) { XMStoreFloat4(reinterpret_cast<XMFLOAT4*>(p), v); }
    static void putQ(const Q& v, float* p) { XMStoreFloat4(reinterpret_cast<XMFLOAT4*>(p), v); }
    static void putM(const M& m, float* p) { XMStoreFloat4x4(reinterpret_cast<XMFLOAT4X4*>(p), m); }
    static void putR(const R& m, float* p) {
        for (int c = 0; c < 3; ++c) {
            putV3(m.r[c], p + c * 3);
        }
    }

    static float dot(FXMVECTOR a, FXMVECTOR b) { return XMVectorGetX(XMVector3Dot(a, b)); }
    static V3 cross(FXMVECTOR a, FXMVECTOR b) { return XMVector3Cross(a, b); }
    static V3 normalize(FXMVECTOR a) { return XMVector3Normalize(a); }
    static Q qmul(FXMVECTOR a, FXMVECTOR b) { return XMQuaternionMultiply(b, a); }
    static V3 rotate(FXMVECTOR q, FXMVECTOR v) { return XMVector3Rotate(v, q); }
    static Q slerp(FXMVECTOR a, FXMVECTOR b, float t) { return XMQuaternionSlerp(a, b, t); }
    static R toMatrix(FXMVECTOR q) { return XMMatrixRotationQuaternion(q); }
    static M mmul(FXMMATRIX a, CXMMATRIX b) { return XMMatrixMultiply(b, a); }
    static V4 mulVec4(FXMMATRIX m, FXMVECTOR v) { return XMVector4Transform(v, m); }
    static M inverse(FXMMATRIX m) { return XMMatrixInverse(nullptr, m); }
    static V3 transformPoint(FXMMATRIX m, FXMVECTOR p) { return XMVector3Transform(p, m); }

    using Pl = XMVECTOR;
    using Sph = XMVECTOR;
    static Pl pl(vs::F4 v) { return XMVectorSet(v.x, v.y, v.z, v.w); }
    static Sph sph(vs::F4 v) { return XMVectorSet(v.x, v.y, v.z, v.w); }
    static bool visible(const Pl* planes, FXMVECTOR s) {
        const XMVECTOR minusRadius = XMVectorNegate(XMVectorSplatW(s));
        bool in = true;
        for (int k = 0; k < 6; ++k) {
            in = in && XMVector4GreaterOrEqual(XMPlaneDotCoord(planes[k], s), minusRadius);
        }
        return in;
    }

    template <typename F> static void array4(const float* in, float* out, std::size_t n, F f) {
        for (std::size_t i = 0; i < n; i += 4) {
            XMStoreFloat4(reinterpret_cast<XMFLOAT4*>(out + i),
                          f(XMLoadFloat4(reinterpret_cast<const XMFLOAT4*>(in + i))));
        }
    }
    static void arraySin(const float* in, float* out, std::size_t n) {
        array4(in, out, n, [](FXMVECTOR v) { return XMVectorSin(v); });
    }
    static void arrayCos(const float* in, float* out, std::size_t n) {
        array4(in, out, n, [](FXMVECTOR v) { return XMVectorCos(v); });
    }
    static void arrayExp(const float* in, float* out, std::size_t n) {
        array4(in, out, n, [](FXMVECTOR v) { return XMVectorExpE(v); });
    }
    static void arrayLog(const float* in, float* out, std::size_t n) {
        array4(in, out, n, [](FXMVECTOR v) { return XMVectorLogE(v); });
    }

    static float sin(float x) { return XMScalarSin(x); }
    static float cos(float x) { return XMScalarCos(x); }
};

} // namespace

int main(int argc, char** argv) {
    vs::Session s("DirectXMath", argc, argv);
    s.setNote("XMVECTOR / XMMATRIX");
    vs::runSuite<Dxm>(s);
    return s.finish();
}
