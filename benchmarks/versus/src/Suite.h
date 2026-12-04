// CySkalyr versus - Suite.h
// The same loops for every library. An adaptor is a struct of static functions; an operation the
// library does not offer is simply left out of the adaptor and skipped here.
//
//   Types:   V3, V4, Q (quaternion), M (4x4 matrix), R (rotation matrix: 3x3 or 4x4), S (scalar)
//   Inputs:  v3(F3) v4(F4) q(F4) m(M4) s(float)
//   Outputs: putV3 putV4 putQ putM putR (9 floats, 3x3 column-major) putS
//   Ops:     dot cross normalize | qmul rotate slerp toMatrix | mmul mulVec4 inverse transformPoint
//            transformPoints(M, const V3*, V3*, count) for a library with a batch function
//            sin cos atan2 exp log sqrt pow
//   SIMD workloads (optional):
//            mmulArray(const M*, const M*, M*, count)        a library's batch matrix product
//            Pl, Sph, pl(F4), sph(F4), visible(const Pl[6], Sph)   frustum test of one sphere
//            cullSpheresBench(Session&)                       a library's own culling kernel
//            arraySin / arrayCos / arrayExp / arrayLog(const float*, float*, count)
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#pragma once

#include "Harness.h"

#include <type_traits>

namespace vs {

template <typename L, typename T> void putScalar(const T& value, float* dst) {
    if constexpr (std::is_same_v<T, float>) {
        dst[0] = value;
    } else {
        L::putS(value, dst);
    }
}

template <typename L> void runVectorSuite(Session& s) {
    const Data& d = data();
    const std::size_t n = kCount;

    if constexpr (requires(typename L::V3 a) { L::dot(a, a); }) {
        if (s.enabled("vec3.dot")) {
            const auto a = convert<typename L::V3>(d.va, L::v3);
            const auto b = convert<typename L::V3>(d.vb, L::v3);
            using Out = decltype(L::dot(a[0], b[0]));
            std::vector<Out> o(n);
            s.time("vec3.dot", [&] {
                for (std::size_t i = 0; i < n; ++i) {
                    o[i] = L::dot(a[i], b[i]);
                }
            });
            s.result("vec3.dot", flatten(o, 1, [](const Out& v, float* p) { putScalar<L>(v, p); }));
        }
    }
    if constexpr (requires(typename L::V3 a) { L::cross(a, a); }) {
        if (s.enabled("vec3.cross")) {
            const auto a = convert<typename L::V3>(d.va, L::v3);
            const auto b = convert<typename L::V3>(d.vb, L::v3);
            std::vector<typename L::V3> o(n);
            s.time("vec3.cross", [&] {
                for (std::size_t i = 0; i < n; ++i) {
                    o[i] = L::cross(a[i], b[i]);
                }
            });
            s.result("vec3.cross", flatten(o, 3, L::putV3));
        }
    }
    if constexpr (requires(typename L::V3 a) { L::normalize(a); }) {
        if (s.enabled("vec3.normalize")) {
            const auto a = convert<typename L::V3>(d.va, L::v3);
            std::vector<typename L::V3> o(n);
            s.time("vec3.normalize", [&] {
                for (std::size_t i = 0; i < n; ++i) {
                    o[i] = L::normalize(a[i]);
                }
            });
            s.result("vec3.normalize", flatten(o, 3, L::putV3));
        }
    }
    if constexpr (requires(typename L::Q a) { L::qmul(a, a); }) {
        if (s.enabled("quat.mul")) {
            const auto a = convert<typename L::Q>(d.qa, L::q);
            const auto b = convert<typename L::Q>(d.qb, L::q);
            std::vector<typename L::Q> o(n);
            s.time("quat.mul", [&] {
                for (std::size_t i = 0; i < n; ++i) {
                    o[i] = L::qmul(a[i], b[i]);
                }
            });
            s.result("quat.mul", flatten(o, 4, L::putQ));
        }
    }
    if constexpr (requires(typename L::Q q, typename L::V3 v) { L::rotate(q, v); }) {
        if (s.enabled("quat.rotate")) {
            const auto q = convert<typename L::Q>(d.qa, L::q);
            const auto v = convert<typename L::V3>(d.va, L::v3);
            std::vector<typename L::V3> o(n);
            s.time("quat.rotate", [&] {
                for (std::size_t i = 0; i < n; ++i) {
                    o[i] = L::rotate(q[i], v[i]);
                }
            });
            s.result("quat.rotate", flatten(o, 3, L::putV3));
        }
    }
    if constexpr (requires(typename L::Q a) { L::slerp(a, a, 0.5f); }) {
        if (s.enabled("quat.slerp")) {
            const auto a = convert<typename L::Q>(d.qa, L::q);
            const auto b = convert<typename L::Q>(d.qb, L::q);
            const std::vector<float>& t = d.t;
            std::vector<typename L::Q> o(n);
            s.time("quat.slerp", [&] {
                for (std::size_t i = 0; i < n; ++i) {
                    o[i] = L::slerp(a[i], b[i], t[i]);
                }
            });
            s.result("quat.slerp", flatten(o, 4, L::putQ));
        }
    }
    if constexpr (requires(typename L::Q a) { L::toMatrix(a); }) {
        if (s.enabled("quat.toMatrix")) {
            const auto a = convert<typename L::Q>(d.qa, L::q);
            std::vector<typename L::R> o(n);
            s.time("quat.toMatrix", [&] {
                for (std::size_t i = 0; i < n; ++i) {
                    o[i] = L::toMatrix(a[i]);
                }
            });
            s.result("quat.toMatrix", flatten(o, 9, L::putR));
        }
    }
    if constexpr (requires(typename L::M a) { L::mmul(a, a); }) {
        if (s.enabled("mat4.mul")) {
            const auto a = convert<typename L::M>(d.ma, L::m);
            const auto b = convert<typename L::M>(d.mb, L::m);
            std::vector<typename L::M> o(n);
            if constexpr (requires(const typename L::M* in, typename L::M* out) {
                              L::mmulArray(in, in, out, std::size_t{});
                          }) {
                s.time("mat4.mul", [&] { L::mmulArray(a.data(), b.data(), o.data(), n); });
            } else {
                s.time("mat4.mul", [&] {
                    for (std::size_t i = 0; i < n; ++i) {
                        o[i] = L::mmul(a[i], b[i]);
                    }
                });
            }
            s.result("mat4.mul", flatten(o, 16, L::putM));
        }
    }
    if constexpr (requires(typename L::M m, typename L::V4 v) { L::mulVec4(m, v); }) {
        if (s.enabled("mat4.mulVec4")) {
            const auto m = convert<typename L::M>(d.ma, L::m);
            const auto v = convert<typename L::V4>(d.v4, L::v4);
            std::vector<typename L::V4> o(n);
            s.time("mat4.mulVec4", [&] {
                for (std::size_t i = 0; i < n; ++i) {
                    o[i] = L::mulVec4(m[i], v[i]);
                }
            });
            s.result("mat4.mulVec4", flatten(o, 4, L::putV4));
        }
    }
    if constexpr (requires(typename L::M a) { L::inverse(a); }) {
        if (s.enabled("mat4.inverse")) {
            const auto a = convert<typename L::M>(d.ma, L::m);
            std::vector<typename L::M> o(n);
            s.time("mat4.inverse", [&] {
                for (std::size_t i = 0; i < n; ++i) {
                    o[i] = L::inverse(a[i]);
                }
            });
            s.result("mat4.inverse", flatten(o, 16, L::putM));
        }
    }
    // One matrix, many points (the usual case: a mesh, a particle system).
    if constexpr (requires(typename L::M m, typename L::V3 v) { L::transformPoint(m, v); }) {
        if (s.enabled("mat4.transformPoints")) {
            const typename L::M m = L::m(d.one);
            const auto p = convert<typename L::V3>(d.va, L::v3);
            std::vector<typename L::V3> o(n);
            if constexpr (requires(const typename L::M& mm, const typename L::V3* in, typename L::V3* out) {
                              L::transformPoints(mm, in, out, std::size_t{});
                          }) {
                s.time("mat4.transformPoints", [&] { L::transformPoints(m, p.data(), o.data(), n); });
            } else {
                s.time("mat4.transformPoints", [&] {
                    for (std::size_t i = 0; i < n; ++i) {
                        o[i] = L::transformPoint(m, p[i]);
                    }
                });
            }
            s.result("mat4.transformPoints", flatten(o, 3, L::putV3));
        }
    }
}

/// The SIMD workloads: frustum culling, functions over whole arrays, all threads.
template <typename L> void runSimdSuite(Session& s) {
    const Data& d = data();
    const std::size_t n = kCount;

    // Frustum culling of spheres.
    if constexpr (requires(Session& session) { L::cullSpheresBench(session); }) {
        if (s.enabled("cull.spheres")) {
            L::cullSpheresBench(s);
        }
    } else if constexpr (requires(const typename L::Pl* p, const typename L::Sph& sp) { L::visible(p, sp); }) {
        if (s.enabled("cull.spheres")) {
            typename L::Pl planes[6];
            for (int k = 0; k < 6; ++k) {
                planes[k] = L::pl(d.planes[k]);
            }
            const auto spheres = convert<typename L::Sph>(d.spheres, L::sph);
            std::vector<unsigned char> o(n);
            s.time("cull.spheres", [&] {
                for (std::size_t i = 0; i < n; ++i) {
                    o[i] = L::visible(planes, spheres[i]) ? 1 : 0;
                }
            });
            s.result("cull.spheres", flatten(o, 1, [](unsigned char v, float* p) { p[0] = v ? 1.0f : 0.0f; }));
        }
    }

    // Elementary functions over whole arrays, through the library's SIMD functions.
    const auto arrayBench = [&](const char* name, const std::vector<float>& in, auto fn) {
        if (!s.enabled(name)) {
            return;
        }
        std::vector<float> o(n);
        s.time(name, [&] { fn(in.data(), o.data(), n); });
        s.result(name, o);
    };
    if constexpr (requires(const float* i, float* o) { L::arraySin(i, o, std::size_t{}); }) {
        arrayBench("array.sin", d.angle, [](const float* i, float* o, std::size_t c) { L::arraySin(i, o, c); });
    }
    if constexpr (requires(const float* i, float* o) { L::arrayCos(i, o, std::size_t{}); }) {
        arrayBench("array.cos", d.angle, [](const float* i, float* o, std::size_t c) { L::arrayCos(i, o, c); });
    }
    if constexpr (requires(const float* i, float* o) { L::arrayExp(i, o, std::size_t{}); }) {
        arrayBench("array.exp", d.ex, [](const float* i, float* o, std::size_t c) { L::arrayExp(i, o, c); });
    }
    if constexpr (requires(const float* i, float* o) { L::arrayLog(i, o, std::size_t{}); }) {
        arrayBench("array.log", d.lx, [](const float* i, float* o, std::size_t c) { L::arrayLog(i, o, c); });
    }

    // One matrix, 2^20 points, every hardware thread (the points stay in the L3 cache).
    if constexpr (requires(typename L::M m, typename L::V3 v) { L::transformPoint(m, v); }) {
        if (s.enabled("mt.transformPoints")) {
            const typename L::M m = L::m(d.one);
            std::vector<typename L::V3> p(kMtCount);
            for (std::size_t i = 0; i < kMtCount; ++i) {
                p[i] = L::v3(d.va[i % kCount]);
            }
            std::vector<typename L::V3> o(kMtCount);
            ThreadPool pool;
            auto chunk = [&](std::size_t begin, std::size_t end) {
                if constexpr (requires(const typename L::M& mm, const typename L::V3* in, typename L::V3* out) {
                                  L::transformPoints(mm, in, out, std::size_t{});
                              }) {
                    L::transformPoints(m, p.data() + begin, o.data() + begin, end - begin);
                } else {
                    for (std::size_t i = begin; i < end; ++i) {
                        o[i] = L::transformPoint(m, p[i]);
                    }
                }
            };
            s.time("mt.transformPoints", [&] { pool.parallelFor(kMtCount, chunk); }, kMtCount);
            s.result("mt.transformPoints", flatten(o, 3, L::putV3));
        }
    }
}

template <typename L, typename F>
void unaryScalar(Session& s, const char* name, const std::vector<float>& input, F&& fn) {
    if (!s.enabled(name)) {
        return;
    }
    using S = typename L::S;
    const auto x = convert<S>(input, L::s);
    std::vector<S> o(kCount);
    s.time(name, [&] {
        for (std::size_t i = 0; i < kCount; ++i) {
            o[i] = fn(x[i]);
        }
    });
    s.result(name, flatten(o, 1, [](const S& v, float* p) { putScalar<L>(v, p); }));
}

template <typename L, typename F>
void binaryScalar(Session& s, const char* name, const std::vector<float>& first, const std::vector<float>& second,
                  F&& fn) {
    if (!s.enabled(name)) {
        return;
    }
    using S = typename L::S;
    const auto x = convert<S>(first, L::s);
    const auto y = convert<S>(second, L::s);
    std::vector<S> o(kCount);
    s.time(name, [&] {
        for (std::size_t i = 0; i < kCount; ++i) {
            o[i] = fn(x[i], y[i]);
        }
    });
    s.result(name, flatten(o, 1, [](const S& v, float* p) { putScalar<L>(v, p); }));
}

template <typename L> void runScalarSuite(Session& s) {
    const Data& d = data();
    using S = typename L::S;
    if constexpr (requires(S x) { L::sin(x); }) {
        unaryScalar<L>(s, "sin", d.angle, [](const S& x) { return L::sin(x); });
    }
    if constexpr (requires(S x) { L::cos(x); }) {
        unaryScalar<L>(s, "cos", d.angle, [](const S& x) { return L::cos(x); });
    }
    if constexpr (requires(S x) { L::atan2(x, x); }) {
        binaryScalar<L>(s, "atan2", d.ay, d.ax, [](const S& y, const S& x) { return L::atan2(y, x); });
    }
    if constexpr (requires(S x) { L::exp(x); }) {
        unaryScalar<L>(s, "exp", d.ex, [](const S& x) { return L::exp(x); });
    }
    if constexpr (requires(S x) { L::log(x); }) {
        unaryScalar<L>(s, "log", d.lx, [](const S& x) { return L::log(x); });
    }
    if constexpr (requires(S x) { L::sqrt(x); }) {
        unaryScalar<L>(s, "sqrt", d.sx, [](const S& x) { return L::sqrt(x); });
    }
    if constexpr (requires(S x) { L::pow(x, x); }) {
        binaryScalar<L>(s, "pow", d.pb, d.pe, [](const S& b, const S& e) { return L::pow(b, e); });
    }
}

template <typename L> void runSuite(Session& s) {
    runVectorSuite<L>(s);
    runSimdSuite<L>(s);
    if constexpr (requires { typename L::S; }) {
        runScalarSuite<L>(s);
    }
}

} // namespace vs
