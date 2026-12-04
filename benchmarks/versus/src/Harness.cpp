// CySkalyr versus - Harness.cpp
// Inputs, double-precision references, error measurement, timing and output of the comparison
// benchmark. Compiled with strict floating-point options (no contraction) so that the inputs
// have the same bits in every executable and every build.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include "Harness.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <condition_variable>
#include <cstdio>
#include <limits>
#include <mutex>
#include <thread>

namespace vs {
namespace {

// ---------------------------------------------------------------------------------------------------
// Inputs
// ---------------------------------------------------------------------------------------------------

struct SplitMix {
    std::uint64_t state;
    std::uint64_t next() {
        std::uint64_t z = (state += 0x9E3779B97F4A7C15ull);
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
        return z ^ (z >> 31);
    }
    /// [0, 1) with 53 bits, exact.
    double unit() { return static_cast<double>(next() >> 11) * (1.0 / 9007199254740992.0); }
    double range(double lo, double hi) { return lo + (hi - lo) * unit(); }
};

struct DQuat {
    double x, y, z, w;
};

DQuat randomQuat(SplitMix& rng) {
    for (;;) {
        const double x = rng.range(-1.0, 1.0);
        const double y = rng.range(-1.0, 1.0);
        const double z = rng.range(-1.0, 1.0);
        const double w = rng.range(-1.0, 1.0);
        const double n2 = x * x + y * y + z * z + w * w;
        if (n2 > 0.01 && n2 <= 1.0) {
            const double inv = 1.0 / std::sqrt(n2); // sqrt is correctly rounded: same bits everywhere
            return {x * inv, y * inv, z * inv, w * inv};
        }
    }
}

F4 toF4(const DQuat& q) {
    return {static_cast<float>(q.x), static_cast<float>(q.y), static_cast<float>(q.z), static_cast<float>(q.w)};
}

/// translation * rotation * scale, computed in double, stored in float.
M4 randomTrs(SplitMix& rng) {
    const DQuat q = randomQuat(rng);
    const double sx = rng.range(0.5, 2.0);
    const double sy = rng.range(0.5, 2.0);
    const double sz = rng.range(0.5, 2.0);
    const double tx = rng.range(-100.0, 100.0);
    const double ty = rng.range(-100.0, 100.0);
    const double tz = rng.range(-100.0, 100.0);
    const double r[9] = {// column-major 3x3
                         1.0 - 2.0 * (q.y * q.y + q.z * q.z), 2.0 * (q.x * q.y + q.w * q.z),
                         2.0 * (q.x * q.z - q.w * q.y),       2.0 * (q.x * q.y - q.w * q.z),
                         1.0 - 2.0 * (q.x * q.x + q.z * q.z), 2.0 * (q.y * q.z + q.w * q.x),
                         2.0 * (q.x * q.z + q.w * q.y),       2.0 * (q.y * q.z - q.w * q.x),
                         1.0 - 2.0 * (q.x * q.x + q.y * q.y)};
    const double s[3] = {sx, sy, sz};
    M4 m{};
    for (int c = 0; c < 3; ++c) {
        for (int row = 0; row < 3; ++row) {
            m.m[c * 4 + row] = static_cast<float>(r[c * 3 + row] * s[c]);
        }
        m.m[c * 4 + 3] = 0.0f;
    }
    m.m[12] = static_cast<float>(tx);
    m.m[13] = static_cast<float>(ty);
    m.m[14] = static_cast<float>(tz);
    m.m[15] = 1.0f;
    return m;
}

Data makeData() {
    SplitMix rng{20261203};
    Data d;
    const auto f = [&](double lo, double hi) { return static_cast<float>(rng.range(lo, hi)); };
    for (std::size_t i = 0; i < kCount; ++i) {
        d.va.push_back({f(-100, 100), f(-100, 100), f(-100, 100)});
        d.vb.push_back({f(-100, 100), f(-100, 100), f(-100, 100)});
        const DQuat a = randomQuat(rng);
        DQuat b = randomQuat(rng);
        if (a.x * b.x + a.y * b.y + a.z * b.z + a.w * b.w < 0.0) {
            b = {-b.x, -b.y, -b.z, -b.w};
        }
        d.qa.push_back(toF4(a));
        d.qb.push_back(toF4(b));
        d.t.push_back(f(0, 1));
        d.ma.push_back(randomTrs(rng));
        d.mb.push_back(randomTrs(rng));
        d.v4.push_back({f(-100, 100), f(-100, 100), f(-100, 100), f(-100, 100)});
        d.angle.push_back(f(-10, 10));
        d.ay.push_back(f(-100, 100));
        d.ax.push_back(f(-100, 100));
        d.ex.push_back(f(-10, 10));
        // log-uniform over [1e-3, 1e3) without a transcendental function: mantissa * 10^k.
        static const double kPow10[6] = {1e-3, 1e-2, 1e-1, 1.0, 1e1, 1e2};
        const std::size_t k = static_cast<std::size_t>(rng.next() % 6);
        d.lx.push_back(static_cast<float>(rng.range(1.0, 10.0) * kPow10[k]));
        d.sx.push_back(f(0, 10000));
        d.pb.push_back(f(0.01, 10));
        d.pe.push_back(f(-3, 3));
    }
    d.one = randomTrs(rng);
    // A pyramid opening along +X from (-50, 0, 0), 90 degrees wide, cut at x = -40 and x = 90.
    const double h = std::sqrt(0.5);
    const double normals[6][3] = {{h, h, 0}, {h, -h, 0}, {h, 0, h}, {h, 0, -h}, {1, 0, 0}, {-1, 0, 0}};
    for (int k = 0; k < 4; ++k) {
        const double offset = 50.0 * normals[k][0]; // -dot(n, apex), apex = (-50, 0, 0)
        d.planes[k] = {static_cast<float>(normals[k][0]), static_cast<float>(normals[k][1]),
                       static_cast<float>(normals[k][2]), static_cast<float>(offset)};
    }
    d.planes[4] = {1.0f, 0.0f, 0.0f, 40.0f};
    d.planes[5] = {-1.0f, 0.0f, 0.0f, 90.0f};
    for (std::size_t i = 0; i < kCount; ++i) {
        d.spheres.push_back({f(-100, 100), f(-100, 100), f(-100, 100), f(0.5, 10)});
    }
    return d;
}

// ---------------------------------------------------------------------------------------------------
// References (double) and error of one element
// ---------------------------------------------------------------------------------------------------

struct D3 {
    double x, y, z;
};
D3 d3(const F3& v) { return {v.x, v.y, v.z}; }
double dot(const D3& a, const D3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
D3 cross(const D3& a, const D3& b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
double len(const D3& a) { return std::sqrt(dot(a, a)); }

DQuat dq(const F4& q) { return {q.x, q.y, q.z, q.w}; }
DQuat mul(const DQuat& a, const DQuat& b) { // Hamilton product: b applied first, then a
    return {a.w * b.x + a.x * b.w + a.y * b.z - a.z * b.y, a.w * b.y - a.x * b.z + a.y * b.w + a.z * b.x,
            a.w * b.z + a.x * b.y - a.y * b.x + a.z * b.w, a.w * b.w - a.x * b.x - a.y * b.y - a.z * b.z};
}
D3 rotate(const DQuat& q, const D3& v) {
    const D3 u{q.x, q.y, q.z};
    const D3 t0 = cross(u, v);
    const D3 t{2.0 * t0.x, 2.0 * t0.y, 2.0 * t0.z};
    const D3 c = cross(u, t);
    return {v.x + q.w * t.x + c.x, v.y + q.w * t.y + c.y, v.z + q.w * t.z + c.z};
}
DQuat slerp(const DQuat& a, const DQuat& b, double t) {
    const double cosTheta = a.x * b.x + a.y * b.y + a.z * b.z + a.w * b.w;
    double wa = 1.0 - t;
    double wb = t;
    if (cosTheta < 0.9999999) {
        const double theta = std::acos(cosTheta);
        const double s = std::sin(theta);
        wa = std::sin((1.0 - t) * theta) / s;
        wb = std::sin(t * theta) / s;
    }
    return {wa * a.x + wb * b.x, wa * a.y + wb * b.y, wa * a.z + wb * b.z, wa * a.w + wb * b.w};
}

struct DM4 {
    double m[16];
};
DM4 dm(const M4& a) {
    DM4 r{};
    for (int i = 0; i < 16; ++i) {
        r.m[i] = a.m[i];
    }
    return r;
}
DM4 mul(const DM4& a, const DM4& b) {
    DM4 r{};
    for (int c = 0; c < 4; ++c) {
        for (int row = 0; row < 4; ++row) {
            double s = 0.0;
            for (int k = 0; k < 4; ++k) {
                s += a.m[k * 4 + row] * b.m[c * 4 + k];
            }
            r.m[c * 4 + row] = s;
        }
    }
    return r;
}
double frob(const double* m, int n) {
    double s = 0.0;
    for (int i = 0; i < n; ++i) {
        s += m[i] * m[i];
    }
    return std::sqrt(s);
}
DM4 inverse(const DM4& in) { // Gauss-Jordan with partial pivoting
    double a[4][8];
    for (int row = 0; row < 4; ++row) {
        for (int c = 0; c < 4; ++c) {
            a[row][c] = in.m[c * 4 + row];
            a[row][c + 4] = row == c ? 1.0 : 0.0;
        }
    }
    for (int c = 0; c < 4; ++c) {
        int pivot = c;
        for (int row = c + 1; row < 4; ++row) {
            if (std::fabs(a[row][c]) > std::fabs(a[pivot][c])) {
                pivot = row;
            }
        }
        for (int k = 0; k < 8; ++k) {
            std::swap(a[c][k], a[pivot][k]);
        }
        const double p = a[c][c];
        for (int k = 0; k < 8; ++k) {
            a[c][k] /= p;
        }
        for (int row = 0; row < 4; ++row) {
            if (row != c) {
                const double factor = a[row][c];
                for (int k = 0; k < 8; ++k) {
                    a[row][k] -= factor * a[c][k];
                }
            }
        }
    }
    DM4 r{};
    for (int row = 0; row < 4; ++row) {
        for (int c = 0; c < 4; ++c) {
            r.m[c * 4 + row] = a[row][c + 4];
        }
    }
    return r;
}

/// Distance in units in the last place of float at the reference (fractional).
double ulpError(float value, double reference) {
    if (std::isnan(value) || std::isnan(reference)) {
        return std::isnan(value) && std::isnan(reference) ? 0.0 : std::numeric_limits<double>::infinity();
    }
    const float rounded = static_cast<float>(reference);
    if (std::isinf(rounded)) {
        return value == rounded ? 0.0 : std::numeric_limits<double>::infinity();
    }
    const float magnitude = std::fabs(rounded);
    // One ulp at the reference: spacing of floats in its binade (the smallest subnormal at 0).
    const float above = std::nextafter(magnitude, std::numeric_limits<float>::infinity());
    const double ulp = static_cast<double>(above) - static_cast<double>(magnitude);
    return std::fabs(static_cast<double>(value) - reference) / ulp;
}

struct Errors {
    double err = 0.0; // relative error, as defined per benchmark
    double ulp = -1.0; // scalar functions only
    double abs = 0.0;  // scalar functions only
    double sanity = 0.0; // scalar functions: max over elements of min(absolute, relative) error
};

void accumulateScalar(Errors& e, float value, double reference) {
    const double u = ulpError(value, reference);
    e.ulp = std::max(e.ulp, u);
    const double a = std::fabs(static_cast<double>(value) - reference);
    e.abs = std::max(e.abs, std::isnan(a) ? std::numeric_limits<double>::infinity() : a);
    const double rel = a / std::max(std::fabs(reference), 1e-30);
    e.err = std::max(e.err, std::isnan(rel) ? std::numeric_limits<double>::infinity() : rel);
    e.sanity = std::max(e.sanity, std::isnan(rel) ? std::numeric_limits<double>::infinity() : std::min(a, rel));
}

double vecErr(const float* o, const double* r, int n, double scale) {
    double s = 0.0;
    for (int i = 0; i < n; ++i) {
        const double diff = static_cast<double>(o[i]) - r[i];
        s += diff * diff;
    }
    const double e = std::sqrt(s) / scale;
    return std::isnan(e) ? std::numeric_limits<double>::infinity() : e;
}

Errors measure(const char* bench, const std::vector<float>& all, std::size_t count) {
    const Data& d = data();
    std::string b = bench;
    if (b.rfind("array.", 0) == 0) {
        b = b.substr(6); // same inputs and reference as the scalar function
    }
    Errors e;
    if (b == "cull.spheres") {
        std::size_t wrong = 0;
        for (std::size_t i = 0; i < count; ++i) {
            const F4& s = d.spheres[i];
            bool visible = true;
            for (const F4& p : d.planes) {
                const double distance = static_cast<double>(p.x) * s.x + static_cast<double>(p.y) * s.y +
                                        static_cast<double>(p.z) * s.z + p.w;
                visible = visible && distance >= -static_cast<double>(s.w);
            }
            wrong += (all[i] != 0.0f) != visible ? 1 : 0;
        }
        e.err = static_cast<double>(wrong) / static_cast<double>(count); // fraction of wrong answers
        return e;
    }
    if (b == "mt.transformPoints") {
        b = "mat4.transformPoints"; // the inputs repeat every kCount points
    }
    const std::size_t width = floatsPerElement(b.c_str());
    for (std::size_t j = 0; j < count; ++j) {
        const std::size_t i = j % kCount; // the inputs repeat every kCount elements
        const float* out = all.data() + (j - i) * width;
        if (b == "vec3.dot") {
            const D3 a = d3(d.va[i]), c = d3(d.vb[i]);
            const double r = dot(a, c);
            e.err = std::max(e.err, vecErr(&out[i], &r, 1, len(a) * len(c)));
        } else if (b == "vec3.cross") {
            const D3 a = d3(d.va[i]), c = d3(d.vb[i]);
            const D3 r = cross(a, c);
            e.err = std::max(e.err, vecErr(&out[i * 3], &r.x, 3, len(a) * len(c)));
        } else if (b == "vec3.normalize") {
            const D3 a = d3(d.va[i]);
            const double l = len(a);
            const D3 r{a.x / l, a.y / l, a.z / l};
            e.err = std::max(e.err, vecErr(&out[i * 3], &r.x, 3, 1.0));
        } else if (b == "quat.mul") {
            const DQuat r = mul(dq(d.qa[i]), dq(d.qb[i]));
            e.err = std::max(e.err, vecErr(&out[i * 4], &r.x, 4, 1.0));
        } else if (b == "quat.rotate") {
            const D3 v = d3(d.va[i]);
            const D3 r = rotate(dq(d.qa[i]), v);
            e.err = std::max(e.err, vecErr(&out[i * 3], &r.x, 3, len(v)));
        } else if (b == "quat.slerp") {
            const DQuat r = slerp(dq(d.qa[i]), dq(d.qb[i]), d.t[i]);
            e.err = std::max(e.err, vecErr(&out[i * 4], &r.x, 4, 1.0));
        } else if (b == "quat.toMatrix") {
            const DQuat q = dq(d.qa[i]);
            const double r[9] = {1.0 - 2.0 * (q.y * q.y + q.z * q.z), 2.0 * (q.x * q.y + q.w * q.z),
                                 2.0 * (q.x * q.z - q.w * q.y),       2.0 * (q.x * q.y - q.w * q.z),
                                 1.0 - 2.0 * (q.x * q.x + q.z * q.z), 2.0 * (q.y * q.z + q.w * q.x),
                                 2.0 * (q.x * q.z + q.w * q.y),       2.0 * (q.y * q.z - q.w * q.x),
                                 1.0 - 2.0 * (q.x * q.x + q.y * q.y)};
            e.err = std::max(e.err, vecErr(&out[i * 9], r, 9, std::sqrt(3.0)));
        } else if (b == "mat4.mul") {
            const DM4 a = dm(d.ma[i]), c = dm(d.mb[i]);
            const DM4 r = mul(a, c);
            e.err = std::max(e.err, vecErr(&out[i * 16], r.m, 16, frob(a.m, 16) * frob(c.m, 16)));
        } else if (b == "mat4.mulVec4") {
            const DM4 a = dm(d.ma[i]);
            const double v[4] = {d.v4[i].x, d.v4[i].y, d.v4[i].z, d.v4[i].w};
            double r[4];
            for (int row = 0; row < 4; ++row) {
                r[row] = a.m[row] * v[0] + a.m[4 + row] * v[1] + a.m[8 + row] * v[2] + a.m[12 + row] * v[3];
            }
            e.err = std::max(e.err, vecErr(&out[i * 4], r, 4, frob(a.m, 16) * frob(v, 4)));
        } else if (b == "mat4.inverse") {
            const DM4 r = inverse(dm(d.ma[i]));
            e.err = std::max(e.err, vecErr(&out[i * 16], r.m, 16, frob(r.m, 16)));
        } else if (b == "mat4.transformPoints") {
            const DM4 a = dm(d.one);
            const D3 p = d3(d.va[i]);
            const D3 r{a.m[0] * p.x + a.m[4] * p.y + a.m[8] * p.z + a.m[12],
                       a.m[1] * p.x + a.m[5] * p.y + a.m[9] * p.z + a.m[13],
                       a.m[2] * p.x + a.m[6] * p.y + a.m[10] * p.z + a.m[14]};
            e.err = std::max(e.err, vecErr(&out[i * 3], &r.x, 3, frob(a.m, 16) * len(p)));
        } else if (b == "sin") {
            accumulateScalar(e, out[i], std::sin(static_cast<double>(d.angle[i])));
        } else if (b == "cos") {
            accumulateScalar(e, out[i], std::cos(static_cast<double>(d.angle[i])));
        } else if (b == "atan2") {
            accumulateScalar(e, out[i], std::atan2(static_cast<double>(d.ay[i]), static_cast<double>(d.ax[i])));
        } else if (b == "exp") {
            accumulateScalar(e, out[i], std::exp(static_cast<double>(d.ex[i])));
        } else if (b == "log") {
            accumulateScalar(e, out[i], std::log(static_cast<double>(d.lx[i])));
        } else if (b == "sqrt") {
            accumulateScalar(e, out[i], std::sqrt(static_cast<double>(d.sx[i])));
        } else if (b == "pow") {
            accumulateScalar(e, out[i], std::pow(static_cast<double>(d.pb[i]), static_cast<double>(d.pe[i])));
        }
    }
    return e;
}

std::uint64_t hashBits(const std::vector<float>& values) {
    std::uint64_t h = 0xCBF29CE484222325ull;
    for (const float v : values) {
        std::uint32_t bits;
        std::memcpy(&bits, &v, 4);
        for (int k = 0; k < 4; ++k) {
            h ^= (bits >> (8 * k)) & 0xFFu;
            h *= 0x100000001B3ull;
        }
    }
    return h;
}

const char* compilerName() {
#if defined(__clang__) && defined(_MSC_VER)
    return "clang-cl " __clang_version__;
#elif defined(__clang__)
    return "clang " __clang_version__;
#elif defined(__GNUC__)
    return "gcc " __VERSION__;
#elif defined(_MSC_VER)
#define VS_STR2(x) #x
#define VS_STR(x) VS_STR2(x)
    return "msvc " VS_STR(_MSC_FULL_VER);
#else
    return "unknown";
#endif
}

const char* isaName() {
#if defined(__AVX512F__)
    return "avx512";
#elif defined(__AVX2__)
    return "avx2";
#elif defined(__aarch64__) || defined(_M_ARM64)
    return "neon";
#else
    return "sse2";
#endif
}

void printJsonString(const std::string& s) {
    std::putchar('"');
    for (const char c : s) {
        if (c == '"' || c == '\\') {
            std::putchar('\\');
        }
        std::putchar(c);
    }
    std::putchar('"');
}

void printNumber(double v) {
    if (std::isinf(v) || std::isnan(v)) {
        std::printf("1e308");
    } else {
        std::printf("%.6g", v);
    }
}

} // namespace

const Data& data() {
    static const Data d = makeData();
    return d;
}

std::size_t floatsPerElement(const char* bench) {
    std::string b = bench;
    if (b.rfind("array.", 0) == 0) {
        b = b.substr(6);
    }
    if (b == "cull.spheres") {
        return 1;
    }
    if (b == "mt.transformPoints") {
        return 3;
    }
    if (b == "vec3.dot" || b == "sin" || b == "cos" || b == "atan2" || b == "exp" || b == "log" || b == "sqrt" ||
        b == "pow") {
        return 1;
    }
    if (b == "vec3.cross" || b == "vec3.normalize" || b == "quat.rotate" || b == "mat4.transformPoints") {
        return 3;
    }
    if (b == "quat.mul" || b == "quat.slerp" || b == "mat4.mulVec4") {
        return 4;
    }
    if (b == "quat.toMatrix") {
        return 9;
    }
    if (b == "mat4.mul" || b == "mat4.inverse") {
        return 16;
    }
    return 0;
}

Session::Session(const char* library, int argc, char** argv) : library_(library) {
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--quick") {
            quick_ = true;
        } else if (arg == "--only" && i + 1 < argc) {
            only_ = argv[++i];
        }
    }
    (void)data(); // generate the inputs before any timing
}

bool Session::enabled(const char* bench) const {
    return only_.empty() || std::string(bench).find(only_) != std::string::npos;
}

void Session::timeThunk(const char* bench, Thunk thunk, void* context, std::size_t count) {
    // The call goes through a volatile pointer: the loop body cannot be hoisted out of the timing.
    Thunk volatile call = thunk;
    const double minSeconds = quick_ ? 0.01 : 0.25;
    const auto secondsSince = [](Clock::time_point start) {
        return std::chrono::duration<double>(Clock::now() - start).count();
    };
    call(context); // warm-up
    std::size_t batch = 1;
    for (;;) {
        const auto t0 = Clock::now();
        for (std::size_t i = 0; i < batch; ++i) {
            call(context);
        }
        if (secondsSince(t0) >= 1e-3 || batch >= (std::size_t{1} << 24)) {
            break;
        }
        batch *= 2;
    }
    double best = 1.0e300;
    for (int attempt = 0; attempt < 5; ++attempt) {
        std::size_t calls = 0;
        const auto start = Clock::now();
        double elapsed = 0.0;
        do {
            for (std::size_t i = 0; i < batch; ++i) {
                call(context);
            }
            calls += batch;
            elapsed = secondsSince(start);
        } while (elapsed < minSeconds / 5.0);
        best = std::min(best, elapsed * 1e9 / (static_cast<double>(calls) * static_cast<double>(count)));
    }
    lastBench_ = bench;
    lastNs_ = best;
    lastCount_ = count;
}

void Session::result(const char* bench, const std::vector<float>& values) {
    const std::size_t width = floatsPerElement(bench);
    const bool timed = lastBench_ == bench;
    bool ok = timed && width != 0 && values.size() == width * lastCount_;
    Errors e;
    if (ok) {
        e = measure(bench, values, lastCount_);
        // Catches adaptor mistakes (a transposed matrix, a reversed product), not accuracy: the
        // accuracy itself is reported. Culling: a sphere touching a plane within rounding may
        // legitimately differ.
        const bool scalar = e.ulp >= 0.0;
        if (std::string(bench) == "cull.spheres") {
            ok = e.err <= 5e-3;
        } else {
            ok = scalar ? e.sanity < 1e-2 : e.err < 1e-3;
        }
    }
    if (!ok) {
        ++failures_;
    }
    std::printf("{\"library\":");
    printJsonString(library_);
    std::printf(",\"bench\":");
    printJsonString(bench);
    std::printf(",\"ns\":");
    printNumber(timed ? lastNs_ : -1.0);
    std::printf(",\"err\":");
    printNumber(e.err);
    std::printf(",\"ulp\":");
    printNumber(e.ulp);
    std::printf(",\"abs\":");
    printNumber(e.abs);
    std::printf(",\"hash\":\"%016llx\",\"ok\":%s,\"note\":", static_cast<unsigned long long>(hashBits(values)),
                ok ? "true" : "false");
    printJsonString(note_);
    std::printf(",\"compiler\":");
    printJsonString(compilerName());
    std::printf(",\"isa\":\"%s\"}\n", isaName());
    std::fflush(stdout);
    lastBench_.clear();
}

int Session::finish() {
    if (failures_ != 0) {
        std::fprintf(stderr, "%s: %d result(s) do not match the reference\n", library_.c_str(), failures_);
    }
    return failures_ == 0 ? 0 : 1;
}

} // namespace vs

namespace vs {

struct ThreadPool::State {
    std::vector<std::thread> workers;
    std::mutex mutex;
    std::condition_variable wake;
    std::atomic<std::uint64_t> generation{0};
    std::atomic<std::size_t> pending{0};
    std::atomic<bool> stop{false};
    Range fn = nullptr;
    void* context = nullptr;
    std::size_t count = 0;
    std::size_t parts = 1;

    void work(std::size_t part) const {
        const std::size_t begin = count * part / parts;
        const std::size_t end = count * (part + 1) / parts;
        if (begin < end) {
            fn(context, begin, end);
        }
    }
};

ThreadPool::ThreadPool() : state_(new State) {
    const std::size_t hardware = std::max<std::size_t>(1, std::thread::hardware_concurrency());
    state_->parts = hardware;
    for (std::size_t part = 1; part < hardware; ++part) {
        state_->workers.emplace_back([this, part] {
            State& st = *state_;
            std::uint64_t seen = 0;
            for (;;) {
                // Spin a little (back-to-back calls of a timing loop), then sleep.
                const auto spinUntil = Clock::now() + std::chrono::milliseconds(2);
                while (st.generation.load(std::memory_order_acquire) == seen && !st.stop.load() &&
                       Clock::now() < spinUntil) {
                    std::this_thread::yield();
                }
                if (st.generation.load(std::memory_order_acquire) == seen && !st.stop.load()) {
                    std::unique_lock<std::mutex> lock(st.mutex);
                    st.wake.wait(lock, [&] {
                        return st.generation.load(std::memory_order_acquire) != seen || st.stop.load();
                    });
                }
                if (st.stop.load()) {
                    return;
                }
                seen = st.generation.load(std::memory_order_acquire);
                st.work(part);
                st.pending.fetch_sub(1, std::memory_order_acq_rel);
            }
        });
    }
}

ThreadPool::~ThreadPool() {
    {
        std::lock_guard<std::mutex> lock(state_->mutex);
        state_->stop.store(true);
    }
    state_->wake.notify_all();
    for (std::thread& t : state_->workers) {
        t.join();
    }
    delete state_;
}

std::size_t ThreadPool::threads() const {
    return state_->parts;
}

void ThreadPool::run(Range fn, void* context, std::size_t count) {
    State& st = *state_;
    st.fn = fn;
    st.context = context;
    st.count = count;
    st.pending.store(st.parts - 1, std::memory_order_release);
    {
        std::lock_guard<std::mutex> lock(st.mutex);
        st.generation.fetch_add(1, std::memory_order_acq_rel);
    }
    st.wake.notify_all();
    st.work(0);
    while (st.pending.load(std::memory_order_acquire) != 0) {
        std::this_thread::yield();
    }
}

} // namespace vs
