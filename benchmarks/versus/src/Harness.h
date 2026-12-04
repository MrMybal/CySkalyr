// CySkalyr versus - Harness.h
// Shared harness of the comparison benchmark: the same inputs for every library, a double-precision
// reference, timing, error measurement and a hash of the result bits.
//
// Every library runs in its own executable (two configurations of one header-only library in the
// same program would break the one-definition rule). Each executable converts the common inputs to
// its native types BEFORE timing, runs the same operation on kCount elements, then hands its
// results back as floats in a canonical order:
//   vectors x, y, z (, w); quaternions x, y, z, w; matrices column-major for column vectors
//   (element (row r, column c) at index c * 4 + r, M * v).
//
// Output: one JSON object per line on stdout, read by run.py.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#pragma once

#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <string>
#include <type_traits>
#include <vector>

namespace vs {

constexpr std::size_t kCount = 1024;

struct F3 {
    float x, y, z;
};
struct F4 {
    float x, y, z, w;
};
struct M4 {
    float m[16]; // column-major, column vectors: m[c * 4 + r]
    float at(int row, int col) const { return m[col * 4 + row]; }
};

/// The common inputs, generated from a fixed seed with integer arithmetic only: identical bits
/// in every executable, on every compiler and instruction set.
struct Data {
    std::vector<F3> va, vb;    // vectors in [-100, 100]^3
    std::vector<F4> qa, qb;    // unit quaternions, dot(qa, qb) >= 0
    std::vector<float> t;      // slerp parameters in [0, 1]
    std::vector<M4> ma, mb;    // translation * rotation * scale (scale in [0.5, 2], translation +-100)
    std::vector<F4> v4;        // vec4 in [-100, 100]^4
    M4 one;                    // one matrix for transformPoints
    std::vector<float> angle;  // sin / cos: [-10, 10]
    std::vector<float> ay, ax; // atan2: [-100, 100]
    std::vector<float> ex;     // exp: [-10, 10]
    std::vector<float> lx;     // log: [1e-3, 1e3], log-uniform
    std::vector<float> sx;     // sqrt: [0, 1e4]
    std::vector<float> pb, pe; // pow: base [0.01, 10], exponent [-3, 3]
    F4 planes[6];              // frustum: inward unit normal (x, y, z) and offset w; inside when n.p + w >= 0
    std::vector<F4> spheres;   // centre (x, y, z), radius w in [0.5, 10]
};
const Data& data();

/// The benchmarks, by name (see Harness.cpp for the reference of each).
///   vec3.dot vec3.cross vec3.normalize
///   quat.mul quat.rotate quat.slerp quat.toMatrix
///   mat4.mul mat4.mulVec4 mat4.inverse mat4.transformPoints
///   sin cos atan2 exp log sqrt pow
///   array.sin array.cos array.exp array.log   (whole arrays through the library's SIMD functions)
///   cull.spheres                              (6 planes against kCount spheres; 1 = visible)
///   mt.transformPoints                        (kMtCount points, one matrix, all hardware threads)
constexpr std::size_t kMtCount = std::size_t{1} << 20;
std::size_t floatsPerElement(const char* bench); // 0 = unknown name

using Clock = std::chrono::steady_clock;

class Session {
public:
    Session(const char* library, int argc, char** argv);

    /// Changes the library label of the following results (e.g. "CySkalyr fast").
    void setLibrary(const char* library) { library_ = library; }
    /// Free-form note attached to the following results (e.g. "batch kernel").
    void setNote(const char* note) { note_ = note; }

    /// False when --only excludes this benchmark.
    bool enabled(const char* bench) const;

    /// Times `fn`, which must process `count` elements (kCount by default); keeps the best ns per
    /// element.
    template <typename F> void time(const char* bench, F&& fn, std::size_t count = kCount) {
        using Fn = std::remove_reference_t<F>;
        Thunk thunk = [](void* context) { (*static_cast<Fn*>(context))(); };
        timeThunk(bench, thunk, const_cast<void*>(static_cast<const void*>(&fn)), count);
    }

    /// Checks the results of the last timing of `bench` against the reference and prints the line.
    void result(const char* bench, const std::vector<float>& values);

    int finish();

private:
    using Thunk = void (*)(void*);
    void timeThunk(const char* bench, Thunk thunk, void* context, std::size_t count);

    std::string library_;
    std::string note_;
    std::string only_;
    bool quick_ = false;
    std::string lastBench_;
    double lastNs_ = 0.0;
    std::size_t lastCount_ = kCount;
    int failures_ = 0;
};

/// Runs fn(context, begin, end) over [0, count) split in equal ranges, one per hardware thread
/// (the calling thread takes the first range). The workers stay alive between calls and spin
/// briefly before sleeping, so that back-to-back calls in a timing loop cost little.
class ThreadPool {
public:
    using Range = void (*)(void* context, std::size_t begin, std::size_t end);
    ThreadPool();
    ~ThreadPool();
    ThreadPool(const ThreadPool&) = delete;
    ThreadPool& operator=(const ThreadPool&) = delete;
    std::size_t threads() const;
    void run(Range fn, void* context, std::size_t count);
    template <typename F> void parallelFor(std::size_t count, F& fn) {
        run([](void* c, std::size_t b, std::size_t e) { (*static_cast<F*>(c))(b, e); }, &fn, count);
    }

private:
    struct State;
    State* state_;
};

// ---------------------------------------------------------------------------------------------------
// Small helpers for the adaptors.
// ---------------------------------------------------------------------------------------------------

template <typename T, typename U, typename F> std::vector<T> convert(const std::vector<U>& in, F&& f) {
    std::vector<T> out;
    out.reserve(in.size());
    for (const U& value : in) {
        out.push_back(f(value));
    }
    return out;
}

/// Flattens native results into the canonical float order; `put(value, float* dst)` writes
/// floatsPerElement floats.
template <typename T, typename F> std::vector<float> flatten(const std::vector<T>& in, std::size_t width, F&& put) {
    std::vector<float> out(in.size() * width);
    for (std::size_t i = 0; i < in.size(); ++i) {
        put(in[i], out.data() + i * width);
    }
    return out;
}

} // namespace vs
