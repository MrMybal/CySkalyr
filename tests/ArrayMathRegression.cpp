// CySkalyr - ArrayMathRegression.cpp
// The elementary functions over arrays (batch/ArrayMath.h) on every instruction-set tier this
// machine can run (forced one after the other with cysokl::setMaxCpuBackend), against the f32
// functions of core/Math.h applied to each element: same bits (any NaN equals any NaN).
//
// Inputs: a sweep of the whole f32 range by bit pattern (every sign, exponent and a spread of
// mantissas, subnormals included), dense random values where the kernels switch paths (the tiny
// thresholds, the edges of their domains), and the special values. Every array length from 0 to
// 67 at every alignment, with canaries after the outputs, and in place.
//
// The fast variants (cyskalyr::fast:: over arrays) on the same inputs: within their documented
// accuracy of the exact value (measured against the f64 functions), on every tier and with the
// fused multiply-add where the CPU has one; the elements outside a kernel's domain get exactly the
// scalar cyskalyr::fast function.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include "TestSupport.h"

#include "cyskalyr/CySkalyr.h"

#include "cysokl/platform/Cpu.h"

#include <algorithm>
#include <memory>
#include <vector>

namespace cyskalyr::tests {

using namespace cyskalyr::test;
using cysokl::CpuBackend;

// ---------------------------------------------------------------------------------------------------
// Tiers
// ---------------------------------------------------------------------------------------------------
constexpr CpuBackend kTiers[] = {CpuBackend::Scalar, CpuBackend::Sse2,   CpuBackend::Sse42,
                                 CpuBackend::Avx2,   CpuBackend::Avx512, CpuBackend::Neon};

/// Runs `body` once per tier this machine can run, with the kernels switched to that tier, then
/// restores the default selection. Returns the number of tiers.
template <typename Body> int forEachTier(Body&& body) {
    int tiers = 0;
    for (const CpuBackend tier : kTiers) {
        if (!hasKernelBackend(tier)) {
            continue;
        }
        cysokl::setMaxCpuBackend(tier);
        if (!CHECK(selectKernels() == tier) || !CHECK(activeKernelBackend() == tier)) {
            continue;
        }
        body(tier);
        ++tiers;
    }
    cysokl::resetMaxCpuBackend();
    (void)selectKernels();
    return tiers;
}

// ---------------------------------------------------------------------------------------------------
// Functions under test
// ---------------------------------------------------------------------------------------------------
using ArrayFn = void (*)(const f32*, f32*, usize) noexcept;
using ScalarFn = f32 (*)(f32) noexcept;

f32 scalarSin(f32 x) noexcept {
    return cyskalyr::sin(x);
}
f32 scalarCos(f32 x) noexcept {
    return cyskalyr::cos(x);
}
f32 scalarExp(f32 x) noexcept {
    return cyskalyr::exp(x);
}
f32 scalarExp2(f32 x) noexcept {
    return cyskalyr::exp2(x);
}
f32 scalarLog(f32 x) noexcept {
    return cyskalyr::log(x);
}
f32 scalarLog2(f32 x) noexcept {
    return cyskalyr::log2(x);
}

struct Unary {
    const char* name;
    ArrayFn array;
    ScalarFn scalar;
};

const Unary kUnary[] = {
    {"sin", static_cast<ArrayFn>(&cyskalyr::sin), &scalarSin},
    {"cos", static_cast<ArrayFn>(&cyskalyr::cos), &scalarCos},
    {"exp", static_cast<ArrayFn>(&cyskalyr::exp), &scalarExp},
    {"exp2", static_cast<ArrayFn>(&cyskalyr::exp2), &scalarExp2},
    {"log", static_cast<ArrayFn>(&cyskalyr::log), &scalarLog},
    {"log2", static_cast<ArrayFn>(&cyskalyr::log2), &scalarLog2},
};

f32 fastScalarSin(f32 x) noexcept {
    return fast::sin(x);
}
f32 fastScalarCos(f32 x) noexcept {
    return fast::cos(x);
}
f32 fastScalarExp(f32 x) noexcept {
    return fast::exp(x);
}
f32 fastScalarExp2(f32 x) noexcept {
    return fast::exp2(x);
}
f32 fastScalarLog(f32 x) noexcept {
    return fast::log(x);
}
f32 fastScalarLog2(f32 x) noexcept {
    return fast::log2(x);
}
f64 referenceSin(f64 x) noexcept {
    return cyskalyr::sin(x);
}
f64 referenceCos(f64 x) noexcept {
    return cyskalyr::cos(x);
}
f64 referenceExp(f64 x) noexcept {
    return cyskalyr::exp(x);
}
f64 referenceExp2(f64 x) noexcept {
    return cyskalyr::exp2(x);
}
f64 referenceLog(f64 x) noexcept {
    return cyskalyr::log(x);
}
f64 referenceLog2(f64 x) noexcept {
    return cyskalyr::log2(x);
}

/// A fast array function, its scalar fallback, its f64 reference, its domain and its documented
/// accuracy (batch/ArrayMath.h).
struct Fast {
    const char* name;
    ArrayFn array;
    ScalarFn scalar;
    f64 (*reference)(f64) noexcept;
    f32 low;
    f32 high;
    f64 maxUlps;
};

const Fast kFast[] = {
    {"fast::sin", static_cast<ArrayFn>(&fast::sin), &fastScalarSin, &referenceSin, -8192.0f, 8192.0f, 1.5},
    {"fast::cos", static_cast<ArrayFn>(&fast::cos), &fastScalarCos, &referenceCos, -8192.0f, 8192.0f, 1.5},
    {"fast::exp", static_cast<ArrayFn>(&fast::exp), &fastScalarExp, &referenceExp, -86.0f, 86.0f, 1.5},
    {"fast::exp2", static_cast<ArrayFn>(&fast::exp2), &fastScalarExp2, &referenceExp2, -124.0f, 124.0f, 1.5},
    {"fast::log", static_cast<ArrayFn>(&fast::log), &fastScalarLog, &referenceLog, 0x1.0p-126f, 0x1.fffffep+127f, 1.5},
    {"fast::log2", static_cast<ArrayFn>(&fast::log2), &fastScalarLog2, &referenceLog2, 0x1.0p-126f, 0x1.fffffep+127f,
     2.0},
};

/// |actual - reference| in units of the last place of the f32 nearest to the reference.
[[nodiscard]] f64 ulpError(f32 actual, f64 reference) noexcept {
    const f32 rounded = static_cast<f32>(reference);
    int exponent = 0;
    (void)std::frexp(static_cast<f64>(std::fabs(rounded)), &exponent);
    const f64 ulp = rounded == 0.0f ? 0x1.0p-149 : std::ldexp(1.0, std::max(exponent - 24, -149));
    return std::fabs(static_cast<f64>(actual) - reference) / ulp;
}

// ---------------------------------------------------------------------------------------------------
// Inputs
// ---------------------------------------------------------------------------------------------------
[[nodiscard]] f32 fromBits(u32 bits) noexcept {
    f32 value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

/// The special values and the thresholds of the kernels, with their neighbours.
[[nodiscard]] std::vector<f32> specialInputs() {
    std::vector<f32> values;
    const f32 inf = Constants<f32>::infinity;
    const f32 seeds[] = {0.0f,        1.0f,           -1.0f,       0.5f,        2.0f,        inf,
                         -inf,        fromBits(0x7FC00000u),       fromBits(0xFFC00000u),    fromBits(0x7F800001u),
                         fromBits(1u), fromBits(0x007FFFFFu),      fromBits(0x00800000u),    3.4028235e38f,
                         0x1.0p-12f,  0x1.0p-13f,     0x1.0p-28f,  0x1.0p20f,   0x1.0p19f,   1.5707964f,
                         3.1415927f,  6.2831855f,     700.0f,      88.72284f,   88.72283f,   -87.33655f,
                         -103.97208f, -103.97207f,    128.0f,      127.99999f,  -126.0f,     -149.0f,
                         -150.0f,     1000.0f,        1.4142135f,  0.70710677f, 0.6931472f,  1.0e-30f,
                         1.0e30f,     105414.36f,     823549.6f,   1048575.9f};
    for (const f32 seed : seeds) {
        for (const f32 sign : {1.0f, -1.0f}) {
            const f32 x = seed * sign;
            values.push_back(x);
            if (isFinite(x)) {
                values.push_back(std::nextafter(x, inf));
                values.push_back(std::nextafter(x, -inf));
            }
        }
    }
    // Integers and half-integers for exp2, multiples of pi/2 for the trigonometric functions.
    for (int k = -160; k <= 160; ++k) {
        values.push_back(static_cast<f32>(k));
        values.push_back(static_cast<f32>(k) + 0.5f);
        values.push_back(static_cast<f32>(k) * 1.5707964f);
    }
    return values;
}

/// Every `stride`-th bit pattern of the f32 range (both signs, NaNs and infinities included).
[[nodiscard]] std::vector<f32> sweepInputs(u32 stride) {
    std::vector<f32> values;
    values.reserve(static_cast<usize>(0xFFFFFFFFull / stride) + 1);
    for (u64 bits = 0; bits <= 0xFFFFFFFFull; bits += stride) {
        values.push_back(fromBits(static_cast<u32>(bits)));
    }
    return values;
}

/// Uniform values in [lo, hi), from a fixed seed.
void appendUniform(std::vector<f32>& values, cysokl::Pcg32& random, f32 lo, f32 hi, usize count) {
    for (usize i = 0; i < count; ++i) {
        values.push_back(lo + (hi - lo) * random.nextFloat());
    }
}

[[nodiscard]] std::vector<f32> testInputs() {
    std::vector<f32> values = specialInputs();
    const std::vector<f32> sweep = sweepInputs(kWorkDivisor == 1 ? 1021u : 16339u);
    values.insert(values.end(), sweep.begin(), sweep.end());
    cysokl::Pcg32 random(0xA77A7u);
    const usize dense = 200000 / static_cast<usize>(kWorkDivisor);
    appendUniform(values, random, -10.0f, 10.0f, dense);           // the usual angles
    appendUniform(values, random, -0x1.0p20f, 0x1.0p20f, dense);   // the whole trigonometric domain
    appendUniform(values, random, -110.0f, 110.0f, dense);         // exp: overflow and underflow edges
    appendUniform(values, random, -160.0f, 160.0f, dense);         // exp2
    appendUniform(values, random, 0.0f, 4.0f, dense);              // log around 1 and sqrt 2
    appendUniform(values, random, -0x1.0p-11f, 0x1.0p-11f, dense); // the tiny thresholds
    return values;
}

// ---------------------------------------------------------------------------------------------------
// Buffers with canaries
// ---------------------------------------------------------------------------------------------------
/// `count` floats at `offset` floats from the start of a heap block, followed by guard floats
/// whose bytes must never change.
class Block {
  public:
    static constexpr usize kGuard = 4;

    Block(usize count, usize offset) : count_(count), offset_(offset), storage_(new f32[offset + count + kGuard]) {
        std::memset(storage_.get(), 0xA5, (offset_ + count_ + kGuard) * sizeof(f32));
    }

    [[nodiscard]] f32* data() noexcept { return storage_.get() + offset_; }
    [[nodiscard]] f32& operator[](usize i) noexcept { return data()[i]; }

    [[nodiscard]] bool intact() const noexcept {
        const auto* bytes = reinterpret_cast<const unsigned char*>(storage_.get());
        for (usize i = 0; i < offset_ * sizeof(f32); ++i) {
            if (bytes[i] != 0xA5) {
                return false;
            }
        }
        for (usize i = (offset_ + count_) * sizeof(f32); i < (offset_ + count_ + kGuard) * sizeof(f32); ++i) {
            if (bytes[i] != 0xA5) {
                return false;
            }
        }
        return true;
    }

  private:
    usize count_;
    usize offset_;
    std::unique_ptr<f32[]> storage_;
};

/// Number of elements whose bits differ; the first few are reported.
[[nodiscard]] usize countDifferences(const char* what, CpuBackend tier, const f32* inputs, const f32* actual,
                                     const f32* expected, usize count) {
    usize wrong = 0;
    for (usize i = 0; i < count; ++i) {
        if (!sameBits(actual[i], expected[i])) {
            if (wrong < 4) {
                std::printf("       %s, tier %d: x = %a gives %a, the scalar function %a\n", what,
                            static_cast<int>(tier), static_cast<double>(inputs[i]), static_cast<double>(actual[i]),
                            static_cast<double>(expected[i]));
            }
            ++wrong;
        }
    }
    return wrong;
}

// ---------------------------------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------------------------------
CYSKALYR_TEST(ArrayFunctionsMatchTheScalarFunctions) {
    const std::vector<f32> inputs = testInputs();
    const usize count = inputs.size();
    std::vector<f32> expected(count), actual(count), expectedCos(count), actualCos(count);
    int tiers = 0;
    for (const Unary& f : kUnary) {
        for (usize i = 0; i < count; ++i) {
            expected[i] = f.scalar(inputs[i]);
        }
        tiers = forEachTier([&](CpuBackend tier) {
            f.array(inputs.data(), actual.data(), count);
            CHECK_EQ(countDifferences(f.name, tier, inputs.data(), actual.data(), expected.data(), count), usize{0});
        });
    }
    for (usize i = 0; i < count; ++i) {
        const SinCos<f32> sc = cyskalyr::sinCos(inputs[i]);
        expected[i] = sc.sin;
        expectedCos[i] = sc.cos;
    }
    forEachTier([&](CpuBackend tier) {
        cyskalyr::sinCos(inputs.data(), actual.data(), actualCos.data(), count);
        CHECK_EQ(countDifferences("sinCos.sin", tier, inputs.data(), actual.data(), expected.data(), count), usize{0});
        CHECK_EQ(countDifferences("sinCos.cos", tier, inputs.data(), actualCos.data(), expectedCos.data(), count),
                 usize{0});
    });
    std::printf("       %llu inputs per function, %d tier(s)\n", static_cast<unsigned long long>(count), tiers);
    CHECK(tiers >= 1);
}

CYSKALYR_TEST(ArrayFunctionsHandleEveryLengthAlignmentAndInPlace) {
    // Inputs that mix the kernels' paths: ordinary values, values the scalar fallback computes,
    // and the tiny thresholds.
    const std::vector<f32> specials = specialInputs();
    constexpr usize kMaxCount = 67;
    std::vector<f32> source(kMaxCount + 8);
    for (usize i = 0; i < source.size(); ++i) {
        source[i] = specials[(i * 37) % specials.size()];
    }
    forEachTier([&](CpuBackend tier) {
        usize wrong = 0;
        // Counts a mismatch and reports the first few.
        const auto differ = [&](const char* what, usize count, usize offset, f32 x, f32 actual, f32 expected) {
            if (sameBits(actual, expected)) {
                return usize{0};
            }
            if (wrong < 6) {
                std::printf("       %s, tier %d, count %llu, offset %llu: x = %a gives %a, expected %a\n", what,
                            static_cast<int>(tier), static_cast<unsigned long long>(count),
                            static_cast<unsigned long long>(offset), static_cast<double>(x),
                            static_cast<double>(actual), static_cast<double>(expected));
            }
            return usize{1};
        };
        for (usize count = 0; count <= kMaxCount; ++count) {
            for (usize offset = 0; offset < 4; ++offset) {
                for (const Unary& f : kUnary) {
                    Block in(count, offset), out(count, (offset + 1) % 4);
                    for (usize i = 0; i < count; ++i) {
                        in[i] = source[i + offset];
                    }
                    f.array(in.data(), out.data(), count);
                    for (usize i = 0; i < count; ++i) {
                        wrong += differ(f.name, count, offset, in[i], out[i], f.scalar(in[i]));
                    }
                    CHECK(in.intact() && out.intact());
                    // In place.
                    f.array(in.data(), in.data(), count);
                    for (usize i = 0; i < count; ++i) {
                        wrong += differ("in place", count, offset, source[i + offset], in[i], out[i]);
                    }
                    CHECK(in.intact());
                }
                Block in(count, offset), sines(count, (offset + 2) % 4), cosines(count, (offset + 3) % 4);
                for (usize i = 0; i < count; ++i) {
                    in[i] = source[i + offset];
                }
                cyskalyr::sinCos(in.data(), sines.data(), cosines.data(), count);
                for (usize i = 0; i < count; ++i) {
                    const SinCos<f32> sc = cyskalyr::sinCos(in[i]);
                    wrong += differ("sinCos.sin", count, offset, in[i], sines[i], sc.sin);
                    wrong += differ("sinCos.cos", count, offset, in[i], cosines[i], sc.cos);
                }
                CHECK(in.intact() && sines.intact() && cosines.intact());
                // In place: the sines over the inputs.
                cyskalyr::sinCos(in.data(), in.data(), cosines.data(), count);
                for (usize i = 0; i < count; ++i) {
                    wrong += differ("sinCos in place", count, offset, source[i + offset], in[i], sines[i]);
                }
            }
        }
        if (wrong != 0) {
            std::printf("       tier %d: %llu wrong elements\n", static_cast<int>(tier),
                        static_cast<unsigned long long>(wrong));
        }
        CHECK_EQ(wrong, usize{0});
    });
}

CYSKALYR_TEST(FastArrayFunctionsAreWithinTheirAccuracy) {
    const std::vector<f32> inputs = testInputs();
    const usize count = inputs.size();
    std::vector<f32> actual(count), cosines(count);
    std::vector<f64> reference(count), referenceCos(count);
    for (const Fast& f : kFast) {
        for (usize i = 0; i < count; ++i) {
            reference[i] = f.reference(static_cast<f64>(inputs[i]));
        }
        f64 worst = 0.0;
        forEachTier([&](CpuBackend tier) {
            f.array(inputs.data(), actual.data(), count);
            usize wrong = 0;
            for (usize i = 0; i < count; ++i) {
                const f32 x = inputs[i];
                if (x >= f.low && x <= f.high) {
                    const f64 error = ulpError(actual[i], reference[i]);
                    worst = std::fmax(worst, error);
                    wrong += error <= f.maxUlps ? usize{0} : usize{1};
                } else {
                    wrong += sameBits(actual[i], f.scalar(x)) ? usize{0} : usize{1}; // the C library
                }
            }
            if (wrong != 0) {
                std::printf("       %s, tier %d: %llu elements out of contract\n", f.name, static_cast<int>(tier),
                            static_cast<unsigned long long>(wrong));
            }
            CHECK_EQ(wrong, usize{0});
        });
        std::printf("       %-10s worst %.3f ulp (bound %.1f)\n", f.name, worst, f.maxUlps);
    }
    for (usize i = 0; i < count; ++i) {
        reference[i] = cyskalyr::sin(static_cast<f64>(inputs[i]));
        referenceCos[i] = cyskalyr::cos(static_cast<f64>(inputs[i]));
    }
    forEachTier([&](CpuBackend tier) {
        fast::sinCos(inputs.data(), actual.data(), cosines.data(), count);
        usize wrong = 0;
        for (usize i = 0; i < count; ++i) {
            const f32 x = inputs[i];
            if (x >= -8192.0f && x <= 8192.0f) {
                wrong += ulpError(actual[i], reference[i]) <= 1.5 && ulpError(cosines[i], referenceCos[i]) <= 1.5
                             ? usize{0}
                             : usize{1};
            } else {
                const SinCos<f32> sc = fast::sinCos(x);
                wrong += sameBits(actual[i], sc.sin) && sameBits(cosines[i], sc.cos) ? usize{0} : usize{1};
            }
        }
        if (wrong != 0) {
            std::printf("       fast::sinCos, tier %d: %llu elements out of contract\n", static_cast<int>(tier),
                        static_cast<unsigned long long>(wrong));
        }
        CHECK_EQ(wrong, usize{0});
    });
}

CYSKALYR_TEST(FastArrayFunctionsHandleEveryLengthAlignmentAndInPlace) {
    const std::vector<f32> specials = specialInputs();
    constexpr usize kMaxCount = 67;
    std::vector<f32> source(kMaxCount + 8);
    for (usize i = 0; i < source.size(); ++i) {
        source[i] = specials[(i * 37) % specials.size()];
    }
    forEachTier([&](CpuBackend tier) {
        usize wrong = 0;
        for (usize count = 0; count <= kMaxCount; ++count) {
            for (usize offset = 0; offset < 4; ++offset) {
                // Each element against the same function on a whole array of copies of it: the lane
                // and the length change nothing.
                for (const Fast& f : kFast) {
                    Block in(count, offset), out(count, (offset + 1) % 4);
                    for (usize i = 0; i < count; ++i) {
                        in[i] = source[i + offset];
                    }
                    f.array(in.data(), out.data(), count);
                    for (usize i = 0; i < count; ++i) {
                        f32 alone[19];
                        f32 results[19];
                        for (f32& v : alone) {
                            v = in[i];
                        }
                        f.array(alone, results, 19);
                        for (const f32 r : results) {
                            wrong += sameBits(out[i], r) ? usize{0} : usize{1};
                        }
                    }
                    CHECK(in.intact() && out.intact());
                    f.array(in.data(), in.data(), count);
                    for (usize i = 0; i < count; ++i) {
                        wrong += sameBits(in[i], out[i]) ? usize{0} : usize{1};
                    }
                    CHECK(in.intact());
                }
                Block in(count, offset), sines(count, (offset + 2) % 4), cosines(count, (offset + 3) % 4);
                Block sinesAlone(count, 0), cosinesAlone(count, 0);
                for (usize i = 0; i < count; ++i) {
                    in[i] = source[i + offset];
                }
                fast::sinCos(in.data(), sines.data(), cosines.data(), count);
                fast::sin(in.data(), sinesAlone.data(), count);
                fast::cos(in.data(), cosinesAlone.data(), count);
                for (usize i = 0; i < count; ++i) {
                    wrong += sameBits(sines[i], sinesAlone[i]) && sameBits(cosines[i], cosinesAlone[i]) ? usize{0}
                                                                                                         : usize{1};
                }
                CHECK(in.intact() && sines.intact() && cosines.intact());
                fast::sinCos(in.data(), in.data(), cosines.data(), count);
                for (usize i = 0; i < count; ++i) {
                    wrong += sameBits(in[i], sines[i]) ? usize{0} : usize{1};
                }
            }
        }
        if (wrong != 0) {
            std::printf("       tier %d: %llu wrong elements\n", static_cast<int>(tier),
                        static_cast<unsigned long long>(wrong));
        }
        CHECK_EQ(wrong, usize{0});
    });
}

} // namespace cyskalyr::tests

int main() {
    return cyskalyr::test::runAll("cyskalyr_array_math_regression");
}
