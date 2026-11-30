// CySkalyr - core/FastMath.h
// The elementary functions of the platform, as an explicit choice: cyskalyr::fast.
//
//   const f32 a = cyskalyr::sin(x);          // Exact: the same bits everywhere, and at compile time
//   const f32 b = cyskalyr::fast::sin(x);    // Fast: what the C library of this platform returns
//
// Determinism is the default of CySkalyr, not an obligation. The functions of core/Math.h return
// the same bits on every compiler, operating system and CPU; they pay for it (1.2 to 8 times the
// C library on x86-64, 2 to 15 times on ARM64, see docs/Validation.md). The functions below are
// the other choice, made call by call, like KernelArithmetic::Fused for the batch kernels:
//
// - at run time they call the C library (std::sin ...): as fast as the platform is;
// - their result may differ in the last bits from one platform, one compiler or one version of
//   a C library to the next (usually by one unit in the last place), and from the Exact function;
// - at compile time there is no C library: the Exact function is evaluated, so a constant and
//   the same call at run time may differ in the last bits too.
//
// Use them for what is consumed on the machine that computed it and then forgotten: audio samples,
// what is only drawn (effects, interface, debug shapes), measurements. Keep the functions of
// core/Math.h for anything another machine or another run must reproduce: simulation,
// networking, replays, saved or cooked data, hashes. Both may be mixed freely in one program:
// what must never be mixed is their results in one reproducible computation.
//
// sqrt is not here: the square root of core/Math.h is already the hardware instruction, exact
// and as fast as it gets.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#pragma once

#include "cyskalyr/core/Config.h"
#include "cyskalyr/core/Math.h"
#include "cyskalyr/core/Scalar.h"

#include <cmath>
#include <type_traits>

namespace cyskalyr::fast {

// ---------------------------------------------------------------------------------------------------
// Trigonometry
// ---------------------------------------------------------------------------------------------------
template <Real T> [[nodiscard]] constexpr T sin(T x) noexcept {
    if (std::is_constant_evaluated()) {
        return cyskalyr::sin(x);
    }
    return std::sin(x);
}
template <Real T> [[nodiscard]] constexpr T cos(T x) noexcept {
    if (std::is_constant_evaluated()) {
        return cyskalyr::cos(x);
    }
    return std::cos(x);
}
/// Both at once (two calls to the C library: it has no portable combined function).
template <Real T> [[nodiscard]] constexpr SinCos<T> sinCos(T x) noexcept {
    if (std::is_constant_evaluated()) {
        return cyskalyr::sinCos(x);
    }
    return {std::sin(x), std::cos(x)};
}
template <Real T> [[nodiscard]] constexpr T tan(T x) noexcept {
    if (std::is_constant_evaluated()) {
        return cyskalyr::tan(x);
    }
    return std::tan(x);
}
template <Real T> [[nodiscard]] constexpr T asin(T x) noexcept {
    if (std::is_constant_evaluated()) {
        return cyskalyr::asin(x);
    }
    return std::asin(x);
}
template <Real T> [[nodiscard]] constexpr T acos(T x) noexcept {
    if (std::is_constant_evaluated()) {
        return cyskalyr::acos(x);
    }
    return std::acos(x);
}
template <Real T> [[nodiscard]] constexpr T atan(T x) noexcept {
    if (std::is_constant_evaluated()) {
        return cyskalyr::atan(x);
    }
    return std::atan(x);
}
template <Real T> [[nodiscard]] constexpr T atan2(T y, T x) noexcept {
    if (std::is_constant_evaluated()) {
        return cyskalyr::atan2(y, x);
    }
    return std::atan2(y, x);
}
template <Real T> [[nodiscard]] constexpr T tanh(T x) noexcept {
    if (std::is_constant_evaluated()) {
        return cyskalyr::tanh(x);
    }
    return std::tanh(x);
}

// ---------------------------------------------------------------------------------------------------
// Exponentials, logarithms, powers
// ---------------------------------------------------------------------------------------------------
template <Real T> [[nodiscard]] constexpr T exp(T x) noexcept {
    if (std::is_constant_evaluated()) {
        return cyskalyr::exp(x);
    }
    return std::exp(x);
}
template <Real T> [[nodiscard]] constexpr T exp2(T x) noexcept {
    if (std::is_constant_evaluated()) {
        return cyskalyr::exp2(x);
    }
    return std::exp2(x);
}
template <Real T> [[nodiscard]] constexpr T log(T x) noexcept {
    if (std::is_constant_evaluated()) {
        return cyskalyr::log(x);
    }
    return std::log(x);
}
template <Real T> [[nodiscard]] constexpr T log2(T x) noexcept {
    if (std::is_constant_evaluated()) {
        return cyskalyr::log2(x);
    }
    return std::log2(x);
}
template <Real T> [[nodiscard]] constexpr T log10(T x) noexcept {
    if (std::is_constant_evaluated()) {
        return cyskalyr::log10(x);
    }
    return std::log10(x);
}
template <Real T> [[nodiscard]] constexpr T log1p(T x) noexcept {
    if (std::is_constant_evaluated()) {
        return cyskalyr::log1p(x);
    }
    return std::log1p(x);
}
template <Real T> [[nodiscard]] constexpr T pow(T x, T y) noexcept {
    if (std::is_constant_evaluated()) {
        return cyskalyr::pow(x, y);
    }
    return std::pow(x, y);
}
template <Real T> [[nodiscard]] constexpr T cbrt(T x) noexcept {
    if (std::is_constant_evaluated()) {
        return cyskalyr::cbrt(x);
    }
    return std::cbrt(x);
}

} // namespace cyskalyr::fast
