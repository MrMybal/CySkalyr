// CySkalyr versus - LibDecimal.cpp
// libdecimal (vargalabs): IEEE 754-2008 decimal floating point over Intel LIBBID, deterministic.
// Scalar functions only, on decimal64 (16 significant digits); libdecimal has no atan2 and no
// pow yet. Inputs are converted before the timing, results converted back after it.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include "Suite.h"

#include <decimal/bid.hpp>

namespace {

struct Decimal {
    using S = math::decimal_t<std::uint64_t>;
    static S s(float x) { return S(static_cast<long double>(x)); }
    static void putS(const S& v, float* p) { p[0] = static_cast<float>(static_cast<long double>(v)); }

    static S sin(S x) { return math::sin(x); }
    static S cos(S x) { return math::cos(x); }
    static S exp(S x) { return math::exp(x); }
    static S log(S x) { return math::log(x); }
    static S sqrt(S x) { return math::sqrt(x); }
};

} // namespace

int main(int argc, char** argv) {
    vs::Session s("libdecimal", argc, argv);
    s.setNote("decimal64 (BID)");
    vs::runSuite<Decimal>(s);
    return s.finish();
}
