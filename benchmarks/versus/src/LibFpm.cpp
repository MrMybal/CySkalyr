// CySkalyr versus - LibFpm.cpp
// fpm: fixed-point numbers (Q16.16 in a 32-bit integer), deterministic by construction. Scalar
// functions only (fpm has no vector or matrix types). Inputs are converted before the timing and
// results converted back to float after it; the error therefore includes the 2^-16 resolution.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include "Suite.h"

#include <fpm/fixed.hpp>
#include <fpm/math.hpp>

namespace {

struct Fpm {
    using S = fpm::fixed_16_16;
    static S s(float x) { return S{x}; }
    static void putS(const S& v, float* p) { p[0] = static_cast<float>(v); }

    static S sin(S x) { return fpm::sin(x); }
    static S cos(S x) { return fpm::cos(x); }
    static S atan2(S y, S x) { return fpm::atan2(y, x); }
    static S exp(S x) { return fpm::exp(x); }
    static S log(S x) { return fpm::log(x); }
    static S sqrt(S x) { return fpm::sqrt(x); }
    static S pow(S b, S e) { return fpm::pow(b, e); }
};

} // namespace

int main(int argc, char** argv) {
    vs::Session s("fpm", argc, argv);
    s.setNote("fixed_16_16");
    vs::runSuite<Fpm>(s);
    return s.finish();
}
