// CySkalyr - TestHarness.h
// Minimal self-registering test harness (zero dependency), taken from CySokl.
//
//   CYSKALYR_TEST(MyCase) { CHECK(1 + 1 == 2); CHECK_EQ(a, b); }
//   int main() { return cyskalyr::test::runAll("suite"); }
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#pragma once

#include <chrono>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <sstream>
#include <string>
#include <type_traits>
#include <vector>

namespace cyskalyr::test {

struct TestCase {
    const char* name;
    void (*fn)();
};

inline std::vector<TestCase>& registry() {
    static std::vector<TestCase> cases;
    return cases;
}

struct Stats {
    int checks = 0;
    int failures = 0;
    const char* current = "";
};

inline Stats& stats() {
    static Stats s;
    return s;
}

struct Registrar {
    Registrar(const char* name, void (*fn)()) { registry().push_back({name, fn}); }
};

template <typename T>
concept Streamable = requires(std::ostream& os, const T& v) { os << v; };

template <typename T> std::string describe(const T& v) {
    if constexpr (std::is_enum_v<T>) {
        return std::to_string(static_cast<long long>(v));
    } else if constexpr (std::is_same_v<T, unsigned char> || std::is_same_v<T, signed char>) {
        return std::to_string(static_cast<int>(v));
    } else if constexpr (std::is_same_v<T, std::nullptr_t>) {
        return "nullptr";
    } else if constexpr (Streamable<T>) {
        std::ostringstream os;
        os << v;
        return os.str();
    } else {
        return "<unprintable>";
    }
}

inline void reportFailure(const char* file, int line, const std::string& what) {
    ++stats().failures;
    std::fprintf(stderr, "  [FAIL] %s  (%s:%d)  in %s\n", what.c_str(), file, line, stats().current);
}

inline bool check(bool ok, const char* expr, const char* file, int line) {
    ++stats().checks;
    if (!ok) {
        reportFailure(file, line, expr);
    }
    return ok;
}

template <typename A, typename B>
bool checkEq(const A& a, const B& b, const char* ea, const char* eb, const char* file, int line) {
    ++stats().checks;
    const bool ok = (a == b);
    if (!ok) {
        reportFailure(file, line, std::string(ea) + " == " + eb + "  [" + describe(a) + " vs " + describe(b) + "]");
    }
    return ok;
}

/// Runs every registered test (or those whose name contains argv[1]). Returns the process code.
inline int runAll(const char* suite, int argc = 0, char** argv = nullptr) {
    const char* filter = argc > 1 ? argv[1] : nullptr;
    int ran = 0;
    const auto start = std::chrono::steady_clock::now();
    for (const TestCase& tc : registry()) {
        if (filter != nullptr && std::strstr(tc.name, filter) == nullptr) {
            continue;
        }
        stats().current = tc.name;
        const int before = stats().failures;
        const auto t0 = std::chrono::steady_clock::now();
        tc.fn();
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        std::printf("  %-4s %-48s %8.2f ms\n", stats().failures == before ? "ok" : "FAIL", tc.name, ms);
        ++ran;
    }
    const double total = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
    std::printf("[%s] %d test cases, %d checks, %d failures (%.1f ms)\n", suite, ran, stats().checks, stats().failures,
                total);
    std::fflush(stdout);
    return (stats().failures == 0 && ran > 0) ? 0 : 1;
}

} // namespace cyskalyr::test

#define CYSKALYR_TEST_CONCAT_IMPL(a, b) a##b
#define CYSKALYR_TEST_CONCAT(a, b) CYSKALYR_TEST_CONCAT_IMPL(a, b)

#define CYSKALYR_TEST(name)                                                                                            \
    static void CYSKALYR_TEST_CONCAT(cyskalyrTest_, name)();                                                           \
    static const ::cyskalyr::test::Registrar CYSKALYR_TEST_CONCAT(cyskalyrTestReg_, name){                             \
        #name, &CYSKALYR_TEST_CONCAT(cyskalyrTest_, name)};                                                            \
    static void CYSKALYR_TEST_CONCAT(cyskalyrTest_, name)()

#define CHECK(expr) ::cyskalyr::test::check(static_cast<bool>(expr), #expr, __FILE__, __LINE__)
#define CHECK_EQ(a, b) ::cyskalyr::test::checkEq((a), (b), #a, #b, __FILE__, __LINE__)
#define REQUIRE(expr)                                                                                                  \
    do {                                                                                                               \
        if (!CHECK(expr)) {                                                                                            \
            return;                                                                                                    \
        }                                                                                                              \
    } while (0)
