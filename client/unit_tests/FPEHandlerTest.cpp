/*
** This file is part of eOn.
**
** SPDX-License-Identifier: BSD-3-Clause
**
** Copyright (c) 2010--present, eOn Development Team
** All rights reserved.
**
** Repo:
** https://github.com/TheochemUI/eOn
*/
#include "catch2/catch_amalgamated.hpp"
#include "eon/Eigen.h"
#include "eon/SafeMath.h"
#include "eon/fpe_handler.h"

#include <algorithm>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>
#include <random>
#include <stdexcept>

#if defined(__APPLE__) && defined(__x86_64__)
#include <xmmintrin.h>
#endif

// The FPE handler must not re-trap the same instruction forever. Clearing
// sticky flags alone re-executes the faulting op with trapping still enabled;
// the handler must demote the exception mask so execution proceeds with Inf.
// This is the defect that flooded multi-GB stderr streams and froze clients
// mid-saddle-search once a single divide-by-zero occurred.
//
// Also covers SafeMath guards that keep application code off the trap path.

TEST_CASE("Windows continue MxCsr sets exception masks and clears sticky flags",
          "[fpe]") {
  // Fault-time word: ZE sticky, IM/ZM/OM unmasked, DM/UM/PM masked, RZ mode.
  const std::uint32_t fault =
      (1u << 2) | (1u << 8) | (1u << 11) | (1u << 12) | (1u << 13) | (1u << 14);
  const auto masked = eonc::maskWindowsMxcsrForContinue(fault);
  REQUIRE((masked & 0x3Fu) == 0u);
  REQUIRE((masked & eonc::kWindowsMxcsrExceptionMasks) ==
          eonc::kWindowsMxcsrExceptionMasks);
  REQUIRE((masked & (1u << 13)) != 0u);
  REQUIRE((masked & (1u << 14)) != 0u);
}

TEST_CASE("enableFPE then divide-by-zero continues once (no re-trap storm)",
          "[fpe]") {
  eonc::enableFPE();

  volatile double num = 1.0;
  volatile double den = 0.0;
  volatile double result = 0.0;
  // Must not hang or abort: handler reports once and masks further ZE traps.
  result = num / den;

  REQUIRE(std::isinf(result));
  // Second div-by-zero must not re-enter a storm either (mask sticks).
  volatile double again = num / den;
  REQUIRE(std::isinf(again));

  eonc::disableFPE();
  // Restore a clean environment for later tests in the same process.
  feclearexcept(FE_ALL_EXCEPT);
}

// #DE points at the DIV. Masking MXCSR and returning re-executes it.
// The handler must step past that instruction. C++ integer division by
// zero is undefined and a compiler may delete it, so the fault is a
// real IDIV.
TEST_CASE("enableFPE integer divide does not restart the faulting instruction",
          "[fpe]") {
#if defined(_WIN32) || !(defined(__x86_64__) || defined(__i386__))
  SKIP("integer divide continue is x86 only");
#else
  eonc::enableFPE();
  int num = 1;
  int den = 0;
  int quot = -1;
  // Register constraints so the address of a memory operand cannot
  // live in eax, which the instruction itself overwrites.
  asm volatile("xorl %%edx, %%edx\n\t"
               "idivl %%ecx\n\t"
               : "=a"(quot)
               : "a"(num), "c"(den)
               : "edx", "cc");
  REQUIRE(quot == 0);
  int again = -1;
  asm volatile("xorl %%edx, %%edx\n\t"
               "idivl %%ecx\n\t"
               : "=a"(again)
               : "a"(num), "c"(den)
               : "edx", "cc");
  REQUIRE(again == 0);
  int marker = 5;
  REQUIRE(marker == 5);
  // Overflow form of #DE: the quotient does not fit in the destination.
  int lo = std::numeric_limits<int>::min();
  int minus = -1;
  int ovf = -1;
  asm volatile("cdq\n\t"
               "idivl %%ecx\n\t"
               : "=a"(ovf)
               : "a"(lo), "c"(minus)
               : "edx", "cc");
  REQUIRE(ovf == 0);
  eonc::disableFPE();
  feclearexcept(FE_ALL_EXCEPT);
#endif
}

TEST_CASE("enableFPE reports overflow and an invalid operation once", "[fpe]") {
  eonc::enableFPE();
  volatile double huge = 1.0e300;
  volatile double overflow = huge * huge;
  REQUIRE(std::isinf(overflow));
  volatile double zero = 0.0;
  volatile double invalid = zero / zero;
  REQUIRE(std::isnan(invalid));
  eonc::disableFPE();
  feclearexcept(FE_ALL_EXCEPT);
}

TEST_CASE("enableFPE steps past a prefixed integer divide", "[fpe][prefix]") {
#if defined(_WIN32) || !(defined(__x86_64__) || defined(__i386__))
  SKIP("prefixed integer divide continue is x86 only");
#else
  eonc::enableFPE();
  int num = 1;
  int den = 0;
  int quot = -1;
  asm volatile("xorl %%edx, %%edx\n\t"
               ".byte 0x66\n\t"
               "idivl %%ecx\n\t"
               : "=a"(quot)
               : "a"(num), "c"(den)
               : "edx", "cc");
  int marker = 7;
  REQUIRE(marker == 7);
  asm volatile("xorl %%edx, %%edx\n\t"
               ".byte 0x67\n\t"
               "idivl %%ecx\n\t"
               : "=a"(quot)
               : "a"(num), "c"(den)
               : "edx", "cc");
  asm volatile("xorl %%edx, %%edx\n\t"
               ".byte 0xf3\n\t"
               "idivl %%ecx\n\t"
               : "=a"(quot)
               : "a"(num), "c"(den)
               : "edx", "cc");
  asm volatile("xorl %%edx, %%edx\n\t"
               ".byte 0x48\n\t"
               "idivl %%ecx\n\t"
               : "=a"(quot)
               : "a"(num), "c"(den)
               : "edx", "cc");
  asm volatile("xorl %%edx, %%edx\n\t"
               ".byte 0x64\n\t"
               "idivl %%ecx\n\t"
               : "=a"(quot)
               : "a"(num), "c"(den)
               : "edx", "cc");
  int mem = 0;
  asm volatile("xorl %%edx, %%edx\n\t"
               "idivl %2\n\t"
               : "=a"(quot)
               : "a"(num), "m"(mem)
               : "edx", "cc");
  REQUIRE(marker == 7);
  eonc::disableFPE();
  feclearexcept(FE_ALL_EXCEPT);
#endif
}

TEST_CASE("safe_div returns fallback on zero denom without trapping",
          "[fpe][safemath]") {
  eonc::enableFPE();
  double v = eonc::safemath::safe_div(1.0, 0.0, 42.0);
  REQUIRE(v == Catch::Approx(42.0));
  v = eonc::safemath::safe_div(6.0, 2.0, -1.0);
  REQUIRE(v == Catch::Approx(3.0));
  eonc::disableFPE();
  feclearexcept(FE_ALL_EXCEPT);
}

TEST_CASE("safe_normalized returns zero for null vector under FPE traps",
          "[fpe][safemath]") {
  eonc::enableFPE();
  Eigen::Vector3d z = Eigen::Vector3d::Zero();
  Eigen::Vector3d n = eonc::safemath::safe_normalized(z);
  REQUIRE(n.norm() == Catch::Approx(0.0));
  Eigen::Vector3d u = eonc::safemath::safe_normalized(Eigen::Vector3d(3, 0, 0));
  REQUIRE(u.norm() == Catch::Approx(1.0));
  Eigen::Vector3d big =
      eonc::safemath::safe_normalized(Eigen::Vector3d(3e200, -4e200, 0.0));
  REQUIRE(big(0) == Catch::Approx(0.6).epsilon(1e-14));
  REQUIRE(big(1) == Catch::Approx(-0.8).epsilon(1e-14));
  Eigen::Vector2d a(1.0, 0.0);
  Eigen::Vector2d b(1.0, 1e-160);
  REQUIRE(eonc::safemath::safe_angle(a, b) ==
          Catch::Approx(1e-160).epsilon(1e-12));
  REQUIRE(eonc::safemath::safe_acute_angle(a, -a) ==
          Catch::Approx(0.0).margin(1e-15));
  eonc::disableFPE();
  feclearexcept(FE_ALL_EXCEPT);
}

TEST_CASE("safe_angle agrees with the arccosine away from 0 and pi",
          "[safemath]") {
  // With u = 2^-53 and n components, the cosine of two normalized vectors
  // is off by at most (2n + 4) u, and |d acos(c) / dc| = 1 / sin(theta).
  // The half-angle form is off by at most sqrt(2) (2n + 8) u. Their sum,
  // with a few u for the two library calls, stays below
  // (5n + 40) u / sin(theta).
  constexpr double u = std::numeric_limits<double>::epsilon() / 2.0;
  std::mt19937_64 gen(20001);
  std::normal_distribution<double> normal;
  for (const int n : {3, 30, 300}) {
    for (int trial = 0; trial < 200; ++trial) {
      Eigen::VectorXd a(n);
      Eigen::VectorXd b(n);
      for (int i = 0; i < n; ++i) {
        a(i) = normal(gen);
        b(i) = normal(gen);
      }
      const double angle = eonc::safemath::safe_angle(a, b);
      const double cosine = a.normalized().dot(b.normalized());
      const double bound = (5.0 * n + 40.0) * u / std::sin(angle);
      INFO("n = " << n << ", angle = " << angle << ", bound = " << bound);
      CHECK(std::abs(angle - eonc::safemath::safe_acos(cosine)) <= bound);
      CHECK(std::abs(eonc::safemath::safe_acute_angle(a, b) -
                     std::min(angle, std::numbers::pi - angle)) <= bound);
    }
  }
}

TEST_CASE("safe_angle resolves angles the cosine rounds away", "[safemath]") {
  // cos(1e-9) = 1 - 5e-19 rounds to 1, so an arccosine returns 0 and pi.
  constexpr double t = 1.0e-9;
  const Eigen::Vector2d a(1.0, 0.0);
  const Eigen::Vector2d b(std::cos(t), std::sin(t));
  REQUIRE(eonc::safemath::safe_acos(a.dot(b)) == 0.0);
  CHECK(eonc::safemath::safe_angle(a, b) == Catch::Approx(t).epsilon(1e-14));
  CHECK(std::numbers::pi - eonc::safemath::safe_angle(a, -b) ==
        Catch::Approx(t).margin(4.0 * std::numeric_limits<double>::epsilon()));
  CHECK(eonc::safemath::safe_acute_angle(a, -b) ==
        Catch::Approx(t).epsilon(1e-14));
}

TEST_CASE("log_two_sinh is ln(2 sinh x) at every size of x", "[safemath]") {
  // With u = 2^-53 the sum x + ln(1 - exp(-2x)) is off by 2u for the argument
  // of the logarithm, 2u times the logarithm and u times the result. Where
  // long double is double, the reference is off by 4u for sinh and 2u times
  // the result. The logarithm is at most x plus the result.
  constexpr double u = std::numeric_limits<double>::epsilon() / 2.0;
  for (const double x : {1e-300, 1e-8, 1e-4, 0.01, 0.3, 0.4812118250596035, 0.7,
                         1.0, 5.0, 16.0, 19.0, 700.0}) {
    const long double wide = x;
    const double exact = static_cast<double>(std::log(2.0L * std::sinh(wide)));
    INFO("x = " << x << ", exact = " << exact);
    CHECK(std::abs(eonc::safemath::log_two_sinh(x) - exact) <=
          6.0 * u * (1.0 + x + std::abs(exact)));
  }
  // exp(-2x) is far below the last bit of 1, and nothing overflows.
  std::feclearexcept(FE_ALL_EXCEPT);
  CHECK(eonc::safemath::log_two_sinh(800.0) == 800.0);
  CHECK(eonc::safemath::log_two_sinh(1e300) == 1e300);
  CHECK(std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO) == 0);
}

TEST_CASE("log_add_exp adds terms outside the range of a double",
          "[safemath]") {
  using eonc::safemath::log_add_exp;
  constexpr double u = std::numeric_limits<double>::epsilon() / 2.0;
  constexpr double empty = -std::numeric_limits<double>::infinity();
  std::feclearexcept(FE_ALL_EXCEPT);
  // e^s + 3 e^s = 4 e^s
  for (const double s : {-2000.0, -1.0, 0.0, 2000.0}) {
    const double sum = log_add_exp(s, s + std::log(3.0));
    INFO("s = " << s << ", sum = " << sum);
    CHECK(std::abs(sum - (s + std::log(4.0))) <= 6.0 * u * (2.0 + std::abs(s)));
    CHECK(log_add_exp(s + std::log(3.0), s) == sum);
  }
  // A small term is not lost against 1.
  CHECK(log_add_exp(0.0, -40.0) == Catch::Approx(std::exp(-40.0)));
  CHECK(log_add_exp(0.0, -800.0) == 0.0);
  CHECK(log_add_exp(empty, 3.0) == 3.0);
  CHECK(log_add_exp(3.0, empty) == 3.0);
  CHECK(log_add_exp(empty, empty) == empty);
  CHECK(std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO) == 0);
}

// Models the LAMMPS worker contract: client main arms traps, the forked pot
// worker must demote them before any external force eval (PairEAM::compute
// can raise FE_DIVBYZERO). Without demotion the child re-stormed under the
// old continue handler.
TEST_CASE("disableFPE demotes traps after enableFPE (worker path)",
          "[fpe][lammps]") {
#if defined(_WIN32)
  SKIP("Windows SEH path uses _controlfp_s; covered by enable/disable pair");
#elif defined(__APPLE__) && defined(__x86_64__)
  eonc::enableFPE();
  unsigned armed = _MM_GET_EXCEPTION_MASK();
  REQUIRE((armed & _MM_MASK_DIV_ZERO) == 0);
  REQUIRE((armed & _MM_MASK_INVALID) == 0);
  REQUIRE((armed & _MM_MASK_OVERFLOW) == 0);
  eonc::disableFPE();
  unsigned masked = _MM_GET_EXCEPTION_MASK();
  REQUIRE((masked & _MM_MASK_DIV_ZERO) != 0);
  REQUIRE((masked & _MM_MASK_INVALID) != 0);
  REQUIRE((masked & _MM_MASK_OVERFLOW) != 0);
  // Soft IEEE: no SIGFPE, result is Inf.
  volatile double r = 1.0 / 0.0;
  REQUIRE(std::isinf(r));
  feclearexcept(FE_ALL_EXCEPT);
#elif defined(__unix__)
  eonc::enableFPE();
#if defined(FE_DIVBYZERO)
  REQUIRE((fegetexcept() & FE_DIVBYZERO) != 0);
#endif
  eonc::disableFPE();
#if defined(FE_DIVBYZERO)
  REQUIRE((fegetexcept() & FE_DIVBYZERO) == 0);
  REQUIRE((fegetexcept() & FE_INVALID) == 0);
  REQUIRE((fegetexcept() & FE_OVERFLOW) == 0);
#endif
  // Soft IEEE: no SIGFPE, result is Inf.
  volatile double r = 1.0 / 0.0;
  REQUIRE(std::isinf(r));
  feclearexcept(FE_ALL_EXCEPT);
#else
  SKIP("fegetexcept only on glibc/unix");
#endif
}

TEST_CASE("FPEHandler::eat_fpe demotes traps for external pot scopes",
          "[fpe][lammps]") {
#if defined(_WIN32) || !defined(__unix__)
  SKIP("eat_fpe / feholdexcept path exercised on unix");
#else
  eonc::enableFPE();
#if defined(FE_DIVBYZERO)
  REQUIRE((fegetexcept() & FE_DIVBYZERO) != 0);
#endif
  {
    eonc::FPEHandler fpeh;
    fpeh.eat_fpe();
#if defined(FE_DIVBYZERO)
    REQUIRE((fegetexcept() & FE_DIVBYZERO) == 0);
    REQUIRE((fegetexcept() & FE_INVALID) == 0);
    REQUIRE((fegetexcept() & FE_OVERFLOW) == 0);
#endif
    // Non-stop environment: div-by-zero must not trap.
    volatile double r = 1.0 / 0.0;
    REQUIRE(std::isinf(r));
    fpeh.restore_fpe();
#if defined(FE_DIVBYZERO)
    REQUIRE((fegetexcept() & FE_DIVBYZERO) != 0);
#endif
  }
  eonc::disableFPE();
  feclearexcept(FE_ALL_EXCEPT);
#endif
}

// AtomicGPDimer::compute masks traps around execute. A throw must not
// leave them masked for the saddle-search catch and later force calls.
TEST_CASE("FPEGuard restores traps when the guarded call throws", "[fpe]") {
#if defined(_WIN32) || !defined(__unix__)
  SKIP("FPEGuard / feholdexcept path exercised on unix");
#else
  eonc::enableFPE();
#if defined(FE_DIVBYZERO)
  REQUIRE((fegetexcept() & FE_DIVBYZERO) != 0);
#endif
  {
    eonc::FPEGuard guard;
#if defined(FE_DIVBYZERO)
    REQUIRE((fegetexcept() & FE_DIVBYZERO) == 0);
#endif
    volatile double quiet = 1.0 / 0.0;
    REQUIRE(std::isinf(quiet));
  }
#if defined(FE_DIVBYZERO)
  REQUIRE((fegetexcept() & FE_DIVBYZERO) != 0);
#endif
  try {
    eonc::FPEGuard guard;
    throw std::runtime_error("execute");
  } catch (const std::runtime_error &) {
  }
#if defined(FE_DIVBYZERO)
  REQUIRE((fegetexcept() & FE_DIVBYZERO) != 0);
  REQUIRE((fegetexcept() & FE_INVALID) != 0);
  REQUIRE((fegetexcept() & FE_OVERFLOW) != 0);
#endif
  eonc::disableFPE();
  feclearexcept(FE_ALL_EXCEPT);
#endif
}
