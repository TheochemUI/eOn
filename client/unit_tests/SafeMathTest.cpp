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
// clang-format off
#include "eon/Eigen.h"
#include "eon/SafeMath.h"
// clang-format on

#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

#ifdef EON_HAS_RGSAFEMATH
#include <rgsafemath.h>
#endif

namespace {

bool near(double got, double want) {
  return got == Catch::Approx(want).epsilon(1e-12);
}

#ifdef EON_HAS_RGSAFEMATH
bool same_number(double got, double want) {
  if (std::isnan(got) && std::isnan(want)) {
    return true;
  }
  return got == want;
}
#endif

} // namespace

TEST_CASE("safe_dot and blue_norm2 match an ordinary product", "[safemath]") {
  const double left[] = {1.0, 2.0, 3.0};
  const double right[] = {4.0, 5.0, 6.0};
  REQUIRE(eonc::safemath::safe_dot(left, right, 3) == 32.0);
  REQUIRE(near(eonc::safemath::blue_norm2(left, 3), std::sqrt(14.0)));

  const Eigen::Vector3d a(1.0, 2.0, 3.0);
  const Eigen::Vector3d b(4.0, 5.0, 6.0);
  REQUIRE(eonc::safemath::safe_dot(a, b) == 32.0);
  REQUIRE(near(eonc::safemath::blue_norm2(a), std::sqrt(14.0)));
  REQUIRE(eonc::safemath::blue_norm2(a) ==
          eonc::safemath::detail::blue_norm2(a));

  Eigen::RowVector3d row_a(1.0, 2.0, 3.0);
  Eigen::RowVector3d row_b(4.0, 5.0, 6.0);
  REQUIRE(eonc::safemath::safe_dot(row_a, row_b) == 32.0);

  Eigen::Vector2f small(1.0f, 2.0f);
  Eigen::Vector2f small_b(3.0f, 4.0f);
  REQUIRE(eonc::safemath::safe_dot(small, small_b) == 11.0);
}

TEST_CASE("empty dots and norms are zero", "[safemath]") {
  REQUIRE(eonc::safemath::safe_dot(nullptr, nullptr, 0) == 0.0);
  REQUIRE(eonc::safemath::blue_norm2(nullptr, 0) == 0.0);

  Eigen::VectorXd empty(0);
  REQUIRE(eonc::safemath::safe_dot(empty, empty) == 0.0);
  REQUIRE(eonc::safemath::blue_norm2(empty) == 0.0);
  REQUIRE(eonc::safemath::blue_norm2(empty) ==
          eonc::safemath::detail::blue_norm2(empty));
}

TEST_CASE("a null pointer with a positive length is NaN", "[safemath]") {
  const double one[] = {1.0};
  REQUIRE(std::isnan(eonc::safemath::safe_dot(nullptr, one, 1)));
  REQUIRE(std::isnan(eonc::safemath::safe_dot(one, nullptr, 1)));
  REQUIRE(std::isnan(eonc::safemath::blue_norm2(nullptr, 1)));
}

TEST_CASE("different shapes return NaN", "[safemath]") {
  const Eigen::Vector3d column(1.0, 2.0, 3.0);
  const Eigen::RowVector3d row(1.0, 2.0, 3.0);
  REQUIRE(std::isnan(eonc::safemath::safe_dot(column, row)));

  Eigen::Matrix<double, 2, 3, Eigen::RowMajor> wide =
      Eigen::Matrix<double, 2, 3, Eigen::RowMajor>::Zero();
  Eigen::Matrix<double, 3, 2, Eigen::RowMajor> tall =
      Eigen::Matrix<double, 3, 2, Eigen::RowMajor>::Zero();
  REQUIRE(std::isnan(eonc::safemath::safe_dot(wide, tall)));
}

TEST_CASE("non-contiguous views use logical entries", "[safemath]") {
  std::vector<double> packed{1.0, 9.0, 2.0, 8.0, 3.0, 7.0};
  Eigen::Map<const Eigen::VectorXd, 0, Eigen::InnerStride<2>> strided(
      packed.data(), 3);
  const Eigen::Vector3d plain(1.0, 2.0, 3.0);
  REQUIRE(eonc::safemath::safe_dot(strided, strided) == 14.0);
  REQUIRE(eonc::safemath::safe_dot(strided, plain) == 14.0);
  REQUIRE(near(eonc::safemath::blue_norm2(strided), std::sqrt(14.0)));
  REQUIRE(eonc::safemath::blue_norm2(strided) ==
          eonc::safemath::detail::blue_norm2(strided));
}

TEST_CASE("storage order does not change a matrix dot", "[safemath]") {
  Eigen::Matrix<double, 2, 2, Eigen::RowMajor> row_major;
  Eigen::Matrix<double, 2, 2, Eigen::ColMajor> col_major;
  row_major(0, 0) = 1.0;
  row_major(0, 1) = 2.0;
  row_major(1, 0) = 3.0;
  row_major(1, 1) = 4.0;
  col_major(0, 0) = 5.0;
  col_major(0, 1) = 6.0;
  col_major(1, 0) = 7.0;
  col_major(1, 1) = 8.0;
  double expect = 0.0;
  for (int row = 0; row < 2; ++row) {
    for (int col = 0; col < 2; ++col) {
      expect += row_major(row, col) * col_major(row, col);
    }
  }
  REQUIRE(expect == 70.0);
  REQUIRE(eonc::safemath::safe_dot(row_major, col_major) == expect);
  REQUIRE(eonc::safemath::safe_dot(row_major, row_major) == 30.0);
}

TEST_CASE("large and tiny vectors keep a finite norm", "[safemath]") {
  const double huge[] = {1e200, -1e200};
  const double tiny[] = {1e-200, -1e-200};
  const double huge_norm = std::sqrt(2.0) * 1e200;
  const double tiny_norm = std::sqrt(2.0) * 1e-200;
  REQUIRE(near(eonc::safemath::blue_norm2(huge, 2), huge_norm));
  REQUIRE(near(eonc::safemath::blue_norm2(tiny, 2), tiny_norm));

  const Eigen::Vector2d huge_v(1e200, -1e200);
  const Eigen::Vector2d tiny_v(1e-200, -1e-200);
  REQUIRE(near(eonc::safemath::blue_norm2(huge_v), huge_norm));
  REQUIRE(near(eonc::safemath::blue_norm2(tiny_v), tiny_norm));
  REQUIRE(eonc::safemath::blue_norm2(huge_v) ==
          eonc::safemath::detail::blue_norm2(huge_v));
  REQUIRE(eonc::safemath::blue_norm2(tiny_v) ==
          eonc::safemath::detail::blue_norm2(tiny_v));
}

#ifndef EON_HAS_RGSAFEMATH
TEST_CASE("fallback dot stays finite when huge products cancel", "[safemath]") {
  const double left[] = {1e155, -1e155, 4.0};
  const double right[] = {1e155, 1e155, 1.5};
  REQUIRE(near(eonc::safemath::safe_dot(left, right, 3), 6.0));

  const Eigen::Vector3d a(1e155, -1e155, 4.0);
  const Eigen::Vector3d b(1e155, 1e155, 1.5);
  REQUIRE(near(eonc::safemath::safe_dot(a, b), 6.0));

  const double cancel_a[] = {1e200, -1e200};
  const double cancel_b[] = {1e200, 1e200};
  REQUIRE(eonc::safemath::safe_dot(cancel_a, cancel_b, 2) == 0.0);
}
#else
TEST_CASE("huge products follow rgsafemath_dot2", "[safemath]") {
  const double left[] = {1e155, -1e155, 4.0};
  const double right[] = {1e155, 1e155, 1.5};
  REQUIRE(same_number(eonc::safemath::safe_dot(left, right, 3),
                      rgsafemath_dot2(left, right, 3)));

  const Eigen::Vector3d a(1e155, -1e155, 4.0);
  const Eigen::Vector3d b(1e155, 1e155, 1.5);
  REQUIRE(same_number(eonc::safemath::safe_dot(a, b),
                      rgsafemath_dot2(a.data(), b.data(), 3)));

  const double cancel_a[] = {1e200, -1e200};
  const double cancel_b[] = {1e200, 1e200};
  REQUIRE(same_number(eonc::safemath::safe_dot(cancel_a, cancel_b, 2),
                      rgsafemath_dot2(cancel_a, cancel_b, 2)));
}
#endif

#ifndef EON_HAS_RGSAFEMATH
TEST_CASE("non-finite entries follow the documented dot and norm",
          "[safemath]") {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  const double with_nan[] = {1.0, nan};
  const double ones[] = {1.0, 1.0};
  REQUIRE(std::isnan(eonc::safemath::safe_dot(with_nan, ones, 2)));
  REQUIRE(std::isnan(eonc::safemath::blue_norm2(with_nan, 2)));

  const double positive[] = {inf, 2.0};
  const double negative[] = {-3.0, 4.0};
  REQUIRE(eonc::safemath::safe_dot(positive, negative, 2) == -inf);
  REQUIRE(eonc::safemath::blue_norm2(positive, 2) == inf);

  const double both[] = {inf, -inf};
  const double unit[] = {1.0, 1.0};
  REQUIRE(std::isnan(eonc::safemath::safe_dot(both, unit, 2)));

  const double zero[] = {0.0, 1.0};
  REQUIRE(std::isnan(eonc::safemath::safe_dot(positive, zero, 2)));

  const Eigen::Vector2d inf_then_nan(inf, nan);
  const Eigen::Vector2d nan_then_inf(nan, inf);
  const Eigen::Vector2d lone_inf(inf, 2.0);
  REQUIRE(std::isnan(eonc::safemath::blue_norm2(inf_then_nan)));
  REQUIRE(std::isnan(eonc::safemath::blue_norm2(nan_then_inf)));
  REQUIRE(eonc::safemath::blue_norm2(lone_inf) == inf);

  Eigen::Matrix2d matrix_inf_nan;
  matrix_inf_nan << inf, 2.0, 3.0, nan;
  Eigen::MatrixXd host = Eigen::MatrixXd::Zero(3, 3);
  host(1, 1) = inf;
  host(2, 2) = nan;
  REQUIRE(std::isnan(eonc::safemath::blue_norm2(matrix_inf_nan)));
  REQUIRE(std::isnan(eonc::safemath::blue_norm2(host.block<2, 2>(1, 1))));
  matrix_inf_nan(1, 1) = 4.0;
  REQUIRE(eonc::safemath::blue_norm2(matrix_inf_nan) == inf);
  REQUIRE(eonc::safemath::blue_norm2(host.block<2, 2>(0, 0)) == inf);
}
#else
TEST_CASE("non-finite entries follow rgsafemath", "[safemath]") {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  const double with_nan[] = {1.0, nan};
  const double ones[] = {1.0, 1.0};
  REQUIRE(same_number(eonc::safemath::safe_dot(with_nan, ones, 2),
                      rgsafemath_dot2(with_nan, ones, 2)));
  REQUIRE(same_number(eonc::safemath::blue_norm2(with_nan, 2),
                      rgsafemath_blue_norm2(with_nan, 2)));

  const double positive[] = {inf, 2.0};
  const double negative[] = {-3.0, 4.0};
  REQUIRE(same_number(eonc::safemath::safe_dot(positive, negative, 2),
                      rgsafemath_dot2(positive, negative, 2)));
  REQUIRE(same_number(eonc::safemath::blue_norm2(positive, 2),
                      rgsafemath_blue_norm2(positive, 2)));

  const Eigen::Vector2d inf_then_nan(inf, nan);
  const Eigen::Vector2d nan_then_inf(nan, inf);
  const Eigen::Vector2d lone_inf(inf, 2.0);
  REQUIRE(std::isnan(eonc::safemath::blue_norm2(inf_then_nan)));
  REQUIRE(std::isnan(eonc::safemath::blue_norm2(nan_then_inf)));
  REQUIRE(eonc::safemath::blue_norm2(lone_inf) == inf);

  Eigen::Matrix2d matrix_inf_nan;
  matrix_inf_nan << inf, 2.0, 3.0, nan;
  Eigen::MatrixXd host = Eigen::MatrixXd::Zero(3, 3);
  host(1, 1) = inf;
  host(2, 2) = nan;
  REQUIRE(std::isnan(eonc::safemath::blue_norm2(matrix_inf_nan)));
  REQUIRE(std::isnan(eonc::safemath::blue_norm2(host.block<2, 2>(1, 1))));
  matrix_inf_nan(1, 1) = 4.0;
  REQUIRE(eonc::safemath::blue_norm2(matrix_inf_nan) == inf);
  REQUIRE(eonc::safemath::blue_norm2(host.block<2, 2>(0, 0)) == inf);
}
#endif

#ifdef EON_HAS_RGSAFEMATH
TEST_CASE("contiguous doubles match rgsafemath", "[safemath]") {
  const double left[] = {1.0, -2.0, 3.5, 1e-8};
  const double right[] = {4.0, 5.0, -6.0, 2.0};
  REQUIRE(same_number(eonc::safemath::safe_dot(left, right, 4),
                      rgsafemath_dot2(left, right, 4)));
  REQUIRE(same_number(eonc::safemath::blue_norm2(left, 4),
                      rgsafemath_blue_norm2(left, 4)));

  const Eigen::Vector4d a(1.0, -2.0, 3.5, 1e-8);
  const Eigen::Vector4d b(4.0, 5.0, -6.0, 2.0);
  REQUIRE(same_number(eonc::safemath::safe_dot(a, b),
                      rgsafemath_dot2(a.data(), b.data(), 4)));
  REQUIRE(same_number(eonc::safemath::blue_norm2(a),
                      rgsafemath_blue_norm2(a.data(), 4)));
}
#endif
