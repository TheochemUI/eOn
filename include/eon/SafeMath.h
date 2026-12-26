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
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <type_traits>

#ifdef EON_HAS_RGSAFEMATH
#include <rgsafemath.h>
#endif

namespace eonc::safemath {

inline constexpr double eps = 1e-300;

[[nodiscard]] inline constexpr double safe_div(double num, double denom,
                                               double fallback = 0.0) {
  if ((denom < 0.0 ? -denom : denom) < eps) [[unlikely]] {
    return fallback;
  }
  return num / denom;
}

[[nodiscard]] inline constexpr double safe_recip(double x,
                                                 double fallback = 0.0) {
  return safe_div(1.0, x, fallback);
}

[[nodiscard]] inline double safe_acos(double x) {
  return std::acos(std::clamp(x, -1.0, 1.0));
}

[[nodiscard]] inline double safe_sqrt(double x) {
  return std::sqrt(std::max(0.0, x));
}

[[nodiscard]] inline double safe_atan_ratio(double num, double denom,
                                            double fallback = 0.0) {
  if ((denom < 0.0 ? -denom : denom) < eps) [[unlikely]] {
    return fallback;
  }
  return std::atan(num / denom);
}

/// ln(2 sinh x) for x > 0, finite for every finite x. The sinh itself
/// overflows above x = 710.
[[nodiscard]] inline double log_two_sinh(double x) {
#ifdef EON_HAS_RGSAFEMATH
  return x + rgsafemath_log1mexp(2.0 * x);
#else
  return x + std::log(-std::expm1(-2.0 * x));
#endif
}

/// ln(exp(a) + exp(b)). Minus infinity is the logarithm of an empty term.
[[nodiscard]] inline double log_add_exp(double a, double b) {
#ifdef EON_HAS_RGSAFEMATH
  return rgsafemath_log_add_exp_certified(a, b);
#else
  const double hi = a < b ? b : a;
  const double lo = a < b ? a : b;
  if (std::isinf(lo)) {
    return hi;
  }
  return hi + std::log1p(std::exp(lo - hi));
#endif
}

namespace detail {

inline constexpr int dot_bin_base = -2208;
inline constexpr int dot_bin_width = 32;
inline constexpr int dot_bin_count = 136;

[[nodiscard]] inline double quiet_nan() {
  return std::numeric_limits<double>::quiet_NaN();
}

[[nodiscard]] inline double fold_dot_bins(const double *bins) {
  double mant = 0.0;
  int exponent = 0;
  for (int bin = dot_bin_count - 1; bin >= 0; --bin) {
    const double term = bins[bin];
    if (term == 0.0) {
      continue;
    }
    int term_shift = 0;
    const double term_mant = std::frexp(term, &term_shift);
    const int term_exp = dot_bin_base + bin * dot_bin_width + term_shift;
    if (mant == 0.0) {
      mant = term_mant;
      exponent = term_exp;
      continue;
    }
    int acc_shift = 0;
    const double acc_mant = std::frexp(mant, &acc_shift);
    const int acc_exp = exponent + acc_shift;
    const int gap = acc_exp - term_exp;
    if (gap > 200) {
      continue;
    }
    if (gap < -200) {
      mant = term_mant;
      exponent = term_exp;
      continue;
    }
    if (acc_exp >= term_exp) {
      mant = acc_mant + std::ldexp(term_mant, term_exp - acc_exp);
      exponent = acc_exp;
    } else {
      mant = term_mant + std::ldexp(acc_mant, acc_exp - term_exp);
      exponent = term_exp;
    }
  }
  if (mant == 0.0) {
    return 0.0;
  }
  return std::ldexp(mant, exponent);
}

[[nodiscard]] inline double dot_scaled(const double *a, const double *b,
                                       std::size_t n) {
  bool positive_inf = false;
  bool negative_inf = false;
  for (std::size_t i = 0; i < n; ++i) {
    const double x = a[i];
    const double y = b[i];
    if (std::isnan(x) || std::isnan(y) ||
        ((std::isinf(x) || std::isinf(y)) && (x == 0.0 || y == 0.0))) {
      return quiet_nan();
    }
    if (std::isinf(x) || std::isinf(y)) {
      if (std::signbit(x) == std::signbit(y)) {
        positive_inf = true;
      } else {
        negative_inf = true;
      }
    }
  }
  if (positive_inf && negative_inf) {
    return quiet_nan();
  }
  if (positive_inf) {
    return std::numeric_limits<double>::infinity();
  }
  if (negative_inf) {
    return -std::numeric_limits<double>::infinity();
  }

  double bins[dot_bin_count] = {};
  for (std::size_t i = 0; i < n; ++i) {
    const double x = a[i];
    const double y = b[i];
    if (x == 0.0 || y == 0.0) {
      continue;
    }
    int x_exp = 0;
    int y_exp = 0;
    const double x_mant = std::frexp(x, &x_exp);
    const double y_mant = std::frexp(y, &y_exp);
    const int shifted = x_exp + y_exp - dot_bin_base;
    if (shifted < 0) {
      continue;
    }
    const int bin = shifted / dot_bin_width;
    if (bin >= dot_bin_count) {
      continue;
    }
    const int place = shifted % dot_bin_width;
    bins[bin] += std::ldexp(x_mant * y_mant, place);
  }
  return fold_dot_bins(bins);
}

[[nodiscard]] inline double norm_scaled(const double *v, std::size_t n) {
  double max_abs = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    if (std::isnan(v[i])) {
      return quiet_nan();
    }
    const double magnitude = std::abs(v[i]);
    if (magnitude > max_abs) {
      max_abs = magnitude;
    }
  }
  if (!std::isfinite(max_abs)) {
    return max_abs;
  }
  if (max_abs == 0.0) {
    return 0.0;
  }
  double sum = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const double scaled = v[i] / max_abs;
    sum += scaled * scaled;
  }
  return max_abs * std::sqrt(sum);
}

} // namespace detail

/// Dot product of `n` pairs from `a` and `b`.
/// An empty product (`n == 0`) is 0 and does not read either pointer.
/// A null pointer with `n > 0` returns a quiet NaN.
/// A build linked to rgsafemath returns `rgsafemath_dot2`.
/// The other path stays finite when the exact dot is finite and representable.
/// On that path a NaN factor, or an infinity multiplied by zero, returns a
/// quiet NaN.
/// Infinite products of one sign return that signed infinity, and both
/// signs return a quiet NaN.
[[nodiscard]] inline double safe_dot(const double *a, const double *b,
                                     std::size_t n) {
  if (n == 0) {
    return 0.0;
  }
  if (a == nullptr || b == nullptr) {
    return detail::quiet_nan();
  }
#ifdef EON_HAS_RGSAFEMATH
  return rgsafemath_dot2(a, b, n);
#else
  return detail::dot_scaled(a, b, n);
#endif
}

/// Euclidean norm of `n` entries.
/// An empty norm (`n == 0`) is 0 and does not read `v`.
/// A null pointer with `n > 0` returns a quiet NaN.
/// A finite vector keeps a finite norm when a naive sum of squares
/// overflows or underflows.
/// A NaN entry returns a quiet NaN. An infinite entry returns +infinity.
[[nodiscard]] inline double blue_norm2(const double *v, std::size_t n) {
  if (n == 0) {
    return 0.0;
  }
  if (v == nullptr) {
    return detail::quiet_nan();
  }
#ifdef EON_HAS_RGSAFEMATH
  return rgsafemath_blue_norm2(v, n);
#else
  return detail::norm_scaled(v, n);
#endif
}

} // namespace eonc::safemath

// Eigen-dependent utilities, available only when Eigen is already included.
// Include order: Eigen headers first, then SafeMath.h.
// Eigen < 5 guards Eigen/Core with EIGEN_CORE_H; Eigen >= 5 renamed the
// guard to EIGEN_CORE_MODULE_H. Accept either, or safe_normalized silently
// disappears and every consumer fails to compile against Eigen 5.
#if defined(EIGEN_CORE_H) || defined(EIGEN_CORE_MODULE_H)
namespace eonc::safemath {

namespace detail {

template <typename Derived>
[[nodiscard]] inline bool is_contiguous(const Eigen::MatrixBase<Derived> &v) {
  if constexpr (Eigen::internal::traits<Derived>::Flags &
                Eigen::DirectAccessBit) {
    const auto &ev = v.derived();
    return ev.innerStride() == 1 &&
           (ev.outerSize() <= 1 || ev.outerStride() == ev.innerSize());
  }
  return false;
}

template <typename Derived>
[[nodiscard]] double blue_norm2(const Eigen::MatrixBase<Derived> &v) {
  if (v.size() == 0) {
    return 0.0;
  }
#ifdef EON_HAS_RGSAFEMATH
  if constexpr (std::is_same_v<typename Derived::Scalar, double>) {
    if constexpr (Eigen::internal::traits<Derived>::Flags &
                  Eigen::DirectAccessBit) {
      if (is_contiguous(v)) {
        return rgsafemath_blue_norm2(v.derived().data(),
                                     static_cast<std::size_t>(v.size()));
      }
    }
    const typename Derived::PlainObject tmp = v.eval();
    return rgsafemath_blue_norm2(tmp.data(), static_cast<std::size_t>(tmp.size()));
  }
#endif
  const double max_abs = v.cwiseAbs().maxCoeff();
  if (!std::isfinite(max_abs)) {
    for (Eigen::Index col = 0; col < v.cols(); ++col) {
      for (Eigen::Index row = 0; row < v.rows(); ++row) {
        if (std::isnan(static_cast<double>(v.coeff(row, col)))) {
          return quiet_nan();
        }
      }
    }
    return max_abs;
  }
  if (max_abs == 0.0) {
    return 0.0;
  }
  return max_abs * (v / max_abs).norm();
}

} // namespace detail

/// Frobenius inner product.
/// Different shapes return a quiet NaN, including a row and a column of
/// equal length. An empty pair of the same shape returns 0.
/// A scalar other than `double` is converted to `double` first.
template <typename DerivedA, typename DerivedB>
[[nodiscard]] inline double safe_dot(const Eigen::MatrixBase<DerivedA> &a,
                                     const Eigen::MatrixBase<DerivedB> &b) {
  using ScalarA = typename DerivedA::Scalar;
  using ScalarB = typename DerivedB::Scalar;
  static_assert(std::is_floating_point_v<ScalarA> &&
                    std::is_floating_point_v<ScalarB>,
                "safe_dot requires real floating-point matrices");
  if (a.rows() != b.rows() || a.cols() != b.cols()) {
    return detail::quiet_nan();
  }
  if (a.size() == 0) {
    return 0.0;
  }
  if constexpr (std::is_same_v<ScalarA, double> &&
                std::is_same_v<ScalarB, double>) {
    constexpr bool same_order =
        ((Eigen::internal::traits<DerivedA>::Flags & Eigen::RowMajorBit) ==
         (Eigen::internal::traits<DerivedB>::Flags & Eigen::RowMajorBit));
    if (same_order || a.rows() == 1 || a.cols() == 1) {
      if constexpr ((Eigen::internal::traits<DerivedA>::Flags &
                     Eigen::DirectAccessBit) &&
                    (Eigen::internal::traits<DerivedB>::Flags &
                     Eigen::DirectAccessBit)) {
        if (detail::is_contiguous(a) && detail::is_contiguous(b)) {
          return safe_dot(a.derived().data(), b.derived().data(),
                          static_cast<std::size_t>(a.size()));
        }
      }
    }
  }
  using Dense =
      Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::ColMajor>;
  const Dense left = a.template cast<double>();
  const Dense right = b.template cast<double>();
  return safe_dot(left.data(), right.data(),
                  static_cast<std::size_t>(left.size()));
}

/// Euclidean norm of the entries, the same value as `detail::blue_norm2`.
template <typename Derived>
[[nodiscard]] inline double blue_norm2(const Eigen::MatrixBase<Derived> &v) {
  return detail::blue_norm2(v);
}

template <typename Derived>
[[nodiscard]] auto safe_normalized(const Eigen::MatrixBase<Derived> &v,
                                   double min_norm = eps) {
  using ResultType = typename Derived::PlainObject;
  const double n = detail::blue_norm2(v);
  if (!(n >= min_norm && std::isfinite(n))) [[unlikely]] {
    return ResultType::Zero(v.rows(), v.cols()).eval();
  }
  return (v / n).eval();
}

template <typename Derived>
void safe_normalize_inplace(Eigen::MatrixBase<Derived> &v,
                            double min_norm = eps) {
  const double n = detail::blue_norm2(v);
  if (!(n >= min_norm && std::isfinite(n))) [[unlikely]] {
    v.derived().setZero();
  } else {
    v.derived() /= n;
  }
}

/// Kahan §12 singularity-free angle in [0, pi] via rgsafemath SIMD Blue norm
/// (when EON_HAS_RGSAFEMATH is enabled) or scaled 2 * atan2(||u - v||, ||u +
/// v||), preserving full 53-bit precision near 0 and pi without acos loss,
/// overflow, or NaN.
template <typename DerivedA, typename DerivedB>
[[nodiscard]] double safe_angle(const Eigen::MatrixBase<DerivedA> &a,
                                const Eigen::MatrixBase<DerivedB> &b,
                                double min_norm = eps) {
#ifdef EON_HAS_RGSAFEMATH
  if constexpr (std::is_same_v<typename DerivedA::Scalar, double> &&
                std::is_same_v<typename DerivedB::Scalar, double>) {
    constexpr bool same_order =
        ((Eigen::internal::traits<DerivedA>::Flags & Eigen::RowMajorBit) ==
         (Eigen::internal::traits<DerivedB>::Flags & Eigen::RowMajorBit));
    if (a.rows() == b.rows() && a.cols() == b.cols() &&
        (same_order || a.rows() == 1 || a.cols() == 1)) {
      const double na = detail::blue_norm2(a);
      const double nb = detail::blue_norm2(b);
      if (!(na >= min_norm && nb >= min_norm && std::isfinite(na) &&
            std::isfinite(nb))) {
        return 0.0;
      }
      double ang = 0.0;
      if constexpr ((Eigen::internal::traits<DerivedA>::Flags &
                     Eigen::DirectAccessBit) &&
                    (Eigen::internal::traits<DerivedB>::Flags &
                     Eigen::DirectAccessBit)) {
        if (detail::is_contiguous(a) && detail::is_contiguous(b)) {
          ang = rgsafemath_angle_rad(a.derived().data(), b.derived().data(),
                                     static_cast<std::size_t>(a.size()));
          return std::isfinite(ang) ? ang : 0.0;
        }
      }
      const typename DerivedA::PlainObject ae = a.eval();
      const typename DerivedB::PlainObject be = b.eval();
      ang = rgsafemath_angle_rad(ae.data(), be.data(),
                                 static_cast<std::size_t>(ae.size()));
      return std::isfinite(ang) ? ang : 0.0;
    }
  }
#endif
  const double na = detail::blue_norm2(a);
  const double nb = detail::blue_norm2(b);
  if (!(na >= min_norm && nb >= min_norm && std::isfinite(na) &&
        std::isfinite(nb))) {
    return 0.0;
  }
  const auto ua = (a / na).eval();
  const auto ub = (b / nb).eval();
  return 2.0 *
         std::atan2(detail::blue_norm2(ua - ub), detail::blue_norm2(ua + ub));
}

/// Kahan §12 singularity-free acute axis angle in [0, pi/2] between unsigned
/// directions.
template <typename DerivedA, typename DerivedB>
[[nodiscard]] double safe_acute_angle(const Eigen::MatrixBase<DerivedA> &a,
                                      const Eigen::MatrixBase<DerivedB> &b,
                                      double min_norm = eps) {
#ifdef EON_HAS_RGSAFEMATH
  if constexpr (std::is_same_v<typename DerivedA::Scalar, double> &&
                std::is_same_v<typename DerivedB::Scalar, double>) {
    constexpr bool same_order =
        ((Eigen::internal::traits<DerivedA>::Flags & Eigen::RowMajorBit) ==
         (Eigen::internal::traits<DerivedB>::Flags & Eigen::RowMajorBit));
    if (a.rows() == b.rows() && a.cols() == b.cols() &&
        (same_order || a.rows() == 1 || a.cols() == 1)) {
      const double na = detail::blue_norm2(a);
      const double nb = detail::blue_norm2(b);
      if (!(na >= min_norm && nb >= min_norm && std::isfinite(na) &&
            std::isfinite(nb))) {
        return 0.0;
      }
      double ang = 0.0;
      if constexpr ((Eigen::internal::traits<DerivedA>::Flags &
                     Eigen::DirectAccessBit) &&
                    (Eigen::internal::traits<DerivedB>::Flags &
                     Eigen::DirectAccessBit)) {
        if (detail::is_contiguous(a) && detail::is_contiguous(b)) {
          ang =
              rgsafemath_acute_angle_rad(a.derived().data(), b.derived().data(),
                                         static_cast<std::size_t>(a.size()));
          return std::isfinite(ang) ? ang : 0.0;
        }
      }
      const typename DerivedA::PlainObject ae = a.eval();
      const typename DerivedB::PlainObject be = b.eval();
      ang = rgsafemath_acute_angle_rad(ae.data(), be.data(),
                                       static_cast<std::size_t>(ae.size()));
      return std::isfinite(ang) ? ang : 0.0;
    }
  }
#endif
  const double na = detail::blue_norm2(a);
  const double nb = detail::blue_norm2(b);
  if (!(na >= min_norm && nb >= min_norm && std::isfinite(na) &&
        std::isfinite(nb))) {
    return 0.0;
  }
  const auto ua = (a / na).eval();
  const auto ub = (b / nb).eval();
  const double nd = detail::blue_norm2(ua - ub);
  const double ns = detail::blue_norm2(ua + ub);
  return (nd <= ns) ? (2.0 * std::atan2(nd, ns)) : (2.0 * std::atan2(ns, nd));
}

} // namespace eonc::safemath
#endif
