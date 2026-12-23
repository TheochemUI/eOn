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
    return max_abs;
  }
  if (max_abs == 0.0) {
    return 0.0;
  }
  return max_abs * (v / max_abs).norm();
}

} // namespace detail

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
/// (when EON_HAS_RGSAFEMATH is enabled) or scaled 2 * atan2(||u - v||, ||u + v||),
/// preserving full 53-bit precision near 0 and pi without acos loss, overflow, or NaN.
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
  return 2.0 * std::atan2(detail::blue_norm2(ua - ub),
                          detail::blue_norm2(ua + ub));
}

/// Kahan §12 singularity-free acute axis angle in [0, pi/2] between unsigned directions.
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
          ang = rgsafemath_acute_angle_rad(a.derived().data(),
                                           b.derived().data(),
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
