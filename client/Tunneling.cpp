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
**
** The half-ring springs, the banded ring Hessian and the friction bath
** are adapted from i-PI under the MIT licence.
** i-PI Copyright (C) 2014-2015 i-PI developers
** Algorithms implemented by Yair Litman and Mariana Rossi, 2017.
** Friction bath: J. Chem. Phys. 156, 194106 (2022).
*/
#include "eon/Tunneling.h"
#include "eon/EonLogger.h"
#include "eon/LowestEigenmode.h"
#include "eon/MinModeSaddleSearch.h"
#include "eon/Parameters.h"
#include "eon/PotentialOwner.h"
#include "eon/RingPolymerPotential.h"
#include "eon/SafeMath.h"

#include <Eigen/Eigenvalues>
#include <Eigen/LU>
#include <Eigen/QR>

#include "RingLapackConfig.h"
#ifdef EON_RING_LAPACK_MODULE
#include "eon/DynLib.h"
#include <filesystem>
#endif

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <deque>
#include <limits>
#include <numbers>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <utility>

namespace eonc::tunneling {

namespace {
BatchPotential ownedEvaluation(const BatchPotential &fallback,
                               const RateInstantonOptions &options,
                               long scratch, long beadCount = 0) {
  if (!options.ownedPotential)
    return fallback;
  return [owned = options.ownedPotential, scratch,
          beadCount](const std::vector<VectorXd> &q, std::vector<double> &v,
                     std::vector<VectorXd> &g) {
    std::vector<long> owners(q.size(), scratch);
    if (beadCount > 0)
      for (size_t j = 0; j < q.size(); ++j)
        owners[j] = static_cast<long>(j % static_cast<size_t>(beadCount));
    owned(q, v, g, owners);
  };
}
} // namespace

double massWeightedDistance(const Matter &a, const Matter &b) {
  if (a.numberOfAtoms() != b.numberOfAtoms()) {
    throw std::invalid_argument("the structures hold different atom counts");
  }
  const AtomMatrix dr = a.pbc(b.getPositions() - a.getPositions());
  const auto mass = a.getMasses();
  double sum = 0.0;
  for (long i = 0; i < a.numberOfAtoms(); ++i) {
    if (mass(i) <= 0.0) {
      throw std::invalid_argument(
          "every atom needs a positive mass for a mass-weighted path");
    }
    sum += mass(i) * dr.row(i).squaredNorm();
  }
  return std::sqrt(sum);
}

std::vector<double>
massWeightedPath(const std::vector<std::shared_ptr<Matter>> &band) {
  std::vector<double> s{0.0};
  s.reserve(band.size());
  for (size_t i = 1; i < band.size(); ++i) {
    s.push_back(s.back() + massWeightedDistance(*band[i - 1], *band[i]));
  }
  return s;
}

Profile::Profile(std::vector<double> s, std::vector<double> v)
    : s_(std::move(s)),
      v_(std::move(v)),
      m_(s_.size(), 0.0) {
  const size_t n = s_.size();
  if (n < 2 || v_.size() != n) {
    throw std::invalid_argument(
        "a profile needs matching s and V with two points or more");
  }
  for (size_t k = 1; k < n; ++k) {
    if (!(s_[k] > s_[k - 1])) {
      throw std::invalid_argument(
          "the path coordinate must increase along the band");
    }
  }
  for (size_t k = 1; k + 1 < n; ++k) {
    const double h0 = s_[k] - s_[k - 1];
    const double h1 = s_[k + 1] - s_[k];
    const double d0 = (v_[k] - v_[k - 1]) / h0;
    const double d1 = (v_[k + 1] - v_[k]) / h1;
    if (d0 * d1 <= 0.0) {
      m_[k] = 0.0;
    } else {
      const double w1 = 2.0 * h1 + h0;
      const double w2 = h1 + 2.0 * h0;
      m_[k] = (w1 + w2) / (w1 / d0 + w2 / d1);
    }
  }
}

double Profile::operator()(double x) const {
  x = std::clamp(x, s_.front(), s_.back());
  auto it = std::upper_bound(s_.begin(), s_.end(), x);
  size_t k = static_cast<size_t>(std::distance(s_.begin(), it));
  k = std::clamp<size_t>(k == 0 ? 0 : k - 1, 0, s_.size() - 2);
  const double h = s_[k + 1] - s_[k];
  const double t = (x - s_[k]) / h;
  const double t2 = t * t;
  const double t3 = t2 * t;
  return (2 * t3 - 3 * t2 + 1) * v_[k] + (t3 - 2 * t2 + t) * h * m_[k] +
         (-2 * t3 + 3 * t2) * v_[k + 1] + (t3 - t2) * h * m_[k + 1];
}

double wellCurvature(const Profile &p, bool leftEnd) {
  return 2.0 * wellFit(p, leftEnd)[0];
}

std::array<double, 2> wellFit(const Profile &p, bool leftEnd) {
  const auto &s = p.s();
  const auto &v = p.v();
  const size_t n = s.size();
  const double top = *std::max_element(v.begin(), v.end());
  const double floor = leftEnd ? v.front() : v.back();
  const double half = 0.5 * (top - floor);
  // Sums for the normal equations of y = a x^2 + b x^3.
  double s44 = 0, s45 = 0, s55 = 0, sy2 = 0, sy3 = 0;
  size_t used = 0;
  for (size_t j = 1; j < n; ++j) {
    const size_t i = leftEnd ? j : n - 1 - j;
    const double x = leftEnd ? s[i] - s.front() : s.back() - s[i];
    const double y = v[i] - floor;
    if (y > half) {
      break;
    }
    const double x2 = x * x;
    s44 += x2 * x2;
    s45 += x2 * x2 * x;
    s55 += x2 * x2 * x2;
    sy2 += y * x2;
    sy3 += y * x2 * x;
    ++used;
  }
  if (used == 0) {
    // The next image already stands above half the barrier: the parabola
    // through it is all the band says about this well.
    const size_t i = leftEnd ? 1 : n - 2;
    const double x = leftEnd ? s[i] - s.front() : s.back() - s[i];
    return {(v[i] - floor) / (x * x), 0.0};
  }
  if (used == 1) {
    return {sy2 / s44, 0.0};
  }
  const double det = s44 * s55 - s45 * s45;
  return {(sy2 * s55 - sy3 * s45) / det, (sy3 * s44 - sy2 * s45) / det};
}

double hbarOmega(double curvature) {
  if (!(curvature > 0.0)) {
    throw std::invalid_argument("a well needs a positive curvature");
  }
  return kHbar * std::sqrt(curvature);
}

double wkbAction(const Profile &p, double energy, int points) {
  const double a = p.s().front();
  const double b = p.s().back();
  const double h = (b - a) / (points - 1);
  double sum = 0.0;
  for (int i = 0; i < points; ++i) {
    const double gap = p(a + i * h) - energy;
    const double f = gap > 0.0 ? std::sqrt(2.0 * gap) : 0.0;
    sum += (i == 0 || i == points - 1) ? 0.5 * f : f;
  }
  return sum * h / kHbar;
}

double Splitting::asymmetry() const {
  return delta + 0.5 * (hwProduct - hwReactant);
}

double Splitting::tlsEnergy() const { return std::hypot(asymmetry(), delta0); }

Splitting wkbSplitting(const Profile &p, double hwReactant, double hwProduct) {
  const auto &v = p.v();
  Splitting out;
  const double top = *std::max_element(v.begin(), v.end());
  out.delta = v.back() - v.front();
  out.barrier = top - v.front();
  out.hwReactant = hwReactant;
  out.hwProduct = hwProduct;
  out.referenceEnergy =
      std::max(v.front() + 0.5 * hwReactant, v.back() + 0.5 * hwProduct);
  out.action = wkbAction(p, out.referenceEnergy);
  const double hw = std::sqrt(hwReactant * hwProduct);
  out.delta0 = hw / std::numbers::pi * std::exp(-out.action);
  out.deepWells =
      (top - v.front()) > hwReactant && (top - v.back()) > hwProduct;
  return out;
}

namespace {

std::vector<double> arcLengths(const std::vector<VectorXd> &path) {
  std::vector<double> s(path.size(), 0.0);
  for (size_t k = 1; k < path.size(); ++k) {
    s[k] = s[k - 1] + (path[k] - path[k - 1]).norm();
  }
  return s;
}

VectorXd atArcLength(const std::vector<VectorXd> &path,
                     const std::vector<double> &s, double target) {
  const auto it = std::upper_bound(s.begin(), s.end(), target);
  const size_t k = std::clamp<size_t>(
      static_cast<size_t>(std::distance(s.begin(), it)), 1, path.size() - 1);
  const double seg = s[k] - s[k - 1];
  const double t = seg > 0.0 ? (target - s[k - 1]) / seg : 0.0;
  return path[k - 1] + std::clamp(t, 0.0, 1.0) * (path[k] - path[k - 1]);
}

// Crossings V(s) = e nearest the barrier top, one on each side.
std::pair<double, double> turningPoints(const Profile &p, double sTop,
                                        double energy) {
  const double s0 = p.s().front();
  const double s1 = p.s().back();
  auto cross = [&](double from, double to) {
    const int steps = 2000;
    double a = from;
    double b = to;
    for (int k = 1; k <= steps; ++k) {
      const double sk = from + (to - from) * static_cast<double>(k) / steps;
      if (p(sk) <= energy) {
        a = from + (to - from) * static_cast<double>(k - 1) / steps;
        b = sk;
        break;
      }
      if (k == steps) {
        return to;
      }
    }
    for (int k = 0; k < 60; ++k) {
      const double m = 0.5 * (a + b);
      if (p(m) > energy) {
        a = m;
      } else {
        b = m;
      }
    }
    return 0.5 * (a + b);
  };
  return {cross(sTop, s0), cross(sTop, s1)};
}

// int_{s-}^{s+} ds / sqrt(2 (V - E)). The cosine substitution keeps the
// integrand finite at the turning points. Optional tables are the running
// integral and the arc length at the end of each panel.
double halfPeriod(const Profile &p, double sMinus, double sPlus, double energy,
                  std::vector<double> *cumulative = nullptr,
                  std::vector<double> *positions = nullptr) {
  const int panels = 4000;
  const double mid = 0.5 * (sMinus + sPlus);
  const double half = 0.5 * (sPlus - sMinus);
  double total = 0.0;
  if (cumulative != nullptr) {
    cumulative->assign(1, 0.0);
    positions->assign(1, sMinus);
  }
  for (int k = 0; k < panels; ++k) {
    const double phi =
        std::numbers::pi * (static_cast<double>(k) + 0.5) / panels;
    const double s = mid - half * std::cos(phi);
    const double under = 2.0 * (p(s) - energy);
    const double integrand =
        half * std::sin(phi) / std::sqrt(std::max(under, 1e-300));
    total += integrand * std::numbers::pi / panels;
    if (cumulative != nullptr) {
      cumulative->push_back(total);
      positions->push_back(
          mid - half * std::cos(std::numbers::pi * (k + 1.0) / panels));
    }
  }
  return total;
}

} // namespace

std::vector<VectorXd> ringFromPath(const std::vector<VectorXd> &path,
                                   const std::vector<double> &energies,
                                   double betaHbar, long beads,
                                   RingSeed *seed) {
  if (path.size() < 3 || path.size() != energies.size() || beads < 4 ||
      !(betaHbar > 0.0)) {
    throw std::invalid_argument(
        "ringFromPath: a path of at least three points with energies, "
        "N >= 4 and beta hbar > 0");
  }
  const long width = path.front().size();
  for (const auto &q : path) {
    if (q.size() != width) {
      throw std::invalid_argument("ringFromPath: the path changes dimension");
    }
  }
  const std::vector<double> s = arcLengths(path);
  const Profile profile(s, energies);
  double sTop = s.front();
  double vTop = -std::numeric_limits<double>::infinity();
  const int grid = 4000;
  for (int k = 0; k <= grid; ++k) {
    const double sk =
        s.front() + (s.back() - s.front()) * static_cast<double>(k) / grid;
    if (profile(sk) > vTop) {
      vTop = profile(sk);
      sTop = sk;
    }
  }
  const double vLow = std::max(energies.front(), energies.back());
  if (!(vTop > vLow)) {
    throw std::invalid_argument("ringFromPath: the path has no barrier");
  }
  auto period = [&](double energy) {
    const auto [sMinus, sPlus] = turningPoints(profile, sTop, energy);
    return 2.0 * halfPeriod(profile, sMinus, sPlus, energy);
  };
  // The crossover along the path from a parabola through the three input
  // points around the barrier top, not from the interpolant, whose slope is
  // clamped to zero at the top node.
  {
    size_t top = 0;
    for (size_t k = 1; k < energies.size(); ++k) {
      if (energies[k] > energies[top]) {
        top = k;
      }
    }
    if (top == 0 || top + 1 == energies.size()) {
      throw std::invalid_argument(
          "ringFromPath: the barrier top is an end of the path");
    }
    const double h1 = s[top] - s[top - 1], h2 = s[top + 1] - s[top];
    const double curvature =
        2.0 *
        (h1 * energies[top + 1] - (h1 + h2) * energies[top] +
         h2 * energies[top - 1]) /
        (h1 * h2 * (h1 + h2));
    if (!(curvature < 0.0)) {
      throw std::invalid_argument("ringFromPath: no curvature at the top");
    }
    const double tc = kHbar * std::sqrt(-curvature) / (2.0 * std::numbers::pi);
    if (!(kHbar / betaHbar < tc)) {
      throw std::invalid_argument(
          "ringFromPath: the temperature is at or above the crossover along "
          "this path");
    }
  }
  // Orbit energies on a geometric grid above the lower end: the period
  // grows only logarithmically as E approaches a well bottom. The period
  // need not fall monotonically with E: a shoulder on the path, where V'
  // nearly vanishes away from a well, makes it spike, and a bisection over
  // the whole range then converges onto the spike for every beta hbar it
  // spans. Every crossing of beta hbar on the grid is refined, and the
  // one kept minimises theta(E) + beta E, theta = 2 x the WKB action: it
  // dominates the steepest-descent integral the instanton evaluates.
  const double span = vTop - vLow;
  const double eBottom = vLow + 1e-14 * span;
  // Geometric in the distance from the top over the upper half, where a
  // flat-topped barrier keeps the crossing within a small fraction of the
  // span, and geometric in the height above the lower end over the lower
  // half, where the period diverges only logarithmically.
  constexpr int kHalf = 200;
  constexpr int kScan = 2 * kHalf + 1;
  std::vector<double> levels(kScan + 1);
  std::vector<double> gap(kScan + 1);
  for (int k = 0; k <= kHalf; ++k) {
    const double u = static_cast<double>(k) / kHalf;
    levels[static_cast<size_t>(k)] =
        vTop - span * std::pow(10.0, -9.0 + u * (9.0 + std::log10(0.5)));
    levels[static_cast<size_t>(kScan - k)] =
        vLow + span * std::pow(10.0, -14.0 + u * (14.0 + std::log10(0.5)));
  }
  for (int k = 0; k <= kScan; ++k) {
    gap[static_cast<size_t>(k)] =
        period(levels[static_cast<size_t>(k)]) - betaHbar;
  }
  const double beta = betaHbar / kHbar;
  double energy = eBottom;
  double best = std::numeric_limits<double>::infinity();
  for (int k = 0; k < kScan; ++k) {
    double a = levels[static_cast<size_t>(k)];
    double b = levels[static_cast<size_t>(k + 1)];
    double ga = gap[static_cast<size_t>(k)];
    if ((ga > 0.0) == (gap[static_cast<size_t>(k + 1)] > 0.0)) {
      continue;
    }
    for (int it = 0; it < 200 && std::abs(a - b) > 1e-15 * span; ++it) {
      const double m = vLow + std::sqrt((a - vLow) * (b - vLow));
      const double gm = period(m) - betaHbar;
      if ((gm > 0.0) == (ga > 0.0)) {
        a = m;
        ga = gm;
      } else {
        b = m;
      }
    }
    const double root = 0.5 * (a + b);
    // A bracket around a jump of the turning point refines onto the jump,
    // where the period is not beta hbar.
    if (!(std::abs(period(root) - betaHbar) <= 1e-6 * betaHbar)) {
      continue;
    }
    const double w = 2.0 * wkbAction(profile, root) + beta * root;
    if (w < best) {
      best = w;
      energy = root;
    }
  }
  // With no crossing the path does not reach a long enough orbit; the
  // lowest one it holds is the start.
  if (seed != nullptr) {
    seed->energy = energy;
    seed->period = period(energy);
    seed->pathLow = vLow;
    seed->reached = std::abs(seed->period - betaHbar) <= 1e-6 * betaHbar;
  }
  const auto [sMinus, sPlus] = turningPoints(profile, sTop, energy);
  std::vector<double> tau;
  std::vector<double> pos;
  const double half = halfPeriod(profile, sMinus, sPlus, energy, &tau, &pos);
  if (tau.size() < 2 || tau.size() != pos.size()) {
    throw std::invalid_argument("ringFromPath: the orbit has no length");
  }
  // Bead j sits at imaginary time j * beta hbar / N on the way from the
  // reactant-side turning point to the other side. The return repeats it.
  std::vector<VectorXd> ring(static_cast<size_t>(beads), VectorXd::Zero(width));
  for (long j = 0; j <= beads / 2; ++j) {
    const double t =
        std::min(half, half * 2.0 * static_cast<double>(j) / beads);
    const auto it = std::upper_bound(tau.begin(), tau.end(), t);
    const size_t k = std::clamp<size_t>(
        static_cast<size_t>(std::distance(tau.begin(), it)), 1, tau.size() - 1);
    const double seg = tau[k] - tau[k - 1];
    const double w = seg > 0.0 ? (t - tau[k - 1]) / seg : 0.0;
    const double sj =
        pos[k - 1] + std::clamp(w, 0.0, 1.0) * (pos[k] - pos[k - 1]);
    ring[static_cast<size_t>(j)] = atArcLength(path, s, sj);
    if (j > 0 && j < beads - j) {
      ring[static_cast<size_t>(beads - j)] = ring[static_cast<size_t>(j)];
    }
  }
  return ring;
}

double wkbLogRateAlongPath(const Profile &profile, double beta,
                           double hwReactant) {
  if (!(beta > 0.0) || !(hwReactant > 0.0)) {
    throw std::invalid_argument(
        "wkbLogRateAlongPath: beta and hbar omega must be positive");
  }
  const double vReactant = profile.v().front();
  const double s0 = profile.s().front();
  const double s1 = profile.s().back();
  double vTop = vReactant;
  double sTop = s0;
  const int grid = 2000;
  for (int k = 0; k <= grid; ++k) {
    const double sk = s0 + (s1 - s0) * static_cast<double>(k) / grid;
    const double vk = profile(sk);
    if (vk >= vTop) {
      vTop = vk;
      sTop = sk;
    }
  }
  const double barrier = vTop - vReactant;
  if (!(barrier > 0.0)) {
    throw std::invalid_argument(
        "wkbLogRateAlongPath: no barrier above the reactant");
  }
  double ds = 1e-3 * (s1 - s0);
  ds = std::min(ds, std::min(sTop - s0, s1 - sTop));
  if (!(ds > 0.0)) {
    throw std::invalid_argument(
        "wkbLogRateAlongPath: the barrier top is at an end of the path");
  }
  const double curvature =
      std::max(1e-12, -(profile(sTop + ds) - 2.0 * vTop + profile(sTop - ds)) /
                          (ds * ds));
  const double hwBarrier = kHbar * std::sqrt(curvature);
  // int P(E) exp(-beta E) dE from the reactant up to where the Boltzmann
  // factor has died. E is measured from the reactant.
  const double eMax = barrier + 40.0 / beta;
  const int points = 600;
  double logTerms = -std::numeric_limits<double>::infinity();
  double prevLog = -std::numeric_limits<double>::infinity();
  double prevE = 0.0;
  for (int k = 0; k <= points; ++k) {
    const double energy = eMax * static_cast<double>(k) / points;
    double theta = 0.0;
    if (energy < barrier) {
      theta = wkbAction(profile, vReactant + energy);
    } else {
      theta = -std::numbers::pi * (energy - barrier) / hwBarrier;
    }
    const double logP =
        theta > 20.0 ? -2.0 * theta : -std::log1p(std::exp(2.0 * theta));
    const double logF = logP - beta * energy;
    if (k > 0) {
      const double segment = std::log(0.5 * (energy - prevE)) +
                             safemath::log_add_exp(prevLog, logF);
      logTerms = safemath::log_add_exp(logTerms, segment);
    }
    prevLog = logF;
    prevE = energy;
  }
  const double logFlux = logTerms - std::log(2.0 * std::numbers::pi * kHbar);
  return logFlux + safemath::log_two_sinh(0.5 * beta * hwReactant);
}

Profile bandProfile(const std::vector<std::shared_ptr<Matter>> &band,
                    double referenceEnergy) {
  std::vector<double> v;
  v.reserve(band.size());
  for (const auto &image : band) {
    v.push_back(image->getPotentialEnergy() - referenceEnergy);
  }
  return Profile(massWeightedPath(band), std::move(v));
}

Splitting bandSplitting(const std::vector<std::shared_ptr<Matter>> &band,
                        double referenceEnergy) {
  const Profile p = bandProfile(band, referenceEnergy);
  return wkbSplitting(p, hbarOmega(wellCurvature(p, true)),
                      hbarOmega(wellCurvature(p, false)));
}

bool singleBarrier(const Profile &p) {
  const auto &v = p.v();
  long peaks = 0;
  long valleys = 0;
  int last = 0;
  for (size_t k = 1; k < v.size(); ++k) {
    const int step = v[k] > v[k - 1] ? 1 : (v[k] < v[k - 1] ? -1 : 0);
    if (step == 0) {
      continue;
    }
    peaks += (last == 1 && step == -1) ? 1 : 0;
    valleys += (last == -1 && step == 1) ? 1 : 0;
    last = step;
  }
  return peaks == 1 && valleys == 0;
}

namespace {

// Symmetric positive-definite pentadiagonal (bandwidth-2) LDL^T factorisation
// and triangular solve, O(n) time and O(n) storage with zero fill-in.
struct PentadiagonalLdlt {
  long n = 0;
  std::vector<double> d;
  std::vector<double> l1;
  std::vector<double> l2;

  bool factor(const Eigen::VectorXd &diag, double off1, double off2) {
    n = diag.size();
    d.assign(static_cast<size_t>(n), 0.0);
    l1.assign(static_cast<size_t>(n), 0.0);
    l2.assign(static_cast<size_t>(n), 0.0);
    for (long i = 0; i < n; ++i) {
      const auto ui = static_cast<size_t>(i);
      double di = diag(i);
      if (i >= 1) {
        di -= l1[ui - 1] * l1[ui - 1] * d[ui - 1];
      }
      if (i >= 2) {
        di -= l2[ui - 2] * l2[ui - 2] * d[ui - 2];
      }
      if (!(di > 0.0) || !std::isfinite(di)) {
        return false;
      }
      d[ui] = di;
      const double invD = 1.0 / di;
      if (i + 1 < n) {
        double s1 = off1;
        if (i >= 1) {
          s1 -= l2[ui - 1] * l1[ui - 1] * d[ui - 1];
        }
        l1[ui] = s1 * invD;
      }
      if (i + 2 < n) {
        l2[ui] = off2 * invD;
      }
    }
    return true;
  }

  void solve(const Eigen::VectorXd &rhs, Eigen::VectorXd &out) const {
    out.resize(n);
    for (long i = 0; i < n; ++i) {
      const auto ui = static_cast<size_t>(i);
      double yi = rhs(i);
      if (i >= 1) {
        yi -= l1[ui - 1] * out(i - 1);
      }
      if (i >= 2) {
        yi -= l2[ui - 2] * out(i - 2);
      }
      out(i) = yi;
    }
    for (long i = 0; i < n; ++i) {
      out(i) /= d[static_cast<size_t>(i)];
    }
    for (long i = n - 1; i >= 0; --i) {
      const auto ui = static_cast<size_t>(i);
      double xi = out(i);
      if (i + 1 < n) {
        xi -= l1[ui] * out(i + 1);
      }
      if (i + 2 < n) {
        xi -= l2[ui] * out(i + 2);
      }
      out(i) = xi;
    }
  }
};

struct LowestTwoStates {
  double e0 = 0.0;
  double e1 = 0.0;
  Eigen::VectorXd u0;
  Eigen::VectorXd u1;
};

void applyPentadiagonal(const Eigen::VectorXd &diag, double off1, double off2,
                        const Eigen::VectorXd &x, Eigen::VectorXd &y) {
  const long n = diag.size();
  y.resize(n);
  for (long i = 0; i < n; ++i) {
    double yi = diag(i) * x(i);
    if (i >= 1) {
      yi += off1 * x(i - 1);
    }
    if (i + 1 < n) {
      yi += off1 * x(i + 1);
    }
    if (i >= 2) {
      yi += off2 * x(i - 2);
    }
    if (i + 2 < n) {
      yi += off2 * x(i + 2);
    }
    y(i) = yi;
  }
}

// Block shift-invert Lanczos on the SPD pentadiagonal operator A = H - vMin I,
// with Rayleigh-Ritz on A itself. The four starting vectors span both local
// well ground states plus global nodeless and odd modes so symmetric or nearly
// degenerate double wells and multi-well profiles cannot miss either state.
std::optional<LowestTwoStates>
dvrLowestTwoBanded(const Eigen::VectorXd &diag, double off1, double off2,
                   double c, double lo, double h, double sReactant,
                   double sProduct, double ellR, double ellP) {
  const long n = diag.size();
  PentadiagonalLdlt ldlt;
  if (!ldlt.factor(diag, off1, off2)) {
    return std::nullopt;
  }

  constexpr long kBlockSize = 4;
  const long maxDim = std::min<long>(n, 128);
  Eigen::MatrixXd q(n, maxDim);
  Eigen::MatrixXd aq(n, maxDim);
  long m = 0;

  auto appendOrthonormal = [&](Eigen::VectorXd &w, double refNorm) -> bool {
    if (m >= maxDim || !(refNorm > 0.0) || !w.allFinite()) {
      return false;
    }
    if (m > 0) {
      // Twice-applied Gram-Schmidt (DGKS) preserves orthogonality to machine
      // precision across block Krylov steps.
      for (int pass = 0; pass < 2; ++pass) {
        const Eigen::VectorXd proj = q.leftCols(m).transpose() * w;
        w.noalias() -= q.leftCols(m) * proj;
      }
    }
    const double nw = w.norm();
    if (!(nw > 1e-12 * refNorm) || !std::isfinite(nw)) {
      return false;
    }
    w /= nw;
    q.col(m) = w;
    Eigen::VectorXd aw;
    applyPentadiagonal(diag, off1, off2, w, aw);
    aq.col(m) = aw;
    ++m;
    return true;
  };

  Eigen::VectorXd seed(n);
  Eigen::VectorXd filtered(n);
  auto pushSeed = [&](const Eigen::VectorXd &raw) {
    ldlt.solve(raw, filtered);
    const double norm = filtered.norm();
    appendOrthonormal(filtered, norm);
  };

  // Seed 0: harmonic ground state in the reactant well.
  for (long i = 0; i < n; ++i) {
    const double z = (lo + static_cast<double>(i) * h - sReactant) / ellR;
    seed(i) = std::exp(-0.5 * z * z);
  }
  pushSeed(seed);

  // Seed 1: harmonic ground state in the product well.
  for (long i = 0; i < n; ++i) {
    const double z = (lo + static_cast<double>(i) * h - sProduct) / ellP;
    seed(i) = std::exp(-0.5 * z * z);
  }
  pushSeed(seed);

  // Seed 2: strictly positive across the whole domain (overlaps any ground
  // state anywhere on [lo, hi]).
  seed.setOnes();
  pushSeed(seed);

  // Seed 3: global odd ramp across the domain.
  for (long i = 0; i < n; ++i) {
    seed(i) = 2.0 * static_cast<double>(i) / static_cast<double>(n - 1) - 1.0;
  }
  pushSeed(seed);

  // Supplement with sine modes if any of the seeds collapsed into the span.
  for (long mode = 1; m < kBlockSize && mode <= 8; ++mode) {
    const double freq = std::numbers::pi * static_cast<double>(mode) /
                        static_cast<double>(n + 1);
    for (long i = 0; i < n; ++i) {
      seed(i) = std::sin(freq * static_cast<double>(i + 1));
    }
    pushSeed(seed);
  }

  if (m < 2) {
    return std::nullopt;
  }

  auto rayleighRitz = [&](LowestTwoStates &states, double &r0, double &r1,
                          double &tol0, double &tol1) -> bool {
    Eigen::MatrixXd hSub = q.leftCols(m).transpose() * aq.leftCols(m);
    hSub = 0.5 * (hSub + hSub.transpose());
    const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(hSub);
    if (es.info() != Eigen::Success || !es.eigenvalues().allFinite()) {
      return false;
    }
    states.e0 = es.eigenvalues()(0);
    states.e1 = es.eigenvalues()(1);
    states.u0 = q.leftCols(m) * es.eigenvectors().col(0);
    states.u1 = q.leftCols(m) * es.eigenvectors().col(1);
    const double n0 = states.u0.norm();
    const double n1 = states.u1.norm();
    if (!(n0 > 0.0) || !(n1 > 0.0)) {
      return false;
    }
    states.u0 /= n0;
    states.u1 /= n1;
    Eigen::VectorXd au0;
    Eigen::VectorXd au1;
    applyPentadiagonal(diag, off1, off2, states.u0, au0);
    applyPentadiagonal(diag, off1, off2, states.u1, au1);
    r0 = (au0 - states.e0 * states.u0).norm();
    r1 = (au1 - states.e1 * states.u1).norm();
    const double scale0 =
        diag.cwiseProduct(states.u0.cwiseAbs()).norm() + 3.0 * c;
    const double scale1 =
        diag.cwiseProduct(states.u1.cwiseAbs()).norm() + 3.0 * c;
    tol0 = 1e-11 * scale0;
    tol1 = 1e-11 * scale1;
    return true;
  };

  long blockStart = 0;
  LowestTwoStates states;
  double r0 = std::numeric_limits<double>::infinity();
  double r1 = std::numeric_limits<double>::infinity();
  double tol0 = 0.0;
  double tol1 = 0.0;

  for (long step = 1; m < maxDim; ++step) {
    const long blockEnd = m;
    for (long j = blockStart; j < blockEnd && m < maxDim; ++j) {
      ldlt.solve(q.col(j), filtered);
      const double norm = filtered.norm();
      appendOrthonormal(filtered, norm);
    }
    const bool invariantSubspace = (m == blockEnd);
    blockStart = blockEnd;

    if (invariantSubspace || m >= maxDim || (step >= 2 && (step % 2 == 0))) {
      if (!rayleighRitz(states, r0, r1, tol0, tol1)) {
        return std::nullopt;
      }
      if (r0 <= tol0 && r1 <= tol1) {
        return states;
      }
      if (invariantSubspace) {
        break;
      }
    }
  }

  if (rayleighRitz(states, r0, r1, tol0, tol1) && r0 <= tol0 && r1 <= tol1) {
    return states;
  }
  return std::nullopt;
}

LowestTwoStates dvrLowestTwoDense(const Eigen::VectorXd &diag, double off1,
                                  double off2) {
  const long n = diag.size();
  MatrixXd hmat = MatrixXd::Zero(n, n);
  for (long i = 0; i < n; ++i) {
    hmat(i, i) = diag(i);
    if (i + 1 < n) {
      hmat(i, i + 1) = hmat(i + 1, i) = off1;
    }
    if (i + 2 < n) {
      hmat(i, i + 2) = hmat(i + 2, i) = off2;
    }
  }
  const Eigen::SelfAdjointEigenSolver<MatrixXd> es(hmat);
  return LowestTwoStates{es.eigenvalues()(0), es.eigenvalues()(1),
                         es.eigenvectors().col(0), es.eigenvectors().col(1)};
}

} // namespace

Levels dvrLevels(const std::function<double(double)> &v, double sReactant,
                 double sProduct, double sTop, double hwReactant,
                 double hwProduct) {
  if (!(hwReactant > 0.0) || !(hwProduct > 0.0) || !(sProduct > sReactant)) {
    throw std::invalid_argument(
        "dvrLevels: two wells with positive hbar omega along an increasing "
        "path");
  }
  const double ellR = kHbar / std::sqrt(hwReactant);
  const double ellP = kHbar / std::sqrt(hwProduct);
  const double lo = sReactant - kDvrPadLengths * ellR;
  const double hi = sProduct + kDvrPadLengths * ellP;
  const long n = std::clamp<long>(
      static_cast<long>(
          std::ceil((hi - lo) * kDvrPointsPerLength / std::min(ellR, ellP))) +
          1,
      64, kDvrMaxPoints);
  const double h = (hi - lo) / static_cast<double>(n - 1);
  const double c = kHbar * kHbar / (2.0 * h * h);
  const double off1 = -4.0 * c / 3.0;
  const double off2 = c / 12.0;

  // Shift V by its grid minimum so A = H - vMin I is strictly symmetric
  // positive definite (the 4th-order Dirichlet kinetic stencil is SPD) and
  // large constant energy offsets cancel before factoring.
  Eigen::VectorXd vVals(n);
  double vMin = std::numeric_limits<double>::infinity();
  bool allFinite = true;
  for (long i = 0; i < n; ++i) {
    const double vi = v(lo + static_cast<double>(i) * h);
    vVals(i) = vi;
    if (!std::isfinite(vi)) {
      allFinite = false;
    } else if (vi < vMin) {
      vMin = vi;
    }
  }
  if (!allFinite) {
    vMin = 0.0;
  }
  const Eigen::VectorXd diag = (vVals.array() - vMin) + 2.5 * c;

  LowestTwoStates states;
  if (allFinite) {
    if (auto banded = dvrLowestTwoBanded(diag, off1, off2, c, lo, h, sReactant,
                                         sProduct, ellR, ellP)) {
      states = std::move(*banded);
    } else {
      states = dvrLowestTwoDense(diag, off1, off2);
    }
  } else {
    states = dvrLowestTwoDense(diag, off1, off2);
  }

  // The overlaps of the two lowest states on the reactant side; their
  // leading eigenvector is the rotation onto the reactant-localised state.
  Eigen::Matrix2d side = Eigen::Matrix2d::Zero();
  for (long i = 0; i < n && lo + static_cast<double>(i) * h < sTop; ++i) {
    const double a = states.u0(i);
    const double b = states.u1(i);
    side(0, 0) += a * a;
    side(0, 1) += a * b;
    side(1, 1) += b * b;
  }
  side(1, 0) = side(0, 1);
  Levels out;
  out.gap = states.e1 - states.e0;
  // When both lowest eigenstates lie on the same side of the barrier (for
  // instance n = 0 and n = 1 of the deeper well in an asymmetric heavy-atom
  // profile), side is a multiple of the identity up to rounding error and its
  // 2x2 eigenbasis angle is noise; there is no inter-well hybridization.
  if (std::hypot(side(0, 0) - side(1, 1), 2.0 * side(0, 1)) <= 1e-12) {
    out.asymmetry = side(0, 0) >= 0.5 ? out.gap : -out.gap;
    out.delta0 = 0.0;
    return out;
  }
  const Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> rotation(side);
  const double cosine = rotation.eigenvectors()(0, 1);
  const double sine = rotation.eigenvectors()(1, 1);
  out.asymmetry = out.gap * (cosine * cosine - sine * sine);
  out.delta0 = 2.0 * out.gap * std::abs(cosine * sine);
  return out;
}

namespace {

// The cubic spline through (0, 0) and the given points, flat at 0 and
// natural at the last point; past it, straight along its end slope.
class FlatStartSpline {
public:
  FlatStartSpline(std::vector<double> x, std::vector<double> y)
      : x_(std::move(x)),
        y_(std::move(y)) {
    const size_t m = x_.size() - 1;
    for (size_t i = 0; i < m; ++i) {
      if (!(x_[i + 1] > x_[i])) {
        throw std::invalid_argument(
            "a wall needs increasing distances past the minimum");
      }
    }
    // Moments M_0 .. M_{m-1} from the tridiagonal system, M_m = 0.
    std::vector<double> sub(m, 0.0), dia(m, 0.0), sup(m, 0.0), rhs(m, 0.0);
    auto h = [&](size_t i) { return x_[i + 1] - x_[i]; };
    auto slope = [&](size_t i) { return (y_[i + 1] - y_[i]) / h(i); };
    dia[0] = 2.0 * h(0);
    sup[0] = h(0);
    rhs[0] = 6.0 * slope(0);
    for (size_t i = 1; i < m; ++i) {
      sub[i] = h(i - 1);
      dia[i] = 2.0 * (h(i - 1) + h(i));
      sup[i] = h(i);
      rhs[i] = 6.0 * (slope(i) - slope(i - 1));
    }
    for (size_t i = 1; i < m; ++i) {
      const double w = sub[i] / dia[i - 1];
      dia[i] -= w * sup[i - 1];
      rhs[i] -= w * rhs[i - 1];
    }
    m_.assign(m + 1, 0.0);
    for (size_t i = m; i-- > 0;) {
      m_[i] = (rhs[i] - (i + 1 < m ? sup[i] * m_[i + 1] : 0.0)) / dia[i];
    }
    endSlope_ = slope(m - 1) + m_[m - 1] * h(m - 1) / 6.0;
  }
  double operator()(double u) const {
    if (u >= x_.back()) {
      return y_.back() + endSlope_ * (u - x_.back());
    }
    const auto it = std::upper_bound(x_.begin(), x_.end(), u);
    const size_t i =
        std::clamp<size_t>(static_cast<size_t>(std::distance(x_.begin(), it)),
                           1, x_.size() - 1) -
        1;
    const double h = x_[i + 1] - x_[i];
    const double a = x_[i + 1] - u;
    const double b = u - x_[i];
    return (m_[i] * a * a * a + m_[i + 1] * b * b * b) / (6.0 * h) +
           (y_[i] - m_[i] * h * h / 6.0) * a / h +
           (y_[i + 1] - m_[i + 1] * h * h / 6.0) * b / h;
  }

private:
  std::vector<double> x_, y_, m_;
  double endSlope_ = 0.0;
};

} // namespace

Levels bandLevels(const Profile &p, const BandWalls *walls) {
  const std::array<double, 2> fitR = wellFit(p, true);
  const std::array<double, 2> fitP = wellFit(p, false);
  const double hwR = hbarOmega(2.0 * fitR[0]);
  const double hwP = hbarOmega(2.0 * fitP[0]);
  const double s0 = p.s().front();
  const double s1 = p.s().back();
  double sTop = s0;
  double vTop = -std::numeric_limits<double>::infinity();
  constexpr int grid = 4000;
  for (int k = 0; k <= grid; ++k) {
    const double sk = s0 + (s1 - s0) * static_cast<double>(k) / grid;
    if (p(sk) > vTop) {
      vTop = p(sk);
      sTop = sk;
    }
  }
  // Past each end the well's fit, its parabola or its cubic, whichever is
  // stiffer. A sampled wall adds the residual of its samples, a spline flat
  // at the minimum: the fit already bends like the potential where the
  // ground state lives, so the residual is small there and smooth beyond.
  auto model = [](double u, const std::array<double, 2> &fit) {
    return std::max(fit[0] * u * u - fit[1] * u * u * u, fit[0] * u * u);
  };
  auto residual = [&](const BandWall *wall, const std::array<double, 2> &fit,
                      double floor) -> std::optional<FlatStartSpline> {
    if (wall == nullptr || wall->distance.empty()) {
      return std::nullopt;
    }
    if (wall->distance.size() != wall->energy.size()) {
      throw std::invalid_argument("a wall needs one energy per distance");
    }
    std::vector<double> x{0.0};
    std::vector<double> y{0.0};
    for (size_t k = 0; k < wall->distance.size(); ++k) {
      x.push_back(wall->distance[k]);
      y.push_back(wall->energy[k] - floor - model(wall->distance[k], fit));
    }
    return FlatStartSpline(std::move(x), std::move(y));
  };
  const std::optional<FlatStartSpline> wallR =
      residual(walls ? &walls->reactant : nullptr, fitR, p.v().front());
  const std::optional<FlatStartSpline> wallP =
      residual(walls ? &walls->product : nullptr, fitP, p.v().back());
  auto outer = [&](double u, const std::array<double, 2> &fit, double floor,
                   const std::optional<FlatStartSpline> &wall) {
    return floor + model(u, fit) + (wall ? (*wall)(u) : 0.0);
  };
  auto v = [&](double s) {
    if (s < s0) {
      return outer(s0 - s, fitR, p.v().front(), wallR);
    }
    if (s > s1) {
      return outer(s - s1, fitP, p.v().back(), wallP);
    }
    return p(s);
  };
  return dvrLevels(v, s0, s1, sTop, hwR, hwP);
}

BandWalls bandWalls(const std::vector<std::shared_ptr<Matter>> &band,
                    double referenceEnergy, long points) {
  if (band.size() < 3 || points < 1) {
    throw std::invalid_argument(
        "bandWalls: a band of three images or more and a point per wall");
  }
  const Profile p = bandProfile(band, referenceEnergy);
  auto wall = [&](const Matter &end, const Matter &next, double a) {
    const double ell = kHbar / std::sqrt(hbarOmega(2.0 * a));
    const AtomMatrix step = end.pbc(end.getPositions() - next.getPositions());
    const auto mass = end.getMasses();
    double norm2 = 0.0;
    for (long i = 0; i < end.numberOfAtoms(); ++i) {
      norm2 += mass(i) * step.row(i).squaredNorm();
    }
    if (!(norm2 > 0.0)) {
      throw std::invalid_argument("bandWalls: an end segment has no length");
    }
    // One unit of mass-weighted length along the end segment, outward.
    const AtomMatrix direction = step / std::sqrt(norm2);
    BandWall out;
    Matter probe(end);
    for (long k = 1; k <= points; ++k) {
      const double u = kDvrPadLengths * ell * static_cast<double>(k) /
                       static_cast<double>(points);
      probe.setPositions(end.getPositions() + u * direction);
      out.distance.push_back(u);
      out.energy.push_back(probe.getPotentialEnergy() - referenceEnergy);
    }
    return out;
  };
  BandWalls out;
  out.reactant = wall(*band.front(), *band[1], wellFit(p, true)[0]);
  out.product =
      wall(*band.back(), *band[band.size() - 2], wellFit(p, false)[0]);
  return out;
}

namespace {

/// Ring coordinates up to which the Newton step takes the dense spectrum
/// and a dense solve; beyond, the block chain and Lanczos.
constexpr long kDenseRing = 4096;

/// Overlap with the last climb below which the lowest mode takes over.
constexpr double kTrackOverlap = 0.3;
/// Lanczos steps a large ring's Newton view grows to at most; the basis
/// holds that many ring vectors.
constexpr long kRitzCap = 400;

using ColMajorXd =
    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::ColMajor>;

std::pair<VectorXd, ColMajorXd> symmetricRingSpectrum(const ColMajorXd &matrix,
                                                      bool useModule) {
#ifdef EON_RING_LAPACK_MODULE
  // The rigid quotient tracks individual vectors in degenerate eigenspaces.
  // Retain its eigenbasis when the ring supplies rigid generators.
  if (useModule && matrix.rows() >= 128) {
    using Solve = int (*)(int, double *, double *);
    static const Solve solve = [] {
      eonc::dynlib::Handle module{};
#ifndef _WIN32
      Dl_info info{};
      if (dladdr(reinterpret_cast<void *>(&symmetricRingSpectrum), &info) &&
          info.dli_fname) {
        const auto path = std::filesystem::path(info.dli_fname).parent_path() /
                          EON_RING_LAPACK_MODULE;
        module = eonc::dynlib::open(path.c_str());
      }
#endif
      if (!module)
        module = eonc::dynlib::open(EON_RING_LAPACK_MODULE);
      return module ? eonc::dynlib::loadSym<Solve>(module, "eon_ring_eigh")
                    : nullptr;
    }();
    ColMajorXd vectors(matrix);
    VectorXd values(matrix.rows());
    if (solve && solve(static_cast<int>(matrix.rows()), vectors.data(),
                       values.data()) == 0)
      return {std::move(values), std::move(vectors)};
  }
#endif
  const Eigen::SelfAdjointEigenSolver<ColMajorXd> solver(matrix);
  return {solver.eigenvalues(), solver.eigenvectors()};
}

// The open chain J with diagonal blocks A_k, each already holding the bead
// Hessian plus 2 c I, and -c I between neighbours.
// Block LU: D_1 = A_1, D_k = A_k - c^2 D_{k-1}^-1.
class BlockChain {
public:
  BlockChain(double c, const std::vector<MatrixXd> &diag)
      : c_(c) {
    lu_.reserve(diag.size());
    for (size_t k = 0; k < diag.size(); ++k) {
      ColMajorXd d = diag[k];
      if (k > 0) {
        d -= c_ * c_ * lu_.back().inverse();
      }
      lu_.emplace_back(std::move(d));
      const auto &f = lu_.back();
      sign_ *= static_cast<int>(std::lround(f.permutationP().determinant()));
      for (long i = 0; i < d.rows(); ++i) {
        const double u = f.matrixLU()(i, i);
        if (u == 0.0) {
          throw std::runtime_error("instanton: singular chain Hessian block");
        }
        sign_ *= u < 0.0 ? -1 : 1;
        logAbsDet_ += std::log(std::abs(u));
      }
    }
  }
  double logAbsDet() const { return logAbsDet_; }
  int sign() const { return sign_; }
  // x = J^-1 b, b and x stacked by bead.
  std::vector<VectorXd> solve(const std::vector<VectorXd> &b) const {
    const size_t m = b.size();
    std::vector<VectorXd> y(m), x(m);
    y[0] = b[0];
    for (size_t k = 1; k < m; ++k) {
      y[k] = b[k] + c_ * lu_[k - 1].solve(y[k - 1]);
    }
    x[m - 1] = lu_[m - 1].solve(y[m - 1]);
    for (size_t k = m - 1; k-- > 0;) {
      x[k] = lu_[k].solve(y[k] + c_ * x[k + 1]);
    }
    return x;
  }
  // Same recurrence, several right-hand sides per bead.
  std::vector<MatrixXd> solve(const std::vector<MatrixXd> &b) const {
    const size_t m = b.size();
    std::vector<MatrixXd> y(m), x(m);
    y[0] = b[0];
    for (size_t k = 1; k < m; ++k) {
      y[k] = b[k] + c_ * lu_[k - 1].solve(y[k - 1]);
    }
    x[m - 1] = lu_[m - 1].solve(y[m - 1]);
    for (size_t k = m - 1; k-- > 0;) {
      x[k] = lu_[k].solve(y[k] + c_ * x[k + 1]);
    }
    return x;
  }

private:
  double c_;
  std::vector<Eigen::PartialPivLU<ColMajorXd>> lu_;
  double logAbsDet_ = 0.0;
  int sign_ = 1;
};

// Spring of every link j (bead j to bead j + 1, the last closing the ring):
// c, or c / w_j under link weights.
std::vector<double> linkSprings(double c, size_t n,
                                const std::vector<double> *weight) {
  std::vector<double> out(n, c);
  if (weight == nullptr || weight->empty()) {
    return out;
  }
  if (weight->size() != n) {
    throw std::invalid_argument(
        "link weights must be one positive value per bead");
  }
  for (size_t j = 0; j < n; ++j) {
    if (!((*weight)[j] > 0.0)) {
      throw std::invalid_argument(
          "link weights must be one positive value per bead");
    }
    out[j] = c / (*weight)[j];
  }
  return out;
}

// Block LU of an open block-tridiagonal chain with given diagonal blocks
// and -c_j I between bead j and j + 1. Solves, and the inertia and
// log-determinant from the Schur complements (Haynsworth: the inertia of
// the chain is the sum over its Schur blocks).
class HaynsworthChain {
public:
  HaynsworthChain(double c, const std::vector<MatrixXd> &diag, bool spectrum,
                  const std::vector<double> *weight = nullptr)
      : link_(linkSprings(c, diag.size(), weight)) {
    lu_.reserve(diag.size());
    for (size_t k = 0; k < diag.size(); ++k) {
      const long f = diag[k].rows();
      MatrixXd d = 0.5 * (diag[k] + diag[k].transpose());
      if (k > 0) {
        const MatrixXd inv = lu_.back().inverse();
        const double ck = link_[k - 1];
        d -= ck * ck * 0.5 * (inv + inv.transpose());
      }
      if (spectrum) {
        const ColMajorXd sym = d;
        const Eigen::SelfAdjointEigenSolver<ColMajorXd> es(
            sym, Eigen::EigenvaluesOnly);
        for (long i = 0; i < f; ++i) {
          const double lam = es.eigenvalues()(i);
          if (lam == 0.0) {
            throw std::runtime_error("instanton: singular chain Hessian block");
          }
          if (lam < 0.0) {
            ++negative_;
          }
          logAbsDet_ += std::log(std::abs(lam));
        }
      }
      lu_.emplace_back(ColMajorXd(d));
    }
  }
  double logAbsDet() const { return logAbsDet_; }
  long negative() const { return negative_; }
  std::vector<VectorXd> solve(const std::vector<VectorXd> &b) const {
    const size_t m = b.size();
    std::vector<VectorXd> y(m), x(m);
    y[0] = b[0];
    for (size_t k = 1; k < m; ++k) {
      y[k] = b[k] + link_[k - 1] * lu_[k - 1].solve(y[k - 1]);
    }
    x[m - 1] = lu_[m - 1].solve(y[m - 1]);
    for (size_t k = m - 1; k-- > 0;) {
      x[k] = lu_[k].solve(y[k] + link_[k] * x[k + 1]);
    }
    return x;
  }
  double closingSpring() const { return link_.back(); }

private:
  std::vector<double> link_;
  std::vector<Eigen::PartialPivLU<ColMajorXd>> lu_;
  double logAbsDet_ = 0.0;
  long negative_ = 0;
};

double dot(const std::vector<VectorXd> &a, const std::vector<VectorXd> &b) {
  double s = 0.0;
  for (size_t k = 0; k < a.size(); ++k) {
    s += a[k].dot(b[k]);
  }
  return s;
}

void scale(std::vector<VectorXd> &a, double f) {
  for (auto &v : a) {
    v *= f;
  }
}

// Point at arc-length fraction f along a polyline.
VectorXd alongPolyline(const std::vector<VectorXd> &pts,
                       const std::vector<double> &cum, double f) {
  const double target = f * cum.back();
  const auto it = std::upper_bound(cum.begin(), cum.end(), target);
  const size_t k = std::clamp<size_t>(
      static_cast<size_t>(std::distance(cum.begin(), it)), 1, pts.size() - 1);
  const double seg = cum[k] - cum[k - 1];
  const double t = seg > 0.0 ? (target - cum[k - 1]) / seg : 0.0;
  return pts[k - 1] + std::clamp(t, 0.0, 1.0) * (pts[k] - pts[k - 1]);
}

struct ActionEval {
  double action = 0.0;
  std::vector<double> v;         // interior beads
  std::vector<VectorXd> grad;    // dS/dq over interior beads
  std::vector<VectorXd> potGrad; // dV/dq over interior beads
};

ActionEval evaluateAction(const std::vector<VectorXd> &interior,
                          const VectorXd &start, const VectorXd &end,
                          double vStart, double vEnd, double dtau,
                          const BatchPotential &potential) {
  ActionEval out;
  potential(interior, out.v, out.potGrad);
  const size_t m = interior.size();
  if (out.v.size() != m || out.potGrad.size() != m) {
    throw std::runtime_error("instanton: potential returned the wrong count");
  }
  auto bead = [&](size_t j) -> const VectorXd & {
    return j == 0 ? start : (j == m + 1 ? end : interior[j - 1]);
  };
  double kinetic = 0.0;
  for (size_t j = 0; j <= m; ++j) {
    kinetic += (bead(j + 1) - bead(j)).squaredNorm();
  }
  double pot = 0.5 * (vStart + vEnd);
  for (double vj : out.v) {
    pot += vj;
  }
  out.action = 0.5 * kinetic / dtau + dtau * pot;
  out.grad.resize(m);
  for (size_t j = 1; j <= m; ++j) {
    out.grad[j - 1] = (2.0 * bead(j) - bead(j - 1) - bead(j + 1)) / dtau +
                      dtau * out.potGrad[j - 1];
  }
  return out;
}

double largestBeadNorm(const std::vector<VectorXd> &g) {
  double m = 0.0;
  for (const auto &v : g) {
    m = std::max(m, v.norm());
  }
  return m;
}

} // namespace

double pathOmega(const MatrixXd &hessStart, const MatrixXd &hessEnd,
                 const VectorXd &start, const VectorXd &end) {
  const VectorXd d = (end - start).normalized();
  const double k = std::max(d.dot(hessStart * d), d.dot(hessEnd * d));
  if (!(k > 0.0)) {
    throw std::invalid_argument(
        "pathOmega: no positive curvature along the path at either minimum");
  }
  return std::sqrt(k);
}

Instanton optimizeInstanton(const VectorXd &start, const VectorXd &end,
                            double betaHbar, std::vector<VectorXd> guess,
                            const BatchPotential &potential,
                            const InstantonOptions &options) {
  const long P = options.beads;
  if (P < 4 || !(betaHbar > 0.0) || start.size() != end.size()) {
    throw std::invalid_argument("optimizeInstanton: need P >= 4, beta hbar > 0 "
                                "and ends of one dimension");
  }
  Instanton inst;
  inst.betaHbar = betaHbar;
  inst.dtau = betaHbar / static_cast<double>(P);
  const double dtau = inst.dtau;

  std::vector<double> vEnds;
  std::vector<VectorXd> gEnds;
  potential({start, end}, vEnds, gEnds);
  if (vEnds.size() != 2) {
    throw std::runtime_error("instanton: potential returned the wrong count");
  }
  inst.asymmetry = vEnds[1] - vEnds[0];

  // Beads along the guess (or the straight line) on a tanh kink centred at
  // beta hbar / 2 whose width follows the harmonic decay of a well.
  if (guess.size() < 2) {
    guess = {start, end};
  }
  std::vector<double> cum(guess.size(), 0.0);
  for (size_t k = 1; k < guess.size(); ++k) {
    cum[k] = cum[k - 1] + (guess[k] - guess[k - 1]).norm();
  }
  if (!(cum.back() > 0.0)) {
    throw std::invalid_argument("optimizeInstanton: the two minima coincide");
  }
  const double width = betaHbar / (2.0 * options.betaHbarOmega);
  std::vector<VectorXd> x(static_cast<size_t>(P - 1));
  for (long j = 1; j < P; ++j) {
    const double tau = static_cast<double>(j) * dtau - 0.5 * betaHbar;
    const double f = 0.5 * (1.0 + std::tanh(tau / width));
    x[static_cast<size_t>(j - 1)] = alongPolyline(guess, cum, f);
  }

  // L-BFGS with a backtracking Armijo line search.
  ActionEval cur =
      evaluateAction(x, start, end, vEnds[0], vEnds[1], dtau, potential);
  std::deque<std::pair<std::vector<VectorXd>, std::vector<VectorXd>>> pairs;
  for (long it = 0; it < options.maxIterations; ++it) {
    inst.iterations = it;
    if (largestBeadNorm(cur.grad) / dtau < options.forceTolerance) {
      inst.converged = true;
      break;
    }
    std::vector<VectorXd> q = cur.grad;
    std::vector<double> alpha(pairs.size());
    for (size_t i = pairs.size(); i-- > 0;) {
      const double rho = 1.0 / dot(pairs[i].second, pairs[i].first);
      alpha[i] = rho * dot(pairs[i].first, q);
      for (size_t k = 0; k < q.size(); ++k) {
        q[k] -= alpha[i] * pairs[i].second[k];
      }
    }
    // Without history, half the inverse spring stiffness 2 / dtau.
    double gamma = dtau / 4.0;
    if (!pairs.empty()) {
      gamma = dot(pairs.back().first, pairs.back().second) /
              dot(pairs.back().second, pairs.back().second);
    }
    scale(q, gamma);
    for (size_t i = 0; i < pairs.size(); ++i) {
      const double rho = 1.0 / dot(pairs[i].second, pairs[i].first);
      const double beta = rho * dot(pairs[i].second, q);
      for (size_t k = 0; k < q.size(); ++k) {
        q[k] += (alpha[i] - beta) * pairs[i].first[k];
      }
    }
    // q is now the inverse-Hessian estimate times the gradient; step -q.
    double slope = -dot(cur.grad, q);
    if (!(slope < 0.0)) {
      pairs.clear();
      q = cur.grad;
      scale(q, dtau / 4.0);
      slope = -dot(cur.grad, q);
    }
    double step = 1.0;
    ActionEval next;
    std::vector<VectorXd> trial(x.size());
    bool accepted = false;
    for (int ls = 0; ls < 30; ++ls) {
      for (size_t k = 0; k < x.size(); ++k) {
        trial[k] = x[k] - step * q[k];
      }
      next = evaluateAction(trial, start, end, vEnds[0], vEnds[1], dtau,
                            potential);
      // Near the minimum the action changes by less than its round-off;
      // there a step that shrinks the gradient is progress too.
      const bool armijo = next.action <= cur.action + 1e-4 * step * slope;
      const bool flat = std::abs(next.action - cur.action) <=
                        1e-13 * std::max(1.0, std::abs(cur.action));
      if (armijo ||
          (flat && largestBeadNorm(next.grad) < largestBeadNorm(cur.grad))) {
        accepted = true;
        break;
      }
      step *= 0.5;
    }
    if (!accepted) {
      break;
    }
    std::vector<VectorXd> sk(x.size()), yk(x.size());
    for (size_t k = 0; k < x.size(); ++k) {
      sk[k] = trial[k] - x[k];
      yk[k] = next.grad[k] - cur.grad[k];
    }
    if (dot(sk, yk) > 0.0) {
      pairs.emplace_back(std::move(sk), std::move(yk));
      if (static_cast<long>(pairs.size()) > options.memory) {
        pairs.pop_front();
      }
    }
    x = std::move(trial);
    cur = std::move(next);
  }
  if (!inst.converged &&
      largestBeadNorm(cur.grad) / dtau < options.forceTolerance) {
    inst.converged = true;
  }

  inst.path.reserve(static_cast<size_t>(P + 1));
  inst.path.push_back(start);
  inst.path.insert(inst.path.end(), x.begin(), x.end());
  inst.path.push_back(end);
  inst.energies.reserve(static_cast<size_t>(P + 1));
  inst.energies.push_back(vEnds[0]);
  inst.energies.insert(inst.energies.end(), cur.v.begin(), cur.v.end());
  inst.energies.push_back(vEnds[1]);
  const double sWell = betaHbar * 0.5 * (vEnds[0] + vEnds[1]);
  inst.action = (cur.action - sWell) / kHbar;
  double s0 = 0.0;
  for (long j = 0; j < P; ++j) {
    s0 += (inst.path[static_cast<size_t>(j + 1)] -
           inst.path[static_cast<size_t>(j)])
              .squaredNorm();
  }
  inst.s0 = s0 / dtau;
  inst.symmetricEnough = std::abs(inst.asymmetry) * betaHbar / kHbar < 0.1;
  return inst;
}

void instantonSplitting(Instanton &inst, const BeadHessian &hessian,
                        const MatrixXd &hessStart, const MatrixXd &hessEnd) {
  const long P = static_cast<long>(inst.path.size()) - 1;
  if (P < 4 || !(inst.dtau > 0.0)) {
    throw std::invalid_argument("instantonSplitting: no optimised path");
  }
  const double dtau = inst.dtau;
  const double c = 1.0 / dtau;
  const long n = inst.path.front().size();
  const MatrixXd spring = 2.0 * c * MatrixXd::Identity(n, n);

  std::vector<MatrixXd> diag;
  diag.reserve(static_cast<size_t>(P - 1));
  for (long j = 1; j < P; ++j) {
    const MatrixXd h = hessian(j, inst.path[static_cast<size_t>(j)]);
    if (h.rows() != n || h.cols() != n) {
      throw std::runtime_error("instantonSplitting: bead Hessian size");
    }
    diag.push_back(spring + dtau * 0.5 * (h + h.transpose()));
  }
  // The inertia comes from the Schur blocks (Haynsworth), so a path with
  // two negative modes is not mistaken for a minimum by the determinant's
  // sign.
  const HaynsworthChain chain(c, diag, true);

  auto wellLogDet = [&](const MatrixXd &h) {
    const std::vector<MatrixXd> d(static_cast<size_t>(P - 1),
                                  spring + dtau * 0.5 * (h + h.transpose()));
    const HaynsworthChain well(c, d, true);
    if (well.negative() > 0) {
      throw std::runtime_error(
          "instantonSplitting: a well Hessian is not positive definite");
    }
    return well.logAbsDet();
  };
  const double logDetWell = 0.5 * (wellLogDet(hessStart) + wellLogDet(hessEnd));

  // The zero mode is the kink's translation in imaginary time, along the
  // discrete velocity v; det' J = det J (v^T J^-1 v) for v its eigenvector.
  std::vector<VectorXd> v(static_cast<size_t>(P - 1));
  for (long j = 1; j < P; ++j) {
    v[static_cast<size_t>(j - 1)] = inst.path[static_cast<size_t>(j + 1)] -
                                    inst.path[static_cast<size_t>(j - 1)];
  }
  scale(v, 1.0 / std::sqrt(dot(v, v)));
  const double vJv = dot(v, chain.solve(v));
  // A zero mode just below zero is one negative eigenvalue the prime
  // leaves out; any other negative eigenvalue is a second unstable mode.
  if (chain.negative() - (vJv < 0.0 ? 1 : 0) != 0) {
    throw std::runtime_error(
        "instantonSplitting: the path is not a minimum of the action "
        "(a negative mode besides the kink's translation)");
  }
  inst.zeroMode = 1.0 / vJv;
  const double logDetPrime = chain.logAbsDet() + std::log(std::abs(vJv));

  // Next eigenvalue: inverse iteration orthogonal to v.
  std::vector<VectorXd> w(v.size());
  for (size_t k = 0; k < w.size(); ++k) {
    w[k].resize(n);
    for (long i = 0; i < n; ++i) {
      w[k](i) = std::sin(0.7 * static_cast<double>(k) +
                         1.3 * static_cast<double>(i) + 0.1);
    }
  }
  double lambda1 = 0.0;
  for (int it = 0; it < 40; ++it) {
    const double proj = dot(v, w);
    for (size_t k = 0; k < w.size(); ++k) {
      w[k] -= proj * v[k];
    }
    scale(w, 1.0 / std::sqrt(dot(w, w)));
    std::vector<VectorXd> z = chain.solve(w);
    lambda1 = 1.0 / dot(w, z);
    w = std::move(z);
  }
  inst.modeSeparation = std::abs(lambda1 / inst.zeroMode);

  inst.delta0 = 2.0 * kHbar *
                std::sqrt(inst.s0 / (2.0 * std::numbers::pi * kHbar * dtau)) *
                std::exp(0.5 * (logDetWell - logDetPrime) - inst.action);
}

double zeroPointDifference(const MatrixXd &hessStart, const MatrixXd &hessEnd,
                           long rigidModes) {
  if (hessStart.rows() != hessEnd.rows() || rigidModes < 0 ||
      rigidModes > hessStart.rows()) {
    throw std::invalid_argument("zeroPointDifference: Hessians of one size and "
                                "a rigid count within it");
  }
  auto zeroPoint = [&](const MatrixXd &h) {
    const Eigen::SelfAdjointEigenSolver<MatrixXd> es(0.5 * (h + h.transpose()),
                                                     Eigen::EigenvaluesOnly);
    std::vector<double> lam(es.eigenvalues().data(),
                            es.eigenvalues().data() + es.eigenvalues().size());
    std::sort(lam.begin(), lam.end(),
              [](double a, double b) { return std::abs(a) < std::abs(b); });
    double sum = 0.0;
    for (size_t k = static_cast<size_t>(rigidModes); k < lam.size(); ++k) {
      sum += std::sqrt(std::max(lam[k], 0.0));
    }
    return 0.5 * kHbar * sum;
  };
  return zeroPoint(hessEnd) - zeroPoint(hessStart);
}

EnergyBias::EnergyBias(const VectorXd &start, const VectorXd &end, double delta)
    : start_(start),
      d_(end - start),
      dd_(d_.squaredNorm()),
      delta_(delta) {
  if (start.size() != end.size() || !(dd_ > 0.0) || !std::isfinite(delta)) {
    throw std::invalid_argument(
        "EnergyBias: two distinct minima of one dimension and a finite delta");
  }
}

double EnergyBias::xi(const VectorXd &q) const {
  return std::clamp((q - start_).dot(d_) / dd_, 0.0, 1.0);
}

double EnergyBias::value(const VectorXd &q) const {
  const double x = xi(q);
  return delta_ * x * x * x * (10.0 + x * (-15.0 + 6.0 * x));
}

VectorXd EnergyBias::gradient(const VectorXd &q) const {
  const double x = xi(q);
  return (delta_ * 30.0 * x * x * (1.0 - x) * (1.0 - x) / dd_) * d_;
}

MatrixXd EnergyBias::hessian(const VectorXd &q) const {
  const double x = xi(q);
  return (delta_ * 60.0 * x * (1.0 - x) * (1.0 - 2.0 * x) / (dd_ * dd_)) *
         (d_ * d_.transpose());
}

double crossoverTemperature(const MatrixXd &hessSaddle) {
  const Eigen::SelfAdjointEigenSolver<MatrixXd> es(
      0.5 * (hessSaddle + hessSaddle.transpose()));
  const double lambda = es.eigenvalues()(0);
  if (!(lambda < 0.0)) {
    throw std::invalid_argument(
        "crossoverTemperature: the saddle Hessian has no negative eigenvalue");
  }
  return kHbar * std::sqrt(-lambda) / (2.0 * std::numbers::pi * kBoltzmann);
}

namespace {

struct RingEval {
  double u = 0.0;                     // U_N
  std::vector<double> v;              // V at each bead
  std::vector<VectorXd> grad;         // dU_N/dq at each bead
  std::vector<VectorXd> physicalGrad; // dV/dq without springs or bath
};

} // namespace

void addFrictionBath(const std::vector<VectorXd> &q, double &u,
                     std::vector<VectorXd> &grad,
                     const std::vector<double> &eta) {
  const size_t n = q.size();
  if (n < 2 || eta.empty() || grad.size() != n) {
    return;
  }
  std::vector<double> s(n, eta.size() == 1 ? eta[0] : 0.0);
  if (eta.size() == n) {
    s = eta;
  } else if (eta.size() != 1) {
    throw std::invalid_argument(
        "addFrictionBath: eta is one value or one per bead");
  }
  for (double value : s) {
    if (!(value >= 0.0)) {
      throw std::invalid_argument("addFrictionBath: eta must be non-negative");
    }
  }
  const long f = q[0].size();
  std::vector<double> root(n);
  for (size_t j = 0; j < n; ++j) {
    root[j] = std::sqrt(s[j]);
  }
  std::vector<VectorXd> g(n, VectorXd::Zero(f));
  std::vector<double> mid(n, 0.0);
  for (size_t j = 1; j < n; ++j) {
    mid[j] = 0.5 * (root[j - 1] + root[j]);
    g[j] = g[j - 1] + mid[j] * (q[j] - q[j - 1]);
  }
  std::vector<VectorXd> dUdg(n, VectorXd::Zero(f));
  const double scale = 1.0 / std::sqrt(static_cast<double>(n));
  for (size_t k = 1; k < n; ++k) {
    const double omega =
        2.0 * std::abs(std::sin(std::numbers::pi * static_cast<double>(k) /
                                static_cast<double>(n)));
    VectorXd real = VectorXd::Zero(f);
    VectorXd imag = VectorXd::Zero(f);
    for (size_t j = 0; j < n; ++j) {
      const double ang = -2.0 * std::numbers::pi * static_cast<double>(k * j) /
                         static_cast<double>(n);
      real += std::cos(ang) * g[j];
      imag += std::sin(ang) * g[j];
    }
    real *= scale;
    imag *= scale;
    u += 0.5 * omega * (real.squaredNorm() + imag.squaredNorm());
    for (size_t j = 0; j < n; ++j) {
      const double ang = -2.0 * std::numbers::pi * static_cast<double>(k * j) /
                         static_cast<double>(n);
      dUdg[j] += omega * scale * (std::cos(ang) * real + std::sin(ang) * imag);
    }
  }
  for (size_t j = n - 1; j >= 1; --j) {
    dUdg[j - 1] += dUdg[j];
    if (j == 1) {
      break;
    }
  }
  for (size_t j = 1; j < n; ++j) {
    grad[j] += mid[j] * dUdg[j];
    grad[j - 1] -= mid[j] * dUdg[j];
  }
}

namespace {

std::vector<double> frictionEta(const RateInstantonOptions &options,
                                size_t beads) {
  if (!options.friction) {
    return {};
  }
  if (options.frictionExplicit) {
    if (options.frictionEtaBeads.size() != beads) {
      throw std::invalid_argument(
          "rate instanton: explicit friction needs one eta per bead");
    }
    return options.frictionEtaBeads;
  }
  if (!(options.frictionEta > 0.0)) {
    return {};
  }
  return {options.frictionEta};
}

bool unitLinkWeights(const std::vector<double> &weights, size_t beads) {
  return weights.size() == beads &&
         std::all_of(weights.begin(), weights.end(),
                     [](double weight) { return weight == 1.0; });
}

RingEval evaluateRing(
    const std::vector<VectorXd> &x, double c, const BatchPotential &potential,
    double energyShift = 0.0, const std::vector<double> &eta = {},
    const std::vector<double> &discretization = {},
    const std::shared_ptr<const PhysicalQuadraticBath> &physicalBath = {}) {
  RingEval out;
  std::vector<VectorXd> gv;
  potential(x, out.v, gv);
  for (double &v : out.v) {
    v -= energyShift;
  }
  const size_t n = x.size();
  if (out.v.size() != n || gv.size() != n) {
    throw std::runtime_error(
        "rate instanton: potential returned the wrong count");
  }
  out.grad.resize(n);
  double spring = 0.0;
  if (discretization.empty()) {
    for (size_t j = 0; j < n; ++j) {
      const VectorXd &prev = x[(j + n - 1) % n];
      const VectorXd &next = x[(j + 1) % n];
      out.grad[j] = gv[j] + c * (2.0 * x[j] - prev - next);
      spring += (next - x[j]).squaredNorm();
      out.u += out.v[j];
    }
    out.u += 0.5 * c * spring;
  } else {
    if (discretization.size() != n) {
      throw std::invalid_argument(
          "link weights must be one positive value per bead");
    }
    for (size_t j = 0; j < n; ++j) {
      const double wj = discretization[j];
      const double wp = discretization[(j + n - 1) % n];
      if (!(wj > 0.0) || !(wp > 0.0) || !std::isfinite(wj) ||
          !std::isfinite(wp)) {
        throw std::invalid_argument(
            "link weights must be one positive value per bead");
      }
      const VectorXd &prev = x[(j + n - 1) % n];
      const VectorXd &next = x[(j + 1) % n];
      const double cj = c / wj;
      const double cp = c / wp;
      out.grad[j] = gv[j] + cj * (x[j] - next) + cp * (x[j] - prev);
      out.u += out.v[j] + 0.5 * cj * (next - x[j]).squaredNorm();
    }
  }
  if (!eta.empty()) {
    addFrictionBath(x, out.u, out.grad, eta);
  }
  if (physicalBath) {
    const auto bath = physicalBath->evaluate(x, c);
    out.u += bath.energy;
    for (size_t j = 0; j < n; ++j)
      out.grad[j] += bath.gradient[j];
  }
  out.physicalGrad = std::move(gv);
  return out;
}

MatrixXd physicalStaticCurvature(const MatrixXd &h, const VectorXd &q,
                                 const RateInstantonOptions &options) {
  if (!options.physicalBath)
    return h;
  return h + options.physicalBath->evaluate({q}, 1.0, true).hessian;
}

// Lowest curvature of the ring Hessian over vectors odd under j -> N-j and
// orthogonal to the cycle mode x[j+1] - x[j-1], at a mirror-symmetric ring
// of even N. A search confined to the even sector cannot see these. The
// products move the ring off the mirror, so `potential` evaluates every bead.
// Returns +inf when no odd direction is left to probe, or no Lanczos step
// is allowed.
double lowestOddMode(const std::vector<VectorXd> &x, const RingEval &here,
                     double c, const BatchPotential &potential,
                     std::vector<VectorXd> &mode, long steps, double eps,
                     const std::vector<double> &eta = {}) {
  if (steps < 1) {
    return std::numeric_limits<double>::infinity();
  }
  const size_t n = x.size();
  const size_t m = n / 2;
  std::vector<VectorXd> cycle(n);
  for (size_t j = 0; j < n; ++j) {
    cycle[j] = x[(j + 1) % n] - x[(j + n - 1) % n];
  }
  auto odd = [&](std::vector<VectorXd> &q) {
    q[0].setZero();
    q[m].setZero();
    for (size_t a = 1; a < m; ++a) {
      const VectorXd half = 0.5 * (q[a] - q[n - a]);
      q[a] = half;
      q[n - a] = -half;
    }
  };
  odd(cycle);
  const double cnorm = std::sqrt(dot(cycle, cycle));
  if (cnorm > 0.0) {
    scale(cycle, 1.0 / cnorm);
  }
  auto project = [&](std::vector<VectorXd> &q) {
    odd(q);
    if (cnorm > 0.0) {
      const double p = dot(q, cycle);
      for (size_t j = 0; j < n; ++j) {
        q[j] -= p * cycle[j];
      }
    }
  };
  auto hv = [&](const std::vector<VectorXd> &u) {
    std::vector<VectorXd> xp(n);
    for (size_t j = 0; j < n; ++j) {
      xp[j] = x[j] + eps * u[j];
    }
    const RingEval e = evaluateRing(xp, c, potential, 0.0, eta);
    std::vector<VectorXd> out(n);
    for (size_t j = 0; j < n; ++j) {
      out[j] = (e.grad[j] - here.grad[j]) / eps;
    }
    project(out);
    return out;
  };
  // Start from the bead displacements with opposite signs on the two
  // halves: two copies of the turning region moving against each other.
  VectorXd mean = VectorXd::Zero(x[0].size());
  for (const auto &b : x) {
    mean += b;
  }
  mean /= static_cast<double>(n);
  std::vector<VectorXd> q(n);
  for (size_t j = 0; j < n; ++j) {
    q[j] = (j < m ? 1.0 : -1.0) * (x[j] - mean);
  }
  project(q);
  const double qnorm = std::sqrt(dot(q, q));
  if (!(qnorm > 1e-12)) {
    return std::numeric_limits<double>::infinity();
  }
  scale(q, 1.0 / qnorm);
  std::vector<std::vector<VectorXd>> basis;
  std::vector<double> alpha, beta;
  for (long k = 0; k < steps; ++k) {
    basis.push_back(q);
    std::vector<VectorXd> w = hv(q);
    alpha.push_back(dot(w, q));
    for (const auto &b : basis) {
      const double p = dot(w, b);
      for (size_t j = 0; j < n; ++j) {
        w[j] -= p * b[j];
      }
    }
    project(w);
    const double bnorm = std::sqrt(dot(w, w));
    if (!(bnorm > 1e-12) || k + 1 == steps) {
      break;
    }
    beta.push_back(bnorm);
    scale(w, 1.0 / bnorm);
    q = std::move(w);
  }
  const long dim = static_cast<long>(alpha.size());
  MatrixXd t = MatrixXd::Zero(dim, dim);
  for (long i = 0; i < dim; ++i) {
    t(i, i) = alpha[static_cast<size_t>(i)];
    if (i + 1 < dim) {
      t(i, i + 1) = t(i + 1, i) = beta[static_cast<size_t>(i)];
    }
  }
  const Eigen::SelfAdjointEigenSolver<MatrixXd> es(t);
  const VectorXd y = es.eigenvectors().col(0);
  mode.assign(n, VectorXd::Zero(x[0].size()));
  for (long i = 0; i < dim; ++i) {
    for (size_t j = 0; j < n; ++j) {
      mode[j] += y(i) * basis[static_cast<size_t>(i)][j];
    }
  }
  project(mode);
  scale(mode, 1.0 / std::sqrt(dot(mode, mode)));
  return es.eigenvalues()(0);
}

// Distance along +dir (sign = 1) or -dir (sign = -1) from the saddle at which
// V has dropped by `drop`, from a scan in steps of h; the lowest point found
// when V never drops that far.
// Energies along +dir (sign = 1) or -dir (sign = -1) from the saddle, in
// steps of h.
std::vector<double> scanFromSaddle(const VectorXd &saddle, const VectorXd &dir,
                                   double sign, double h, long maxPoints,
                                   const BatchPotential &potential) {
  if (!(h > 0.0) || !std::isfinite(h) || maxPoints < 1) {
    throw std::invalid_argument(
        "rate instanton: the scan from the saddle needs a positive step and "
        "at least one point");
  }
  std::vector<VectorXd> pts;
  for (long k = 1; k <= maxPoints; ++k) {
    pts.push_back(saddle + sign * h * static_cast<double>(k) * dir);
  }
  std::vector<double> v;
  std::vector<VectorXd> g;
  potential(pts, v, g);
  if (v.size() != pts.size()) {
    throw std::runtime_error(
        "rate instanton: potential returned the wrong count");
  }
  return v;
}

double turningDistance(const VectorXd &saddle, const VectorXd &dir,
                       double vSaddle, double drop, double sign, double h,
                       long maxPoints, const BatchPotential &potential) {
  if (!(drop > 0.0)) {
    return 0.0;
  }
  const std::vector<double> v =
      scanFromSaddle(saddle, dir, sign, h, maxPoints, potential);
  double prevV = vSaddle, prevS = 0.0, best = 0.0, bestV = vSaddle;
  for (long k = 0; k < maxPoints; ++k) {
    const double sk = h * static_cast<double>(k + 1);
    const double vk = v[static_cast<size_t>(k)];
    if (vk <= vSaddle - drop) {
      const double t = (prevV - (vSaddle - drop)) / (prevV - vk);
      return prevS + t * (sk - prevS);
    }
    if (vk < bestV) {
      bestV = vk;
      best = sk;
    }
    if (vk > prevV + 1e-12 && k > 0) {
      break; // past the minimum on this side
    }
    prevV = vk;
    prevS = sk;
  }
  return best;
}

double sideDrop(const VectorXd &saddle, const VectorXd &dir, double vSaddle,
                double sign, double h, long maxPoints,
                const BatchPotential &potential) {
  const std::vector<double> v =
      scanFromSaddle(saddle, dir, sign, h, maxPoints, potential);
  double lowest = vSaddle;
  for (long k = 0; k < maxPoints; ++k) {
    const double vk = v[static_cast<size_t>(k)];
    if (vk > lowest + 1e-12 && k > 0 && lowest < vSaddle) {
      return vSaddle - lowest; // found this side's minimum
    }
    lowest = std::min(lowest, vk);
  }
  return vSaddle - lowest; // still falling: the drop to the last point
}

struct RingMode {
  double theta = 0.0;
  double residual = 0.0;
  std::vector<VectorXd> vector;
};

// Lowest Ritz pairs of a symmetric ring operator, full reorthogonalisation.
// `steps` at the dimension is the whole spectrum.
std::vector<RingMode> lowestRingModes(
    const std::function<std::vector<VectorXd>(const std::vector<VectorXd> &)>
        &apply,
    std::vector<VectorXd> start, long steps) {
  const size_t n = start.size();
  const long f = start.empty() ? 0 : start.front().size();
  const double n0 = std::sqrt(dot(start, start));
  if (!(n0 > 0.0) || f < 1) {
    throw std::runtime_error("instantonRate: Lanczos was given a zero vector");
  }
  scale(start, 1.0 / n0);
  std::vector<std::vector<VectorXd>> basis;
  std::vector<double> alpha;
  std::vector<double> beta;
  std::vector<VectorXd> q = std::move(start);
  for (long k = 0; k < steps; ++k) {
    basis.push_back(q);
    std::vector<VectorXd> w = apply(q);
    alpha.push_back(dot(w, q));
    for (int pass = 0; pass < 2; ++pass) {
      for (const auto &b : basis) {
        const double p = dot(w, b);
        for (size_t j = 0; j < n; ++j) {
          w[j] -= p * b[j];
        }
      }
    }
    const double bnorm = std::sqrt(dot(w, w));
    if (!(bnorm > 1e-14) || k + 1 == steps) {
      break;
    }
    beta.push_back(bnorm);
    scale(w, 1.0 / bnorm);
    q = std::move(w);
  }
  const long m = static_cast<long>(alpha.size());
  MatrixXd tridiag = MatrixXd::Zero(m, m);
  for (long i = 0; i < m; ++i) {
    tridiag(i, i) = alpha[static_cast<size_t>(i)];
    if (i + 1 < m) {
      tridiag(i, i + 1) = tridiag(i + 1, i) = beta[static_cast<size_t>(i)];
    }
  }
  const Eigen::SelfAdjointEigenSolver<MatrixXd> es(tridiag);
  std::vector<RingMode> modes;
  modes.reserve(static_cast<size_t>(m));
  for (long i = 0; i < m; ++i) {
    RingMode mode;
    mode.theta = es.eigenvalues()(i);
    mode.vector.assign(n, VectorXd::Zero(f));
    const VectorXd y = es.eigenvectors().col(i);
    for (long s = 0; s < m; ++s) {
      for (size_t j = 0; j < n; ++j) {
        mode.vector[j] += y(s) * basis[static_cast<size_t>(s)][j];
      }
    }
    scale(mode.vector, 1.0 / std::sqrt(dot(mode.vector, mode.vector)));
    const std::vector<VectorXd> applied = apply(mode.vector);
    double residual = 0.0;
    for (size_t j = 0; j < n; ++j) {
      residual += (applied[j] - mode.theta * mode.vector[j]).squaredNorm();
    }
    mode.residual = std::sqrt(residual);
    modes.push_back(std::move(mode));
  }
  return modes;
}

// Factored cyclic ring Hessian: the open chain plus the corner coupling
// M between bead 0 and bead N-1.
// det(H_open + P M P^T) = det(H_open) det(M) det(M^{-1} + P^T H_open^{-1} P),
// and |det M| = c^{2f}. A singular ring makes the last factor zero.
struct CyclicFactor {
  BlockChain open;
  Eigen::PartialPivLU<ColMajorXd> cornerLu;
  double c;
  long f;
  long n;
  double logAbs;
  bool singular;

  CyclicFactor(double cIn, const std::vector<MatrixXd> &diag)
      : open(cIn, diag),
        c(cIn),
        f(diag.front().rows()),
        n(static_cast<long>(diag.size())),
        logAbs(0.0),
        singular(false) {
    const MatrixXd eye = MatrixXd::Identity(f, f);
    const MatrixXd zero = MatrixXd::Zero(f, f);
    std::vector<MatrixXd> rhs(static_cast<size_t>(n), zero);
    rhs.front() = eye;
    const std::vector<MatrixXd> fromFirst = open.solve(rhs);
    rhs.front() = zero;
    rhs.back() = eye;
    const std::vector<MatrixXd> fromLast = open.solve(rhs);
    MatrixXd corner(2 * f, 2 * f);
    corner.topLeftCorner(f, f) = fromFirst.front();
    corner.bottomLeftCorner(f, f) = fromFirst.back();
    corner.topRightCorner(f, f) = fromLast.front();
    corner.bottomRightCorner(f, f) = fromLast.back();
    corner.topRightCorner(f, f) -= eye / c;
    corner.bottomLeftCorner(f, f) -= eye / c;
    cornerLu.compute(ColMajorXd(corner));
    logAbs = open.logAbsDet() + 2.0 * static_cast<double>(f) * std::log(c);
    const MatrixXd &upper = cornerLu.matrixLU();
    // A pivot at round-off of the corner's own scale is a singular ring: a
    // zero mode leaves exactly that, never an exact zero.
    const double floor = 1e-12 * corner.cwiseAbs().maxCoeff();
    for (long i = 0; i < upper.rows(); ++i) {
      const double pivot = upper(i, i);
      if (!(std::abs(pivot) > floor)) {
        singular = true;
        logAbs = -std::numeric_limits<double>::infinity();
        return;
      }
      logAbs += std::log(std::abs(pivot));
    }
  }

  std::vector<VectorXd> solve(const std::vector<VectorXd> &rhs) const {
    if (singular || static_cast<long>(rhs.size()) != n) {
      throw std::runtime_error("cyclic ring: singular");
    }
    std::vector<VectorXd> y = open.solve(rhs);
    VectorXd g(2 * f);
    g.head(f) = y.front();
    g.tail(f) = y.back();
    const VectorXd z = cornerLu.solve(g);
    std::vector<VectorXd> bump(static_cast<size_t>(n), VectorXd::Zero(f));
    bump.front() = z.head(f);
    bump.back() = z.tail(f);
    const std::vector<VectorXd> corr = open.solve(bump);
    for (long j = 0; j < n; ++j) {
      y[static_cast<size_t>(j)] -= corr[static_cast<size_t>(j)];
    }
    return y;
  }
};

// J = T + G K G^T over the chain T: the closure blocks (-c I between the
// last bead and the first, c / w_{N-1} under link weights) when `closed`,
// and symmetric rank-one terms kappa_i u_i u_i^T. Woodbury gives J^{-1} b,
// the determinant lemma ln|det J| and Haynsworth the inertia, all
// O(N f^3), so the N f by N f matrix is never formed.
class WoodburyRing {
public:
  WoodburyRing(double c, const std::vector<MatrixXd> &diag, bool closed,
               const std::vector<std::vector<VectorXd>> &extras,
               const std::vector<double> &kappas, bool spectrum,
               const std::vector<double> *weight = nullptr)
      : n_(static_cast<long>(diag.size())),
        f_(diag.front().rows()),
        closed_(closed),
        chain_(c, diag, spectrum, weight),
        extras_(extras) {
    const long base = closed ? 2 * f_ : 0;
    const long m = base + static_cast<long>(extras.size());
    kinv_ = MatrixXd::Zero(m, m);
    MatrixXd k = MatrixXd::Zero(m, m);
    if (closed) {
      const double cl = chain_.closingSpring();
      kinv_.block(0, f_, f_, f_) = -MatrixXd::Identity(f_, f_) / cl;
      kinv_.block(f_, 0, f_, f_) = -MatrixXd::Identity(f_, f_) / cl;
      k.block(0, f_, f_, f_) = -cl * MatrixXd::Identity(f_, f_);
      k.block(f_, 0, f_, f_) = -cl * MatrixXd::Identity(f_, f_);
    }
    for (size_t i = 0; i < extras.size(); ++i) {
      const long r = base + static_cast<long>(i);
      kinv_(r, r) = 1.0 / kappas[i];
      k(r, r) = kappas[i];
    }
    if (m == 0) {
      ok_ = true;
      logAbsDet_ = chain_.logAbsDet();
      negative_ = chain_.negative();
      return;
    }
    gtg_ = MatrixXd::Zero(m, m);
    for (long col = 0; col < m; ++col) {
      gtg_.col(col) = pieces(chain_.solve(column(col)));
    }
    woodbury_.compute(ColMajorXd(kinv_ + gtg_));
    ok_ = gtg_.array().isFinite().all();
    if (spectrum) {
      const Eigen::PartialPivLU<ColMajorXd> lu(
          ColMajorXd(MatrixXd::Identity(m, m) + k * gtg_));
      double logDet = 0.0;
      for (long i = 0; i < m; ++i) {
        const double u = lu.matrixLU()(i, i);
        if (u == 0.0) {
          ok_ = false;
          logAbsDet_ = -std::numeric_limits<double>::infinity();
          return;
        }
        logDet += std::log(std::abs(u));
      }
      logAbsDet_ = chain_.logAbsDet() + logDet;
      // neg(J) = neg(T) + neg(S) - neg(-K^{-1}), S = -K^{-1} - G^T T^{-1} G.
      const ColMajorXd sMat = -kinv_ - gtg_;
      const ColMajorXd sSym = 0.5 * (sMat + sMat.transpose());
      const Eigen::SelfAdjointEigenSolver<ColMajorXd> es(
          sSym, Eigen::EigenvaluesOnly);
      const ColMajorXd kn = -kinv_;
      const Eigen::SelfAdjointEigenSolver<ColMajorXd> ek(
          kn, Eigen::EigenvaluesOnly);
      negative_ = chain_.negative() + (es.eigenvalues().array() < 0.0).count() -
                  (ek.eigenvalues().array() < 0.0).count();
    }
  }
  bool ok() const { return ok_; }
  std::vector<VectorXd> solve(const std::vector<VectorXd> &b) const {
    std::vector<VectorXd> tb = chain_.solve(b);
    if (kinv_.rows() == 0) {
      return tb;
    }
    const VectorXd y = woodbury_.solve(pieces(tb));
    const std::vector<VectorXd> gy = chain_.solve(expand(y));
    for (size_t j = 0; j < tb.size(); ++j) {
      tb[j] -= gy[j];
    }
    return tb;
  }
  double logAbsDet() const { return logAbsDet_; }
  long negative() const { return negative_; }

private:
  std::vector<VectorXd> column(long col) const {
    const long base = closed_ ? 2 * f_ : 0;
    if (col < base) {
      std::vector<VectorXd> g(static_cast<size_t>(n_), VectorXd::Zero(f_));
      g[static_cast<size_t>(col < f_ ? 0 : n_ - 1)](col % f_) = 1.0;
      return g;
    }
    return extras_[static_cast<size_t>(col - base)];
  }
  VectorXd pieces(const std::vector<VectorXd> &x) const {
    const long base = closed_ ? 2 * f_ : 0;
    VectorXd out(base + static_cast<long>(extras_.size()));
    if (closed_) {
      out.head(f_) = x[0];
      out.segment(f_, f_) = x[static_cast<size_t>(n_ - 1)];
    }
    for (size_t i = 0; i < extras_.size(); ++i) {
      out(base + static_cast<long>(i)) = dot(extras_[i], x);
    }
    return out;
  }
  std::vector<VectorXd> expand(const VectorXd &y) const {
    const long base = closed_ ? 2 * f_ : 0;
    std::vector<VectorXd> g(static_cast<size_t>(n_), VectorXd::Zero(f_));
    if (closed_) {
      g[0] += y.head(f_);
      g[static_cast<size_t>(n_ - 1)] += y.segment(f_, f_);
    }
    for (size_t i = 0; i < extras_.size(); ++i) {
      const double w = y(base + static_cast<long>(i));
      for (long j = 0; j < n_; ++j) {
        g[static_cast<size_t>(j)] += w * extras_[i][static_cast<size_t>(j)];
      }
    }
    return g;
  }

  long n_, f_;
  bool closed_;
  HaynsworthChain chain_;
  std::vector<std::vector<VectorXd>> extras_;
  MatrixXd kinv_, gtg_;
  Eigen::PartialPivLU<ColMajorXd> woodbury_;
  bool ok_ = false;
  double logAbsDet_ = 0.0;
  long negative_ = 0;
};

// Diagonal blocks of the closed ring (H + 2 c I) or of the half chain from
// one turning point to the other (end blocks H / 2 + c I).
std::vector<MatrixXd>
ringDiagonal(const std::vector<MatrixXd> &physical, double c, bool half,
             const std::vector<double> *weight = nullptr) {
  const long beads = static_cast<long>(physical.size());
  const long f = physical.front().rows();
  const bool weighted = weight != nullptr && !weight->empty();
  if (weighted && (half || static_cast<long>(weight->size()) != beads)) {
    throw std::invalid_argument(
        "link weights must be one positive value per bead");
  }
  std::vector<MatrixXd> diag(static_cast<size_t>(beads));
  for (long j = 0; j < beads; ++j) {
    const bool end = half && (j == 0 || j + 1 == beads);
    MatrixXd block = 0.5 * (physical[static_cast<size_t>(j)] +
                            physical[static_cast<size_t>(j)].transpose());
    if (end) {
      block *= 0.5;
    }
    double add = end ? c : 2.0 * c;
    if (weighted) {
      const double wj = (*weight)[static_cast<size_t>(j)];
      const double wp = (*weight)[static_cast<size_t>((j + beads - 1) % beads)];
      if (!(wj > 0.0) || !(wp > 0.0) || !std::isfinite(wj) ||
          !std::isfinite(wp)) {
        throw std::invalid_argument(
            "link weights must be one positive value per bead");
      }
      add = c / wj + c / wp;
    }
    block += add * MatrixXd::Identity(f, f);
    diag[static_cast<size_t>(j)] = block;
  }
  return diag;
}

// (diag - c neighbours) v for the closed ring or the open half chain.
std::vector<VectorXd>
applyDiagonal(const std::vector<MatrixXd> &diag, double c, bool closed,
              const std::vector<VectorXd> &v,
              const std::vector<double> *weight = nullptr) {
  const size_t n = v.size();
  const bool weighted = weight != nullptr && !weight->empty();
  if (weighted && (!closed || weight->size() != n)) {
    throw std::invalid_argument(
        "link weights must be one positive value per bead");
  }
  std::vector<VectorXd> out(n);
  for (size_t j = 0; j < n; ++j) {
    out[j] = diag[j] * v[j];
    const size_t prev = (j + n - 1) % n;
    const size_t next = (j + 1) % n;
    double cPrev = c;
    double cNext = c;
    if (weighted) {
      const double wp = (*weight)[prev];
      const double wj = (*weight)[j];
      if (!(wp > 0.0) || !(wj > 0.0)) {
        throw std::invalid_argument(
            "link weights must be one positive value per bead");
      }
      cPrev = c / wp;
      cNext = c / wj;
    }
    if (j > 0 || closed) {
      out[j] -= cPrev * v[prev];
    }
    if (j + 1 < n || closed) {
      out[j] -= cNext * v[next];
    }
  }
  return out;
}

} // namespace

namespace {

void requireCyclicBlocks(double c, const std::vector<MatrixXd> &diag,
                         const char *what) {
  if (!(c > 0.0) || diag.empty()) {
    throw std::invalid_argument(std::string(what) +
                                ": need a positive spring constant and blocks");
  }
  const long f = diag.front().rows();
  const long n = static_cast<long>(diag.size());
  if (f < 1 || n < 2) {
    throw std::invalid_argument(std::string(what) +
                                ": need at least two beads and one coordinate");
  }
  for (const auto &block : diag) {
    if (block.rows() != f || block.cols() != f) {
      throw std::invalid_argument(std::string(what) +
                                  ": the blocks differ in size");
    }
  }
}

} // namespace

RingSpectrum ringSpectrum(const std::vector<MatrixXd> &beadHessians, double c,
                          const std::vector<VectorXd> &tau) {
  if (beadHessians.empty() || beadHessians.size() != tau.size()) {
    throw std::invalid_argument(
        "ringSpectrum: N bead Hessians and N tau blocks");
  }
  const std::vector<MatrixXd> diag = ringDiagonal(beadHessians, c, false);
  // Lifted by the spring, as the rate lifts it: a unit lift would leave
  // ln|1 + lambda_0| in det', a unit-dependent amount.
  const WoodburyRing ring(c, diag, true, {tau}, {c}, true);
  if (!ring.ok()) {
    throw std::runtime_error("ringSpectrum: singular ring");
  }
  RingSpectrum out;
  out.zeroEigenvalue = dot(tau, applyDiagonal(diag, c, true, tau));
  out.logDetPrime =
      ring.logAbsDet() - std::log(std::abs(c + out.zeroEigenvalue));
  out.negativeModes = ring.negative();
  return out;
}

double cyclicRingLogAbsDet(double c, const std::vector<MatrixXd> &diag) {
  requireCyclicBlocks(c, diag, "cyclicRingLogAbsDet");
  return CyclicFactor(c, diag).logAbs;
}

std::vector<VectorXd> cyclicRingSolve(double c,
                                      const std::vector<MatrixXd> &diag,
                                      const std::vector<VectorXd> &rhs) {
  requireCyclicBlocks(c, diag, "cyclicRingSolve");
  if (static_cast<long>(rhs.size()) != static_cast<long>(diag.size())) {
    throw std::invalid_argument(
        "cyclicRingSolve: one right-hand side per bead");
  }
  for (const auto &row : rhs) {
    if (row.size() != diag.front().rows()) {
      throw std::invalid_argument(
          "cyclicRingSolve: the right-hand side does not match the blocks");
    }
  }
  return CyclicFactor(c, diag).solve(rhs);
}

namespace {

// Central difference of dV/dq. One batch of 2 f displaced beads.
MatrixXd fdPhysicalHessian(const VectorXd &q, const BatchPotential &potential,
                           double eps) {
  const long f = q.size();
  std::vector<VectorXd> pts;
  pts.reserve(static_cast<size_t>(2 * f));
  for (long a = 0; a < f; ++a) {
    VectorXd qp = q;
    VectorXd qm = q;
    qp[a] += eps;
    qm[a] -= eps;
    pts.push_back(std::move(qp));
    pts.push_back(std::move(qm));
  }
  std::vector<double> v;
  std::vector<VectorXd> g;
  potential(pts, v, g);
  if (static_cast<long>(g.size()) != 2 * f) {
    throw std::runtime_error(
        "rate instanton: the Hessian sample returned the wrong count");
  }
  MatrixXd h(f, f);
  for (long a = 0; a < f; ++a) {
    h.col(a) =
        (g[static_cast<size_t>(2 * a)] - g[static_cast<size_t>(2 * a + 1)]) /
        (2.0 * eps);
  }
  return (0.5 * (h + h.transpose())).eval();
}

// Bofill mix of Powell's symmetric Broyden and SR1. H is d2V/dq2.
void bofillUpdate(MatrixXd &h, const VectorXd &dq, const VectorXd &dg) {
  const double dq2 = dq.squaredNorm();
  if (!(dq2 > 1e-24)) {
    return;
  }
  const VectorXd r = dg - h * dq;
  const double rq = r.dot(dq);
  const double r2 = r.squaredNorm();
  const double phi = r2 * dq2 > 1e-30 ? (rq * rq) / (r2 * dq2) : 0.0;
  const double inv = 1.0 / dq2;
  h.noalias() += (1.0 - phi) * inv *
                 (r * dq.transpose() + dq * r.transpose() -
                  (rq * inv) * (dq * dq.transpose()));
  if (std::abs(rq) > 1e-12 * std::sqrt(std::max(0.0, r2 * dq2))) {
    h.noalias() += (phi / rq) * (r * r.transpose());
  }
  h = (0.5 * (h + h.transpose())).eval();
}

// Eigenvalues below -1e-6 of the largest |lambda|. Rigid-body directions
// sit at zero to round-off, and their sign carries no curvature; counting
// it would make the allowed count, and with it the update below, depend on
// noise in the last digits of the geometry.
long clearlyNegative(const VectorXd &lam) {
  if (lam.size() == 0) {
    return 0;
  }
  const double span = lam.cwiseAbs().maxCoeff();
  return (lam.array() < -1e-6 * span).count();
}

long negativeEigenvalues(const MatrixXd &h) {
  const ColMajorXd sym = 0.5 * (h + h.transpose());
  const Eigen::SelfAdjointEigenSolver<ColMajorXd> es(sym,
                                                     Eigen::EigenvaluesOnly);
  return clearlyNegative(es.eigenvalues());
}

// A Bofill update that keeps the block's count of negative curvatures at
// `allowed`, the count the last exact (finite-difference) block had. A
// secant pair carries curvature along one direction only; on a block of
// many coordinates with noisy gradient differences it can open new
// negative directions the surface does not have, and those then steer the
// ring's index-1 step. Extra negative eigenvalues, the least negative
// first, are mirrored to |lambda|. A negative `allowed` leaves the update
// alone.
void inertiaKeepingUpdate(MatrixXd &h, const VectorXd &dq, const VectorXd &dg,
                          long allowed) {
  bofillUpdate(h, dq, dg);
  if (allowed < 0) {
    return;
  }
  const ColMajorXd sym = 0.5 * (h + h.transpose());
  const Eigen::SelfAdjointEigenSolver<ColMajorXd> es(sym);
  const VectorXd lam = es.eigenvalues();
  const long negative = clearlyNegative(lam);
  if (negative <= allowed) {
    return;
  }
  VectorXd fixed = lam;
  // Ascending order: indices allowed .. negative - 1 are the extra ones.
  for (long i = allowed; i < negative; ++i) {
    fixed(i) = std::abs(lam(i));
  }
  h = es.eigenvectors() * fixed.asDiagonal() * es.eigenvectors().transpose();
}

VectorXd packBeads(const std::vector<VectorXd> &x) {
  const long f = x.front().size();
  VectorXd flat(static_cast<long>(x.size()) * f);
  for (long j = 0; j < static_cast<long>(x.size()); ++j) {
    flat.segment(j * f, f) = x[static_cast<size_t>(j)];
  }
  return flat;
}

void addPacked(std::vector<VectorXd> &x, const VectorXd &step) {
  const long f = x.front().size();
  for (long j = 0; j < static_cast<long>(x.size()); ++j) {
    x[static_cast<size_t>(j)] += step.segment(j * f, f);
  }
}

double packedBeadNorm(const VectorXd &step, long f) {
  double big = 0.0;
  const long n = step.size() / f;
  for (long j = 0; j < n; ++j) {
    big = std::max(big, step.segment(j * f, f).norm());
  }
  return big;
}

bool finiteBeads(const std::vector<VectorXd> &x) {
  for (const auto &q : x) {
    if (!q.array().isFinite().all()) {
      return false;
    }
  }
  return true;
}

// Bead velocity times beta_N hbar: (q_{j+1} - q_{j-1}) / 2 on a uniform
// ring, the three-point derivative over the two time steps under link
// weights.
std::vector<VectorXd> beadVelocities(const std::vector<VectorXd> &x,
                                     const std::vector<double> *weight) {
  const size_t n = x.size();
  const bool weighted = weight != nullptr && !weight->empty();
  std::vector<VectorXd> out(n);
  for (size_t j = 0; j < n; ++j) {
    const size_t prev = (j + n - 1) % n;
    const size_t next = (j + 1) % n;
    if (!weighted) {
      out[j] = 0.5 * (x[next] - x[prev]);
    } else {
      const double a = (*weight)[prev];
      const double b = (*weight)[j];
      out[j] = (a * a * (x[next] - x[j]) + b * b * (x[j] - x[prev])) /
               (a * b * (a + b));
    }
  }
  return out;
}

// Normalised bead velocity. Empty when the beads coincide.
VectorXd timeTranslation(const std::vector<VectorXd> &x,
                         const std::vector<double> *weight = nullptr) {
  const long n = static_cast<long>(x.size());
  const long f = x.front().size();
  const std::vector<VectorXd> vel = beadVelocities(x, weight);
  VectorXd tau(n * f);
  for (long j = 0; j < n; ++j) {
    tau.segment(j * f, f) = vel[static_cast<size_t>(j)];
  }
  const double nrm = tau.norm();
  if (!(nrm > 0.0)) {
    return VectorXd();
  }
  tau /= nrm;
  return tau;
}

// B_N, sum_j |q_{j+1} - q_j|^2: the squared speed of the ring's time shift
// times (beta_N hbar)^2. Link j of a weighted ring lasts w_j, so its
// velocity is the difference over w_j.
double ringSpeed(const std::vector<VectorXd> &x,
                 const std::vector<double> &weight) {
  if (!weight.empty() && weight.size() != x.size()) {
    throw std::invalid_argument(
        "link weights must be one positive value per bead");
  }
  double b = 0.0;
  for (size_t j = 0; j < x.size(); ++j) {
    const double d = (x[(j + 1) % x.size()] - x[j]).squaredNorm();
    b += weight.empty() ? d : d / (weight[j] * weight[j]);
  }
  return b;
}

struct Climb {
  long index = -1;
  double curvature = 0.0;
  long negative = 0;
};

// Cosine between the turning points, opened by (1 - T / Tc) of the lower
// barrier, over each bead's imaginary time. The far turning point sits on
// bead 0.
std::vector<VectorXd> cosineSeed(const VectorXd &saddle, const VectorXd &dir,
                                 double lambda0, double temperature,
                                 double crossover, long nBeads,
                                 const BatchPotential &potential,
                                 const std::vector<double> &weight = {}) {
  if (!weight.empty() && static_cast<long>(weight.size()) != nBeads) {
    throw std::invalid_argument(
        "link weights must be one positive value per bead");
  }
  std::vector<double> v0;
  std::vector<VectorXd> g0;
  potential({saddle}, v0, g0);
  const double vS = v0.at(0);
  const double h = 0.25 * std::sqrt(2.0 * kBoltzmann * crossover / -lambda0);
  const long pts = 200;
  const double dPlus = sideDrop(saddle, dir, vS, 1.0, h, pts, potential);
  const double dMinus = sideDrop(saddle, dir, vS, -1.0, h, pts, potential);
  const double dMin = std::min(dPlus, dMinus);
  const double drop = (1.0 - temperature / crossover) *
                      (dMin > 0.0 ? dMin : kBoltzmann * crossover);
  const double sPlus =
      turningDistance(saddle, dir, vS, drop, 1.0, h, pts, potential);
  const double sMinus =
      turningDistance(saddle, dir, vS, drop, -1.0, h, pts, potential);
  std::vector<VectorXd> guess(static_cast<size_t>(nBeads));
  double time = 0.0;
  for (long j = 0; j < nBeads; ++j) {
    const double ct =
        std::cos(2.0 * std::numbers::pi * time / static_cast<double>(nBeads));
    guess[static_cast<size_t>(j)] =
        saddle + dir * (ct >= 0.0 ? sPlus * ct : sMinus * ct);
    time += weight.empty() ? 1.0 : weight[static_cast<size_t>(j)];
  }
  return guess;
}

// Index-1 Newton step through the block chain: a negative climb eigenvalue
// stays and a raw Newton step climbs it; a positive one is flipped, as is
// every other negative Ritz value off the cycle; a tiny one is parked at a
// spring-sized curvature. The cycle keeps its component of the step, on its
// own curvature, and is lifted to a spring-sized one only while that
// curvature is near zero; the rigid modes are projected out. Each flip is a
// rank-one term in the Woodbury correction, so the solve stays O(N f^3).
VectorXd chainIndexOneStep(const std::vector<RingMode> &ritz,
                           const Climb &climb,
                           const std::vector<MatrixXd> &diag, double spring,
                           bool closed, const std::vector<VectorXd> &grad,
                           const VectorXd &tau, const ColMajorXd &denseOperator,
                           const std::vector<std::vector<VectorXd>> &nullRing,
                           const std::vector<double> *weight = nullptr,
                           const std::vector<double> &eta = {},
                           const MatrixXd &physicalBathHessian = MatrixXd()) {
  if (climb.index < 0 || ritz.empty() || grad.empty()) {
    return VectorXd();
  }
  const long f = grad.front().size();
  const long dim = static_cast<long>(grad.size()) * f;
  const double cut = -1e-8 * std::max(1.0, spring);
  const double tiny = 1e-8 * std::max(1.0, spring);
  const double parked = std::max(1.0, spring);
  std::vector<std::vector<VectorXd>> extras;
  std::vector<double> kappas;
  std::vector<VectorXd> tauRing;
  if (tau.size() == dim) {
    tauRing.assign(grad.size(), VectorXd::Zero(f));
    for (size_t j = 0; j < grad.size(); ++j) {
      tauRing[j] = tau.segment(static_cast<long>(j) * f, f);
    }
    // On a discrete ring the time shift has a small curvature of its own,
    // and the stationary ring is where Newton on that curvature leads; the
    // lift is only for a cycle too flat to solve with.
    double cycleCurvature = 0.0;
    for (const auto &m : ritz) {
      if (std::abs(dot(m.vector, tauRing)) > 0.5) {
        cycleCurvature = m.theta;
        break;
      }
    }
    if (std::abs(cycleCurvature) <= 1e-6 * std::max(1.0, spring)) {
      extras.push_back(tauRing);
      kappas.push_back(spring);
    }
  }
  // The rigid ring motions are lifted like the cycle.
  auto onNull = [&](const std::vector<VectorXd> &m) {
    for (const auto &r : nullRing) {
      if (std::abs(dot(m, r)) > 0.5) {
        return true;
      }
    }
    return false;
  };
  for (const auto &r : nullRing) {
    extras.push_back(r);
    kappas.push_back(spring);
  }
  for (size_t i = 0; i < ritz.size(); ++i) {
    if (!tauRing.empty() && std::abs(dot(ritz[i].vector, tauRing)) > 0.5) {
      continue;
    }
    if (onNull(ritz[i].vector)) {
      continue;
    }
    const double li = ritz[i].theta;
    const bool isClimb = static_cast<long>(i) == climb.index;
    if ((isClimb && li > 0.0) || (!isClimb && li < cut)) {
      extras.push_back(ritz[i].vector);
      kappas.push_back(-2.0 * li);
    } else if (!isClimb && std::abs(li) <= tiny) {
      extras.push_back(ritz[i].vector);
      kappas.push_back(parked - li);
    }
  }
  std::vector<VectorXd> rhs = grad;
  scale(rhs, -1.0);
  // The operator the step solves with: the ring plus every rank-one term.
  auto applyShifted = [&](const std::vector<VectorXd> &x) {
    std::vector<VectorXd> out = applyDiagonal(diag, spring, closed, x, weight);
    if (physicalBathHessian.size()) {
      const VectorXd added = physicalBathHessian * packBeads(x);
      for (size_t j = 0; j < out.size(); ++j)
        out[j] += added.segment(j * f, f);
    }
    if (!eta.empty()) {
      double energy = 0.0;
      addFrictionBath(x, energy, out, eta);
    }
    for (size_t i = 0; i < extras.size(); ++i) {
      const double w = kappas[i] * dot(extras[i], x);
      for (size_t j = 0; j < out.size(); ++j) {
        out[j] += w * extras[i][j];
      }
    }
    return out;
  };
  const double rhsNorm = std::sqrt(dot(rhs, rhs));
  std::vector<VectorXd> stepRing;
  bool solved = false;
  try {
    if (dim <= kDenseRing || !eta.empty() || physicalBathHessian.size()) {
      throw std::runtime_error("dense ring or nonlocal bath: dense solve");
    }
    const WoodburyRing ring(spring, diag, closed, extras, kappas, false,
                            weight);
    if (ring.ok()) {
      stepRing = ring.solve(rhs);
      // Cutting the ring open can leave a Schur pivot near zero next to
      // the barrier, and the Woodbury solve then loses digits; iterative
      // refinement against the exact operator recovers them.
      for (int pass = 0; pass < 4; ++pass) {
        std::vector<VectorXd> r = applyShifted(stepRing);
        for (size_t j = 0; j < r.size(); ++j) {
          r[j] = rhs[j] - r[j];
        }
        const double rn = std::sqrt(dot(r, r));
        if (!std::isfinite(rn)) {
          break;
        }
        if (rn <= 1e-10 * std::max(1.0, rhsNorm)) {
          solved = true;
          break;
        }
        const std::vector<VectorXd> dx = ring.solve(r);
        for (size_t j = 0; j < stepRing.size(); ++j) {
          stepRing[j] += dx[j];
        }
      }
    }
  } catch (const std::runtime_error &) {
    solved = false;
  }
  if (!solved && dim <= kDenseRing) {
    // A small ring is cheap to solve densely when the chain cannot.
    const long n = static_cast<long>(grad.size());
    ColMajorXd jt = denseOperator;
    for (size_t i = 0; i < extras.size(); ++i) {
      const VectorXd mode = packBeads(extras[i]);
      jt.noalias() += mode * (kappas[i] * mode).transpose();
    }
    const Eigen::PartialPivLU<ColMajorXd> lu(jt);
    const VectorXd x = lu.solve(packBeads(rhs));
    stepRing.assign(static_cast<size_t>(n), VectorXd::Zero(f));
    for (long j = 0; j < n; ++j) {
      stepRing[static_cast<size_t>(j)] = x.segment(j * f, f);
    }
    solved = x.array().isFinite().all();
  }
  if (!solved && stepRing.empty()) {
    return VectorXd();
  }
  // The cycle component stays: a gradient along it has to be stepped out.
  VectorXd step = packBeads(stepRing);
  for (const auto &r : nullRing) {
    const VectorXd rf = packBeads(r);
    if (rf.size() == step.size()) {
      step -= step.dot(rf) * rf;
    }
  }
  if (!step.array().isFinite().all()) {
    return VectorXd();
  }
  return step;
}

// Non-increasing isotonic regression (pool adjacent violators).
std::vector<double> pavaNonIncreasing(const std::vector<double> &values) {
  const long n = static_cast<long>(values.size());
  struct Block {
    long start;
    long end;
    double average;
    double weight;
  };
  std::vector<Block> blocks;
  blocks.reserve(static_cast<size_t>(n));
  for (long i = 0; i < n; ++i) {
    blocks.push_back(Block{i, i, -values[static_cast<size_t>(i)], 1.0});
    while (blocks.size() >= 2 &&
           blocks[blocks.size() - 2].average > blocks.back().average) {
      const Block b = blocks.back();
      blocks.pop_back();
      Block &a = blocks.back();
      const double w = a.weight + b.weight;
      a.average = (a.average * a.weight + b.average * b.weight) / w;
      a.end = b.end;
      a.weight = w;
    }
  }
  std::vector<double> out(static_cast<size_t>(n));
  for (const Block &b : blocks) {
    for (long i = b.start; i <= b.end; ++i) {
      out[static_cast<size_t>(i)] = -b.average;
    }
  }
  return out;
}

// Beads 0..last move along the unit vector dir until that coordinate is
// monotone.
// The sense follows the two ends, so an arbitrary eigenvector sign is harmless.
void projectMonotonePrefix(std::vector<VectorXd> &q, long last,
                           const VectorXd &dir) {
  if (last < 1 || q.empty() || dir.size() != q.front().size()) {
    return;
  }
  const long m = last;
  std::vector<double> s(static_cast<size_t>(m + 1));
  for (long j = 0; j <= m; ++j) {
    s[static_cast<size_t>(j)] = dir.dot(q[static_cast<size_t>(j)]);
  }
  std::vector<double> target;
  if (s.front() >= s.back()) {
    target = pavaNonIncreasing(s);
  } else {
    std::vector<double> flipped(s.size());
    for (size_t j = 0; j < s.size(); ++j) {
      flipped[j] = -s[j];
    }
    target = pavaNonIncreasing(flipped);
    for (double &v : target) {
      v = -v;
    }
  }
  for (long j = 0; j <= m; ++j) {
    q[static_cast<size_t>(j)] +=
        (target[static_cast<size_t>(j)] - s[static_cast<size_t>(j)]) * dir;
  }
}

/// The rigid motions of a whole ring: the three translations and each free
/// rotation about the ring's centre of mass, built from the beads
/// themselves and orthonormalised (rank-revealing, so a linear ring keeps
/// two rotations). A rotation moves bead j along sqrt(m) e x (r_j - centre),
/// which differs from bead to bead, so a single structure's generator copied
/// to every bead is not a null vector of the ring Hessian.
std::vector<std::vector<VectorXd>>
ringRigidBasis(const std::vector<VectorXd> &q,
               const std::vector<double> &sqrtMasses, const VectorXd &reference,
               const std::array<bool, 3> &rotations) {
  std::vector<std::vector<VectorXd>> out;
  const long nAtoms = static_cast<long>(sqrtMasses.size());
  if (nAtoms == 0 || q.empty() || reference.size() != 3 * nAtoms ||
      q.front().size() != 3 * nAtoms) {
    return out;
  }
  const long nb = static_cast<long>(q.size());
  // Cartesian positions and the ring's centre of mass.
  Eigen::Vector3d centre = Eigen::Vector3d::Zero();
  double total = 0.0;
  for (long j = 0; j < nb; ++j) {
    for (long k = 0; k < nAtoms; ++k) {
      const double sm = sqrtMasses[static_cast<size_t>(k)];
      const Eigen::Vector3d r =
          reference.segment<3>(3 * k) +
          q[static_cast<size_t>(j)].segment<3>(3 * k) / sm;
      centre += sm * sm * r;
      total += sm * sm;
    }
  }
  centre /= total;
  std::vector<int> kinds{0, 1, 2};
  for (int c = 0; c < 3; ++c) {
    if (rotations[static_cast<size_t>(c)]) {
      kinds.push_back(3 + c);
    }
  }
  const long dim = nb * 3 * nAtoms;
  MatrixXd g = MatrixXd::Zero(dim, static_cast<long>(kinds.size()));
  for (size_t col = 0; col < kinds.size(); ++col) {
    const int kind = kinds[col];
    for (long j = 0; j < nb; ++j) {
      for (long k = 0; k < nAtoms; ++k) {
        const double sm = sqrtMasses[static_cast<size_t>(k)];
        Eigen::Vector3d d = Eigen::Vector3d::Zero();
        if (kind < 3) {
          d(kind) = sm;
        } else {
          const Eigen::Vector3d r =
              reference.segment<3>(3 * k) +
              q[static_cast<size_t>(j)].segment<3>(3 * k) / sm;
          Eigen::Vector3d e = Eigen::Vector3d::Zero();
          e(kind - 3) = 1.0;
          d = sm * e.cross(r - centre);
        }
        g.block(j * 3 * nAtoms + 3 * k, static_cast<long>(col), 3, 1) = d;
      }
    }
  }
  // Unit columns and a relative cut, so that translations and rotations
  // compete as directions. A rotation about the axis of a ring that is
  // straight to round-off has a generator of round-off size; it is no
  // rigid motion and must not be scaled up into one.
  ColMajorXd gc(dim, g.cols());
  long kept = 0;
  const double largest = g.colwise().norm().maxCoeff();
  for (long col = 0; col < g.cols(); ++col) {
    const double norm = g.col(col).norm();
    if (norm > 1e-8 * largest) {
      gc.col(kept++) = g.col(col) / norm;
    }
  }
  if (kept == 0) {
    return out;
  }
  Eigen::ColPivHouseholderQR<ColMajorXd> qr(gc.leftCols(kept));
  qr.setThreshold(1e-8);
  const long rank = qr.rank();
  const ColMajorXd basis = qr.householderQ() * ColMajorXd::Identity(dim, rank);
  for (long r = 0; r < rank; ++r) {
    std::vector<VectorXd> u(static_cast<size_t>(nb));
    for (long j = 0; j < nb; ++j) {
      u[static_cast<size_t>(j)] =
          basis.col(r).segment(j * 3 * nAtoms, 3 * nAtoms);
    }
    out.push_back(std::move(u));
  }
  return out;
}

struct NewtonOut {
  std::vector<VectorXd> beads;
  std::vector<double> energies;
  double ringPotential = 0.0;
  double bN = 0.0;
  long iterations = 0;
  bool converged = false;
  // Half ring, stationary, and not index 1. The odd-mode probe decides
  // whether the search continues on the whole ring.
  bool stalledHalf = false;
  // The beads fell together: B_N dropped below collapseFraction of the
  // starting ring, so the search left the bounce for a stationary point of
  // V.
  bool collapsed = false;
};

// Index-1 Newton on one ring. `x` holds N beads. A half ring optimises beads
// 0..N/2 and mirrors them. Trust is the largest bead displacement.
NewtonOut newtonInstanton(std::vector<VectorXd> guess, double c,
                          const MatrixXd &hessSaddle,
                          const RateInstantonOptions &options,
                          const BatchPotential &potential) {
  const long nBeads = options.beads;
  // Fold only an even ring that already matches under j -> N - j. An empty
  // guess is seeded into that shape before this call.
  // The folded Newton objective contains no bath term. Friction uses the
  // full objective so its energy and residual include the requested bath.
  // Link weights keep the whole ring.
  bool half = options.halfRing && options.discretization.empty() &&
              !options.friction && !options.physicalBath && nBeads % 2 == 0 &&
              static_cast<long>(guess.size()) == nBeads;
  if (half) {
    const long m = nBeads / 2;
    for (long j = 1; j < m; ++j) {
      if ((guess[static_cast<size_t>(j)] -
           guess[static_cast<size_t>(nBeads - j)])
              .norm() > 1e-8) {
        half = false;
        break;
      }
    }
  }
  if (half && !options.discretization.empty()) {
    throw std::invalid_argument("link weights need the full ring; a half ring "
                                "keeps the uniform spring");
  }
  const std::vector<double> *linkWeight =
      options.discretization.empty() ? nullptr : &options.discretization;
  std::vector<VectorXd> x;
  if (half) {
    const long m = nBeads / 2;
    x.resize(static_cast<size_t>(m + 1));
    for (long j = 0; j <= m; ++j) {
      x[static_cast<size_t>(j)] = guess[static_cast<size_t>(j)];
    }
  } else {
    x = std::move(guess);
  }
  const long f = x.front().size();
  const std::vector<double> eta = frictionEta(options, x.size());
  const MatrixXd hS = (0.5 * (hessSaddle + hessSaddle.transpose())).eval();
  // The rigid quotient: translations and free rotations of the whole ring
  // about its centre of mass, from the current beads, orthonormalised.
  const long nAtoms = static_cast<long>(options.rigidSqrtMasses.size());
  const bool quotient = nAtoms > 0 && 3 * nAtoms == hS.rows() &&
                        options.rigidReference.size() == 3 * nAtoms;
  auto ringRigid = [&](const std::vector<VectorXd> &q) {
    if (!quotient) {
      return std::vector<std::vector<VectorXd>>{};
    }
    return ringRigidBasis(q, options.rigidSqrtMasses, options.rigidReference,
                          options.rigidRotations);
  };
  std::vector<std::vector<VectorXd>> nullRing;
  // A one-dimensional well is already the saddle curvature. In more
  // dimensions the turning points are not the saddle, so each bead starts
  // from its own curvature and the Bofill update carries it.
  std::vector<MatrixXd> physical;
  const auto beadPotential =
      ownedEvaluation(potential, options, 0, static_cast<long>(x.size()));
  const auto derivativePotential =
      ownedEvaluation(potential, options, potential_owner::derivative);
  auto physicalAt = [&](const VectorXd &q) -> MatrixXd {
    if (!options.physicalHessian)
      return fdPhysicalHessian(q, derivativePotential,
                               options.physicalHessianStep);
    const MatrixXd h = options.physicalHessian(q);
    if (h.rows() != f || h.cols() != f || !h.allFinite() ||
        !h.isApprox(h.transpose(), 1e-12))
      throw std::invalid_argument(
          "rate instanton: invalid analytic physical Hessian");
    return h;
  };
  if (options.physicalHessian) {
    physical.resize(x.size());
    for (size_t j = 0; j < x.size(); ++j)
      physical[j] = physicalAt(x[j]);
  } else if (f == 1 || options.initialHessians != "finite_difference") {
    physical.assign(x.size(), hS);
  } else {
    physical.resize(x.size());
    for (size_t j = 0; j < x.size(); ++j) {
      physical[j] = physicalAt(x[j]);
    }
  }
  // Negative curvatures each bead block may carry between exact rebuilds.
  std::vector<long> allowedNegatives(x.size(), -1);
  auto recountNegatives = [&]() {
    if (f == 1) {
      return;
    }
    for (size_t j = 0; j < x.size(); ++j) {
      allowedNegatives[j] = negativeEigenvalues(physical[j]);
    }
  };
  recountNegatives();

  struct Obj {
    std::vector<VectorXd> grad;
    std::vector<VectorXd> gradPot;
    std::vector<double> energies;
    double u = 0.0;
  };
  auto objective = [&](const std::vector<VectorXd> &q) {
    Obj out;
    if (half) {
      // The potential is evaluated on beads 0..N/2. The closed ring is that
      // chain plus its mirror, and the folded gradient is half the derivative
      // of the closed-ring energy.
      const long m = static_cast<long>(q.size()) - 1;
      const long n = 2 * m;
      std::vector<double> vu;
      std::vector<VectorXd> gu;
      beadPotential(q, vu, gu);
      for (double &vj : vu) {
        vj -= options.energyShift;
      }
      if (vu.size() != q.size() || gu.size() != q.size()) {
        throw std::runtime_error(
            "rate instanton: potential returned the wrong count");
      }
      std::vector<VectorXd> full(static_cast<size_t>(n));
      std::vector<double> vFull(static_cast<size_t>(n));
      std::vector<VectorXd> gFull(static_cast<size_t>(n));
      for (long j = 0; j <= m; ++j) {
        full[static_cast<size_t>(j)] = q[static_cast<size_t>(j)];
        vFull[static_cast<size_t>(j)] = vu[static_cast<size_t>(j)];
        gFull[static_cast<size_t>(j)] = gu[static_cast<size_t>(j)];
      }
      for (long j = 1; j < m; ++j) {
        full[static_cast<size_t>(n - j)] = q[static_cast<size_t>(j)];
        vFull[static_cast<size_t>(n - j)] = vu[static_cast<size_t>(j)];
        gFull[static_cast<size_t>(n - j)] = gu[static_cast<size_t>(j)];
      }
      std::vector<VectorXd> gRing(static_cast<size_t>(n));
      double uFull = 0.0;
      double springE = 0.0;
      for (long j = 0; j < n; ++j) {
        const long prev = (j + n - 1) % n;
        const long next = (j + 1) % n;
        gRing[static_cast<size_t>(j)] =
            gFull[static_cast<size_t>(j)] +
            c * (2.0 * full[static_cast<size_t>(j)] -
                 full[static_cast<size_t>(prev)] -
                 full[static_cast<size_t>(next)]);
        springE +=
            (full[static_cast<size_t>(next)] - full[static_cast<size_t>(j)])
                .squaredNorm();
        uFull += vFull[static_cast<size_t>(j)];
      }
      uFull += 0.5 * c * springE;
      out.u = 0.5 * uFull;
      out.grad.resize(q.size());
      out.grad.front() = 0.5 * gRing.front();
      out.grad.back() = 0.5 * gRing[static_cast<size_t>(m)];
      for (long j = 1; j < m; ++j) {
        out.grad[static_cast<size_t>(j)] =
            0.5 *
            (gRing[static_cast<size_t>(j)] + gRing[static_cast<size_t>(n - j)]);
      }
      out.gradPot = std::move(gu);
      out.energies = std::move(vu);
    } else {
      const RingEval ev =
          evaluateRing(q, c, beadPotential, options.energyShift,
                       frictionEta(options, q.size()), options.discretization,
                       options.physicalBath);
      out.u = ev.u;
      out.grad = ev.grad;
      out.gradPot = ev.physicalGrad;
      out.energies = ev.v;
    }
    return out;
  };

  struct View {
    bool ok = false;
    std::vector<RingMode> ritz; // lowest Ritz pairs, ascending
    ColMajorXd denseOperator;
    double denseSpectralRadius = 0.0;
    std::vector<MatrixXd> diag; // ring blocks the step solves with
    MatrixXd physicalBathHessian;
    VectorXd tau;
    Climb climb;
    double gmax = 0.0;
  };
  // Turning-point blocks store half the closed-ring derivative. The
  // residual that stops the climb is the closed-ring residual.
  auto closedGmax = [&](const Obj &ev) {
    if (!half || ev.grad.size() < 2) {
      return largestBeadNorm(ev.grad);
    }
    double big = 2.0 * ev.grad.front().norm();
    big = std::max(big, 2.0 * ev.grad.back().norm());
    const long last = static_cast<long>(ev.grad.size()) - 1;
    for (long j = 1; j < last; ++j) {
      big = std::max(big, ev.grad[static_cast<size_t>(j)].norm());
    }
    return big;
  };
  // Lowest modes of the ring Hessian from matrix-vector products alone,
  // started along the saddle's unstable direction on every bead.
  std::vector<VectorXd> ritzStart(x.size(), VectorXd::Zero(f));
  VectorXd climbDir(f);
  {
    const ColMajorXd hs0 = physicalStaticCurvature(hS, x.front(), options);
    const Eigen::SelfAdjointEigenSolver<ColMajorXd> es0(hs0);
    climbDir = es0.eigenvectors().col(0);
    for (auto &v : ritzStart) {
      v = climbDir;
    }
  }
  // The climb follows the mode that overlaps the last one, as in dimer and
  // minimum-mode following: the lowest curvature can switch to another
  // channel, and climbing it walks the ring to a neighbouring saddle.
  std::vector<VectorXd> track = ritzStart;
  {
    const double n0 = std::sqrt(dot(track, track));
    if (n0 > 0.0) {
      scale(track, 1.0 / n0);
    }
  }
  // A half chain that folds back is a second bounce. The single instanton
  // is monotone in the saddle's unstable direction.
  if (half) {
    projectMonotonePrefix(x, static_cast<long>(x.size()) - 1, climbDir);
  }
  auto viewOf = [&](const Obj &ev) {
    if (options.physicalHessian) {
      for (size_t j = 0; j < x.size(); ++j)
        physical[j] = physicalAt(x[j]);
      recountNegatives();
    }
    nullRing = ringRigid(x);
    View v;
    if (options.physicalBath)
      v.physicalBathHessian =
          options.physicalBath->evaluate(x, c, true).hessian;
    const bool constantBath =
        eta.empty() || std::all_of(eta.begin(), eta.end(), [&](double value) {
          return value == eta.front();
        });
    v.tau = (half || !constantBath) ? VectorXd() : timeTranslation(x);
    // Physical curvature determines inertia. Known rigid motions enter the
    // quotient and the step solve without changing this operator.
    v.diag = ringDiagonal(physical, c, half, linkWeight);
    auto apply = [&](const std::vector<VectorXd> &vec) {
      std::vector<VectorXd> out =
          applyDiagonal(v.diag, c, !half, vec, linkWeight);
      if (v.physicalBathHessian.size()) {
        const VectorXd added = v.physicalBathHessian * packBeads(vec);
        for (size_t j = 0; j < out.size(); ++j)
          out[j] += added.segment(j * f, f);
      }
      if (!eta.empty()) {
        double energy = 0.0;
        addFrictionBath(vec, energy, out, eta);
      }
      return out;
    };
    if (v.tau.size() > 0) {
      std::vector<VectorXd> phase(x.size(), VectorXd::Zero(f));
      for (size_t j = 0; j < x.size(); ++j) {
        phase[j] = v.tau.segment(static_cast<long>(j) * f, f);
      }
      const auto residual = apply(phase);
      // A discrete time-shift direction can carry physical curvature.
      if (std::sqrt(dot(residual, residual)) > 1e-6 * std::max(1.0, c)) {
        v.tau.resize(0);
      }
    }
    const long dim = static_cast<long>(x.size()) * f;
    if (dim <= kDenseRing) {
      // A small ring takes its whole spectrum densely: every negative
      // curvature in every symmetry sector, exactly.
      const long nb = static_cast<long>(x.size());
      auto &big = v.denseOperator;
      big = ColMajorXd::Zero(dim, dim);
      if (eta.empty()) {
        for (long j = 0; j < nb; ++j)
          big.block(j * f, j * f, f, f) = v.diag[j];
        const long links = half ? nb - 1 : nb;
        for (long j = 0; j < links; ++j) {
          const long next = (j + 1) % nb;
          const double coupling =
              linkWeight && !linkWeight->empty() ? c / (*linkWeight)[j] : c;
          big.block(j * f, next * f, f, f).diagonal().array() -= coupling;
          big.block(next * f, j * f, f, f).diagonal().array() -= coupling;
        }
        if (v.physicalBathHessian.size())
          big += v.physicalBathHessian;
      } else {
        for (long col = 0; col < dim; ++col) {
          std::vector<VectorXd> e(static_cast<size_t>(nb), VectorXd::Zero(f));
          e[static_cast<size_t>(col / f)](col % f) = 1.0;
          big.col(col) = packBeads(apply(e));
        }
      }
      const ColMajorXd sym = 0.5 * (big + big.transpose());
      const auto [values, vectors] = symmetricRingSpectrum(
          sym, nullRing.empty() && options.allowThreadedSpectrum);
      v.denseSpectralRadius = values.cwiseAbs().maxCoeff();
      // The step uses the unstable and soft eigenvectors, the climb fallback,
      // and any mode with phase overlap above 1/2. For a normalized mode
      // u, |lambda| |u.t() tau| <= ||H tau|| for the retained phase.
      const double softLimit = 1e-8 * std::max(1.0, c);
      const double phaseLimit = v.tau.size() ? 2.0 * (sym * v.tau).norm() : 0.0;
      bool havePhysical = false;
      for (long i = 0; i < dim; ++i) {
        if (havePhysical && values(i) > std::max(softLimit, phaseLimit))
          break;
        RingMode m;
        m.theta = values(i);
        m.residual = 0.0;
        m.vector.assign(static_cast<size_t>(nb), VectorXd::Zero(f));
        for (long j = 0; j < nb; ++j) {
          m.vector[static_cast<size_t>(j)] = vectors.col(i).segment(j * f, f);
        }
        if (!havePhysical) {
          const bool phase =
              v.tau.size() && std::abs(v.tau.dot(vectors.col(i))) > 0.5;
          const bool rigid =
              std::any_of(nullRing.begin(), nullRing.end(), [&](const auto &r) {
                return std::abs(dot(m.vector, r)) > 0.5;
              });
          havePhysical = !phase && !rigid;
        }
        v.ritz.push_back(std::move(m));
      }
    } else {
      // The number of negative curvatures off the cycle, exactly, from the
      // inertia of the same chain with the cycle lifted by c.
      long negatives = 0;
      {
        std::vector<std::vector<VectorXd>> lift;
        std::vector<double> kap;
        if (v.tau.size() == dim) {
          std::vector<VectorXd> tauRing(x.size(), VectorXd::Zero(f));
          for (size_t j = 0; j < x.size(); ++j) {
            tauRing[j] = v.tau.segment(static_cast<long>(j) * f, f);
          }
          lift.push_back(std::move(tauRing));
          kap.push_back(c);
        }
        try {
          negatives =
              WoodburyRing(c, v.diag, !half, lift, kap, true, linkWeight)
                  .negative();
        } catch (const std::runtime_error &) {
          negatives = 0;
        }
      }
      // Lanczos deepens until every one of those negative curvatures is a
      // resolved Ritz pair; a flip on an unresolved vector corrupts the step.
      // The ring spectrum reaches 4 c, so residuals scale with c.
      const double resolvedTol = 1e-8 * std::max(1.0, 4.0 * c);
      auto resolvedNegatives = [&](const std::vector<RingMode> &modes) {
        long count = 0;
        for (const auto &m : modes) {
          if (m.theta < 0.0 && m.residual <= resolvedTol) {
            ++count;
          }
        }
        return count;
      };
      long steps = std::min(dim, std::max(60L, 4 * (negatives + 2)));
      for (;;) {
        // J commutes with the ring's mirror about any bead, so a start that
        // is mirror-symmetric spans no antisymmetric mode at all; a fixed
        // pseudo-random admixture reaches every symmetry sector.
        std::vector<VectorXd> start = ritzStart;
        std::uint64_t h = 0x9E3779B97F4A7C15ULL;
        for (auto &bead : start) {
          for (long a2 = 0; a2 < bead.size(); ++a2) {
            h ^= h << 13;
            h ^= h >> 7;
            h ^= h << 17;
            bead(a2) += 1e-2 * (static_cast<double>(h >> 11) * 0x1.0p-53 - 0.5);
          }
        }
        v.ritz = lowestRingModes(apply, std::move(start), steps);
        if (steps >= std::min(dim, kRitzCap) ||
            resolvedNegatives(v.ritz) >= negatives) {
          break;
        }
        steps = std::min(std::min(dim, kRitzCap), 2 * steps);
      }
      // Only resolved pairs enter the classification and the flips.
      v.ritz.erase(std::remove_if(v.ritz.begin(), v.ritz.end(),
                                  [](const RingMode &m) {
                                    return m.residual >
                                           1e-6 *
                                               std::max(1.0, std::abs(m.theta));
                                  }),
                   v.ritz.end());
    }
    v.ok = !v.ritz.empty();
    if (v.ok) {
      // Physical instabilities retain their sign independently of the
      // climb curvature. Only the matrix roundoff scale defines zero.
      double minimumWeight = 1.0;
      for (double weight : options.discretization) {
        minimumWeight = std::min(minimumWeight, weight);
      }
      double operatorBound = 0.0;
      for (const auto &block : v.diag) {
        operatorBound = std::max(operatorBound,
                                 block.cwiseAbs().rowwise().sum().maxCoeff() +
                                     2.0 * c / minimumWeight);
      }
      if (!eta.empty()) {
        operatorBound += 2.0 * (*std::max_element(eta.begin(), eta.end()));
      }
      if (dim <= kDenseRing) {
        operatorBound = v.denseSpectralRadius;
      }
      const double cut =
          -64.0 * std::numeric_limits<double>::epsilon() * dim * operatorBound;
      v.climb = Climb{};
      std::vector<VectorXd> tauRing;
      if (v.tau.size() == dim) {
        tauRing.assign(x.size(), VectorXd::Zero(f));
        for (size_t j = 0; j < x.size(); ++j) {
          tauRing[j] = v.tau.segment(static_cast<long>(j) * f, f);
        }
      }
      auto onCycle = [&](const std::vector<VectorXd> &m) {
        if (!tauRing.empty() && std::abs(dot(m, tauRing)) > 0.5) {
          return true;
        }
        for (const auto &r : nullRing) {
          if (std::abs(dot(m, r)) > 0.5) {
            return true;
          }
        }
        return false;
      };
      double best = 0.0;
      long lowest = -1;
      for (size_t i = 0; i < v.ritz.size(); ++i) {
        if (onCycle(v.ritz[i].vector)) {
          continue;
        }
        if (lowest < 0 ||
            v.ritz[i].theta < v.ritz[static_cast<size_t>(lowest)].theta) {
          lowest = static_cast<long>(i);
        }
        if (v.ritz[i].theta < 0.0 && track.size() == v.ritz[i].vector.size()) {
          const double o = std::abs(dot(v.ritz[i].vector, track));
          if (o > best) {
            best = o;
            v.climb.index = static_cast<long>(i);
          }
        }
      }
      if (v.climb.index < 0 || best < kTrackOverlap) {
        v.climb.index = lowest;
      }
      if (v.climb.index >= 0) {
        v.climb.curvature = v.ritz[static_cast<size_t>(v.climb.index)].theta;
      }
      if (v.climb.curvature < 0.0) {
        for (size_t i = 0; i < v.ritz.size(); ++i) {
          if (onCycle(v.ritz[i].vector)) {
            continue;
          }
          if (v.ritz[i].theta + v.ritz[i].residual < cut) {
            ++v.climb.negative;
          }
        }
      }
      v.gmax = closedGmax(ev);
      if (v.climb.index >= 0) {
        ritzStart = v.ritz[static_cast<size_t>(v.climb.index)].vector;
        if (v.climb.curvature < 0.0) {
          track = ritzStart;
          if (track.size() == ritzStart.size() && dot(track, track) > 0.0) {
            scale(track, 1.0 / std::sqrt(dot(track, track)));
          }
        }
      }
    }
    return v;
  };
  auto done = [&](const View &v) {
    return v.ok && v.gmax < options.forceTolerance && v.climb.negative == 1 &&
           v.climb.curvature < 0.0;
  };

  Obj cur = objective(x);
  double trust = options.maxStep;
  long entries = 0;
  bool converged = false;
  bool analyticPolishAttempted = false;
  bool stalledHalf = false;
  const double trustFloor = std::min(1e-4, options.maxStep);
  // Finite-difference rebuilds of the bead blocks when the search stalls.
  constexpr int kMaxHessianRefreshes = 3;
  int refreshes = 0;
  bool exactAtX = options.physicalHessian ||
                  (f > 1 && options.initialHessians == "finite_difference");
  // Negative curvatures the last finite-difference blocks showed, and the
  // rebuilds a growing Bofill count has asked for.
  long exactNegatives = -1;
  long previousModeledNegatives = -1;
  constexpr int kMaxDriftRefreshes = 4;
  int driftRefreshes = 0;
  // B_N of the closed ring the beads describe.
  auto ringLength = [&](const std::vector<VectorXd> &q) {
    double b = 0.0;
    if (half) {
      for (size_t j = 0; j + 1 < q.size(); ++j) {
        b += 2.0 * (q[j + 1] - q[j]).squaredNorm();
      }
    } else {
      for (size_t j = 0; j < q.size(); ++j) {
        b += (q[(j + 1) % q.size()] - q[j]).squaredNorm();
      }
    }
    return b;
  };
  const double startLength = ringLength(x);
  bool collapsed = false;
  for (long it = 0; it < options.maxIterations; ++it) {
    ++entries;
    const double length = ringLength(x);
    if (startLength > 0.0 && length < options.collapseFraction * startLength) {
      collapsed = true;
      break;
    }
    if (f == 1) {
      for (size_t j = 0; j < x.size(); ++j) {
        physical[j] = physicalAt(x[j]);
      }
    }
    const View v = viewOf(cur);
    const bool modeledCountGrew = previousModeledNegatives >= 0 &&
                                  v.climb.negative > previousModeledNegatives;
    if (v.ok)
      previousModeledNegatives = v.climb.negative;
    EONC_LOG_DEBUG("[Instanton] Newton {}: U_N {:.10g} eV, largest residual "
                   "{:.3e}, B_N {:.6e}, climb curvature {:.4e}, {} negative, "
                   "trust {:.3e}",
                   it, half ? 2.0 * cur.u : cur.u, v.gmax, length,
                   v.climb.curvature, v.climb.negative, trust);
    // A converged gradient is classified with exact bead Hessians before it
    // counts. A Bofill block learns curvature only along the steps taken, so
    // it can miss a negative curvature as well as invent one: on a ring that
    // never moved off a mirror plane the held blocks kept one negative
    // curvature where the surface had three.
    if (f > 1 && v.ok && v.gmax < options.forceTolerance && !exactAtX) {
      for (size_t j = 0; j < x.size(); ++j) {
        physical[j] = physicalAt(x[j]);
      }
      exactAtX = true;
      continue;
    }
    const bool polishing = done(v) && options.physicalHessian &&
                           !analyticPolishAttempted && v.gmax > 0.0;
    if (done(v) && !polishing) {
      converged = true;
      break;
    }
    if (polishing) {
      // An exact-curvature polish reduces residual-induced phase curvature.
      // Its trial obeys the trust rules and cannot increase the residual.
      analyticPolishAttempted = true;
    }
    // Bofill blocks copied from the saddle can grow negative curvatures the
    // surface does not have: on a 1203-coordinate Al slab the model's count
    // rose from 2 to 11 while every flip turned the ring downhill, and the
    // ring collapsed onto a minimum. More negatives than the last exact
    // blocks showed rebuild them from finite differences, a few times.
    if (f > 1 && v.ok) {
      if (exactAtX) {
        exactNegatives = v.climb.negative;
      } else if ((v.gmax < options.forceTolerance || modeledCountGrew) &&
                 v.climb.negative > std::max(1L, exactNegatives) &&
                 driftRefreshes < kMaxDriftRefreshes) {
        ++driftRefreshes;
        for (size_t j = 0; j < x.size(); ++j) {
          physical[j] = physicalAt(x[j]);
        }
        recountNegatives();
        exactAtX = true;
        EONC_LOG_DEBUG("[Instanton] Newton {}: {} negative curvatures in the "
                       "Bofill blocks, rebuilt from finite differences",
                       it, v.climb.negative);
        continue;
      }
    }
    // A shorter Newton step when the quadratic model does not match. A step
    // that only reduces the residual is a walk into a well.
    auto accept = [&](VectorXd dir) {
      if (dir.size() == 0 || !dir.array().isFinite().all()) {
        return false;
      }
      const double big = packedBeadNorm(dir, f);
      if (!(big > 0.0)) {
        return false;
      }
      std::vector<VectorXd> trial = x;
      addPacked(trial, dir);
      if (half) {
        projectMonotonePrefix(trial, static_cast<long>(trial.size()) - 1,
                              climbDir);
      }
      if (!finiteBeads(trial)) {
        return false;
      }
      VectorXd taken(dir.size());
      for (size_t k = 0; k < x.size(); ++k) {
        taken.segment(static_cast<long>(k) * f, f) =
            trial[k] - x[static_cast<size_t>(k)];
      }
      if (!(packedBeadNorm(taken, f) > 0.0) ||
          !taken.array().isFinite().all()) {
        return false;
      }
      dir = taken;
      Obj next = objective(trial);
      if (!finiteBeads(next.grad) || !std::isfinite(next.u)) {
        return false;
      }
      bool ratioOk = false;
      double ratio = 0.0;
      if (v.ok && static_cast<long>(x.size()) * f == dir.size()) {
        const VectorXd gflat = packBeads(cur.grad);
        std::vector<VectorXd> dirRing(x.size(), VectorXd::Zero(f));
        for (size_t k = 0; k < x.size(); ++k) {
          dirRing[k] = dir.segment(static_cast<long>(k) * f, f);
        }
        auto model = applyDiagonal(v.diag, c, !half, dirRing, linkWeight);
        if (v.physicalBathHessian.size()) {
          const VectorXd added = v.physicalBathHessian * packBeads(dirRing);
          for (size_t j = 0; j < model.size(); ++j)
            model[j] += added.segment(j * f, f);
        }
        if (!eta.empty()) {
          double energy = 0.0;
          addFrictionBath(dirRing, energy, model, eta);
        }
        const VectorXd jd = packBeads(model);
        const double pred = gflat.dot(dir) + 0.5 * dir.dot(jd);
        const double actual = next.u - cur.u;
        // Predicted and actual changes below the energy resolution are
        // roundoff. Their ratio is not a disagreement with the model,
        // and rejecting it repeats one micro-step until the budget ends.
        const double unresolved = 1e-12 * std::max(1.0, std::abs(cur.u));
        if (std::abs(pred) <= unresolved) {
          const bool quiet = std::abs(actual) <= unresolved &&
                             packedBeadNorm(dir, f) <= trustFloor;
          ratio = quiet ? 1.0 : 0.0;
        } else {
          ratio = actual / pred;
        }
        ratioOk = std::isfinite(ratio) && ratio >= 0.1 && ratio <= 3.0;
        // Near the saddle the predicted change sits at the round-off of
        // U_N and the ratio is noise; there the step stands on the residual.
        double magnitude = std::abs(cur.u);
        for (const double vj : cur.energies) {
          magnitude += std::abs(vj);
        }
        const double roundoff =
            1e3 * std::numeric_limits<double>::epsilon() * magnitude;
        if (!ratioOk && std::abs(pred) < roundoff &&
            closedGmax(next) <= closedGmax(cur)) {
          ratioOk = true;
          ratio = 1.0;
        }
      }
      if (!ratioOk) {
        return false;
      }
      if (polishing && closedGmax(next) > closedGmax(cur))
        return false;
      if (!options.physicalHessian)
        for (size_t k = 0; k < x.size(); ++k) {
          inertiaKeepingUpdate(physical[k], trial[k] - x[k],
                               next.gradPot[k] - cur.gradPot[k],
                               allowedNegatives[k]);
        }
      x = std::move(trial);
      cur = std::move(next);
      exactAtX = static_cast<bool>(options.physicalHessian);
      if (ratioOk && ratio > 0.75 && ratio < 1.25 &&
          packedBeadNorm(dir, f) >= 0.99 * trust) {
        trust = std::min(2.0 * trust, options.maxStep);
      }
      return true;
    };
    // A converged gradient is classified with exact bead Hessians, as
    // i-PI's hessian_final does: the Bofill blocks can carry negative
    // curvatures the surface does not have. A second negative curvature
    // that survives the rebuild is a higher-index stationary ring, where
    // the flipped Newton step vanishes; a trust-sized displacement down
    // that mode leaves it.
    if (v.ok && v.gmax < options.forceTolerance && v.climb.negative != 1 &&
        !exactAtX) {
      for (size_t j = 0; j < x.size(); ++j) {
        physical[j] = physicalAt(x[j]);
      }
      recountNegatives();
      exactAtX = true;
      continue;
    }
    if (v.ok && v.gmax < options.forceTolerance && v.climb.negative > 1) {
      long down = -1;
      for (size_t i = 0; i < v.ritz.size(); ++i) {
        const auto &m = v.ritz[i];
        if (static_cast<long>(i) == v.climb.index || !(m.theta < 0.0)) {
          continue;
        }
        bool held = false;
        if (v.tau.size() == static_cast<long>(x.size()) * f) {
          held = std::abs(packBeads(m.vector).dot(v.tau)) > 0.5;
        }
        for (const auto &r : nullRing) {
          held = held || std::abs(dot(m.vector, r)) > 0.5;
        }
        if (!held &&
            (down < 0 || m.theta < v.ritz[static_cast<size_t>(down)].theta)) {
          down = static_cast<long>(i);
        }
      }
      if (down >= 0) {
        trust = options.maxStep;
        // The Ritz vector has unit norm over every bead; scaled so its
        // largest bead moves the trust radius, as the Newton step is.
        VectorXd mode = packBeads(v.ritz[static_cast<size_t>(down)].vector);
        const double big = packedBeadNorm(mode, f);
        if (big > 0.0) {
          mode *= trust / big;
          if (accept(mode) || accept(-mode)) {
            continue;
          }
        }
      }
    }
    // A half ring that is stationary at the wrong index cannot see a mode
    // odd under the mirror. Leave it for the odd-mode probe instead of
    // spending the remaining iterations on this point.
    if (half && options.checkOddSector && exactAtX && v.ok &&
        v.gmax < options.forceTolerance && v.climb.negative != 1) {
      stalledHalf = true;
      break;
    }
    const VectorXd step = chainIndexOneStep(
        v.ritz, v.climb, v.diag, c, !half, cur.grad, v.tau, v.denseOperator,
        nullRing, linkWeight, eta, v.physicalBathHessian);
    bool moved = false;
    VectorXd dir = step;
    // Clip to the trust radius once, then halve that capped step.
    if (dir.size() > 0) {
      const double big0 = packedBeadNorm(dir, f);
      if (big0 > trust) {
        dir *= trust / big0;
      }
    }
    for (int bt = 0; bt < 4 && !moved; ++bt) {
      moved = accept(dir);
      dir *= 0.5;
    }
    if (!moved) {
      if (polishing) {
        converged = true;
        break;
      }
      trust = std::max(0.5 * trust, trustFloor);
      // At the trust floor the Bofill blocks no longer model the ring and
      // every step is refused; rebuild them from finite differences, 2 f
      // gradient calls per bead, a few times at most, and start the trust
      // region again.
      if (trust <= trustFloor && refreshes < kMaxHessianRefreshes) {
        ++refreshes;
        for (size_t j = 0; j < x.size(); ++j) {
          physical[j] = physicalAt(x[j]);
        }
        recountNegatives();
        trust = options.maxStep;
      }
    }
  }
  // A budget that ends on a converged gradient still classifies it with
  // exact blocks.
  if (!converged) {
    View last = viewOf(cur);
    if (f > 1 && last.ok && last.gmax < options.forceTolerance && !exactAtX) {
      const double eps = options.lanczosStep > 0.0 ? options.lanczosStep : 1e-4;
      for (size_t j = 0; j < x.size(); ++j) {
        physical[j] = fdPhysicalHessian(x[j], potential, eps);
      }
      last = viewOf(cur);
    }
    converged = done(last);
  }

  NewtonOut out;
  out.iterations = entries;
  out.converged = converged;
  out.stalledHalf = stalledHalf;
  out.collapsed = collapsed;
  if (half) {
    const long m = static_cast<long>(x.size()) - 1;
    const long n = 2 * m;
    out.beads.resize(static_cast<size_t>(n));
    out.energies.assign(static_cast<size_t>(n), 0.0);
    for (long j = 0; j <= m; ++j) {
      out.beads[static_cast<size_t>(j)] = x[static_cast<size_t>(j)];
      out.energies[static_cast<size_t>(j)] =
          cur.energies[static_cast<size_t>(j)];
    }
    for (long j = 1; j < m; ++j) {
      out.beads[static_cast<size_t>(n - j)] = x[static_cast<size_t>(j)];
      out.energies[static_cast<size_t>(n - j)] =
          cur.energies[static_cast<size_t>(j)];
    }
    out.ringPotential = 2.0 * cur.u;
  } else {
    out.beads = std::move(x);
    out.ringPotential = cur.u;
    out.energies = std::move(cur.energies);
  }
  out.bN = ringSpeed(out.beads, options.discretization);
  return out;
}

// A one-dimensional bead carries its own curvature, so the requested
// temperature is solved first. Below 0.75 Tc an empty guess that does not
// converge walks down from 0.85 Tc, and that walk replaces the first try.
RateInstanton optimizeRateByNewton(const VectorXd &saddle,
                                   const MatrixXd &hessSaddle, double beta,
                                   std::vector<VectorXd> guess,
                                   const BatchPotential &potential,
                                   const RateInstantonOptions &options) {
  const long nBeads = options.beads;
  if (nBeads < 4 || !(beta > 0.0) || hessSaddle.rows() != saddle.size()) {
    throw std::invalid_argument(
        "optimizeRateInstanton: need N >= 4, beta > 0 and a saddle Hessian "
        "of the saddle's dimension");
  }
  if (!options.discretization.empty() &&
      static_cast<long>(options.discretization.size()) != nBeads) {
    throw std::invalid_argument(
        "link weights must be one positive value per bead");
  }
  RateInstanton inst;
  inst.physicalBath = options.physicalBath;
  inst.discretization = options.discretization;
  inst.bathEta = frictionEta(options, options.beads);
  inst.beta = beta;
  inst.betaN = beta / static_cast<double>(nBeads);
  inst.temperature = 1.0 / (kBoltzmann * beta);
  inst.crossover = crossoverTemperature(
      options.physicalBath
          ? MatrixXd(options.physicalBath->fullHessian(saddle, hessSaddle))
          : hessSaddle);
  if (!(inst.temperature < inst.crossover)) {
    throw std::invalid_argument(
        "optimizeRateInstanton: T is at or above the crossover temperature; "
        "the ring collapses onto the saddle and steepest descent needs the "
        "parabolic barrier correction, of which classical transition-state "
        "theory is only the one-bead limit");
  }

  const bool cool = static_cast<long>(guess.size()) != nBeads &&
                    inst.temperature < 0.75 * inst.crossover;
  // A half ring cannot see modes odd under j -> N-j, so two copies of the
  // instanton are a stationary point it can accept or sit on. An unstable
  // odd mode there sends the search onto the whole ring from a kick along
  // that mode.
  auto probeOddSector = [&](NewtonOut &got, double spring) {
    const long nGot = static_cast<long>(got.beads.size());
    bool mirrored = (got.converged || got.stalledHalf) && options.halfRing &&
                    options.discretization.empty() && options.checkOddSector &&
                    nGot == nBeads && nGot % 2 == 0;
    for (long j = 1; mirrored && j < nGot / 2; ++j) {
      mirrored = (got.beads[static_cast<size_t>(j)] -
                  got.beads[static_cast<size_t>(nGot - j)])
                     .norm() <= 1e-8;
    }
    if (!mirrored) {
      return;
    }
    const Eigen::SelfAdjointEigenSolver<MatrixXd> es0(
        0.5 * (hessSaddle + hessSaddle.transpose()));
    const double barrierCurvature = std::abs(es0.eigenvalues()(0));
    const RingEval here =
        evaluateRing(got.beads, spring, potential, options.energyShift,
                     frictionEta(options, got.beads.size()));
    std::vector<VectorXd> oddMode;
    const double oddCurv = lowestOddMode(
        got.beads, here, spring, potential, oddMode, options.lanczosFirst,
        options.lanczosStep, frictionEta(options, got.beads.size()));
    if (!(oddCurv < -1e-3 * barrierCurvature) ||
        oddMode.size() != got.beads.size()) {
      return;
    }
    std::vector<VectorXd> kicked = got.beads;
    const double kick = std::sqrt(2.0 / (inst.betaN * -oddCurv));
    for (size_t k = 0; k < kicked.size(); ++k) {
      kicked[k] += kick * oddMode[k];
    }
    RateInstantonOptions whole = options;
    whole.halfRing = false;
    const long before = got.iterations;
    got = newtonInstanton(std::move(kicked), spring, hessSaddle, whole,
                          potential);
    got.iterations += before;
  };
  // One dimension solves the requested temperature before any walk. A
  // higher-dimensional empty guess below 0.75 Tc keeps the walk, which
  // starts from a curvature copied off the saddle.
  if (saddle.size() == 1 || !cool) {
    if (static_cast<long>(guess.size()) != nBeads) {
      const ColMajorXd hS = physicalStaticCurvature(
          0.5 * (hessSaddle + hessSaddle.transpose()), saddle, options);
      const Eigen::SelfAdjointEigenSolver<ColMajorXd> es(hS);
      guess = cosineSeed(saddle, es.eigenvectors().col(0), es.eigenvalues()(0),
                         inst.temperature, inst.crossover, nBeads, potential,
                         options.discretization);
    }
    const double bnh = inst.betaN * kHbar;
    const double spring = 1.0 / (bnh * bnh);
    NewtonOut got = newtonInstanton(std::move(guess), spring, hessSaddle,
                                    options, potential);
    probeOddSector(got, spring);
    inst.beads = got.beads;
    inst.energies = got.energies;
    inst.ringPotential = got.ringPotential;
    inst.bN = got.bN;
    inst.iterations = got.iterations;
    inst.converged = got.converged;
    inst.collapsed = got.collapsed;
    if (inst.converged || !cool) {
      return inst;
    }
  }
  {
    std::vector<double> temps;
    for (double t = 0.85 * inst.crossover; t > inst.temperature * 1.05;
         t *= 0.75) {
      temps.push_back(t);
    }
    temps.push_back(inst.temperature);
    std::vector<VectorXd> beads;
    RateInstanton last;
    // A one-dimensional first try spent part of the budget already; with
    // nothing left it is the answer.
    long used = saddle.size() == 1 ? inst.iterations : 0;
    if (used >= options.maxIterations) {
      return inst;
    }
    bool targetRan = false;
    const ColMajorXd hS = physicalStaticCurvature(
        0.5 * (hessSaddle + hessSaddle.transpose()), saddle, options);
    const Eigen::SelfAdjointEigenSolver<ColMajorXd> es(hS);
    for (size_t s = 0; s < temps.size(); ++s) {
      const long remain = options.maxIterations - used;
      if (remain <= 0) {
        break;
      }
      RateInstantonOptions opt = options;
      opt.maxIterations = remain;
      const bool target = s + 1 == temps.size();
      opt.checkOddSector = options.checkOddSector && target;
      const double betaStage = target ? beta : 1.0 / (kBoltzmann * temps[s]);
      std::vector<VectorXd> stageGuess = beads;
      if (static_cast<long>(stageGuess.size()) != nBeads) {
        stageGuess = cosineSeed(saddle, es.eigenvectors().col(0),
                                es.eigenvalues()(0), temps[s], inst.crossover,
                                nBeads, potential, options.discretization);
      }
      last = optimizeRateInstanton(saddle, hessSaddle, betaStage,
                                   std::move(stageGuess), potential, opt);
      used += last.iterations;
      if (last.collapsed) {
        break;
      }
      beads = last.beads;
      if (target) {
        targetRan = true;
      }
    }
    last.iterations = used;
    if (targetRan) {
      last.beta = beta;
      last.betaN = beta / static_cast<double>(nBeads);
      last.temperature = inst.temperature;
      last.crossover = inst.crossover;
    } else {
      last.converged = false;
    }
    return last;
  }

  if (static_cast<long>(guess.size()) != nBeads) {
    const ColMajorXd hS = physicalStaticCurvature(
        0.5 * (hessSaddle + hessSaddle.transpose()), saddle, options);
    const Eigen::SelfAdjointEigenSolver<ColMajorXd> es(hS);
    guess = cosineSeed(saddle, es.eigenvectors().col(0), es.eigenvalues()(0),
                       inst.temperature, inst.crossover, nBeads, potential);
  }
  const double bnh = inst.betaN * kHbar;
  const double spring = 1.0 / (bnh * bnh);
  NewtonOut got =
      newtonInstanton(std::move(guess), spring, hessSaddle, options, potential);
  // A half ring cannot see modes odd under j -> N-j, so two copies of the
  // instanton are a stationary point it can accept or sit on. An unstable
  // odd mode there sends the search onto the whole ring from a kick along
  // that mode.
  const long nGot = static_cast<long>(got.beads.size());
  bool mirrored = (got.converged || got.stalledHalf) && options.halfRing &&
                  !options.friction && !options.physicalBath &&
                  options.checkOddSector && nGot == nBeads && nGot % 2 == 0;
  for (long j = 1; mirrored && j < nGot / 2; ++j) {
    mirrored = (got.beads[static_cast<size_t>(j)] -
                got.beads[static_cast<size_t>(nGot - j)])
                   .norm() <= 1e-8;
  }
  if (mirrored) {
    const Eigen::SelfAdjointEigenSolver<MatrixXd> es0(
        0.5 * (hessSaddle + hessSaddle.transpose()));
    const double barrierCurvature = std::abs(es0.eigenvalues()(0));
    const RingEval here =
        evaluateRing(got.beads, spring, potential, options.energyShift,
                     frictionEta(options, got.beads.size()));
    std::vector<VectorXd> oddMode;
    const double oddCurv =
        lowestOddMode(got.beads, here, spring, potential, oddMode,
                      options.lanczosFirst, options.lanczosStep);
    if (oddCurv < -1e-3 * barrierCurvature &&
        oddMode.size() == got.beads.size()) {
      std::vector<VectorXd> kicked = got.beads;
      const double kick = std::sqrt(2.0 / (inst.betaN * -oddCurv));
      for (size_t k = 0; k < kicked.size(); ++k) {
        kicked[k] += kick * oddMode[k];
      }
      RateInstantonOptions whole = options;
      whole.halfRing = false;
      const long before = got.iterations;
      got = newtonInstanton(std::move(kicked), spring, hessSaddle, whole,
                            potential);
      got.iterations += before;
    }
  }
  inst.beads = got.beads;
  inst.energies = got.energies;
  inst.ringPotential = got.ringPotential;
  inst.bN = got.bN;
  inst.iterations = got.iterations;
  inst.converged = got.converged;
  inst.collapsed = got.collapsed;
  return inst;
}

} // namespace

namespace {

struct SearchedRing {
  std::vector<VectorXd> beads;
  std::vector<double> energies;
  double ringPotential = 0.0;
  double bN = 0.0;
  long iterations = 0;
  bool converged = false;
};

std::vector<VectorXd> activeBeadsOf(const std::vector<VectorXd> &full,
                                    bool fold) {
  if (!fold) {
    return full;
  }
  const long m = static_cast<long>(full.size()) / 2;
  return std::vector<VectorXd>(full.begin(), full.begin() + (m + 1));
}

std::vector<VectorXd> expandMirrored(const std::vector<VectorXd> &active,
                                     long nBeads, bool fold) {
  if (!fold) {
    return active;
  }
  const long m = nBeads / 2;
  std::vector<VectorXd> full(static_cast<size_t>(nBeads));
  full[0] = active[0];
  full[static_cast<size_t>(m)] = active[static_cast<size_t>(m)];
  for (long j = 1; j < m; ++j) {
    full[static_cast<size_t>(j)] = active[static_cast<size_t>(j)];
    full[static_cast<size_t>(nBeads - j)] = active[static_cast<size_t>(j)];
  }
  return full;
}

} // namespace

void RingPolymerPotential::fixLayout(long nBeads, long dof, bool fold,
                                     const VectorXd &modeDir) {
  if (nBeads < 4 || dof < 1 || modeDir.size() != dof) {
    throw std::invalid_argument(
        "ring structure: need at least 4 beads and a mode of the bead "
        "dimension");
  }
  if (fold && nBeads % 2 != 0) {
    throw std::invalid_argument(
        "ring structure: a folded ring needs an even bead count");
  }
  nBeads_ = nBeads;
  dof_ = dof;
  fold_ = fold;
  nActive_ = fold ? (nBeads / 2 + 1) : nBeads;
  atomsPerBead_ = (dof + 2) / 3;
  usedOnLast_ = static_cast<int>(dof % 3 == 0 ? 3 : dof % 3);
  nAtoms_ = atomsPerBead_ * nActive_;
  modeDir_ = modeDir;
  const double nrm = modeDir_.norm();
  if (!(nrm > 0.0)) {
    throw std::invalid_argument("ring structure: the saddle direction is zero");
  }
  modeDir_ /= nrm;
}

RingPolymerPotential::RingPolymerPotential(BatchPotential beads, long nBeads,
                                           long dof, double spring,
                                           double energyShift,
                                           std::vector<double> eta, bool fold,
                                           VectorXd modeDir)
    : Potential(PotType::UNKNOWN),
      beads_(std::move(beads)),
      spring_(spring),
      energyShift_(energyShift),
      eta_(std::move(eta)) {
  if (!(spring > 0.0) || !std::isfinite(spring)) {
    throw std::invalid_argument(
        "ring structure: the spring constant must be positive");
  }
  fixLayout(nBeads, dof, fold, modeDir);
}

void RingPolymerPotential::packActive(const std::vector<VectorXd> &active,
                                      double *positions) const {
  if (static_cast<long>(active.size()) != nActive_ || positions == nullptr) {
    throw std::invalid_argument("ring structure: bead count does not match");
  }
  std::fill(positions, positions + 3 * nAtoms_, 0.0);
  for (long j = 0; j < nActive_; ++j) {
    if (active[static_cast<size_t>(j)].size() != dof_) {
      throw std::invalid_argument(
          "ring structure: bead dimension does not match");
    }
    long flat = 0;
    const double *src = active[static_cast<size_t>(j)].data();
    for (long a = 0; a < atomsPerBead_; ++a) {
      double *atom = positions + (j * atomsPerBead_ + a) * 3;
      const int nax = (a + 1 == atomsPerBead_) ? usedOnLast_ : 3;
      for (int ax = 0; ax < nax; ++ax, ++flat) {
        atom[ax] = src[flat];
      }
    }
  }
}

std::vector<VectorXd>
RingPolymerPotential::unpack(const double *positions) const {
  if (positions == nullptr) {
    throw std::invalid_argument("ring structure: missing positions");
  }
  std::vector<VectorXd> active(static_cast<size_t>(nActive_),
                               VectorXd::Zero(dof_));
  for (long j = 0; j < nActive_; ++j) {
    long flat = 0;
    for (long a = 0; a < atomsPerBead_; ++a) {
      const double *atom = positions + (j * atomsPerBead_ + a) * 3;
      const int nax = (a + 1 == atomsPerBead_) ? usedOnLast_ : 3;
      for (int ax = 0; ax < nax; ++ax, ++flat) {
        active[static_cast<size_t>(j)](flat) = atom[ax];
      }
    }
  }
  return active;
}

void RingPolymerPotential::packMode(const VectorXd &dir,
                                    AtomMatrix &mode) const {
  if (mode.rows() != nAtoms_) {
    throw std::invalid_argument("ring mode: atom count does not match");
  }
  std::vector<VectorXd> beads(static_cast<size_t>(nActive_), dir);
  packActive(beads, mode.data());
  const double nrm = mode.norm();
  if (!(nrm > 0.0)) {
    throw std::invalid_argument("ring mode: the saddle direction is zero");
  }
  mode /= nrm;
}

double RingPolymerPotential::writeForces(const std::vector<VectorXd> &grad,
                                         const double *positions,
                                         double *forces) const {
  std::fill(forces, forces + 3 * nAtoms_, 0.0);
  for (long j = 0; j < nActive_; ++j) {
    long flat = 0;
    const double *src = grad[static_cast<size_t>(j)].data();
    for (long a = 0; a < atomsPerBead_; ++a) {
      double *atom = forces + (j * atomsPerBead_ + a) * 3;
      const int nax = (a + 1 == atomsPerBead_) ? usedOnLast_ : 3;
      for (int ax = 0; ax < nax; ++ax, ++flat) {
        atom[ax] = -src[flat];
      }
    }
  }
  double extra = 0.0;
  constexpr double kAxis = 1.0e3;
  if (usedOnLast_ == 3) {
    return extra;
  }
  for (long j = 0; j < nActive_; ++j) {
    const long atom = j * atomsPerBead_ + atomsPerBead_ - 1;
    double *frc = forces + atom * 3;
    const double *pos = positions + atom * 3;
    for (int ax = usedOnLast_; ax < 3; ++ax) {
      extra += 0.5 * kAxis * pos[ax] * pos[ax];
      frc[ax] = -kAxis * pos[ax];
    }
  }
  return extra;
}

void RingPolymerPotential::force(long nAtoms, const double *positions,
                                 const int *atomicNrs, double *forces,
                                 double *energy, double *variance,
                                 const double *box) {
  const double *pos[] = {positions};
  const int *nrs[] = {atomicNrs};
  double *frc[] = {forces};
  const double *boxes[] = {box};
  double var = 0.0;
  forceBatch(1, nAtoms, pos, nrs, frc, energy, variance ? &var : &var, boxes);
  if (variance) {
    *variance = var;
  }
  forceCallCounter -= 1;
}

void RingPolymerPotential::forceBatch(long nSystems, long nAtoms,
                                      const double *const *positions,
                                      const int *const *atomicNrs,
                                      double *const *forces, double *energies,
                                      double *variances,
                                      const double *const *boxes) {
  static_cast<void>(atomicNrs);
  static_cast<void>(boxes);
  if (nSystems < 1 || nAtoms != nAtoms_ || positions == nullptr ||
      forces == nullptr || energies == nullptr) {
    throw std::invalid_argument(
        "ring structure: the atom count does not match the bead packing");
  }
  struct Item {
    std::vector<VectorXd> raw;
    std::vector<VectorXd> q;
  };
  std::vector<Item> items(static_cast<size_t>(nSystems));
  std::vector<VectorXd> all;
  all.reserve(static_cast<size_t>(nSystems * nActive_));
  for (long i = 0; i < nSystems; ++i) {
    items[static_cast<size_t>(i)].raw = unpack(positions[i]);
    items[static_cast<size_t>(i)].q = items[static_cast<size_t>(i)].raw;
    if (fold_) {
      projectMonotonePrefix(items[static_cast<size_t>(i)].q, nActive_ - 1,
                            modeDir_);
    }
    all.insert(all.end(), items[static_cast<size_t>(i)].q.begin(),
               items[static_cast<size_t>(i)].q.end());
  }
  std::vector<double> vAll;
  std::vector<VectorXd> gAll;
  beads_(all, vAll, gAll);
  if (vAll.size() != all.size() || gAll.size() != all.size()) {
    throw std::runtime_error(
        "ring structure: the bead potential returned the wrong count");
  }
  size_t cursor = 0;
  const double kMono = std::max(4.0 * spring_, 1.0);
  for (long i = 0; i < nSystems; ++i) {
    const auto &q = items[static_cast<size_t>(i)].q;
    const auto &raw = items[static_cast<size_t>(i)].raw;
    std::vector<double> vActive(
        vAll.begin() + static_cast<std::ptrdiff_t>(cursor),
        vAll.begin() + static_cast<std::ptrdiff_t>(cursor + nActive_));
    std::vector<VectorXd> gActive(
        gAll.begin() + static_cast<std::ptrdiff_t>(cursor),
        gAll.begin() + static_cast<std::ptrdiff_t>(cursor + nActive_));
    cursor += static_cast<size_t>(nActive_);
    for (const auto &g : gActive) {
      if (g.size() != dof_) {
        throw std::runtime_error(
            "ring structure: a bead gradient has the wrong dimension");
      }
    }
    std::vector<VectorXd> fullQ = expandMirrored(q, nBeads_, fold_);
    std::vector<double> vFull(static_cast<size_t>(nBeads_));
    std::vector<VectorXd> gFull(static_cast<size_t>(nBeads_),
                                VectorXd::Zero(dof_));
    if (!fold_) {
      vFull = std::move(vActive);
      gFull = std::move(gActive);
    } else {
      const long m = nBeads_ / 2;
      vFull[0] = vActive[0];
      gFull[0] = gActive[0];
      vFull[static_cast<size_t>(m)] = vActive[static_cast<size_t>(m)];
      gFull[static_cast<size_t>(m)] = gActive[static_cast<size_t>(m)];
      for (long j = 1; j < m; ++j) {
        vFull[static_cast<size_t>(j)] = vActive[static_cast<size_t>(j)];
        vFull[static_cast<size_t>(nBeads_ - j)] =
            vActive[static_cast<size_t>(j)];
        gFull[static_cast<size_t>(j)] = gActive[static_cast<size_t>(j)];
        gFull[static_cast<size_t>(nBeads_ - j)] =
            gActive[static_cast<size_t>(j)];
      }
    }
    auto replay = [&](const std::vector<VectorXd> &, std::vector<double> &v,
                      std::vector<VectorXd> &g) {
      v = vFull;
      g = gFull;
    };
    const RingEval ev = evaluateRing(fullQ, spring_, replay, energyShift_, eta_,
                                     discretization_, physicalBath_);
    std::vector<VectorXd> reduced;
    if (!fold_) {
      reduced = ev.grad;
    } else {
      const long m = nBeads_ / 2;
      reduced.resize(static_cast<size_t>(m + 1));
      reduced[0] = ev.grad[0];
      reduced[static_cast<size_t>(m)] = ev.grad[static_cast<size_t>(m)];
      for (long j = 1; j < m; ++j) {
        reduced[static_cast<size_t>(j)] =
            ev.grad[static_cast<size_t>(j)] +
            ev.grad[static_cast<size_t>(nBeads_ - j)];
      }
    }
    double penalty = 0.0;
    if (fold_) {
      for (long j = 0; j < nActive_; ++j) {
        const VectorXd d =
            raw[static_cast<size_t>(j)] - q[static_cast<size_t>(j)];
        penalty += 0.5 * kMono * d.squaredNorm();
        reduced[static_cast<size_t>(j)] += kMono * d;
      }
    }
    const double axis = writeForces(reduced, positions[i], forces[i]);
    energies[i] = ev.u + penalty + axis;
    if (variances) {
      variances[i] = 0.0;
    }
    forceCallCounter += 1;
  }
}

namespace {

SearchedRing oneDimerSearch(const std::vector<VectorXd> &full, double c,
                            const BatchPotential &potential,
                            const RateInstantonOptions &options,
                            const VectorXd &dir, bool fold,
                            const std::vector<double> &eta) {
  auto pot = std::make_shared<RingPolymerPotential>(
      ownedEvaluation(potential, options, 0,
                      fold ? options.beads / 2 + 1 : options.beads),
      options.beads, dir.size(), c, options.energyShift, eta, fold, dir);
  pot->setDiscretization(options.discretization);
  pot->setPhysicalBath(options.physicalBath);
  Parameters params;
  ParametersLoadAccess::main_options(params).removeNetForce = false;
  ParametersLoadAccess::main_options(params).parallel = false;
  ParametersLoadAccess::main_options(params).finiteDifference =
      options.lanczosStep > 0.0 ? options.lanczosStep : 1.0e-4;
  ParametersLoadAccess::optimizer_options(params).method = OptType::CG;
  ParametersLoadAccess::optimizer_options(params).max_move = options.maxStep;
  ParametersLoadAccess::optimizer_options(params).convergence_metric =
      "max_component";
  ParametersLoadAccess::optimizer_options(params).converged_force =
      options.forceTolerance;
  ParametersLoadAccess::saddle_search_options(params).minmode_method =
      LowestEigenmode::MINMODE_DIMER;
  ParametersLoadAccess::saddle_search_options(params).max_iterations =
      options.maxIterations;
  ParametersLoadAccess::saddle_search_options(params).converged_force =
      options.forceTolerance;
  ParametersLoadAccess::saddle_search_options(params).max_energy = 1.0e9;
  ParametersLoadAccess::dimer_options(params).improved = true;
  ParametersLoadAccess::dimer_options(params).rotation_backend =
      DimerRotationBackend::Classical;

  auto matter = std::make_shared<Matter>(pot, params);
  matter->resize(pot->structureAtoms());
  matter->setPeriodic(false);
  matter->setMasses(VectorXd::Ones(pot->structureAtoms()));
  for (long i = 0; i < pot->structureAtoms(); ++i) {
    matter->setAtomicNr(i, 1);
  }
  const long atomsPer = pot->structureAtoms() / pot->activeBeads();
  const int used =
      static_cast<int>((dir.size() % 3 == 0) ? 3 : (dir.size() % 3));
  if (used < 3) {
    for (long j = 0; j < pot->activeBeads(); ++j) {
      const long atom = j * atomsPer + atomsPer - 1;
      for (int ax = used; ax < 3; ++ax) {
        matter->setFixed(atom, ax, 1);
      }
    }
  }
  VectorXd packed = VectorXd::Zero(3 * pot->structureAtoms());
  pot->packActive(activeBeadsOf(full, fold), packed.data());
  matter->setPositionsV(packed);
  AtomMatrix mode(pot->structureAtoms(), 3);
  pot->packMode(dir, mode);
  const double e0 = matter->getPotentialEnergy();
  MinModeSaddleSearch search(matter, mode, e0, params, pot);
  const int status = search.run(options.maxIterations);

  std::vector<VectorXd> beads = expandMirrored(
      pot->unpack(matter->getPositions().data()), options.beads, fold);
  RingEval ev = evaluateRing(beads, c, potential, options.energyShift, eta,
                             options.discretization, options.physicalBath);
  if (fold) {
    std::vector<VectorXd> projected = beads;
    projectMonotonePrefix(projected, options.beads / 2, dir);
    const long m = options.beads / 2;
    for (long j = 1; j < m; ++j) {
      projected[static_cast<size_t>(options.beads - j)] =
          projected[static_cast<size_t>(j)];
    }
    RingEval evFold = evaluateRing(projected, c, potential, options.energyShift,
                                   eta, options.discretization);
    if (largestBeadNorm(evFold.grad) <= largestBeadNorm(ev.grad)) {
      beads = std::move(projected);
      ev = std::move(evFold);
    }
  }
  SearchedRing out;
  out.beads = std::move(beads);
  out.energies = ev.v;
  out.ringPotential = ev.u;
  for (size_t j = 0; j < out.beads.size(); ++j) {
    const size_t next = (j + 1) % out.beads.size();
    out.bN += (out.beads[next] - out.beads[j]).squaredNorm();
  }
  out.iterations = search.getIterationCount();
  const double residual = largestBeadNorm(ev.grad);
  out.converged =
      search.getEigenvalue() < 0.0 && residual < options.forceTolerance;
  EONC_LOG_INFO("[Instanton] dimer status {} after {} iterations, largest "
                "residual {:.3e}, curvature {:.6f}",
                status, out.iterations, residual, search.getEigenvalue());
  return out;
}

SearchedRing searchRingWithDimer(std::vector<VectorXd> full, double c,
                                 const BatchPotential &potential,
                                 const RateInstantonOptions &options,
                                 const VectorXd &dir, bool fold, double betaN,
                                 double barrierCurvature) {
  const std::vector<double> eta = frictionEta(options, full.size());
  SearchedRing out =
      oneDimerSearch(full, c, potential, options, dir, fold, eta);
  if (!fold || !options.checkOddSector || out.beads.size() != full.size()) {
    return out;
  }
  const RingEval here =
      evaluateRing(out.beads, c, potential, options.energyShift, eta,
                   options.discretization);
  if (!(largestBeadNorm(here.grad) < options.forceTolerance)) {
    return out;
  }
  std::vector<VectorXd> oddMode;
  const double oddCurv =
      lowestOddMode(out.beads, here, c, potential, oddMode,
                    options.lanczosFirst, options.lanczosStep, eta);
  if (!(oddCurv < -1.0e-3 * barrierCurvature) ||
      oddMode.size() != out.beads.size()) {
    return out;
  }
  std::vector<VectorXd> kicked = out.beads;
  const double kick = std::sqrt(2.0 / (betaN * -oddCurv));
  for (size_t k = 0; k < kicked.size(); ++k) {
    kicked[k] += kick * oddMode[k];
  }
  const long before = out.iterations;
  out = oneDimerSearch(kicked, c, potential, options, dir, false, eta);
  out.iterations += before;
  return out;
}

} // namespace

RateInstanton optimizeRateInstanton(const VectorXd &saddle,
                                    const MatrixXd &hessSaddle, double beta,
                                    std::vector<VectorXd> guess,
                                    const BatchPotential &potential,
                                    const RateInstantonOptions &request) {
  if (request.physicalBath) {
    request.physicalBath->validate(saddle.size());
    if (request.friction || !request.discretization.empty() ||
        !request.rigidSqrtMasses.empty())
      throw std::invalid_argument(
          "physical quadratic bath requires uniform links and a retained "
          "coordinate basis without rigid generators");
  }
  if (!(request.physicalHessianStep > 0.0) ||
      !std::isfinite(request.physicalHessianStep)) {
    throw std::invalid_argument("optimizeRateInstanton: physicalHessianStep "
                                "must be finite and positive "
                                "in sqrt(amu) Angstrom");
  }
  const long N = request.beads;
  if (N < 4 || !(beta > 0.0) || hessSaddle.rows() != saddle.size()) {
    throw std::invalid_argument(
        "optimizeRateInstanton: need N >= 4, beta > 0 and a saddle Hessian "
        "of the saddle's dimension");
  }
  RateInstantonOptions options = request;
  // A friction bath couples every bead to every other, which the Newton
  // step's block-tridiagonal model cannot hold; the dimer needs gradients
  // only, and the rate takes the bath's curvature from the dense ring.
  const std::vector<double> bath = frictionEta(options, N);
  if (!bath.empty() && !options.discretization.empty()) {
    throw std::invalid_argument(
        "optimizeRateInstanton: the friction bath's frequencies are those of "
        "the uniform ring, so it takes no link weights");
  }
  RateInstanton inst;
  inst.physicalBath = options.physicalBath;
  inst.discretization = options.discretization;
  inst.bathEta = frictionEta(options, options.beads);
  inst.beta = beta;
  inst.betaN = beta / static_cast<double>(N);
  inst.temperature = 1.0 / (kBoltzmann * beta);
  inst.crossover = crossoverTemperature(
      options.physicalBath
          ? MatrixXd(options.physicalBath->fullHessian(saddle, hessSaddle))
          : hessSaddle);
  if (!(inst.temperature < inst.crossover)) {
    throw std::invalid_argument(
        "optimizeRateInstanton: T is at or above the crossover temperature; "
        "the ring collapses onto the saddle and steepest descent needs the "
        "parabolic barrier correction, of which classical transition-state "
        "theory is only the one-bead limit");
  }
  bool mirror = options.halfRing && options.discretization.empty() &&
                !options.friction && !options.physicalBath && N % 2 == 0;
  if (mirror && static_cast<long>(guess.size()) == N) {
    const long mid = N / 2;
    for (long j = 1; j < mid && mirror; ++j) {
      if ((guess[static_cast<size_t>(j)] - guess[static_cast<size_t>(N - j)])
              .norm() > 1e-8) {
        mirror = false;
      }
    }
  }
  const long active = mirror ? (N / 2 + 1) : N;
  // The nonlocal bath uses the dense Newton operator. Larger rings
  // use the dimer backend, whose products include the complete bath.
  const bool denseBath =
      options.physicalBath || !frictionEta(options, N).empty();
  if (options.newtonLimit > 0 &&
      active * saddle.size() <= options.newtonLimit &&
      (!denseBath || active * saddle.size() <= kDenseRing)) {
    if (unitLinkWeights(options.discretization, static_cast<size_t>(N))) {
      // An explicit list selects a full ring. Unit weights have exactly
      // the same action, derivatives and Newton trajectory as uniform links.
      options.halfRing = false;
      options.discretization.clear();
    }
    auto result = optimizeRateByNewton(saddle, hessSaddle, beta,
                                       std::move(guess), potential, options);
    result.discretization = request.discretization;
    return result;
  }
  if (!options.discretization.empty()) {
    throw std::invalid_argument(
        "optimizeRateInstanton: link weights take the Newton search; "
        "minimum-mode following keeps the uniform ring");
  }
  const double bnh = inst.betaN * kHbar;
  const double c = 1.0 / (bnh * bnh);

  const ColMajorXd saddleCurvature = physicalStaticCurvature(
      0.5 * (hessSaddle + hessSaddle.transpose()), saddle, options);
  const Eigen::SelfAdjointEigenSolver<ColMajorXd> es(saddleCurvature);
  const VectorXd dir = es.eigenvectors().col(0);

  if (static_cast<long>(guess.size()) != N) {
    std::vector<double> v0;
    std::vector<VectorXd> g0;
    potential({saddle}, v0, g0);
    const double vS = v0.at(0);
    // Scan in steps of a quarter of the length over which the barrier's
    // curvature drops V by kB T_c.
    const double h = 0.25 * std::sqrt(2.0 * kBoltzmann * inst.crossover /
                                      -es.eigenvalues()(0));
    const long pts = 200;
    const double dPlus = sideDrop(saddle, dir, vS, 1.0, h, pts, potential);
    const double dMinus = sideDrop(saddle, dir, vS, -1.0, h, pts, potential);
    const double dMin = std::min(dPlus, dMinus);
    const double drop =
        (1.0 - inst.temperature / inst.crossover) *
        (std::isfinite(dMin) ? dMin : kBoltzmann * inst.crossover);
    const double sPlus =
        turningDistance(saddle, dir, vS, drop, 1.0, h, pts, potential);
    const double sMinus =
        turningDistance(saddle, dir, vS, drop, -1.0, h, pts, potential);
    guess.resize(static_cast<size_t>(N));
    for (long j = 0; j < N; ++j) {
      const double ct =
          std::cos(2.0 * std::numbers::pi * static_cast<double>(j) /
                   static_cast<double>(N));
      guess[static_cast<size_t>(j)] =
          saddle + dir * (ct >= 0.0 ? sPlus * ct : sMinus * ct);
    }
  }

  // An even count whose beads already match under j -> N-j is the
  // out-and-back instanton. The shared dimer sees one half of that ring.
  const bool wantMirror = options.halfRing && !options.friction &&
                          !options.physicalBath &&
                          options.discretization.empty() && N % 2 == 0;
  std::vector<VectorXd> x = std::move(guess);
  bool fold = false;
  if (wantMirror) {
    fold = true;
    const long m = N / 2;
    for (long j = 1; j < m; ++j) {
      if ((x[static_cast<size_t>(j)] - x[static_cast<size_t>(N - j)]).norm() >
          1e-8) {
        fold = false;
        break;
      }
    }
  }
  if (fold) {
    const long m = N / 2;
    for (long j = 1; j < m; ++j) {
      const size_t a = static_cast<size_t>(j);
      const size_t b = static_cast<size_t>(N - j);
      const VectorXd mid = 0.5 * (x[a] + x[b]);
      x[a] = mid;
      x[b] = mid;
    }
    projectMonotonePrefix(x, m, dir);
    for (long j = 1; j < m; ++j) {
      x[static_cast<size_t>(N - j)] = x[static_cast<size_t>(j)];
    }
  }
  const double barrierCurvature = std::abs(es.eigenvalues()(0));
  const SearchedRing found =
      searchRingWithDimer(std::move(x), c, potential, options, dir, fold,
                          inst.betaN, barrierCurvature);
  inst.beads = found.beads;
  inst.energies = found.energies;
  inst.ringPotential = found.ringPotential;
  inst.bN = found.bN;
  inst.iterations = found.iterations;
  inst.converged = found.converged;
  return inst;
}

namespace {

/// Flags the count entries of lam nearest zero, among the entries from
/// index `first` on. A saddle passes first = 1 so that its unstable mode,
/// eigenvalue 0 in ascending order, is never taken for a rigid mode however
/// soft the barrier is.
std::vector<bool> nearestZero(const VectorXd &lam, long count, long first = 0) {
  std::vector<long> order(static_cast<size_t>(lam.size() - first));
  std::iota(order.begin(), order.end(), first);
  std::sort(order.begin(), order.end(), [&](long a, long b) {
    return std::abs(lam(a)) < std::abs(lam(b));
  });
  std::vector<bool> out(static_cast<size_t>(lam.size()), false);
  for (long k = 0; k < std::min<long>(count, static_cast<long>(order.size()));
       ++k) {
    out[static_cast<size_t>(order[static_cast<size_t>(k)])] = true;
  }
  return out;
}

} // namespace

namespace {

// The principal moments, about the beads' common centre of mass, of the
// inertia restricted to the free rotation axes, sorted, those under 1e-8
// of the largest left out.
std::vector<double> rotationMoments(const std::vector<VectorXd> &beads,
                                    const RingRigidBodies &bodies) {
  const long nAtoms = static_cast<long>(bodies.sqrtMasses.size());
  Eigen::Vector3d centre = Eigen::Vector3d::Zero();
  double total = 0.0;
  auto position = [&](const VectorXd &q, long k) {
    return Eigen::Vector3d(bodies.reference.segment<3>(3 * k) +
                           q.segment<3>(3 * k) /
                               bodies.sqrtMasses[static_cast<size_t>(k)]);
  };
  for (const auto &q : beads) {
    for (long k = 0; k < nAtoms; ++k) {
      const double m = bodies.sqrtMasses[static_cast<size_t>(k)] *
                       bodies.sqrtMasses[static_cast<size_t>(k)];
      centre += m * position(q, k);
      total += m;
    }
  }
  centre /= total;
  Eigen::Matrix3d inertia = Eigen::Matrix3d::Zero();
  for (const auto &q : beads) {
    for (long k = 0; k < nAtoms; ++k) {
      const double m = bodies.sqrtMasses[static_cast<size_t>(k)] *
                       bodies.sqrtMasses[static_cast<size_t>(k)];
      const Eigen::Vector3d x = position(q, k) - centre;
      inertia += m * (x.squaredNorm() * Eigen::Matrix3d::Identity() -
                      x * x.transpose());
    }
  }
  std::vector<int> axes;
  for (int c = 0; c < 3; ++c) {
    if (bodies.rotations[static_cast<size_t>(c)]) {
      axes.push_back(c);
    }
  }
  MatrixXd sub(static_cast<long>(axes.size()), static_cast<long>(axes.size()));
  for (size_t a = 0; a < axes.size(); ++a) {
    for (size_t b = 0; b < axes.size(); ++b) {
      sub(static_cast<long>(a), static_cast<long>(b)) =
          inertia(axes[a], axes[b]);
    }
  }
  const Eigen::SelfAdjointEigenSolver<MatrixXd> es(sub, Eigen::EigenvaluesOnly);
  const VectorXd &moments = es.eigenvalues();
  const double largest = moments.size() > 0 ? moments.maxCoeff() : 0.0;
  std::vector<double> out;
  for (long i = 0; i < moments.size(); ++i) {
    if (moments(i) > 1e-8 * largest) {
      out.push_back(moments(i));
    }
  }
  return out;
}

} // namespace

double logRotationalRatio(const std::vector<VectorXd> &beads,
                          const RingRigidBodies &bodies) {
  const long nAtoms = static_cast<long>(bodies.sqrtMasses.size());
  const bool anyFree =
      bodies.rotations[0] || bodies.rotations[1] || bodies.rotations[2];
  if (nAtoms == 0 || !anyFree || beads.empty()) {
    return 0.0;
  }
  if (bodies.reference.size() != 3 * nAtoms) {
    throw std::invalid_argument(
        "logRotationalRatio: the reference needs three coordinates per atom");
  }
  for (const auto &q : beads) {
    if (q.size() != 3 * nAtoms) {
      throw std::invalid_argument(
          "logRotationalRatio: a bead needs three coordinates per atom");
    }
  }
  const std::vector<double> ring = rotationMoments(beads, bodies);
  const std::vector<double> reactant = rotationMoments(
      std::vector<VectorXd>(beads.size(), VectorXd::Zero(3 * nAtoms)), bodies);
  if (ring.size() != reactant.size()) {
    throw std::runtime_error("logRotationalRatio: the beads turn about " +
                             std::to_string(ring.size()) +
                             " axes and the reactant about " +
                             std::to_string(reactant.size()));
  }
  double out = 0.0;
  for (size_t i = 0; i < ring.size(); ++i) {
    out += 0.5 * (std::log(ring[i]) - std::log(reactant[i]));
  }
  return out;
}

double closedRingPotential(const std::vector<VectorXd> &beads, double spring,
                           const BatchPotential &potential,
                           const std::vector<double> &discretization) {
  if (beads.size() < 2 || !(spring > 0.0)) {
    throw std::invalid_argument(
        "closedRingPotential: need two beads and a positive spring");
  }
  return evaluateRing(beads, spring, potential, 0.0, {}, discretization).u;
}

namespace {

// The quadratic bath is K=T^T F^* Omega F T. Applying its gradient to
// coordinate basis vectors retains the same finite operator as the energy.
MatrixXd finiteBathKernel(long n, const std::vector<double> &eta,
                          double &symmetryResidual) {
  MatrixXd kernel = MatrixXd::Zero(n, n);
  for (long col = 0; col < n; ++col) {
    std::vector<VectorXd> q(static_cast<size_t>(n), VectorXd::Zero(1));
    std::vector<VectorXd> g = q;
    q[static_cast<size_t>(col)](0) = 1.0;
    double energy = 0.0;
    addFrictionBath(q, energy, g, eta);
    for (long row = 0; row < n; ++row) {
      kernel(row, col) = g[static_cast<size_t>(row)](0);
    }
  }
  symmetryResidual = (kernel - kernel.transpose()).cwiseAbs().maxCoeff();
  const double tolerance = 64.0 * std::numeric_limits<double>::epsilon() * n *
                           kernel.cwiseAbs().maxCoeff();
  if (!kernel.allFinite() || symmetryResidual > tolerance) {
    throw std::runtime_error("instantonRate: asymmetric finite bath kernel");
  }
  return (0.5 * (kernel + kernel.transpose())).eval();
}

void bathFluctuations(RateInstanton &inst,
                      const std::vector<MatrixXd> &physical,
                      const std::vector<std::vector<VectorXd>> &rigid,
                      const VectorXd &reactantValues,
                      const std::vector<bool> &rigidReactant, double vReactant,
                      double c) {
  const long n = static_cast<long>(inst.beads.size());
  const long f = inst.beads.front().size();
  const long dim = n * f;
  const double bnh = inst.betaN * kHbar;
  if (!(bnh > 0.0) || !std::isfinite(bnh) || !(inst.beta > 0.0) ||
      !std::isfinite(inst.beta)) {
    throw std::invalid_argument(
        "instantonRate: finite positive bath inverse temperature required");
  }
  if (!reactantValues.allFinite()) {
    throw std::runtime_error(
        "instantonRate: non-finite bath reactant spectrum");
  }
  MatrixXd bead = finiteBathKernel(n, inst.bathEta, inst.bathSymmetryResidual);
  for (long j = 0; j < n; ++j) {
    const long k = (j + 1) % n;
    const double w = inst.discretization.empty()
                         ? 1.0
                         : inst.discretization[static_cast<size_t>(j)];
    const double link = c / w;
    bead(j, j) += link;
    bead(k, k) += link;
    bead(j, k) -= link;
    bead(k, j) -= link;
  }
  const Eigen::SelfAdjointEigenSolver<ColMajorXd> eb(bead);
  if (eb.info() != Eigen::Success || !eb.eigenvalues().allFinite()) {
    throw std::runtime_error("instantonRate: bath bead eigensolver failed");
  }
  const double beadScale = bead.cwiseAbs().maxCoeff();
  const double beadTol =
      64.0 * std::numeric_limits<double>::epsilon() * n * beadScale;
  if (eb.eigenvalues()(0) < -beadTol) {
    throw std::runtime_error(
        "instantonRate: bath bead operator is not positive semidefinite");
  }
  // The reactant Hessian is constant over beads, so its eigenvalues add
  // to the exact eigenvalues of the scalar bead operator, including K.
  double reactantLogDet = 0.0;
  long reactantDim = 0;
  for (long k = 0; k < n; ++k) {
    const double mu = std::max(0.0, eb.eigenvalues()(k));
    for (long m = 0; m < f; ++m) {
      if (k == 0 && rigidReactant[static_cast<size_t>(m)]) {
        continue;
      }
      const double curvature =
          rigidReactant[static_cast<size_t>(m)] ? 0.0 : reactantValues(m);
      if ((!rigidReactant[static_cast<size_t>(m)] && !(curvature > 0.0)) ||
          !(curvature + mu > 0.0) || !std::isfinite(curvature + mu)) {
        throw std::runtime_error(
            "instantonRate: bath reactant curvature is not positive");
      }
      reactantLogDet += std::log(curvature + mu);
      ++reactantDim;
    }
  }
  inst.bathReactantLogAbsDet = reactantLogDet;
  inst.logZr = -inst.beta * vReactant - reactantDim * std::log(bnh) -
               0.5 * reactantLogDet;

  ColMajorXd full = ColMajorXd::Zero(dim, dim);
  const MatrixXd eye = MatrixXd::Identity(f, f);
  for (long j = 0; j < n; ++j) {
    for (long k = 0; k < n; ++k) {
      full.block(j * f, k * f, f, f) = bead(j, k) * eye;
    }
    if (!physical[static_cast<size_t>(j)].allFinite()) {
      throw std::runtime_error(
          "instantonRate: non-finite physical bead Hessian");
    }
    full.block(j * f, j * f, f, f) += physical[static_cast<size_t>(j)];
  }
  // Only declared physical rigid generators leave this operator.
  ColMajorXd quotient = ColMajorXd::Identity(dim, dim);
  if (!rigid.empty()) {
    ColMajorXd generators(dim, static_cast<long>(rigid.size()));
    for (long j = 0; j < generators.cols(); ++j) {
      generators.col(j) = packBeads(rigid[static_cast<size_t>(j)]);
    }
    Eigen::ColPivHouseholderQR<ColMajorXd> qr(generators);
    if (qr.rank() != generators.cols()) {
      throw std::runtime_error(
          "instantonRate: dependent declared rigid generators");
    }
    const ColMajorXd q = qr.householderQ() * ColMajorXd::Identity(dim, dim);
    quotient = q.rightCols(dim - generators.cols());
  }
  const double fullResidual = (full - full.transpose()).cwiseAbs().maxCoeff();
  const double fullTolerance = 64.0 * std::numeric_limits<double>::epsilon() *
                               dim * full.cwiseAbs().maxCoeff();
  if (!full.allFinite() || fullResidual > fullTolerance) {
    throw std::runtime_error(
        "instantonRate: asymmetric bath fluctuation operator");
  }
  const ColMajorXd reducedRaw = quotient.transpose() * full * quotient;
  const double reducedResidual =
      (reducedRaw - reducedRaw.transpose()).cwiseAbs().maxCoeff();
  const double reducedTolerance =
      64.0 * std::numeric_limits<double>::epsilon() * reducedRaw.rows() *
      reducedRaw.cwiseAbs().maxCoeff();
  if (!reducedRaw.allFinite() || reducedResidual > reducedTolerance) {
    throw std::runtime_error(
        "instantonRate: asymmetric reduced bath fluctuation operator");
  }
  inst.bathSymmetryResidual =
      std::max({inst.bathSymmetryResidual, fullResidual, reducedResidual});
  const ColMajorXd reduced =
      (0.5 * (reducedRaw + reducedRaw.transpose())).eval();
  const Eigen::SelfAdjointEigenSolver<ColMajorXd> es(reduced);
  if (es.info() != Eigen::Success || !es.eigenvalues().allFinite()) {
    throw std::runtime_error(
        "instantonRate: bath fluctuation eigensolver failed");
  }
  const VectorXd values = es.eigenvalues();
  const double span = values.cwiseAbs().maxCoeff();
  const double zeroTol =
      64.0 * std::numeric_limits<double>::epsilon() * values.size() * span;
  inst.bathRoundoffScale = zeroTol;
  inst.bathSignedCurvatures.assign(values.data(),
                                   values.data() + values.size());
  inst.negativeModes = 0;
  long nulls = 0;
  for (long i = 0; i < values.size(); ++i) {
    inst.negativeModes += values(i) < -zeroTol ? 1 : 0;
    nulls += std::abs(values(i)) <= zeroTol ? 1 : 0;
  }
  inst.negativeEigenvalue = std::min(0.0, values(0));
  VectorXd cycle = quotient.transpose() * timeTranslation(inst.beads);
  const double cycleNorm = cycle.norm();
  long phase = -1;
  double bestOverlap = 0.0;
  if (cycleNorm > 1e-8) {
    cycle /= cycleNorm;
    for (long i = 0; i < values.size(); ++i) {
      const double overlap = std::abs(es.eigenvectors().col(i).dot(cycle));
      if (std::abs(values(i)) <= zeroTol && overlap > 0.9 &&
          overlap > bestOverlap) {
        phase = i;
        bestOverlap = overlap;
      }
    }
  }
  // Integer bead shifts are a discrete symmetry, not a continuous zero mode.
  bool circulant = true;
  for (long j = 0; j < n; ++j) {
    for (long k = 0; k < n; ++k) {
      circulant =
          circulant &&
          std::abs(bead(j, k) - bead((j + 1) % n, (k + 1) % n)) <= beadTol;
    }
  }
  inst.phaseEigenResidual = phase >= 0
                                ? (reduced * es.eigenvectors().col(phase) -
                                   values(phase) * es.eigenvectors().col(phase))
                                      .norm()
                                : std::numeric_limits<double>::quiet_NaN();
  inst.phaseZeroVerified = phase >= 0 && nulls == 1 && circulant &&
                           inst.phaseEigenResidual <= zeroTol;
  inst.zeroEigenvalue = phase >= 0 ? values(phase) : 0.0;
  inst.bathLogAbsDet = 0.0;
  for (long i = 0; i < values.size(); ++i) {
    if (std::abs(values(i)) > zeroTol) {
      inst.bathLogAbsDet += std::log(std::abs(values(i)));
    }
  }
  // This absolute Gaussian integral excludes contour and rate normalization.
  inst.logAbsoluteGaussianWeight =
      nulls == 0 ? -inst.betaN * inst.ringPotential -
                       values.size() * std::log(bnh) - 0.5 * inst.bathLogAbsDet
                 : std::numeric_limits<double>::quiet_NaN();
  inst.rateValid =
      inst.converged && inst.phaseZeroVerified && inst.negativeModes == 1;
  inst.rateValidity =
      !inst.converged
          ? "unconverged_bath_ring"
          : (nulls > 1
                 ? "additional_bath_null_modes"
                 : (!circulant
                        ? "bead_dependent_operator_no_continuous_phase"
                        : (inst.negativeModes != 1
                               ? "non_index_one_bath_ring"
                               : (inst.phaseZeroVerified
                                      ? "numerically_null_collective_phase"
                                      : "resolved_finite_bead_phase"))));
  if (!inst.rateValid) {
    const double invalid = std::numeric_limits<double>::quiet_NaN();
    inst.logRateTimesZr = inst.logRate = inst.rate = inst.effectiveBarrier =
        invalid;
    return;
  }
  const long kept = values.size() - 1;
  const double logProd = kept * std::log(bnh) + 0.5 * inst.bathLogAbsDet;
  inst.logRateTimesZr = -std::log(bnh) +
                        0.5 * std::log(inst.bN / (2.0 * std::numbers::pi *
                                                  inst.betaN * kHbar * kHbar)) -
                        logProd - inst.betaN * inst.ringPotential;
  inst.logRate = inst.logRateTimesZr - inst.logZr;
  inst.rate = std::exp(inst.logRate) / kTimeUnitSeconds;
  inst.effectiveBarrier =
      -std::log(2.0 * std::numbers::pi * kHbar * inst.beta) / inst.beta -
      inst.logRate / inst.beta;
  if (!std::isfinite(inst.logRateTimesZr) || !std::isfinite(inst.logZr) ||
      !std::isfinite(inst.logRate)) {
    throw std::runtime_error("instantonRate: non-finite bath prefactor");
  }
}

void physicalBathFluctuations(RateInstanton &inst,
                              const std::vector<MatrixXd> &physical,
                              const MatrixXd &reactant, double vReactant,
                              double c) {
  const long n = inst.beads.size(), f = inst.beads.front().size(), dim = n * f;
  const auto bath = inst.physicalBath->evaluate(inst.beads, c, true);
  const std::vector<VectorXd> qr(n, VectorXd::Zero(f));
  const auto referenceBath = inst.physicalBath->evaluate(qr, c, true);
  ColMajorXd h = bath.hessian, hr = referenceBath.hessian;
  const MatrixXd eye = MatrixXd::Identity(f, f);
  for (long j = 0; j < n; ++j) {
    const long next = (j + 1) % n;
    h.block(j * f, j * f, f, f) += physical[j];
    hr.block(j * f, j * f, f, f) += reactant;
    for (auto *matrix : {&h, &hr}) {
      matrix->block(j * f, j * f, f, f) += c * eye;
      matrix->block(next * f, next * f, f, f) += c * eye;
      matrix->block(j * f, next * f, f, f) -= c * eye;
      matrix->block(next * f, j * f, f, f) -= c * eye;
    }
  }
  const Eigen::SelfAdjointEigenSolver<ColMajorXd> es(0.5 * (h + h.transpose()));
  const Eigen::SelfAdjointEigenSolver<ColMajorXd> er(0.5 *
                                                     (hr + hr.transpose()));
  if (es.info() != Eigen::Success || er.info() != Eigen::Success ||
      !es.eigenvalues().allFinite() || !er.eigenvalues().allFinite() ||
      !(er.eigenvalues().minCoeff() > 0))
    throw std::runtime_error(
        "physical bath: invalid fluctuation or reactant spectrum");
  const VectorXd values = es.eigenvalues();
  const double zeroTol = 64 * std::numeric_limits<double>::epsilon() * dim *
                         values.cwiseAbs().maxCoeff();
  inst.bathRoundoffScale = zeroTol;
  inst.bathSignedCurvatures.assign(values.data(),
                                   values.data() + values.size());
  inst.bathSymmetryResidual = (h - h.transpose()).cwiseAbs().maxCoeff();
  inst.negativeModes = 0;
  long zeros = 0, phase = -1;
  double overlap = 0;
  const VectorXd tau = timeTranslation(inst.beads);
  if (tau.size() != dim)
    throw std::runtime_error("physical bath: collapsed ring");
  for (long k = 0; k < dim; ++k) {
    inst.negativeModes += values[k] < -zeroTol;
    zeros += std::abs(values[k]) <= zeroTol;
    const double candidate = std::abs(es.eigenvectors().col(k).dot(tau));
    if (candidate > overlap) {
      overlap = candidate;
      phase = k;
    }
  }
  inst.negativeEigenvalue = values[0];
  inst.zeroEigenvalue = values[phase];
  inst.phaseEigenResidual = (h * es.eigenvectors().col(phase) -
                             values[phase] * es.eigenvectors().col(phase))
                                .norm();
  inst.phaseZeroVerified = zeros == 1 && std::abs(values[phase]) <= zeroTol &&
                           overlap > 0.9 && inst.phaseEigenResidual <= zeroTol;
  const long bathDimension = inst.physicalBath->curvatures.size();
  double phaseMetric = 1.0, fullBN = inst.bN;
  const VectorXd retainedPhase = es.eigenvectors().col(phase);
  Eigen::MatrixXd sourceVariation(n * bathDimension, 1);
  for (long l = 0; l < n; ++l)
    sourceVariation.middleRows(l * bathDimension, bathDimension) =
        bath.sourceJacobians[l] * retainedPhase.segment(l * f, f);
  const Eigen::MatrixXd lifted = -bath.solveBath(sourceVariation);
  phaseMetric += lifted.squaredNorm();
  for (long j = 0; j < n; ++j) {
    fullBN +=
        (bath.bathPositions[(j + 1) % n] - bath.bathPositions[j]).squaredNorm();
  }
  if (!(fullBN > 0) || !std::isfinite(fullBN) || !std::isfinite(phaseMetric))
    throw std::runtime_error("physical bath: invalid lifted phase measure");
  EONC_LOG_INFO(
      "[Instanton] physical bath phase measure: bN_full {:.17g}, bN_retained "
      "{:.17g}, lift_metric {:.17g}, effective_bN {:.17g}",
      fullBN, inst.bN, phaseMetric, fullBN / phaseMetric);
  double logPrime = 0;
  for (long k = 0; k < dim; ++k)
    if (k != phase)
      logPrime += std::log(std::abs(values[k]));
  const double referenceDet = er.eigenvalues().array().log().sum();
  const double fullDimension = n * (f + inst.physicalBath->curvatures.size());
  const double logMeasure = fullDimension * std::log(inst.betaN * kHbar);
  inst.bathLogAbsDet =
      logPrime + bath.bathLogDeterminant + std::log(phaseMetric);
  inst.bathReactantLogAbsDet = referenceDet + referenceBath.bathLogDeterminant;
  inst.logZr =
      -inst.beta * vReactant - logMeasure - 0.5 * inst.bathReactantLogAbsDet;
  // For an exact phase zero, det' H_full=det D_bath det' S times
  // ||u_full||^2/||u_retained||^2. Use the full primitive link measure
  // with this lifted pseudodeterminant. At finite N the link measure
  // and the phase-eigenvector metric are distinct quadratures.
  inst.logRateTimesZr =
      -logMeasure +
      0.5 * std::log(fullBN /
                     (2 * std::numbers::pi * inst.betaN * kHbar * kHbar)) -
      0.5 * inst.bathLogAbsDet - inst.betaN * inst.ringPotential;
  inst.rateValid =
      inst.converged && inst.phaseZeroVerified && inst.negativeModes == 1;
  inst.rateValidity =
      !inst.converged
          ? "unconverged_physical_bath_ring"
          : (!inst.phaseZeroVerified
                 ? "unverified_physical_bath_phase"
                 : (inst.negativeModes != 1 ? "non_index_one_physical_bath_ring"
                                            : "physical_quadratic_bath"));
  if (!inst.rateValid) {
    const double invalid = std::numeric_limits<double>::quiet_NaN();
    inst.logRateTimesZr = inst.logRate = inst.rate = inst.effectiveBarrier =
        invalid;
    return;
  }
  inst.logRate = inst.logRateTimesZr - inst.logZr;
  inst.rate = std::exp(inst.logRate) / kTimeUnitSeconds;
  inst.effectiveBarrier =
      -std::log(2 * std::numbers::pi * kHbar * inst.beta) / inst.beta -
      inst.logRate / inst.beta;
  inst.classicalRate = inst.classicalLogRate =
      std::numeric_limits<double>::quiet_NaN();
}

} // namespace

void instantonRate(RateInstanton &inst, const RingBeadHessian &hessian,
                   const MatrixXd &hessReactant, double vReactant,
                   const MatrixXd &hessSaddle, double vSaddle, long rigidModes,
                   long denseLimit, const RingRigidBodies &rigidBodies) {
  const long N = static_cast<long>(inst.beads.size());
  if (N < 4 || !(inst.betaN > 0.0)) {
    throw std::invalid_argument("instantonRate: no optimised ring");
  }
  const long f = inst.beads.front().size();
  if (rigidModes < 0 || rigidModes > f) {
    throw std::invalid_argument(
        "instantonRate: rigidModes exceeds the degrees of freedom");
  }
  const double bnh = inst.betaN * kHbar;
  const double c = 1.0 / (bnh * bnh);
  const MatrixXd eye = MatrixXd::Identity(f, f);
  const std::vector<double> *linkWeight =
      inst.discretization.empty() || unitLinkWeights(inst.discretization, N)
          ? nullptr
          : &inst.discretization;

  std::vector<MatrixXd> hBead(static_cast<size_t>(N));
  for (long j = 0; j < N; ++j) {
    const MatrixXd h = hessian(j, inst.beads[static_cast<size_t>(j)]);
    if (h.rows() != f || h.cols() != f) {
      throw std::runtime_error("instantonRate: bead Hessian size");
    }
    const double hTolerance = 64.0 * std::numeric_limits<double>::epsilon() *
                              f * h.cwiseAbs().maxCoeff();
    if (!h.allFinite() ||
        (h - h.transpose()).cwiseAbs().maxCoeff() > hTolerance) {
      throw std::runtime_error(
          "instantonRate: asymmetric physical bead Hessian");
    }
    hBead[static_cast<size_t>(j)] = 0.5 * (h + h.transpose());
  }
  const std::vector<MatrixXd> diag = ringDiagonal(hBead, c, false, linkWeight);

  if (inst.physicalBath) {
    if (rigidModes || !inst.discretization.empty() || !inst.bathEta.empty())
      throw std::invalid_argument(
          "physical bath fluctuations require retained coordinates and uniform "
          "links without scalar friction");
    physicalBathFluctuations(inst, hBead, hessReactant, vReactant, c);
    return;
  }

  if (hessReactant.rows() != f || hessReactant.cols() != f ||
      !hessReactant.allFinite()) {
    throw std::runtime_error("instantonRate: invalid reactant Hessian");
  }
  const double reactantTolerance = 64.0 *
                                   std::numeric_limits<double>::epsilon() * f *
                                   hessReactant.cwiseAbs().maxCoeff();
  if ((hessReactant - hessReactant.transpose()).cwiseAbs().maxCoeff() >
      reactantTolerance) {
    throw std::runtime_error("instantonRate: asymmetric reactant Hessian");
  }
  const Eigen::SelfAdjointEigenSolver<MatrixXd> er(
      0.5 * (hessReactant + hessReactant.transpose()));
  if (er.info() != Eigen::Success || !er.eigenvalues().allFinite()) {
    throw std::runtime_error("instantonRate: reactant eigensolver failed");
  }
  const VectorXd &lr = er.eigenvalues();
  const std::vector<bool> rigidR = nearestZero(lr, rigidModes);
  MatrixXd nullBasis(f, 0);
  // The rigid vectors leave the product whether or not every bead Hessian
  // annihilates them exactly; a finite-difference Hessian never does, and
  // the reactant side drops the same modes at k = 0.
  for (long m = 0; m < lr.size(); ++m) {
    if (!rigidR[static_cast<size_t>(m)]) {
      continue;
    }
    nullBasis.conservativeResize(f, nullBasis.cols() + 1);
    nullBasis.col(nullBasis.cols() - 1) = er.eigenvectors().col(m);
  }
  if (rigidModes >= f) {
    throw std::runtime_error("instantonRate: every direction is a rigid mode");
  }
  // det' through the block chain: the cyclic zero mode and the rigid null
  // vectors leave the product by the determinant lemma, the inertia comes
  // from the Schur complements, and the N f by N f matrix is never formed.
  std::vector<VectorXd> cycle = beadVelocities(inst.beads, linkWeight);
  const double cycleNorm = dot(cycle, cycle);
  if (!(cycleNorm > 0.0)) {
    throw std::runtime_error(
        "instantonRate: the beads coincide, so the ring has collapsed");
  }
  scale(cycle, 1.0 / std::sqrt(cycleNorm));
  // The rigid null vectors, orthonormal.
  std::vector<std::vector<VectorXd>> rigid;
  if (!rigidBodies.sqrtMasses.empty()) {
    // The ring's own rigid motions; the lemma needs an orthonormal basis of
    // the null space, not the generators themselves.
    rigid = ringRigidBasis(inst.beads, rigidBodies.sqrtMasses,
                           rigidBodies.reference, rigidBodies.rotations);
    if (static_cast<long>(rigid.size()) != nullBasis.cols()) {
      throw std::runtime_error("instantonRate: the ring has " +
                               std::to_string(rigid.size()) +
                               " rigid motions and the reactant " +
                               std::to_string(nullBasis.cols()));
    }
  } else {
    for (long r = 0; r < nullBasis.cols(); ++r) {
      rigid.emplace_back(
          static_cast<size_t>(N),
          (nullBasis.col(r) / std::sqrt(static_cast<double>(N))).eval());
    }
  }
  for (double eta : inst.bathEta) {
    if (!(eta >= 0.0) || !std::isfinite(eta)) {
      throw std::invalid_argument(
          "instantonRate: bath eta must be finite and nonnegative");
    }
  }
  const bool weightedLinks =
      std::any_of(inst.discretization.begin(), inst.discretization.end(),
                  [](double weight) { return weight != 1.0; });
  if (weightedLinks || std::any_of(inst.bathEta.begin(), inst.bathEta.end(),
                                   [](double eta) { return eta > 0.0; })) {
    bathFluctuations(inst, hBead, rigid, lr, rigidR, vReactant, c);
    if (hessSaddle.size() > 0) {
      inst.classicalLogRate = harmonicTstLogRate(
          hessReactant, hessSaddle, inst.beta, vSaddle - vReactant, rigidModes);
      if (rigidBodies.saddle.size() > 0) {
        inst.classicalLogRate +=
            logRotationalRatio({rigidBodies.saddle}, rigidBodies);
      }
      inst.classicalRate = std::exp(inst.classicalLogRate) / kTimeUnitSeconds;
    }
    return;
  }
  auto offRigid = [&](std::vector<VectorXd> &v) {
    for (const auto &u : rigid) {
      const double o = dot(u, v);
      for (long j = 0; j < N; ++j) {
        v[static_cast<size_t>(j)] -= o * u[static_cast<size_t>(j)];
      }
    }
    const double vn = std::sqrt(dot(v, v));
    if (!(vn > 1e-8)) {
      throw std::runtime_error(
          "instantonRate: a rigid motion of the ring lies along its cycle");
    }
    scale(v, 1.0 / vn);
  };
  offRigid(cycle);
  const long nDrop = 1 + nullBasis.cols();

  // On a discrete ring the time shift is only nearly a symmetry, so the
  // central difference tau is not quite the eigenvector of J's near-zero
  // eigenvalue, and lifting tau would leave out cos^2 of their angle
  // times that eigenvalue rather than the eigenvalue itself. Inverse
  // iteration with the rigid modes lifted finds the eigenvector; tau stays
  // when the iteration fails or wanders off it.
  {
    const std::vector<double> rigidKappas(rigid.size(), c);
    const WoodburyRing lifted(c, diag, true, rigid, rigidKappas, false,
                              linkWeight);
    std::vector<VectorXd> v = cycle;
    bool good = lifted.ok();
    for (int it = 0; good && it < 12; ++it) {
      std::vector<VectorXd> x = lifted.solve(v);
      for (const auto &b : x) {
        good = good && b.allFinite();
      }
      if (!good) {
        break;
      }
      offRigid(x);
      const double change = 1.0 - std::abs(dot(x, v));
      v = std::move(x);
      if (change < 1e-15) {
        break;
      }
    }
    if (good && std::abs(dot(v, cycle)) > 0.9) {
      cycle = std::move(v);
    }
  }
  // Each omitted direction is lifted by a spring-sized curvature c, far
  // above any physical near-zero eigenvalue, and the lift comes off the
  // log-determinant again: det(J + c u u^T) = (c + lambda) det' J for u the
  // eigenvector of lambda.
  std::vector<std::vector<VectorXd>> dropped{cycle};
  std::vector<double> kappas{c};
  for (auto &u : rigid) {
    dropped.push_back(std::move(u));
    kappas.push_back(c);
  }
  const WoodburyRing ring(c, diag, true, dropped, kappas, true, linkWeight);
  if (!ring.ok() || !std::isfinite(ring.logAbsDet())) {
    throw std::runtime_error(
        "instantonRate: the ring Hessian is singular and the zero mode was "
        "not removed with the rigid modes");
  }
  const auto phaseProduct = applyDiagonal(diag, c, true, cycle, linkWeight);
  inst.zeroEigenvalue = dot(cycle, phaseProduct);
  double phaseResidualSquared = 0.0, phaseOperatorBound = 0.0;
  for (long j = 0; j < N; ++j) {
    phaseResidualSquared +=
        (phaseProduct[j] - inst.zeroEigenvalue * cycle[j]).squaredNorm();
    const double offDiagonal =
        linkWeight ? c / (*linkWeight)[j] + c / (*linkWeight)[(j + N - 1) % N]
                   : 2.0 * c;
    phaseOperatorBound =
        std::max(phaseOperatorBound,
                 diag[j].cwiseAbs().rowwise().sum().maxCoeff() + offDiagonal);
  }
  inst.phaseEigenResidual = std::sqrt(phaseResidualSquared);
  const double phaseRoundoff = 64.0 * std::numeric_limits<double>::epsilon() *
                               N * f * phaseOperatorBound;
  inst.phaseZeroVerified = std::abs(inst.zeroEigenvalue) <= phaseRoundoff &&
                           inst.phaseEigenResidual <= phaseRoundoff;
  inst.negativeModes = ring.negative();
  double logAbsDet = ring.logAbsDet();
  const long dim = N * f;
  if (denseLimit < 0 || dim <= denseLimit) {
    // The lifted ring Hessian, dense: its eigenvalues give the determinant,
    // the inertia and the lowest mode directly, and check the block chain.
    ColMajorXd full = ColMajorXd::Zero(dim, dim);
    for (long j = 0; j < N; ++j) {
      full.block(j * f, j * f, f, f) = diag[static_cast<size_t>(j)];
      const long k = (j + 1) % N;
      full.block(j * f, k * f, f, f) -= c * eye;
      full.block(k * f, j * f, f, f) -= c * eye;
    }
    for (size_t d = 0; d < dropped.size(); ++d) {
      VectorXd u(dim);
      for (long j = 0; j < N; ++j) {
        u.segment(j * f, f) = dropped[d][static_cast<size_t>(j)];
      }
      full += kappas[d] * u * u.transpose();
    }
    const Eigen::SelfAdjointEigenSolver<ColMajorXd> es(full,
                                                       Eigen::EigenvaluesOnly);
    const VectorXd lam = es.eigenvalues();
    const double inertiaTol = 64.0 * std::numeric_limits<double>::epsilon() *
                              dim * lam.cwiseAbs().maxCoeff();
    double dense = 0.0, scaleSum = 0.0;
    long negative = 0;
    for (long i = 0; i < dim; ++i) {
      const double l = std::abs(lam(i));
      dense += std::log(l);
      scaleSum += std::abs(std::log(l));
      negative += lam(i) < -inertiaTol ? 1 : 0;
    }
    if (!(std::abs(dense - logAbsDet) <= 1e-6 * std::max(1.0, scaleSum))) {
      throw std::runtime_error(
          "instantonRate: the block-chain determinant disagrees with the "
          "dense ring Hessian");
    }
    logAbsDet = dense;
    inst.negativeEigenvalue = std::min(0.0, lam(0));
    inst.negativeModes = negative;
  } else {
    // The lowest ring eigenvalue, for the report, from products alone.
    auto applyFull = [&](const std::vector<VectorXd> &vec) {
      return applyDiagonal(diag, c, true, vec, linkWeight);
    };
    const long steps = std::min(dim, static_cast<long>(60));
    std::vector<VectorXd> start = cycle;
    std::uint64_t h = 0x9E3779B97F4A7C15ULL;
    for (auto &bead : start) {
      for (long a2 = 0; a2 < bead.size(); ++a2) {
        h ^= h << 13;
        h ^= h >> 7;
        h ^= h << 17;
        bead(a2) += 0.1 * (static_cast<double>(h >> 11) * 0x1.0p-53 - 0.5);
      }
    }
    const std::vector<RingMode> modes =
        lowestRingModes(applyFull, std::move(start), steps);
    inst.negativeEigenvalue = 0.0;
    for (const auto &mode : modes) {
      if (mode.theta < inst.negativeEigenvalue &&
          std::abs(dot(mode.vector, cycle)) < 0.5) {
        inst.negativeEigenvalue = mode.theta;
      }
    }
    // Only resolved eigenpairs inside the matrix roundoff scale can
    // account for numerical zeros outside the declared lifted directions.
    double operatorBound = 2.0 * c;
    for (const auto &block : diag) {
      operatorBound = std::max(
          operatorBound, block.cwiseAbs().rowwise().sum().maxCoeff() + 2.0 * c);
    }
    const double inertiaTol =
        64.0 * std::numeric_limits<double>::epsilon() * dim * operatorBound;
    long numericalZeros = 0;
    for (const auto &mode : modes) {
      bool lifted = false;
      for (const auto &direction : dropped) {
        lifted = lifted || std::abs(dot(mode.vector, direction)) > 0.5;
      }
      if (!lifted && mode.theta < 0.0 && std::abs(mode.theta) <= inertiaTol &&
          mode.residual <= inertiaTol) {
        ++numericalZeros;
      }
    }
    inst.negativeModes = std::max(0L, inst.negativeModes - numericalZeros);
  }
  // Along an eigenvector the lift adds c to its eigenvalue, so it comes off
  // as c + lambda_0 for the cycle (lambda_0 is not zero on a discrete ring)
  // and as c for the exact rigid zeros.
  const double logDetPrime = logAbsDet -
                             std::log(std::abs(c + inst.zeroEigenvalue)) -
                             static_cast<double>(nDrop - 1) * std::log(c);
  const double logProd =
      static_cast<double>(N * f - nDrop) * std::log(bnh) + 0.5 * logDetPrime;

  inst.logRateTimesZr = -std::log(bnh) +
                        0.5 * std::log(inst.bN / (2.0 * std::numbers::pi *
                                                  inst.betaN * kHbar * kHbar)) -
                        logProd - inst.betaN * inst.ringPotential;
  inst.logRotationRatio = logRotationalRatio(inst.beads, rigidBodies);
  inst.logRateTimesZr += inst.logRotationRatio;

  for (long m = 0; m < lr.size(); ++m) {
    if (!rigidR[static_cast<size_t>(m)] && !(lr(m) > 0.0)) {
      throw std::runtime_error(
          "instantonRate: the reactant Hessian is not positive definite");
    }
  }
  // The rigid modes leave the centroid (k = 0) factor, as the ring's own
  // rigid modes leave its product; both carry them as free particles for
  // k > 0.
  double logZr = -inst.beta * vReactant;
  for (long k = 0; k < N; ++k) {
    const double sk = std::sin(std::numbers::pi * static_cast<double>(k) /
                               static_cast<double>(N));
    for (long m = 0; m < lr.size(); ++m) {
      if (k == 0 && rigidR[static_cast<size_t>(m)]) {
        continue;
      }
      const double l = rigidR[static_cast<size_t>(m)] ? 0.0 : lr(m);
      logZr -= std::log(bnh) + 0.5 * std::log(l + 4.0 * c * sk * sk);
    }
  }
  inst.logZr = logZr;
  inst.rateValid = inst.converged && inst.negativeModes == 1;
  inst.rateValidity = !inst.converged
                          ? "unconverged_ring"
                          : (inst.negativeModes == 1 ? "collective_coordinate"
                                                     : "non_index_one_ring");
  inst.logRate = inst.logRateTimesZr - logZr;
  inst.rate = std::exp(inst.logRate) / kTimeUnitSeconds;
  inst.effectiveBarrier =
      -std::log(2.0 * std::numbers::pi * kHbar * inst.beta) / inst.beta -
      inst.logRate / inst.beta;
  // An unconverged index-one input retains its numerical prefactor
  // diagnostic; rateValid prevents its use as a stationary physical rate.
  if (inst.negativeModes != 1) {
    const double invalid = std::numeric_limits<double>::quiet_NaN();
    inst.logRateTimesZr = inst.logRate = inst.rate = inst.effectiveBarrier =
        invalid;
  }

  if (hessSaddle.size() > 0) {
    inst.classicalLogRate = harmonicTstLogRate(
        hessReactant, hessSaddle, inst.beta, vSaddle - vReactant, rigidModes);
    if (rigidBodies.saddle.size() > 0) {
      inst.classicalLogRate +=
          logRotationalRatio({rigidBodies.saddle}, rigidBodies);
    }
    inst.classicalRate = std::exp(inst.classicalLogRate) / kTimeUnitSeconds;
  }
}

std::vector<std::vector<VectorXd>>
ringRigidMotions(const std::vector<VectorXd> &beads,
                 const RingRigidBodies &bodies) {
  return ringRigidBasis(beads, bodies.sqrtMasses, bodies.reference,
                        bodies.rotations);
}

RotationZeroModes rotationZeroModes(const MatrixXd &hess,
                                    const MatrixXd &generators,
                                    double fraction) {
  RotationZeroModes out;
  const long n = hess.rows();
  if (hess.cols() != n || generators.rows() != n || generators.cols() != 6) {
    throw std::invalid_argument(
        "rotationZeroModes: need a square Hessian and six generators");
  }
  const ColMajorXd h = 0.5 * (hess + hess.transpose());
  const ColMajorXd g = generators;
  const Eigen::ColPivHouseholderQR<ColMajorXd> qr(g);
  const long rank = qr.rank();
  if (rank >= n) {
    return out;
  }
  const ColMajorXd q = qr.householderQ() * ColMajorXd::Identity(n, n);
  const ColMajorXd z = q.rightCols(n - rank);
  const ColMajorXd reduced = z.transpose() * h * z;
  const Eigen::SelfAdjointEigenSolver<ColMajorXd> es(
      0.5 * (reduced + reduced.transpose()), Eigen::EigenvaluesOnly);
  out.softestVibration = es.eigenvalues()(0);
  for (int c = 0; c < 3; ++c) {
    const VectorXd r = generators.col(3 + c);
    const double rr = r.squaredNorm();
    if (!(rr > 0.0)) {
      continue;
    }
    const double rq = r.dot(h * r) / rr;
    if (out.softestVibration > 0.0) {
      out.residual[static_cast<size_t>(c)] = rq / out.softestVibration;
      out.zero[static_cast<size_t>(c)] =
          std::abs(rq) <= fraction * out.softestVibration;
    } else {
      out.residual[static_cast<size_t>(c)] =
          std::numeric_limits<double>::infinity();
    }
  }
  return out;
}

void bofillKeepingInertia(MatrixXd &h, const VectorXd &dq, const VectorXd &dg,
                          long allowedNegatives) {
  inertiaKeepingUpdate(h, dq, dg, allowedNegatives);
}

RingChannel ringChannel(const std::vector<VectorXd> &beads,
                        const VectorXd &saddle, const VectorXd &mode) {
  RingChannel out;
  const double mn = mode.norm();
  if (beads.size() < 2 || !(mn > 0.0)) {
    return out;
  }
  const VectorXd n = mode / mn;
  const size_t nb = beads.size();
  std::vector<double> s(nb);
  size_t jLo = 0, jHi = 0;
  for (size_t j = 0; j < nb; ++j) {
    s[j] = (beads[j] - saddle).dot(n);
    if (s[j] < s[jLo]) {
      jLo = j;
    }
    if (s[j] > s[jHi]) {
      jHi = j;
    }
  }
  out.sMin = s[jLo];
  out.sMax = s[jHi];
  const VectorXd chord = beads[jHi] - beads[jLo];
  const double cn = chord.norm();
  out.chordOverlap = cn > 0.0 ? std::abs(chord.dot(n)) / cn : 0.0;
  bool crossed = false;
  for (size_t j = 0; j < nb; ++j) {
    const size_t k = (j + 1) % nb;
    if ((s[j] < 0.0) == (s[k] < 0.0)) {
      continue;
    }
    const double t = s[j] / (s[j] - s[k]);
    const VectorXd p = beads[j] + t * (beads[k] - beads[j]) - saddle;
    const VectorXd across = p - p.dot(n) * n;
    out.crossingOffset = std::max(out.crossingOffset, across.norm());
    crossed = true;
  }
  out.belongs = crossed && out.sMin < 0.0 && out.sMax > 0.0 &&
                out.chordOverlap >= 0.5 &&
                out.crossingOffset <= out.sMax - out.sMin;
  return out;
}

double parabolicFactor(double temperature, double crossover) {
  if (!(temperature > 0.0) || !(crossover > 0.0)) {
    throw std::invalid_argument(
        "parabolicFactor: temperature and crossover must be positive");
  }
  if (!(temperature > crossover)) {
    throw std::invalid_argument(
        "parabolicFactor: T is at or below the crossover; the factor "
        "diverges there");
  }
  // beta hbar omega_b / 2 = pi T_c / T, since T_c = hbar omega_b / (2 pi kB).
  const double phase = std::numbers::pi * crossover / temperature;
  const double s = std::sin(phase);
  if (!(s > 0.0)) {
    throw std::invalid_argument(
        "parabolicFactor: the sine of the barrier phase is not positive");
  }
  return phase / s;
}

namespace {

struct HarmonicSpectrum {
  VectorXd reactant;
  VectorXd saddle;
  std::vector<bool> rigidReactant;
  std::vector<bool> rigidSaddle;
};

HarmonicSpectrum harmonicSpectrum(const MatrixXd &hessReactant,
                                  const MatrixXd &hessSaddle, double beta,
                                  double barrier, long rigidModes) {
  if (!(beta > 0.0) || !std::isfinite(beta) || !std::isfinite(barrier) ||
      hessReactant.size() == 0 || hessSaddle.size() == 0 ||
      hessReactant.rows() != hessReactant.cols() ||
      hessSaddle.rows() != hessSaddle.cols() ||
      hessReactant.rows() != hessSaddle.rows() || rigidModes < 0 ||
      rigidModes >= hessReactant.rows() || !hessReactant.allFinite() ||
      !hessSaddle.allFinite()) {
    throw std::invalid_argument(
        "harmonic TST: need finite beta > 0 and barrier, matching finite "
        "square Hessians, and fewer rigid modes than degrees of freedom");
  }
  if (beta > 1.0 &&
      std::abs(barrier) > std::numeric_limits<double>::max() / beta) {
    throw std::overflow_error("harmonic TST: beta times barrier overflows");
  }
  const ColMajorXd hr = 0.5 * hessReactant + 0.5 * hessReactant.transpose();
  const ColMajorXd hs = 0.5 * hessSaddle + 0.5 * hessSaddle.transpose();
  const Eigen::SelfAdjointEigenSolver<ColMajorXd> er(hr,
                                                     Eigen::EigenvaluesOnly);
  const Eigen::SelfAdjointEigenSolver<ColMajorXd> es(hs,
                                                     Eigen::EigenvaluesOnly);
  if (er.info() != Eigen::Success || es.info() != Eigen::Success ||
      !er.eigenvalues().allFinite() || !es.eigenvalues().allFinite()) {
    throw std::runtime_error("harmonic TST: Hessian eigensolver failed");
  }
  HarmonicSpectrum out{er.eigenvalues(), es.eigenvalues(), {}, {}};
  if (!(out.saddle(0) < 0.0)) {
    throw std::invalid_argument(
        "harmonic TST: the saddle Hessian has no negative eigenvalue");
  }
  out.rigidReactant = nearestZero(out.reactant, rigidModes);
  out.rigidSaddle = nearestZero(out.saddle, rigidModes, 1);
  for (long m = 0; m < out.reactant.size(); ++m) {
    if (!out.rigidReactant[static_cast<size_t>(m)] &&
        !(out.reactant(m) > 0.0)) {
      throw std::invalid_argument(
          "harmonic TST: the reactant Hessian has a non-positive "
          "vibrational eigenvalue");
    }
  }
  for (long m = 1; m < out.saddle.size(); ++m) {
    if (!out.rigidSaddle[static_cast<size_t>(m)] && !(out.saddle(m) > 0.0)) {
      throw std::invalid_argument(
          "harmonic TST: the saddle Hessian has a non-positive "
          "vibrational eigenvalue besides its unstable mode");
    }
  }
  return out;
}

double finiteHarmonicLogRate(double rate) {
  if (!std::isfinite(rate)) {
    throw std::overflow_error("harmonic TST: non-finite logarithmic rate");
  }
  return rate;
}

} // namespace

double harmonicTstLogRate(const MatrixXd &hessReactant,
                          const MatrixXd &hessSaddle, double beta,
                          double barrier, long rigidModes) {
  const HarmonicSpectrum spectrum =
      harmonicSpectrum(hessReactant, hessSaddle, beta, barrier, rigidModes);
  const VectorXd &lr = spectrum.reactant;
  const VectorXd &ls = spectrum.saddle;
  double logRatio = 0.0;
  for (long m = 0; m < lr.size(); ++m) {
    if (!spectrum.rigidReactant[static_cast<size_t>(m)]) {
      logRatio += 0.5 * std::log(lr(m));
    }
  }
  // Eigenvalue 0 is the unstable mode, the most negative.
  for (long m = 1; m < ls.size(); ++m) {
    if (!spectrum.rigidSaddle[static_cast<size_t>(m)]) {
      logRatio -= 0.5 * std::log(ls(m));
    }
  }
  return finiteHarmonicLogRate(logRatio - std::log(2.0 * std::numbers::pi) -
                               beta * barrier);
}

double quantumHarmonicTstLogRate(const MatrixXd &hessReactant,
                                 const MatrixXd &hessSaddle, double beta,
                                 double barrier, long rigidModes) {
  const HarmonicSpectrum spectrum =
      harmonicSpectrum(hessReactant, hessSaddle, beta, barrier, rigidModes);
  const VectorXd &lr = spectrum.reactant;
  const VectorXd &ls = spectrum.saddle;
  const double bh = beta * kHbar;
  if (!(bh > 0.0) || !std::isfinite(bh)) {
    throw std::overflow_error(
        "harmonic TST: beta hbar is not finite and positive");
  }
  auto logTwoSinhHalf = [bh](double omega) {
    if (omega > 1.0 && bh > std::numeric_limits<double>::max() / omega) {
      throw std::overflow_error("harmonic TST: beta hbar omega overflows");
    }
    const double x = bh * omega;
    if (!(x > 0.0)) {
      throw std::underflow_error("harmonic TST: beta hbar omega underflows");
    }
    return safemath::log_two_sinh(0.5 * x);
  };
  double logRatio = 0.0;
  for (long m = 0; m < lr.size(); ++m) {
    if (!spectrum.rigidReactant[static_cast<size_t>(m)]) {
      logRatio += logTwoSinhHalf(std::sqrt(lr(m)));
    }
  }
  for (long m = 1; m < ls.size(); ++m) {
    if (!spectrum.rigidSaddle[static_cast<size_t>(m)]) {
      logRatio -= logTwoSinhHalf(std::sqrt(ls(m)));
    }
  }
  return finiteHarmonicLogRate(logRatio - std::log(2.0 * std::numbers::pi) -
                               std::log(bh) - beta * barrier);
}

} // namespace eonc::tunneling
