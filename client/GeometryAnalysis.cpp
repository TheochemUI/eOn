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
#include "eon/GeometryAnalysis.h"
#include "eon/ExactReduction.h"
#include "eon/Matter.h"
#include "eon/SafeMath.h"

#include <algorithm>
#include <cmath>
#include <vector>

RotationMatrix eonc::geometry::rotationExtract(const AtomMatrix r1,
                                               const AtomMatrix r2) {
  RotationMatrix R;

  // Determine optimal rotation
  // Horn, J. Opt. Soc. Am. A, 1987
  Matrix3d m = r1.transpose() * r2;

  double sxx = m(0, 0);
  double sxy = m(0, 1);
  double sxz = m(0, 2);
  double syx = m(1, 0);
  double syy = m(1, 1);
  double syz = m(1, 2);
  double szx = m(2, 0);
  double szy = m(2, 1);
  double szz = m(2, 2);

  Matrix4d n;
  n.setZero();
  n(0, 1) = syz - szy;
  n(0, 2) = szx - sxz;
  n(0, 3) = sxy - syx;

  n(1, 2) = sxy + syx;
  n(1, 3) = szx + sxz;

  n(2, 3) = syz + szy;

  n += n.transpose().eval();

  n(0, 0) = sxx + syy + szz;
  n(1, 1) = sxx - syy - szz;
  n(2, 2) = -sxx + syy - szz;
  n(3, 3) = -sxx - syy + szz;

  Eigen::SelfAdjointEigenSolver<Matrix4d> es(n);
  Eigen::Vector4d maxv = es.eigenvectors().col(3);

  double aa = maxv[0] * maxv[0];
  double bb = maxv[1] * maxv[1];
  double cc = maxv[2] * maxv[2];
  double dd = maxv[3] * maxv[3];
  double ab = maxv[0] * maxv[1];
  double ac = maxv[0] * maxv[2];
  double ad = maxv[0] * maxv[3];
  double bc = maxv[1] * maxv[2];
  double bd = maxv[1] * maxv[3];
  double cd = maxv[2] * maxv[3];

  R(0, 0) = aa + bb - cc - dd;
  R(0, 1) = 2 * (bc - ad);
  R(0, 2) = 2 * (bd + ac);
  R(1, 0) = 2 * (bc + ad);
  R(1, 1) = aa - bb + cc - dd;
  R(1, 2) = 2 * (cd - ab);
  R(2, 0) = 2 * (bd - ac);
  R(2, 1) = 2 * (cd + ab);
  R(2, 2) = aa - bb - cc + dd;

  return R;
}

bool eonc::geometry::rotationMatch(const Matter &m1, const Matter &m2,
                                   const double max_diff) {
  AtomMatrix r1 = m1.getPositions();
  AtomMatrix r2 = m2.getPositions();

  // Align centroids
  Eigen::VectorXd c1(3);
  Eigen::VectorXd c2(3);

  c1[0] = r1.col(0).sum();
  c1[1] = r1.col(1).sum();
  c1[2] = r1.col(2).sum();
  c2[0] = r2.col(0).sum();
  c2[1] = r2.col(1).sum();
  c2[2] = r2.col(2).sum();
  c1 /= r1.rows();
  c2 /= r2.rows();

  for (int i = 0; i < r1.rows(); i++) {
    r1(i, 0) -= c1[0];
    r1(i, 1) -= c1[1];
    r1(i, 2) -= c1[2];

    r2(i, 0) -= c2[0];
    r2(i, 1) -= c2[1];
    r2(i, 2) -= c2[2];
  }

  RotationMatrix R = rotationExtract(r1, r2);

  // Eigen is transposed relative to numpy
  r2 = r2 * R;

  for (int i = 0; i < r1.rows(); i++) {
    double diff = (r2.row(i) - r1.row(i)).norm();
    if (diff > max_diff) {
      return false;
    }
  }
  return true;
}

std::vector<Eigen::VectorXd>
eonc::geometry::shiftsAndTurns(const AtomMatrix &positions) {
  long nAtoms = positions.rows();
  long dof = nAtoms * 3;

  // Compute center of mass (unweighted geometric center)
  Eigen::Vector3d com = Eigen::Vector3d::Zero();
  for (long i = 0; i < nAtoms; ++i) {
    com(0) += positions(i, 0);
    com(1) += positions(i, 1);
    com(2) += positions(i, 2);
  }
  com /= static_cast<double>(nAtoms);

  // Construct 6 basis vectors for rigid-body translation and rotation
  std::vector<Eigen::VectorXd> basis;
  basis.reserve(6);

  // Translational basis vectors
  for (int d = 0; d < 3; ++d) {
    Eigen::VectorXd t = Eigen::VectorXd::Zero(dof);
    for (long j = 0; j < nAtoms; ++j) {
      t(3 * j + d) = 1.0;
    }
    basis.push_back(t);
  }

  // Rotational basis vectors (infinitesimal rotations around COM)
  Eigen::VectorXd rx = Eigen::VectorXd::Zero(dof);
  Eigen::VectorXd ry = Eigen::VectorXd::Zero(dof);
  Eigen::VectorXd rz = Eigen::VectorXd::Zero(dof);

  for (long i = 0; i < nAtoms; ++i) {
    double x = positions(i, 0) - com(0);
    double y = positions(i, 1) - com(1);
    double z = positions(i, 2) - com(2);
    // Rotation around x-axis: cross(xhat, r) = (0, -z, y)
    rx(3 * i + 1) = -z;
    rx(3 * i + 2) = y;
    // Rotation around y-axis: cross(yhat, r) = (z, 0, -x)
    ry(3 * i + 0) = z;
    ry(3 * i + 2) = -x;
    // Rotation around z-axis: cross(zhat, r) = (-y, x, 0)
    rz(3 * i + 0) = -y;
    rz(3 * i + 1) = x;
  }
  basis.push_back(rx);
  basis.push_back(ry);
  basis.push_back(rz);
  return basis;
}

// Modified Gram-Schmidt
std::vector<Eigen::VectorXd>
eonc::geometry::orthonormalized(const std::vector<Eigen::VectorXd> &vectors,
                                double smallest) {
  std::vector<Eigen::VectorXd> ortho;
  ortho.reserve(vectors.size());

  for (const auto &v : vectors) {
    Eigen::VectorXd u = v;
    for (const auto &e : ortho) {
      u -= u.dot(e) * e;
    }
    // Handles linear molecules where one rotational mode is degenerate
    if (u.norm() > smallest) {
      u.normalize();
      ortho.push_back(u);
    }
  }
  return ortho;
}

// Project out rigid-body translation and rotation from a displacement vector.
// Uses infinitesimal-rotation basis vectors and modified Gram-Schmidt
// orthonormalization, following the approach in:
//   R. Goswami and H. Jonsson, "Adaptive Pruning for Increased Robustness and
//   Reduced Computational Overhead in Gaussian Process Accelerated Saddle Point
//   Searches," ChemPhysChem, Nov. 2025, doi: 10.1002/cphc.202500730.
void eonc::geometry::projectOutRotTrans(Eigen::VectorXd &step,
                                        const AtomMatrix &positions) {
  for (const auto &e : orthonormalized(shiftsAndTurns(positions))) {
    step -= step.dot(e) * e;
  }
}

void eonc::geometry::rotationRemove(const AtomMatrix r1_passed,
                                    std::shared_ptr<Matter> m2) {
  // Skip for extended systems (slabs/surfaces with frozen atoms).
  // Rigid-body rotation and translation are not well-defined when the
  // system is anchored by frozen atoms.
  if (m2->numberOfFixedAtoms() > 0) {
    return;
  }

  AtomMatrix r2 = m2->getPositions();
  long n = r1_passed.size();

  // Compute displacement as flat 3N vector
  Eigen::VectorXd step(n);
  Eigen::Map<const Eigen::VectorXd> r1_flat(r1_passed.data(), n);
  Eigen::Map<const Eigen::VectorXd> r2_flat(r2.data(), n);
  step = r2_flat - r1_flat;

  // Project out rigid-body translation and rotation
  projectOutRotTrans(step, r1_passed);

  // Reconstruct positions: r1 + projected step
  Eigen::VectorXd result = r1_flat + step;
  AtomMatrix resultMat(r1_passed.rows(), 3);
  Eigen::Map<Eigen::VectorXd>(resultMat.data(), n) = result;

  m2->setPositions(resultMat);
}

void eonc::geometry::rotationRemove(const std::shared_ptr<Matter> m1,
                                    std::shared_ptr<Matter> m2) {
  AtomMatrix r1 = m1->getPositions();
  rotationRemove(r1, m2);
  return;
}

void eonc::geometry::translationRemove(Matter &m1, const AtomMatrix r2_passed) {
  AtomMatrix r1 = m1.getPositions();
  AtomMatrix r2 = r2_passed;

  // net displacement
  Eigen::VectorXd disp(3);
  AtomMatrix r12 = m1.pbc(r2 - r1);

  disp[0] = r12.col(0).sum();
  disp[1] = r12.col(1).sum();
  disp[2] = r12.col(2).sum();
  disp /= r1.rows();

  for (int i = 0; i < r1.rows(); i++) {
    r1(i, 0) += disp[0];
    r1(i, 1) += disp[1];
    r1(i, 2) += disp[2];
  }

  m1.setPositions(r1);
  return;
}

void eonc::geometry::translationRemove(Matter &m1, const Matter &m2) {
  AtomMatrix r2 = m2.getPositions();
  translationRemove(m1, r2);
  return;
}

double eonc::geometry::maxAtomMotion(const AtomMatrix v1) {
  double max = 0.0;
  for (Eigen::Index i = 0; i < v1.rows(); ++i) {
    max = std::max(max, eonc::exact::orderedNorm(v1.row(i)));
  }
  return max;
}

double eonc::geometry::maxAtomMotionV(const VectorXd v1) {
  double max = 0.0;
  long n = v1.rows();
  if (n < 3) {
    // Vector too short for 3D atom grouping; treat as single displacement
    return eonc::exact::norm(v1);
  }
  for (long i = 0; i + 3 <= n; i += 3) {
    double norm = eonc::exact::orderedNorm(v1.segment<3>(i));
    if (max < norm) {
      max = norm;
    }
  }
  // Handle trailing elements (vector size not multiple of 3)
  long rem = n % 3;
  if (rem > 0) {
    double norm = eonc::exact::orderedNorm(v1.tail(rem));
    if (max < norm) {
      max = norm;
    }
  }
  return max;
}

long eonc::geometry::numAtomsMoved(const AtomMatrix v1, double cutoff) {
  long num = 0;
  for (int i = 0; i < v1.rows(); i++) {
    double norm = v1.row(i).norm();
    if (norm >= cutoff) {
      num += 1;
    }
  }
  return num;
}

AtomMatrix eonc::geometry::maxAtomMotionApplied(const AtomMatrix v1,
                                                double maxMotion) {
  AtomMatrix v2(v1);

  double max = maxAtomMotion(v1);
  if (max > maxMotion) {
    v2 *= maxMotion / max;
  }
  return v2;
}

VectorXd eonc::geometry::maxAtomMotionAppliedV(const VectorXd v1,
                                               double maxMotion) {
  VectorXd v2(v1);

  double max = maxAtomMotionV(v1);
  if (max > maxMotion) {
    v2 *= maxMotion / max;
  }
  return v2;
}

AtomMatrix eonc::geometry::maxMotionApplied(const AtomMatrix v1,
                                            double maxMotion) {
  AtomMatrix v2(v1);

  double max = eonc::exact::norm(v1);
  if (max > maxMotion) {
    v2 *= maxMotion / max;
  }
  return v2;
}

VectorXd eonc::geometry::maxMotionAppliedV(const VectorXd v1,
                                           double maxMotion) {
  VectorXd v2(v1);

  double max = eonc::exact::norm(v1);
  if (max > maxMotion) {
    v2 *= maxMotion / max;
  }
  return v2;
}

namespace eonc::geometry {
namespace {

bool pairInside(const Matter &m1, const Matter &m2, const AtomMatrix &r1,
                const AtomMatrix &r2, int left, int right, double tolerance) {
  return std::fabs((m1.pbc(r1.row(left) - r2.row(right))).norm()) < tolerance &&
         m1.getAtomicNr(left) == m2.getAtomicNr(right);
}

// Augmenting path for one left atom. Index-aligned pairs are not reserved.
bool identicalAugment(int left, const std::vector<std::vector<int>> &adj,
                      std::vector<int> &matchRight, std::vector<char> &seen) {
  for (int right : adj[static_cast<size_t>(left)]) {
    if (seen[static_cast<size_t>(right)] != 0) {
      continue;
    }
    seen[static_cast<size_t>(right)] = 1;
    const int taken = matchRight[static_cast<size_t>(right)];
    if (taken < 0 || identicalAugment(taken, adj, matchRight, seen)) {
      matchRight[static_cast<size_t>(right)] = left;
      return true;
    }
  }
  return false;
}

// True when every left atom gets a right atom of its own.
bool pairsUp(const std::vector<std::vector<int>> &adj) {
  std::vector<int> matchRight(adj.size(), -1);
  for (size_t left = 0; left < adj.size(); left++) {
    std::vector<char> seen(adj.size(), 0);
    if (!identicalAugment(static_cast<int>(left), adj, matchRight, seen)) {
      return false;
    }
  }
  return true;
}

struct Neighbor {
  long z;
  double r;
};

// Every other atom of the structure, sorted by element and distance. Equal
// distances stay in the list: rounding splits them in a rotated copy.
std::vector<std::vector<Neighbor>> neighborLists(const Matter &m) {
  const int nAtoms = static_cast<int>(m.numberOfAtoms());
  std::vector<std::vector<Neighbor>> lists(static_cast<size_t>(nAtoms));
  for (int i = 0; i < nAtoms; i++) {
    for (int j = i + 1; j < nAtoms; j++) {
      const double r = m.distance(i, j);
      lists[static_cast<size_t>(i)].push_back({m.getAtomicNr(j), r});
      lists[static_cast<size_t>(j)].push_back({m.getAtomicNr(i), r});
    }
  }
  for (auto &list : lists) {
    std::sort(list.begin(), list.end(),
              [](const Neighbor &a, const Neighbor &b) {
                return a.z != b.z ? a.z < b.z : a.r < b.r;
              });
  }
  return lists;
}

} // namespace

} // namespace eonc::geometry

bool eonc::geometry::identical(const Matter &m1, const Matter &m2,
                               const double distanceDifference) {
  AtomMatrix r1 = m1.getPositions();
  AtomMatrix r2 = m2.getPositions();
  if (r1.rows() != r2.rows()) {
    return false;
  }
  const int nAtoms = static_cast<int>(r1.rows());
  const double tolerance = distanceDifference;

  bool indexAligned = true;
  for (int i = 0; i < nAtoms; i++) {
    if (!pairInside(m1, m2, r1, r2, i, i, tolerance)) {
      indexAligned = false;
      break;
    }
  }
  if (indexAligned) {
    return true;
  }

  std::vector<std::vector<int>> adj(static_cast<size_t>(nAtoms));
  for (int left = 0; left < nAtoms; left++) {
    for (int right = 0; right < nAtoms; right++) {
      if (pairInside(m1, m2, r1, r2, left, right, tolerance)) {
        adj[static_cast<size_t>(left)].push_back(right);
      }
    }
  }

  return pairsUp(adj);
}

bool eonc::geometry::sortedR(const Matter &m1, const Matter &m2,
                             const double distanceDifference) {
  if (m1.numberOfAtoms() != m2.numberOfAtoms()) {
    return false;
  }
  const auto lists1 = neighborLists(m1);
  const auto lists2 = neighborLists(m2);
  const auto close = [distanceDifference](const Neighbor &a,
                                          const Neighbor &b) {
    return a.z == b.z && std::fabs(a.r - b.r) < distanceDifference;
  };

  std::vector<std::vector<int>> adj(lists1.size());
  for (size_t left = 0; left < lists1.size(); left++) {
    for (size_t right = 0; right < lists2.size(); right++) {
      if (m1.getAtomicNr(static_cast<long>(left)) ==
              m2.getAtomicNr(static_cast<long>(right)) &&
          std::equal(lists1[left].begin(), lists1[left].end(),
                     lists2[right].begin(), close)) {
        adj[left].push_back(static_cast<int>(right));
      }
    }
  }
  return pairsUp(adj);
}

void eonc::geometry::pushApart(std::shared_ptr<Matter> m1, double minDistance) {
  if (minDistance <= 0)
    return;

  AtomMatrix r1 = m1->getPositions();
  AtomMatrix Force(r1.rows(), 3);
  double f = 0.025;
  double cut = minDistance;
  double pushAparts = 500;
  Force.setZero();
  for (int count = 0; count < pushAparts; count++) {
    int moved = 0;
    for (int i = 0; i < r1.rows(); i++) {
      for (int j = i + 1; j < r1.rows(); j++) {
        // distance() is the minimum-image length. The step has to use that
        // same vector: the raw Cartesian separation is the long box diagonal
        // when the close pair straddles a periodic face.
        AtomMatrix delta(1, 3);
        delta.row(0) = r1.row(i) - r1.row(j);
        delta = m1->pbc(delta);
        const double d = eonc::exact::orderedNorm(delta);
        if (!(d < cut)) {
          continue;
        }
        moved++;
        // A zero minimum-image vector has no direction. Take the finite
        // step a unit separation would, along +x, instead of dividing.
        if (!(d > eonc::safemath::eps)) {
          Force(i, 0) += f;
          Force(j, 0) -= f;
          continue;
        }
        for (int axis = 0; axis <= 2; axis++) {
          const double component = f * delta(0, axis) / d;
          Force(i, axis) += component;
          Force(j, axis) -= component;
        }
      }
    }
    if (moved == 0)
      break;
    r1 += Force;
    Force.setZero();
    m1->setPositions(r1);
    // setPositions wraps when periodic boundaries are on. The next pass
    // has to see those wrapped coordinates, not the pre-wrap copy.
    r1 = m1->getPositions();
  }
}
