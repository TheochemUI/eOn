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
#include "eon/SolidStateNEB.h"

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <stdexcept>

namespace eonc::neb {
namespace {

void zeroUpper(Matrix3d &cell) {
  cell(0, 1) = 0.0;
  cell(0, 2) = 0.0;
  cell(1, 2) = 0.0;
}

double wrapFrac(double value) {
  double wrapped = value - std::floor(value);
  if (wrapped >= 0.5) {
    wrapped -= 1.0;
  }
  return wrapped;
}

AtomMatrix fractionalCoordinates(const Matter &image) {
  return image.getPositions() * image.getCell().inverse();
}

} // namespace

double solidStateJacobian(double meanVolume, int nAtoms, double weight) {
  if (!(meanVolume > 0.0) || nAtoms < 1 || !(weight > 0.0)) {
    throw std::invalid_argument(
        "solid-state Jacobian needs a positive volume, atom count, and weight");
  }
  const double n = static_cast<double>(nAtoms);
  return std::cbrt(meanVolume / n) * std::sqrt(n) * weight;
}

bool orientCellLowerTriangular(Matrix3d &cell, AtomMatrix &positions) {
  // Already in form. The rotation below would make a negative edge positive
  // and turn the structure with it.
  if (cell(0, 1) == 0.0 && cell(0, 2) == 0.0 && cell(1, 2) == 0.0 &&
      std::abs(cell.determinant()) > 1e-18) {
    return true;
  }
  const Vector3d a = cell.row(0);
  const Vector3d b = cell.row(1);
  const double na = a.norm();
  if (!(na > 1e-12)) {
    return false;
  }
  const Vector3d e1 = a / na;
  const Vector3d bPerp = b - b.dot(e1) * e1;
  const double nb = bPerp.norm();
  if (!(nb > 1e-12)) {
    return false;
  }
  const Vector3d e2 = bPerp / nb;
  const Vector3d e3 = e1.cross(e2);
  Matrix3d rotation;
  rotation.col(0) = e1;
  rotation.col(1) = e2;
  rotation.col(2) = e3;
  Matrix3d oriented = cell * rotation;
  zeroUpper(oriented);
  if (positions.rows() > 0) {
    positions = positions * rotation;
  }
  if (!(std::abs(oriented.determinant()) > 1e-18)) {
    return false;
  }
  cell = oriented;
  return true;
}

void orientSolidStateMatter(Matter &image) {
  Matrix3d cell = image.getCell();
  AtomMatrix positions = image.getPositions();
  if (!orientCellLowerTriangular(cell, positions)) {
    throw std::invalid_argument(
        "solid_state NEB could not put the cell in lower-triangular form");
  }
  image.setCell(cell);
  if (positions.rows() > 0) {
    image.setPositions(positions);
  }
}

Matter interpolateSolidStateImage(const Matter &from, const Matter &to,
                                  double fraction) {
  const AtomMatrix start = fractionalCoordinates(from);
  AtomMatrix shift = fractionalCoordinates(to) - start;
  for (int atom = 0; atom < shift.rows(); ++atom) {
    for (int axis = 0; axis < 3; ++axis) {
      shift(atom, axis) = wrapFrac(shift(atom, axis));
    }
  }
  Matrix3d cell = (1.0 - fraction) * from.getCell() + fraction * to.getCell();
  zeroUpper(cell);
  Matter image(from);
  image.setCell(cell);
  image.setPositions((start + fraction * shift) * cell);
  return image;
}

void interpolateSolidStateLinear(std::vector<Matter> &images) {
  const auto n = static_cast<long>(images.size());
  if (n < 3) {
    throw std::invalid_argument(
        "solid_state interpolation needs two endpoints and one image");
  }
  const double denom = static_cast<double>(n - 1);
  for (long i = 1; i < n - 1; ++i) {
    images[static_cast<size_t>(i)] = interpolateSolidStateImage(
        images.front(), images.back(), static_cast<double>(i) / denom);
  }
}

double minimumPerpendicularWidth(const Matrix3d &cell) {
  const double volume = std::abs(cell.determinant());
  // A zero or singular cell makes volume / |b x c| a 0/0 NaN. std::min
  // then keeps the other argument, so the width would come back infinite
  // and a direct check would accept the cell.
  if (!(volume > 0.0)) {
    return 0.0;
  }
  double width = std::numeric_limits<double>::infinity();
  for (int axis = 0; axis < 3; ++axis) {
    const Vector3d b = cell.row((axis + 1) % 3);
    const Vector3d c = cell.row((axis + 2) % 3);
    const double span = b.cross(c).norm();
    if (!(span > 0.0)) {
      return 0.0;
    }
    const double face = volume / span;
    if (!std::isfinite(face)) {
      return 0.0;
    }
    width = std::min(width, face);
  }
  return width;
}

void requireMinimumImageCell(const Matrix3d &cell, double cutoff,
                             const std::string &label) {
  if (!(cutoff > 0.0)) {
    return;
  }
  const double width = minimumPerpendicularWidth(cell);
  // The pair list keeps a pair at r^2 <= cutoff^2, so a half-cell
  // separation equal to the cutoff is still a tie. Equality is refused.
  if (!(2.0 * cutoff < width)) {
    throw std::invalid_argument(std::format(
        "solid_state NEB: the potential sums one minimum image out to a "
        "cutoff of {:.4f} Angstrom, but the {} has a perpendicular cell "
        "width of {:.4f} Angstrom. The cell must be wider than twice the "
        "cutoff. Lower [Potential] pair_cutoff or use a larger cell.",
        cutoff, label, width));
  }
}

JointBlock jointDisplacement(const Matter &from, const Matter &to,
                             double jacobian) {
  if (!(jacobian > 0.0)) {
    throw std::invalid_argument(
        "solid-state displacement needs a positive Jacobian");
  }
  const Matrix3d hFrom = from.getCell();
  const Matrix3d hTo = to.getCell();
  AtomMatrix frac = fractionalCoordinates(to) - fractionalCoordinates(from);
  for (int atom = 0; atom < frac.rows(); ++atom) {
    for (int axis = 0; axis < 3; ++axis) {
      frac(atom, axis) = wrapFrac(frac(atom, axis));
    }
  }
  const Matrix3d average = 0.5 * (hFrom + hTo);
  JointBlock out;
  out.atomic = frac * average;
  const Matrix3d dh = jacobian * (hTo - hFrom);
  out.cell = 0.5 * (hFrom.inverse() * dh + hTo.inverse() * dh);
  zeroUpper(out.cell);
  return out;
}

double jointNorm(const JointBlock &block) {
  return std::hypot(block.atomic.norm(), block.cell.norm());
}

Matrix3d cellNebForce(const Matrix3d &cauchy, double volume, double jacobian,
                      const Matrix3d &externalStress) {
  if (!(volume > 0.0) || !(jacobian > 0.0)) {
    throw std::invalid_argument(
        "solid-state cell force needs a positive volume and Jacobian");
  }
  Matrix3d force = -(volume / jacobian) * (cauchy + externalStress);
  zeroUpper(force);
  return force;
}

Matrix3d finiteDifferenceCauchyStress(const Matter &image, double strainStep) {
  const Matter *const one[] = {&image};
  return finiteDifferenceCauchyStresses(one, strainStep).front();
}

std::vector<Matrix3d>
finiteDifferenceCauchyStresses(std::span<const Matter *const> images,
                               double strainStep) {
  if (!(strainStep > 0.0)) {
    throw std::invalid_argument(
        "stress finite difference needs a positive step");
  }
  const int rows[6] = {0, 1, 1, 2, 2, 2};
  const int cols[6] = {0, 0, 1, 0, 1, 2};
  // Per image: raised then lowered copy for each of the six components.
  std::vector<Matter> strained;
  strained.reserve(12 * images.size());
  std::vector<double> volumes;
  volumes.reserve(images.size());
  for (const Matter *image : images) {
    const Matrix3d cell = image->getCell();
    const AtomMatrix positions = image->getPositions();
    const double volume = std::abs(cell.determinant());
    if (!(volume > 0.0)) {
      throw std::invalid_argument(
          "stress finite difference needs a nonzero cell");
    }
    volumes.push_back(volume);
    for (int comp = 0; comp < 6; ++comp) {
      Matrix3d strain = Matrix3d::Zero();
      strain(rows[comp], cols[comp]) = strainStep;
      for (const Matrix3d &deformation :
           {Matrix3d(Matrix3d::Identity() + strain),
            Matrix3d(Matrix3d::Identity() - strain)}) {
        Matter &copy = strained.emplace_back(*image);
        copy.setCell(cell * deformation);
        copy.setPositions(positions * deformation);
      }
    }
  }
  std::vector<Matter *> batch;
  batch.reserve(strained.size());
  for (Matter &m : strained) {
    batch.push_back(&m);
  }
  if (!batch.empty()) {
    eonc::evaluateTogether(*batch.front()->getPotential(), batch);
  }
  std::vector<Matrix3d> sigma(images.size(), Matrix3d::Zero());
  for (size_t k = 0; k < images.size(); ++k) {
    for (int comp = 0; comp < 6; ++comp) {
      const Matter &raised = strained[12 * k + 2 * comp];
      const Matter &lowered = strained[12 * k + 2 * comp + 1];
      const double derivative =
          (raised.getPotentialEnergy() - lowered.getPotentialEnergy()) /
          (2.0 * strainStep);
      sigma[k](rows[comp], cols[comp]) = derivative / volumes[k];
    }
  }
  return sigma;
}

double solidStateEnthalpy(const Matter &image, const Matter &reference,
                          double pressure) {
  const double energy = image.getPotentialEnergy();
  if (pressure == 0.0) {
    return energy;
  }
  const Matrix3d h0 = reference.getCell();
  const Matrix3d strain = h0.inverse() * (image.getCell() - h0);
  const double volume = std::abs(h0.determinant());
  return energy + pressure * strain.trace() * volume;
}

CartesianStep solidStateCartesianStep(const Matter &image,
                                      const AtomMatrix &atomicForce,
                                      const Matrix3d &cellForce,
                                      double jacobian) {
  if (!(jacobian > 0.0)) {
    throw std::invalid_argument("solid-state step needs a positive Jacobian");
  }
  if (atomicForce.rows() != image.numberOfAtoms()) {
    throw std::invalid_argument("solid-state step force row count mismatch");
  }
  const Matrix3d cell = image.getCell();
  Matrix3d strain = cellForce / jacobian;
  zeroUpper(strain);
  CartesianStep step;
  step.cell = cell * strain;
  zeroUpper(step.cell);
  step.positions = atomicForce + image.getPositions() * strain;
  for (long atom = 0; atom < image.numberOfAtoms(); ++atom) {
    if (image.getFixed(atom)) {
      step.positions.row(atom).setZero();
    }
  }
  return step;
}

} // namespace eonc::neb
