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

#include "Matter.h"
#include "RigidMotions.h"

#include <optional>

namespace eonc {

class ObjectiveFunction {
protected:
  const Parameters &params;

public:
  ObjectiveFunction(const Parameters &paramsPassed) : params{paramsPassed} {}
  virtual ~ObjectiveFunction() {}
  virtual double getEnergy() = 0;
  virtual VectorXd getGradient(bool fdstep = false) = 0;
  virtual void setPositions(const VectorXd &x) = 0;
  virtual VectorXd getPositions() = 0;
  virtual int degreesOfFreedom() = 0;
  virtual bool isConverged() = 0;
  virtual double getConvergence() = 0;
  virtual VectorXd difference(const VectorXd &a, const VectorXd &b) = 0;
  // Allow the initial finite-difference curvature estimate used by L-BFGS.
  virtual bool supportsFiniteDifferenceCurvature() const { return true; }
  // True when getGradient() is the gradient of getEnergy(). Only then can
  // an energy test accept or shape a step (lbfgs_accept, the Zhang-Xu
  // secant); an objective that climbs its energy rejects every good step.
  virtual bool gradientMatchesEnergy() const { return true; }
  // True when the current geometry is already past the climbing energy
  // limit. FIRE asks before the post-step getGradient(), which would
  // rotate the mode at a point the search is about to pull back.
  // The default is a minimization: the gradient descends the energy
  // and there is no such limit. A true answer has already evaluated
  // the centre, and a batching mode solver's first displaced image
  // with it, so a following getGradient() still uses that image.
  virtual bool pastClimbCeiling() { return false; }
  // The band reuses the previous displacement as a secant. A minimizer
  // and a dimer translation keep a finite-difference probe each step.
  virtual bool reuseDisplacementCurvature() const { return false; }
  // A curvature the objective already knows (eV / A^2, magnitude), so
  // L-BFGS can seed H0 from it instead of spending a force call on the
  // finite-difference probe. Empty when nothing is known.
  virtual std::optional<double> knownCurvature() const { return std::nullopt; }
  // Packwood/Kermode pair preconditioner: MIC of one Cartesian pair.
  // Default leaves dr unchanged (no cell).
  virtual void minimumImage(Eigen::Ref<Eigen::Vector3d> /*dr*/) const {}
  // The atoms that getPositions() leaves out because they are frozen. A pair
  // Hessian counts their pull on the free atoms. Empty when none is left out.
  virtual VectorXd getFixedPositions() const { return VectorXd(); }
  // One per coordinate of getPositions(), zero for a frozen axis. Empty when
  // no coordinate is frozen.
  virtual VectorXd getFreeMask() const { return VectorXd(); }
  // Per-atom masses of the free atoms (length N, not 3N). Empty if unknown.
  virtual VectorXd getMasses() const { return VectorXd(); }
  // The shifts and turns of all atoms that leave the energy unchanged, for
  // lbfgs_project_rigid. None by default.
  virtual RigidMotions rigidMotions() { return {}; }
  // The force of the potential. The force of a saddle search is not it.
  virtual VectorXd potentialForce() { return -getGradient(); }
  // True when the geometry uses periodic boundaries (Sella proj_rot off).
  virtual bool getPeriodic() const { return false; }
};

} // namespace eonc
