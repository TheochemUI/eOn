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

#include "eon/Optimizer.h"
#include "eon/XtsciEindir.h"

#include <string>

struct rgmin_solver_t;

namespace eonc {

/// rgmin backend (opt_method = xtsci, or opt_backend = rgmin). Newton /
/// RFO live in Rust; this class is the ObjectiveFunction + pair-Hessian
/// waist.
class XtsciOptimizer final : public Optimizer {
public:
  /// a_method is an [Xtsci] method token; empty reads [Xtsci] method.
  XtsciOptimizer(std::shared_ptr<ObjectiveFunction> a_objf,
                 const Parameters &a_params, std::string a_method = {})
      : Optimizer(a_objf, OptType::XTSCI,
                  OptimizerConfig::fromParams(a_params)),
        m_method(a_method.empty() ? m_optConfig.opts.xtsci.method
                                  : std::move(a_method)) {}
  ~XtsciOptimizer() override;

  XtsciOptimizer(const XtsciOptimizer &) = delete;
  XtsciOptimizer &operator=(const XtsciOptimizer &) = delete;

  int step(double a_maxMove) override;
  int run(size_t a_maxIterations, double a_maxMove) override;

  const std::string &method() const { return m_method; }

private:
  std::string m_method;
  // Opaque rgmin session. L-BFGS pairs / NLCG directions live here.
  rgmin_solver_t *m_solver{nullptr};
  // Borrowed eindir objective. Null unless eindir-core is linked.
  xtsci_eindir::State *m_eindir{nullptr};
  // Last x passed to setPositions. Persists across step() so eval
  // at the accepted point does not dirty Matter.
  Eigen::VectorXd m_cached_x;
  // Solver state. write_report updates this in place. Do not refresh
  // from Matter::getPositions: PBC wrap would break last-x reuse.
  Eigen::VectorXd m_x;
  // A session in mass-weighted coordinates steps q = s x in place of x. The
  // factors s = sqrt(m / m_min) are at least one, so a limit on the move of
  // an atom in q also limits its Cartesian move. Both empty otherwise.
  Eigen::VectorXd m_scale;
  Eigen::VectorXd m_q;
  // Geometry of the last rgmin_exp pair list, and its r_nn.
  Eigen::VectorXd m_preconAt;
  double m_preconRnn{0.0};

  bool usesWolfeLbfgs() const;
  void ensureSolver(double a_maxMove);
  void refreshExpPrecon();
};

} // namespace eonc

using eonc::XtsciOptimizer;
