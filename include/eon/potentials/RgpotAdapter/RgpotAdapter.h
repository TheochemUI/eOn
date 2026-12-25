/*
** This file is part of eOn.
**
** SPDX-License-Identifier: BSD-3-Clause
**
** Adapter over rgpot potential kernels. Migrated pair potentials live in
** librgpot (github.com/OmniPotentRPC/rgpot); eOn's config surface,
** PotRegistry, and driver request counters stay on this side.
*/
#pragma once

#include <cmath>
#include <functional>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include "eon/Matter.h"
#include "eon/Parameters.h"
#include "eon/Potential.h"
#include "eon/potentials/PluginLoader.h"
#include "eon/potentials/RgpotAdapter/HessianRange.h"
#include "eon/potentials/RgpotAdapter/ProcessMutex.h"

#include "eon/potentials/RgpotAdapter/ResultCache.h"

#include "rgpot/ForceStructs.hpp"
#include "rgpot/HessianVector.hpp"
#include "rgpot/pot_caps.hpp"

namespace rgpot {
class GPRPot; // Not in every rgpot this header compiles against.
} // namespace rgpot

namespace eonc {

/// Whether the images of a band share one kernel that serves one thread at
/// a time. A PerInstance kernel otherwise gets an instance per image: each
/// image keeps its own neighbour table, and the images run on threads.
/// Neither helps a kernel that keeps nothing of the last geometry, takes a
/// band in one call, and is expensive to construct.
template <class RPot> struct ImagesShareKernel : std::false_type {};

/// The model is the same at every geometry, and an instance costs a
/// hyperparameter fit.
template <> struct ImagesShareKernel<rgpot::GPRPot> : std::true_type {};

/// A kernel that implements rgpot's analytic Hessian-vector product.
template <class RPot>
concept HasHessianVectorImpl =
    requires(const RPot &pot, const rgpot::ForceInput &in, const double *v,
             double *hv) { pot.hessianVectorImpl(in, v, hv); };

/// Whether @a pot offers that product. rgpot 3.7.0 has no capability bit
/// for it, so there the member alone decides; a later rgpot can have the
/// member and still report that this instance does not offer the product.
template <class RPot>
[[nodiscard]] bool offersAnalyticHessianVector(const RPot &pot) noexcept {
  if constexpr (!HasHessianVectorImpl<RPot>) {
    return false;
  } else if constexpr (requires { pot.caps().analyticHvp; }) {
    return pot.caps().analyticHvp;
  } else {
    return true;
  }
}

/// Recreate an independent kernel with its original construction parameters.
class RgpotImageProvider {
public:
  virtual ~RgpotImageProvider() = default;
  virtual std::shared_ptr<Potential> makeImage(const Parameters &params) const = 0;
};

} // namespace eonc

/// Wraps one rgpot kernel as an eOn Potential.
///
/// Scalar and batched requests use rgpot's public batch interface so its
/// result cache and kernel accounting apply to both paths.
template <class RPot>
class RgpotAdapter final : public eonc::Potential, public eonc::ForceStressProvider, public eonc::RgpotImageProvider
#ifdef RGPOT_HAS_CACHE
    ,
                           public eonc::RgpotCacheProvider
#endif
{
public:
  /// Kernels construct in place from their config: several hold mutexes
  /// or other immovable state, so the adapter never copies or moves them.
  /// Production: process-default PluginLoader.
  template <class Cfg>
    requires(!std::is_base_of_v<eonc::IPluginLoader, std::remove_cvref_t<Cfg>>)
  RgpotAdapter(eonc::PotType ptype, const eonc::Parameters &params,
               const Cfg &cfg)
      : RgpotAdapter(ptype, params, cfg, eonc::PluginLoader::instance()) {}
  /// Test seam: injected loader, no process-default search-path mutation.
  template <class Cfg>
    requires(!std::is_base_of_v<eonc::IPluginLoader, std::remove_cvref_t<Cfg>>)
  RgpotAdapter(eonc::PotType ptype, const eonc::Parameters &params,
               const Cfg &cfg, eonc::IPluginLoader &loader)
      : eonc::Potential(ptype, params), pot_(cfg), loader_(loader) {
    if constexpr (std::is_copy_constructible_v<Cfg>) {
      imageFactory_ = [cfg](eonc::PotType type, const eonc::Parameters &p,
                            eonc::IPluginLoader &source) {
        return std::make_shared<RgpotAdapter>(type, p, cfg, source);
      };
    }
    finishConstruct(params);
  }

  /// Kernels with no configuration surface default-construct in place.
  RgpotAdapter(eonc::PotType ptype, const eonc::Parameters &params)
      : eonc::Potential(ptype, params), pot_(),
        loader_(eonc::PluginLoader::instance()) {
    finishConstruct(params);
  }
  /// Test seam: injected loader, no process-default search-path mutation.
  RgpotAdapter(eonc::PotType ptype, const eonc::Parameters &params,
               eonc::IPluginLoader &loader)
      : eonc::Potential(ptype, params), pot_(), loader_(loader) {
    finishConstruct(params);
  }

  /// Take a pre-built kernel (ExprPot and other move-only constructors).
  RgpotAdapter(eonc::PotType ptype, const eonc::Parameters &params,
               RPot &&kernel)
      : RgpotAdapter(ptype, params, std::move(kernel),
                     eonc::PluginLoader::instance()) {}
  /// Test seam: injected loader, no process-default search-path mutation.
  RgpotAdapter(eonc::PotType ptype, const eonc::Parameters &params,
               RPot &&kernel, eonc::IPluginLoader &loader)
      : eonc::Potential(ptype, params), pot_(std::move(kernel)),
        loader_(loader) {
    finishConstruct(params);
  }

  std::shared_ptr<eonc::Potential>
  makeImage(const eonc::Parameters &params) const override {
    if (imageFactory_) {
      return imageFactory_(getType(), params, loader_);
    }
    return nullptr;
  }

#ifdef RGPOT_HAS_CACHE
  void setResultCache(rgpot::cache::PotentialCache *cache) override {
    if constexpr (requires { pot_.set_cache(cache); }) {
      pot_.set_cache(cache);
    } else {
      pot_.setCache(cache);
    }
  }
#endif

  void force(long N, const double *R, const int *atomicNrs, double *F,
             double *U, double *variance, const double *box) override {
    forceWithStress(N, R, atomicNrs, F, U, variance, box, nullptr);
  }

  bool forceWithStress(long N, const double *R, const int *atomicNrs, double *F,
                       double *U, double *variance, const double *box,
                       Matrix3d *stress) override {
    rgpot::ForceInput in{static_cast<size_t>(N), R, atomicNrs, box};
    in.compute_stress = pot_.caps().stress;
    rgpot::ForceOut out{F, 0.0, 0.0};
    evaluateBatch(rgpot::ForceBatch{.nSystems = 1, .in = &in, .out = &out});
    *U = out.energy;
    if (variance != nullptr) {
      *variance = out.variance;
    }
    const std::lock_guard lock(stressMutex_);
    storeStress(out);
    if (haveStress_ && stress) {
      *stress = stress_;
    }
    return haveStress_;
  }

  [[nodiscard]] bool computesStress() const noexcept override {
    const std::lock_guard lock(stressMutex_);
    return haveStress_;
  }

  /// Cauchy stress from the last force() that reported one.
  /// sigma = (1/V) dE/dε, eV/Angstrom^3.
  [[nodiscard]] Matrix3d cauchyStress() const override {
    const std::lock_guard lock(stressMutex_);
    if (!haveStress_) {
      throw std::logic_error("rgpot kernel did not return a stress tensor");
    }
    return stress_;
  }

  /// Reports whether the kernel serves a batch natively. rgpot answers
  /// every batch call, falling back to a per-system loop, so this asks
  /// the narrower question the eOn callers care about: is one batched
  /// call cheaper than N single ones? Only a native kernel makes it so.
  [[nodiscard]] bool supportsBatchEvaluation() const noexcept override {
    return pot_.caps().batched;
  }

  /// Hands eOn's batch straight to the kernel. eOn batches images of one
  /// system, so every system shares an atom count; rgpot allows them to
  /// differ, and filling nAtoms per system costs nothing and keeps the
  /// two contracts independent.
  void forceBatch(long nSystems, long nAtoms, const double *const *positions,
                  const int *const *atomicNrs, double *const *forces,
                  double *energies, double *variances,
                  const double *const *boxes) override {
    const auto n = static_cast<size_t>(nSystems);
    std::vector<rgpot::ForceInput> in;
    std::vector<rgpot::ForceOut> out;
    in.reserve(n);
    out.reserve(n);
    const bool stress = pot_.caps().stress;
    for (size_t i = 0; i < n; ++i) {
      in.push_back(rgpot::ForceInput{static_cast<size_t>(nAtoms), positions[i],
                                     atomicNrs[i], boxes[i]});
      in.back().compute_stress = stress;
      out.push_back(rgpot::ForceOut{forces[i], 0.0, 0.0});
    }

    evaluateBatch(
        rgpot::ForceBatch{.nSystems = n, .in = in.data(), .out = out.data()});

    const std::lock_guard lock(stressMutex_);
    haveStress_ = false;
    for (size_t i = 0; i < n; ++i) {
      energies[i] = out[i].energy;
      if (variances != nullptr) {
        variances[i] = out[i].variance;
      }
      if (out[i].has_stress) {
        storeStress(out[i]);
      }
      recordForceCall();
    }
  }

  [[nodiscard]] bool isThreadSafe() const noexcept override {
    return pot_.caps().reentrancy == rgpot::Reentrancy::SharedInstance;
  }

  /// Kernels that do not implement periodic boundaries must not have their
  /// coordinates wrapped. A free cluster with an atom on the cell face is
  /// torn by that wrap on the first optimizer step.
  [[nodiscard]] bool requiresIsolatedMoleculeLayout() const noexcept override {
    return !pot_.caps().periodic;
  }

  [[nodiscard]] bool needsPerImageInstance() const noexcept override {
    const auto caps = pot_.caps();
    return caps.perImageInstances ||
           (caps.reentrancy == rgpot::Reentrancy::PerInstance &&
            !eonc::ImagesShareKernel<RPot>::value);
  }

  [[nodiscard]] bool isSharedInstanceThreadSafe() const noexcept override {
    if (pot_.caps().reentrancy != rgpot::Reentrancy::SharedInstance) {
      return false;
    }
    return eonc::Potential::isSharedInstanceThreadSafe();
  }

  /// Only a kernel with rgpot's analytic product qualifies; rgpot's
  /// finite-difference schemes are never used here.
  [[nodiscard]] bool
  supportsMassWeightedHessianVectorProduct() const noexcept override {
    return eonc::offersAnalyticHessianVector(pot_);
  }

  /// H v in q = sqrt(m) x over the free atoms: the Cartesian direction is
  /// v / sqrt(m) with the fixed atoms held, and the product is divided by
  /// sqrt(m) again. The box is the one force() sees, Matter::potentialCell.
  VectorXd massWeightedHessianVectorProduct(const eonc::Matter &matter,
                                            const VectorXd &direction,
                                            const VectorXi &freeAtoms) override {
    if constexpr (eonc::HasHessianVectorImpl<RPot>) {
      if (!eonc::offersAnalyticHessianVector(pot_)) {
        return eonc::Potential::massWeightedHessianVectorProduct(
            matter, direction, freeAtoms);
      }
      if (direction.size() != 3 * freeAtoms.size()) {
        throw std::invalid_argument(
            "rgpot Hessian-vector product: direction does not match the free "
            "atoms");
      }
      const long atoms = matter.numberOfAtoms();
      std::vector<double> cartesian(static_cast<size_t>(3 * atoms), 0.0);
      std::vector<double> product(cartesian.size());
      std::vector<double> inverseSqrtMass(static_cast<size_t>(freeAtoms.size()));
      for (long k = 0; k < freeAtoms.size(); ++k) {
        const long atom = freeAtoms(k);
        inverseSqrtMass[static_cast<size_t>(k)] =
            1.0 / std::sqrt(matter.getMass(atom));
        for (long axis = 0; axis < 3; ++axis) {
          cartesian[static_cast<size_t>(3 * atom + axis)] =
              direction(3 * k + axis) * inverseSqrtMass[static_cast<size_t>(k)];
        }
      }
      const VectorXi numbers = matter.getAtomicNrs();
      const Matrix3d cell = matter.potentialCell(*this);
      const rgpot::ForceInput in{static_cast<size_t>(atoms),
                                 matter.getPositions().data(), numbers.data(),
                                 cell.data()};
      rgpot::HessianVectorCache products;
      products.apply(pot_, in, cartesian.data(), product.data(), 0.0,
                     rgpot::HvpScheme::Analytic);
      VectorXd out(direction.size());
      for (long k = 0; k < freeAtoms.size(); ++k) {
        const long atom = freeAtoms(k);
        for (long axis = 0; axis < 3; ++axis) {
          out(3 * k + axis) = product[static_cast<size_t>(3 * atom + axis)] *
                              inverseSqrtMass[static_cast<size_t>(k)];
        }
      }
      return out;
    } else {
      return eonc::Potential::massWeightedHessianVectorProduct(
          matter, direction, freeAtoms);
    }
  }

  [[nodiscard]] const RPot &kernel() const noexcept { return pot_; }

  /// The pair cutoff of a periodic pair kernel (Lennard-Jones and Morse).
  /// The solid-state band asks for perpendicular widths above twice this
  /// distance. A nonperiodic pair kernel such as ZBL, and the many-body and
  /// message-passing kernels, report 0.
  [[nodiscard]] double minimumImageCutoff() const noexcept override {
    if constexpr (eonc::HessianRangeOf<RPot>::locality ==
                  eonc::HessianLocality::Pair) {
      return pot_.caps().periodic ? hessianRange() : 0.0;
    } else {
      return 0.0;
    }
  }

  /// Hessian block range from HessianRangeOf<RPot>, not from whether
  /// the kernel happens to have a cutoff field. 0 leaves coloring off.
  [[nodiscard]] double hessianRange() const noexcept override {
    return eonc::acceptedHessianRange(eonc::HessianRangeOf<RPot>::range(pot_));
  }

private:
  void evaluateBatch(const rgpot::ForceBatch &batch) {
    switch (pot_.caps().reentrancy) {
    case rgpot::Reentrancy::SharedInstance:
      return pot_.forceBatch(batch);
    case rgpot::Reentrancy::PerInstance: {
      const std::lock_guard lock(kernelMutex_);
      return pot_.forceBatch(batch);
    }
    case rgpot::Reentrancy::ProcessSerial: {
      const std::lock_guard lock(eonc::rgpotProcessMutex());
      return pot_.forceBatch(batch);
    }
    }
    throw std::logic_error("unknown rgpot reentrancy");
  }

  void finishConstruct(const eonc::Parameters &params) {
    loader_.add_config_paths(params.potential_options().potentialsPath);
    validateCaps();
  }

  void validateCaps() const {
    const auto caps = pot_.caps();
    using R = rgpot::Reentrancy;
    if (caps.reentrancy != R::SharedInstance &&
        caps.reentrancy != R::PerInstance &&
        caps.reentrancy != R::ProcessSerial) {
      throw std::runtime_error("rgpot kernel advertised an unknown reentrancy");
    }
  }

  void storeStress(const rgpot::ForceOut &out) {
    haveStress_ = out.has_stress != 0;
    if (!haveStress_) {
      return;
    }
    for (int row = 0; row < 3; ++row) {
      for (int col = 0; col < 3; ++col) {
        stress_(row, col) = out.stress[row * 3 + col];
      }
    }
  }

  std::function<std::shared_ptr<eonc::Potential>(
      eonc::PotType, const eonc::Parameters &, eonc::IPluginLoader &)>
      imageFactory_;
  RPot pot_;
  eonc::IPluginLoader &loader_;
  std::mutex kernelMutex_;
  mutable std::mutex stressMutex_;
  Matrix3d stress_{Matrix3d::Zero()};
  bool haveStress_{false};
};

/// Factory arm helper for kernels whose parameters are fixed tabulated
/// data with no eOn-side configuration surface.
template <class RPot>
std::unique_ptr<eonc::Potential>
makeRgpotDefault(eonc::PotType ptype, const eonc::Parameters &params) {
  return std::make_unique<RgpotAdapter<RPot>>(ptype, params);
}

/// Factory arm helper: construct the kernel from its config and wrap it.
template <class RPot, class Cfg>
std::unique_ptr<eonc::Potential>
makeRgpot(eonc::PotType ptype, const eonc::Parameters &params, const Cfg &cfg) {
  return std::make_unique<RgpotAdapter<RPot>>(ptype, params, cfg);
}
