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
#include "EonLogger.h"

#include "Eigen.h"
#include "PotRegistry.h"
#include <atomic>
#include <memory>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace eonc {

class Matter;
class Parameters;
class Runtime;

/// RAII: Potential default construction records on this registry instead of
/// PotRegistry::get(). Job/makePotential(Runtime&) uses this so the
/// production path does not touch the process singleton.
class PotentialConstructionScope {
public:
  explicit PotentialConstructionScope(IPotRegistry &registry);
  ~PotentialConstructionScope();
  PotentialConstructionScope(const PotentialConstructionScope &) = delete;
  PotentialConstructionScope &
  operator=(const PotentialConstructionScope &) = delete;

private:
  IPotRegistry *prev_;
};

/// A potential that can return the stress of the same force evaluation.
class ForceStressProvider {
public:
  virtual ~ForceStressProvider() = default;
  virtual bool forceWithStress(long nAtoms, const double *positions,
                               const int *atomicNrs, double *forces,
                               double *energy, double *variance,
                               const double *box, Matrix3d *stress) = 0;
};

class Potential {
protected:
  PotType ptype;

private:
  IPotRegistry &registry_;
  std::shared_ptr<RegistryLifetime> lifetime_;
  uint64_t m_registry_id;
  IPotRegistry::TimePoint m_created_at;
  bool force_serial_{false};

public:
  std::atomic<size_t> forceCallCounter;

  /// Charge one evaluated geometry to this potential and its owning registry.
  void recordForceCall() noexcept;

  /// The registry this potential charges its force calls to.
  [[nodiscard]] IPotRegistry &registry() const noexcept { return registry_; }

  /// Production default: construction-scope registry, else PotRegistry::get().
  explicit Potential(PotType a_ptype);

  /// Test seam: injected registry, no process-default get() counters.
  Potential(PotType a_ptype, IPotRegistry &registry)
      : ptype{a_ptype}, registry_{registry}, lifetime_{registry.lifetime()},
        m_registry_id{registry.on_created(a_ptype)},
        m_created_at{IPotRegistry::Clock::now()}, forceCallCounter{0} {}

  // Out-of-line in eoncbase (PotentialParams.cpp) so shared plugins
  // that link only eoncbase get the symbols. This header only
  // forward-declares Parameters (header-surface contract).
  Potential(PotType a_ptype, const Parameters &p);
  explicit Potential(const Parameters &a_params);

  virtual ~Potential() {
    // The registry reference dangles once its owner is gone. The lifetime
    // flag is a separate allocation and stays readable.
    if (lifetime_ && lifetime_->alive.load(std::memory_order_acquire)) {
      registry_.on_destroyed(m_registry_id, ptype, forceCallCounter,
                             m_created_at);
    }
  }

  // Does not take into account the fixed / free atoms
  // Variance here is null when not needed and that's OK
  void virtual force(long nAtoms, const double *positions, const int *atomicNrs,
                     double *forces, double *energy, double *variance,
                     const double *box) = 0;

  /// C++ call site: size-checked view over the raw FFI force().
  void force(std::span<const double> positions, std::span<const int> atomicNrs,
             std::span<double> forces, double *energy, double *variance,
             std::span<const double> box) {
    if (positions.size() % 3 != 0 || positions.size() / 3 != atomicNrs.size() ||
        forces.size() != positions.size() || box.size() != 9) {
      throw std::invalid_argument("Potential::force span size mismatch");
    }
    force(static_cast<long>(atomicNrs.size()), positions.data(),
          atomicNrs.data(), forces.data(), energy, variance, box.data());
  }

  /// Optional frozen-atom mask (nAtoms*3, 1.0 = fixed). Default no-op.
  /// Matter calls this immediately before force() so wrappers that need
  /// it (LAMMPS setforce) see Atom.fixed without changing force().
  virtual void setFixedMask(long nAtoms, const double *isFixed) {
    (void)nAtoms;
    (void)isFixed;
  }

  std::tuple<double, AtomMatrix>
  get_ef(const AtomMatrix &pos, const VectorXi &atmnrs, const Matrix3d &box);

  [[nodiscard]] PotType getType() const { return this->ptype; }

  /// Host-visible surface generation. A learning host increments this on
  /// every refit; Matter keys its energy and variance caches on the value
  /// so identical positions after a refit cannot return a stale energy or
  /// variance. Static pots stay 0.
  [[nodiscard]] virtual unsigned long long surfaceEpoch() const noexcept {
    return 0;
  }

  /// Finite interaction range in position length units.
  ///
  /// Deprecated. Override hessianRange() instead. The default
  /// hessianRange() returns this value, so an existing override still
  /// colors the finite-difference Hessian. 0 means the range is unknown.
  [[deprecated("Override hessianRange() instead.")]]
  [[nodiscard]] virtual double finiteCutoff() const noexcept { return 0.0; }

  /// Whether this is a surrogate (GP) potential. Override in
  /// SurrogatePotential.
  [[nodiscard]] virtual bool isSurrogate() const noexcept { return false; }

  /// True for molecular QM / non-PBC backends (NWChem socket, ASE ORCA/NWChem,
  /// …). Callers must not apply periodic wraps that can tear molecules (#188).
  [[nodiscard]] virtual bool requiresIsolatedMoleculeLayout() const noexcept {
    return false;
  }

  /// Whether this potential's force() can be called from multiple threads
  /// on the SAME instance. Python-based potentials and the rgpot kernels
  /// return false. A potential that serializes behind a mutex may return
  /// true -- use needsPerImageInstance() to check if separate instances
  /// would enable true parallelism.
  [[nodiscard]] virtual bool isThreadSafe() const noexcept { return true; }

  /// How the pot is executed. Combine with bitwise or.
  enum class PotLayout : unsigned {
    InProcess = 1u << 0,
    NeedsWorkingDirectory = 1u << 1,
    Subprocess = 1u << 2,
  };
  [[nodiscard]] virtual unsigned layoutFlags() const noexcept {
    return static_cast<unsigned>(PotLayout::InProcess);
  }

  /// Conservative gate for sharing one Potential instance across threads.
  /// Defaults to isThreadSafe(); backends whose state lives outside the
  /// wrapper instance (global/common-block Fortran entry points) override
  /// this to false on their own classes.
  [[nodiscard]] virtual bool isSharedInstanceThreadSafe() const noexcept {
    if (force_serial_)
      return false;
    return isThreadSafe();
  }

  /// Whether NEB should create separate Potential instances per image
  /// for true parallel force evaluation. When true, NEB takes one
  /// instance per image from makeImagePotential() instead of sharing one.
  /// Override in potentials that keep state per geometry or per call.
  [[nodiscard]] virtual bool needsPerImageInstance() const noexcept {
    return false;
  }

  /// Independent instance that does not reload from disk. nullptr means
  /// the caller should use makePotential().
  [[nodiscard]] virtual std::shared_ptr<Potential> clonePotential() const {
    return nullptr;
  }

  /// Whether this potential supports batched evaluation of N systems in a
  /// single call. When true, callers (NEB, Dimer) should use forceBatch()
  /// instead of N individual force() calls for better GPU utilization.
  [[nodiscard]] virtual bool supportsBatchEvaluation() const noexcept {
    return false;
  }

  /// NEB calls this with the finished band before the first force
  /// evaluation, so a host surface can name each image.
  virtual void bindBand(const std::vector<std::shared_ptr<Matter>> &) {}

  /// A host that owns the cell reads the stored matrix. Pots that infer
  /// periodic boundaries from a non-zero box keep seeing a zero box when
  /// the image is not periodic.
  [[nodiscard]] virtual bool forwardsStoredCell() const noexcept {
    return false;
  }

  /// True when force() leaves a Cauchy stress that cauchyStress() can read
  /// until the next force() on this instance.
  [[nodiscard]] virtual bool computesStress() const noexcept { return false; }

  /// Cauchy stress in eV/Angstrom^3. sigma = (1/V) dE/dε for the right
  /// strain h <- h (I+ε) at fixed fractional coordinates.
  [[nodiscard]] virtual Matrix3d cauchyStress() const {
    throw std::logic_error("Potential::cauchyStress is not implemented");
  }

  /// Evaluate forces for N systems in a single call. Default: loops over
  /// force(). Override in potentials that support native batching (e.g.
  /// MetatomicPotential uses a single model.forward() for all N systems).
  /// forceBatch with an owner hint per system: a stable identity (a NEB
  /// image index) a potential that spreads a batch over calculators can
  /// route by, so the same calculator keeps seeing the same image and its
  /// stored state stays close to it. Default: the hint is ignored.
  virtual void forceBatchOwned(long nSystems, long nAtoms,
                               const double *const *positions,
                               const int *const *atomicNrs,
                               double *const *forces, double *energies,
                               double *variances, const double *const *boxes,
                               const long *owners) {
    (void)owners;
    forceBatch(nSystems, nAtoms, positions, atomicNrs, forces, energies,
               variances, boxes);
  }

  virtual void forceBatch(long nSystems, long nAtoms,
                          const double *const *positions,
                          const int *const *atomicNrs, double *const *forces,
                          double *energies, double *variances,
                          const double *const *boxes) {
    for (long i = 0; i < nSystems; i++) {
      double var = 0;
      force(nAtoms, positions[i], atomicNrs[i], forces[i], &energies[i], &var,
            boxes[i]);
      if (variances)
        variances[i] = var;
      recordForceCall();
    }
  }

  /// Cutoff of a kernel that sums one minimum image per atom pair, in
  /// position length units. The energy stays continuous, but a half-cell
  /// tie is an energy cusp: the force jumps and is not the energy
  /// gradient, unless twice this cutoff is strictly inside every
  /// perpendicular width of the cell. 0 means the potential has no such
  /// limit.
  [[nodiscard]] virtual double minimumImageCutoff() const noexcept {
    return 0.0;
  }

  /// Distance beyond which every Hessian block between two atoms is
  /// exactly zero, in position length units.
  ///
  /// The default returns finiteCutoff(), so an override of that
  /// deprecated method still colors. 0, or any non-finite value, means
  /// the range is unknown. The finite-difference Hessian then stays one
  /// column per coordinate. A potential opts in by overriding this. An
  /// interaction cutoff is not this distance: a many-body kernel is
  /// nonzero out to twice its cutoff, and a kernel that merely has a
  /// cutoff field stays at 0.
  [[nodiscard]] virtual double hessianRange() const noexcept {
#if defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#endif
#if defined(_MSC_VER)
#pragma warning(push)
#pragma warning(disable : 4996)
#endif
    const double range = finiteCutoff();
#if defined(_MSC_VER)
#pragma warning(pop)
#endif
#if defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic pop
#endif
    return range;
  }

  /// True when this potential exposes an exact mass-weighted Hessian-vector
  /// product in the free-atom coordinate basis.
  [[nodiscard]] virtual bool
  supportsMassWeightedHessianVectorProduct() const noexcept {
    return false;
  }

  /// Exact mass-weighted Hessian-vector product in free-atom coordinates.
  /// Direction and return size are 3*freeAtoms.size(). Implementations must
  /// not approximate this with finite differences.
  virtual VectorXd massWeightedHessianVectorProduct(const Matter &matter,
                                                    const VectorXd &direction,
                                                    const VectorXi &freeAtoms) {
    (void)matter;
    (void)direction;
    (void)freeAtoms;
    throw std::logic_error(
        "Potential::massWeightedHessianVectorProduct is not implemented");
  }
};

namespace helpers {
/// Exclusive ownership. Share only at a multi-owner boundary via
/// sharePotential().
[[nodiscard]] std::unique_ptr<Potential>
makePotential(const Parameters &params);
[[nodiscard]] std::unique_ptr<Potential>
makePotential(PotType ptype, const Parameters &params);
[[nodiscard]] std::unique_ptr<Potential>
makePotential(PotType ptype, const Parameters &params, Runtime &runtime);

/// Multi-owner boundary: one instance observed by several Matters, images, or a
/// binding.
[[nodiscard]] inline std::shared_ptr<Potential>
sharePotential(std::unique_ptr<Potential> pot) {
  return std::shared_ptr<Potential>(std::move(pot));
}

/// A separate instance of ``pot`` for one image of a band, dimer or pair
/// of minimizations: a clone when the backend can clone, else a new
/// instance built from ``params``. It charges its force calls to the
/// registry that counts ``pot``'s, so a job's force-call total includes
/// every image.
[[nodiscard]] std::shared_ptr<Potential>
makeImagePotential(const Potential &pot, const Parameters &params);
} // namespace helpers

} // namespace eonc
