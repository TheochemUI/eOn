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
#include "CancelToken.h"
#include "ChemfilesIO.h"
#include "ConFileIO.h"
#include "Eigen.h"
#include "EonLogger.h"
#include "PbcSimd.h"
#include "Potential.h"
#include "StructureComparisonOptions.h"
#include "SurrogatePotential.h"
#include <array>
#include <cstdint>
#include <memory>
#include <span>
#include <string>
#include <utility>
#include <vector>

// This is a forward declaration of BondBoost to avoid a circular dependency.
namespace eonc {
class BondBoost;
class Parameters;

// Absolute positions use either fractional [0,1) or centered [-0.5,0.5)
// representatives. Euclidean closest-image differences are independent of
// this position convention.
enum class PbcConvention {
  Legacy = 0,
  MinimumImage = 1,
};

namespace pbc {

// Euclidean closest image of each Cartesian difference.
inline AtomMatrix apply(const AtomMatrix &diff, const Matrix3d &cell,
                        const Matrix3d &cellInverse) {
  static_cast<void>(cellInverse);
  AtomMatrix image = diff;
  closestDisplacements(image.data(), static_cast<size_t>(image.size()),
                       cell.data());
  return image;
}

// Legacy position wrap: fractional coords into [0, 1) via fmod (historical
// Matter).
inline AtomMatrix applyLegacy(const AtomMatrix &coords, const Matrix3d &cell,
                              const Matrix3d &cellInverse) {
  AtomMatrix frac = coords * cellInverse;
  // Same values as fmod(x + 1, 1): (x + 1) - trunc(x + 1).
  wrapLegacyUnit(frac.data(), static_cast<size_t>(frac.size()));
  return frac * cell;
}

// Position wrap selecting convention (Legacy vs MinimumImage centering).
inline AtomMatrix applyPositions(const AtomMatrix &coords, const Matrix3d &cell,
                                 const Matrix3d &cellInverse,
                                 PbcConvention convention) {
  if (convention == PbcConvention::MinimumImage) {
    AtomMatrix frac = coords * cellInverse;
    wrapMinimumImage(frac.data(), static_cast<size_t>(frac.size()));
    return frac * cell;
  }
  return applyLegacy(coords, cell, cellInverse);
}

inline VectorXd applyV(const VectorXd &diffVector, const Matrix3d &cell,
                       const Matrix3d &cellInverse) {
  AtomMatrix pbcMatrix =
      apply(AtomMatrix::Map(diffVector.data(), diffVector.size() / 3, 3), cell,
            cellInverse);
  return VectorXd(VectorXd::Map(pbcMatrix.data(), diffVector.size()));
}

} // namespace pbc

/* Data describing an atomic structure. This class has been devised to handle
 * information about an atomic structure such as positions, velocities, masses,
 * etc. It also allow to associate a forcefield for the structure through a
 * pointer to function (potential()). The class can read and save data to a .con
 * file (atom2con() and con2atom()). It can also save to a .xyz file
 * (atom2xyz()).*/

class Matter {
public:
  ~Matter();
  Matter(std::shared_ptr<Potential> pot, const Parameters &params);
  /// Exclusive handoff. The Potential stays a unique_ptr until a copy
  /// shares that same instance. A copy does not clone it.
  Matter(std::unique_ptr<Potential> pot, const Parameters &params);
  /// True while no copy has shared the Potential from an exclusive handoff.
  [[nodiscard]] bool holdsExclusivePotential() const;
  Matter(const Matter &matter);                  // create a copy of matter
  const Matter &operator=(const Matter &matter); // copy the matter object
  /// Move: transfers retained movie ConFrames (move-only). User copy
  /// suppresses implicit move — without this, relax(inplace=False,
  /// retain_frames=True) loses frames when returning the working Matter.
  Matter(Matter &&other) noexcept;
  Matter &operator=(Matter &&other) noexcept;
  bool compare(const Matter &matter, bool indistinguishable = false);

  double
  distanceTo(const Matter &matter); // the distance to the given matter object
  double perAtomNorm(const Matter &matter); // the maximum distance between two
                                            // atoms in the Matter objects
  void
  setPotential(std::shared_ptr<Potential> pot); // set potential function to use
  std::shared_ptr<Potential> getPotential();    // get potential function to use
  void resize(long int nAtoms);   // set or reset the number of atoms
  long int numberOfAtoms() const; // return the number of atoms
  Matrix3d getCell() const;
  /// The cell to hand to `potential` with this structure: zero without
  /// periodic boundaries, else getCell() with negative edges turned. A
  /// potential that forwards the stored cell gets getCell() itself.
  [[nodiscard]] Matrix3d potentialCell(const Potential &potential) const;
  void setCell(const Matrix3d &newCell);
  double getPosition(long int atom, int axis)
      const; // return the position of an atom along one of the axis
  void setPosition(
      long int atom, int axis,
      double position); // set the position of atom along axis to position
  void setVelocity(
      long int atom, int axis,
      double velocity); // set the velocity of atom along axis to velocity
  bool relax(bool quiet = false, bool writeMovie = false,
             bool checkpoint = false, std::string prefixMovie = std::string(),
             std::string prefixCheckpoint = std::string(),
             bool retainMovieFrames = false);

  /// In-memory minimization movie (same stamps as writeMovie CON). Cleared
  /// when retainMovieFrames=false on the next relax, or via clearMovieFrames().
  [[nodiscard]] const std::vector<readcon::ConFrame> &movieFrames() const {
    return movie_frames_;
  }
  void clearMovieFrames() { movie_frames_.clear(); }
  /// Take ownership of retained frames (leaves storage empty).
  [[nodiscard]] std::vector<readcon::ConFrame> takeMovieFrames() {
    return std::move(movie_frames_);
  }

  AtomMatrix pbc(const AtomMatrix &diff) const;
  VectorXd pbcV(const VectorXd &diff) const;

  size_t getPotentialCalls() const;
  const AtomMatrix &getPositions() const; // return coordinates of atoms
  AtomMatrix getPositionsCopy() const;    // return a modifiable copy
  VectorXd getPositionsV() const;
  AtomMatrix
  getPositionsFree() const; // return coordinates of free atoms in array pos
  VectorXd getPositionsFreeV() const;
  // the atoms that getPositionsFreeV leaves out
  VectorXd getPositionsFixedV() const;
  // one per entry of getPositionsFreeV, zero for a frozen axis
  VectorXd getFreeMaskFreeV() const;
  void
  setPositions(const AtomMatrix &pos); // update Matter with the new positions
                                       // of the free atoms given in array pos
  void setPositionsV(const VectorXd &pos);
  void setPositionsFree(
      const AtomMatrix &pos); // update Matter with the new positions of the
                              // free atoms given in array pos
  void setPositionsFreeV(const VectorXd &pos);

  AtomMatrix getVelocities() const;
  void setVelocities(const AtomMatrix &v);
  /// Stored velocities, including components on fixed axes.
  /// getVelocities() zeros those components for dynamics. File I/O uses the
  /// raw matrix so a convel round-trip keeps the velocity that belongs to
  /// the atom id.
  const AtomMatrix &getVelocitiesRaw() const;
  void setVelocitiesRaw(const AtomMatrix &v);
  void setBiasForces(const AtomMatrix &bf);
  void setBiasPotential(BondBoost *bondBoost);
  /// The bias potential added to this Matter's forces, or nullptr.
  BondBoost *getBiasPotential() const;
  /// Copy another structure in and keep this Matter's own bias potential.
  /// operator= clears the bias pointer, because it names the source's boost.
  void assignKeepingBias(const Matter &other);
  void setForces(const AtomMatrix &f);
  AtomMatrix getAccelerations();

  const AtomMatrix &getForces() const;
  const AtomMatrix &getForcesRaw() const;
  AtomMatrix getBiasForces();
  VectorXd getForcesV() const;
  // Const so callers can read free-atom forces without mutating Matter (#171).
  AtomMatrix getForcesFree() const;
  VectorXd getForcesFreeV() const;

  PbcConvention getPbcConvention() const { return pbcConvention; }
  void setPbcConvention(PbcConvention convention) {
    pbcConvention = convention;
  }

  double getMass(long int atom) const; // return the mass of the atom specified
  void setMass(long int atom, double mass); // set the mass of an atom
  void setMasses(const VectorXd &massesIn); // set the mass of an atom
  long getAtomicNr(
      long int atom) const; // return the atomic number of the atom specified
  void setAtomicNr(long int atom,
                   long atomicNr);           // set the atomic number of an atom
  VectorXi getAtomicNrs() const;             // Get the vector of atomic numbers
  VectorXi getAtomicNrsFree() const;         // Get the vector of atomic numbers
  void setAtomicNrs(const VectorXi &atmnrs); // set the vector of atomic numbers

  /// 1 if every Cartesian axis of the atom is fixed, else 0.
  int getFixed(long int atom) const;
  /// 1 if this atom's axis is fixed, else 0. axis is 0=x, 1=y, 2=z.
  int getFixed(long int atom, int axis) const;
  /// Per-axis CON column-4 mask (bit0=x, bit1=y, bit2=z).
  [[nodiscard]] std::array<bool, 3> getFixedMask(long int atom) const;
  /// Broadcast a whole-atom flag onto all three axes.
  void setFixed(long int atom, int isFixed);
  /// Set one Cartesian axis. axis is 0=x, 1=y, 2=z.
  void setFixed(long int atom, int axis, int isFixed);
  void setFixedMask(long int atom, std::array<bool, 3> mask);
  double getEnergyVariance() const;
  double getPotentialEnergy() const;
  /// Cauchy stress in eV/Angstrom^3. Recomputes the potential so the tensor
  /// belongs to this image. The potential must report stress.
  Matrix3d cauchyStress();

  /// Whether forces need recomputation (positions or surface epoch changed).
  [[nodiscard]] bool needsForceUpdate() const {
    return recomputePotential || epochDirty();
  }

  /// Host surface generation. A GP refit increments this; identical
  /// positions then miss the energy and variance caches. Combined with
  /// Potential::surfaceEpoch() as the other half of the cache key.
  void setSurfaceEpoch(unsigned long long epoch);
  [[nodiscard]] unsigned long long getSurfaceEpoch() const noexcept {
    return surfaceEpoch_;
  }

  /// Mutable access to force storage for batched potential evaluation.
  /// Caller must also call setComputedPotential() after writing forces.
  double *forcesData();
  /// Puts a known evaluation back after a position reset: the forces and
  /// energy of a geometry this object held before, so no potential call
  /// follows. Fixed-atom masking applies on read as for any evaluation.
  void setEvaluation(const AtomMatrix &forces, double energy) {
    restoreFileForces(forces, true, energy);
  }

  /// Set energy/variance from external batched evaluation and mark forces
  /// as up-to-date (recomputePotential = false).
  void setComputedPotential(double energy, double variance);
  double getKineticEnergy() const;
  double getMechanicalEnergy() const;

  double distance(long index1, long index2)
      const; // return the distance between two atoms in same configuration
  double pdistance(long index1, long index2, int axis) const;
  double distance(const Matter &matter, long index)
      const; // the distance between the same atom in two cofigurations

  long int
  numberOfFreeAtoms() const; // return the number of free (or movable) atoms
  long int numberOfFixedAtoms() const; // return the number of fixed atoms

  long
  getForceCalls() const; // return how many force calls that have been performed
  void resetForceCalls(); // zeroing the value of force calls

  double maxForce(void) const;

  /// Max per-atom Euclidean norm of `rows`. Atoms fixed on every axis are
  /// ignored. `rows` must have one row per atom.
  [[nodiscard]] double maxFreeAtomForce(const AtomMatrix &rows) const;

  /// Parameters.main_options().writeConForces for this Matter.
  /// Follows later writes to that same Parameters. After it is destroyed,
  /// the last value remains. The read does not use the Parameters address.
  [[nodiscard]] bool getWriteConForces() const noexcept;

  // I/O delegates to eonc::io free functions (IoStatus for bindings).
  [[nodiscard]] io::IoStatus writeTibble(std::string filename) {
    return io::writeTibble(*this, filename);
  }
  /// Any structure file: .con/.convel via readcon, the rest via chemfiles.
  [[nodiscard]] io::IoStatus inp2matter(const std::string &filename) {
    return io::inp2matter(*this, filename);
  }
  [[nodiscard]] io::IoStatus con2matter(std::string filename) {
    return io::con2matter(*this, filename);
  }
  [[nodiscard]] io::IoStatus
  con2matter(const readcon::ConFrame &frame,
             io::ConFrameMetadata *out_metadata = nullptr) {
    return io::con2matter(*this, frame, out_metadata);
  }
  [[nodiscard]] io::IoStatus convel2matter(std::string filename) {
    return io::convel2matter(*this, filename);
  }
  [[nodiscard]] io::IoStatus
  matter2con(std::string filename, bool append = false,
             const io::ConFrameMetadata *metadata = nullptr) {
    return io::matter2con(*this, filename, append, metadata);
  }
  [[nodiscard]] io::IoStatus matter2convel(std::string filename) {
    return io::matter2convel(*this, filename);
  }
  [[nodiscard]] io::IoStatus matter2xyz(std::string filename,
                                        bool append = false) {
    return io::matter2xyz(*this, filename, append);
  }

  AtomMatrix getFree() const;
  VectorXd getFreeV() const;
  Eigen::Matrix<double, Eigen::Dynamic, 1> getMasses() const;

  /// .con column-5 index (pre-grouping); public for I/O / bindings.
  /// Held 64-bit wide: readcon carries the column as a uint64_t, and a
  /// 32-bit slot drops the high half of any id past 2^31.
  [[nodiscard]] std::int64_t getAtomIndex(long int atom) const;
  void setAtomIndex(long int atom, std::int64_t index);

  /// Map a CON file-order row onto the Matter row after matter_order.
  /// Identity when the Matter was not loaded from a .con, or the ids
  /// were already ascending.
  [[nodiscard]] long mapFileRow(long file_row) const {
    if (file_row < 0 || file_row >= nAtoms ||
        fileToMatter.size() != static_cast<size_t>(nAtoms)) {
      return file_row;
    }
    return fileToMatter[static_cast<size_t>(file_row)];
  }
  void setFileToMatter(std::vector<long> map) { fileToMatter = std::move(map); }

  /// CON header lines (indices 0..4); public for I/O / bindings.
  [[nodiscard]] const std::array<std::string, 5> &getHeaderCon() const {
    return headerCon;
  }
  void setHeaderCon(const std::array<std::string, 5> &headers) {
    headerCon = headers;
  }
  void setHeaderConLine(size_t i, std::string line) {
    headerCon.at(i) = std::move(line);
  }

  [[nodiscard]] bool getPeriodic() const noexcept {
    return usePeriodicBoundaries;
  }
  void setPeriodic(bool periodic) {
    usePeriodicBoundaries = periodic;
    recomputePotential = true;
    recomputeMaskedForces = true;
  }

  void setCancelToken(CancelToken token) { cancel_token_ = std::move(token); }
  [[nodiscard]] const CancelToken &cancelToken() const { return cancel_token_; }
  void pollCancel(const char *site) const { cancel_token_.poll(site); }
  /// Apply MIC wrap when periodic boundaries are enabled (I/O path).
  void applyPeriodicBoundaryIfEnabled() {
    if (usePeriodicBoundaries) {
      applyPeriodicBoundary();
    }
  }

private:
  // Friend declarations for eonc::io free functions that need private access
  // con2matter still needs private headerCon + recompute flags for faithful
  // force/energy restore without an extra potential evaluation.
  friend io::IoStatus io::con2matter(Matter &, const readcon::ConFrame &,
                                     io::ConFrameMetadata *);

  eonc::log::Scoped m_log;
  Potential *livePotential() const;
  void shareOwnedPotential() const;
  mutable std::unique_ptr<Potential> ownedPotential;
  mutable std::shared_ptr<Potential>
      potential; // shared once a second Matter needs the same instance
  bool usePeriodicBoundaries; // boolean telling periodic boundaries are used

  /// Throw if pot forbids PBC (isolated molecular QM backends, issue #188).
  void assertIsolatedMoleculeLayoutSafe() const;
  PbcConvention pbcConvention;     // position-wrap MIC convention (issue #176)
  mutable bool recomputePotential; // boolean indicating if the potential energy
                                   // and forces need to be recalculated
  mutable long
      forceCalls; // keep track of how many force calls have been performed

  // CON file header lines (indices 0-4 map to old headerCon1,2,4,5,6)
  std::array<std::string, 5> headerCon;

  [[nodiscard]] bool epochDirty() const;
  void stampSurfaceEpoch() const;
  void computePotential() const;
  void captureStress() const;
  void applyPeriodicBoundary();
  void applyPeriodicBoundary(double &component, int axis);
  void applyPeriodicBoundary(AtomMatrix &diff);

  // Narrowed from Parameters: only fields Matter actually reads
  bool removeNetForce{true};
  StructureComparisonOptions structComp;
  // Same cell as Parameters::main_options().writeConForces. relax() and
  // captureStress() still borrow `parameters`; a write does not.
  std::shared_ptr<bool> writeConForces_;
  // Full Parameters pointer retained for relax() and the parallel flag.
  const Parameters *parameters{nullptr};
  long nAtoms;
  /// Eigen matrices (positions, forces, cell, masks, masses). Incomplete
  /// here so this header does not embed their layout in Matter.
  struct Impl;
  std::unique_ptr<Impl> impl_;
  BondBoost *biasPotential{nullptr};
  std::vector<long> fileToMatter; // CON file row -> Matter row
  /// Write .con forces without the fixed-atom mask setForces applies.
  void restoreFileForces(const AtomMatrix &fileForces, bool trustEnergy,
                         double energy);
  mutable std::vector<int> freeIndices; // cached indices of free atoms
  mutable bool recomputeFreeMask{true};
  mutable bool recomputeMaskedForces{true};
  mutable double energyVariance;
  std::vector<readcon::ConFrame> movie_frames_;
  mutable double potentialEnergy;
  unsigned long long surfaceEpoch_{0};
  mutable unsigned long long cachedHostEpoch_{0};
  mutable unsigned long long cachedPotEpoch_{0};
  CancelToken cancel_token_;
};

/// Evaluates every system that needs a force update. With a potential
/// that batches, the dirty systems go through forceBatch in one call, so
/// calculator groups take them together; otherwise each computes on its
/// own. Systems that are current are left alone.
///
/// With ``threads`` set, systems that compute on their own run on the
/// image pool (eonc::forEachImage) when no two of them share an instance
/// that is unsafe to share. Each system's result is the one its own
/// serial evaluation gives.
///
/// ``owners``, when given, holds one identity per system (a NEB image),
/// which a batch passes to forceBatchOwned so the potential keeps
/// per-system state (stored orbitals) under it; empty, the batch carries
/// no owners.
void evaluateTogether(Potential &pot, std::span<Matter *const> systems,
                      bool threads = false, std::span<const long> owners = {});

/// True when the systems can compute on separate threads at once: every
/// potential instance that two of them share is safe to share.
[[nodiscard]] bool canComputeConcurrently(std::span<Matter *const> systems);

} // namespace eonc
