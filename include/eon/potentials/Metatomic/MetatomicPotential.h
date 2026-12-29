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

#include "eon/Parameters.h"
#include "eon/Potential.h"
#include <mutex>

// Metatomic and torch headers
// These pragmas are included to suppress warnings from third-party libraries
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wpedantic"
#pragma GCC diagnostic ignored "-Wunused-parameter"
#pragma GCC diagnostic ignored "-Wfloat-equal"
#pragma GCC diagnostic ignored "-Wfloat-conversion"
#pragma GCC diagnostic ignored "-Wsign-conversion"
#pragma GCC diagnostic ignored "-Wold-style-cast"

#include <torch/script.h>
#include <torch/version.h>
#if __has_include(<torch/cuda.h>)
#include <torch/cuda.h>
#endif
#if __has_include(<torch/mps.h>)
#include <torch/mps.h>
#endif

#include "metatensor/torch.hpp"
#include "metatensor/torch/module.hpp"
#include "metatomic/torch.hpp"

#pragma GCC diagnostic pop

// A Windows DLL exports nothing unless asked. The units that define this
// constructor set EON_MTA_POT_BUILD so the shared pot exports it. Callers
// stay undecorated: the Windows metatomic CI links a static archive, and
// dllimport would look for an __imp_ symbol that archive does not have.
#if defined(_WIN32) && defined(EON_MTA_POT_BUILD)
#define EON_MTA_POT_API __declspec(dllexport)
#else
#define EON_MTA_POT_API
#endif

/**
 * @class MetatomicPotential
 * @brief A potential class that uses a metatomic model for energy and force
 * calculations.
 *
 * This class loads a pre-trained atomistic model (via metatomic/PyTorch)
 * and uses it to compute the potential energy and corresponding forces on
 * atoms. It uses the `vesin` library to compute neighbor lists required by the
 * model.
 *
 */
class MetatomicPotential : public eonc::Potential {
private:
  eonc::log::Scoped m_log;
  eonc::Parameters::metatomic_options_t m_metatomic_opts;
  // --- Metatomic and Torch members ---
  metatensor_torch::Module model_;
  metatomic_torch::ModelCapabilities capabilities_;
  std::vector<metatomic_torch::NeighborListOptions> nl_requests_;
  metatomic_torch::ModelEvaluationOptions evaluations_options_;

  torch::ScalarType dtype_;
  c10::DeviceType device_type_;
  torch::Device device_;
  bool check_consistency_;
  // -- Variants / output keys
  std::string energy_key_;
  std::string energy_uncertainty_key_;
  std::string nc_forces_key_; // empty => conservative (autograd) forces
  bool non_conservative_{false};
  bool random_rotation_{false};
  long n_symmetry_rotations_{0};
  // --- Uncertainty handling ---
  // If non-positive, uncertainty checks are effectively disabled.
  double uncertainty_threshold_{-1.0};

  /**
   * @brief Computes neighbor list using the vesin library.
   *
   * This function calls `vesin_neighbors` to build a neighbor list based on the
   * model's requirements (cutoff, full/half list) and converts it into a
   * metatensor::TensorBlock suitable for metatomic.
   *
   * @param request The neighbor list options requested by the model.
   * @param nAtoms The number of atoms in the system.
   * @param positions Pointer to the atomic positions array.
   * @param box Pointer to the simulation box matrix.
   * @param periodic Periodicity flags for the three cell axes.
   * @return A metatensor_torch::TensorBlock containing the neighbor list.
   */
  metatensor_torch::TensorBlock
  computeNeighbors(metatomic_torch::NeighborListOptions request, long nAtoms,
                   const double *positions, const double *box,
                   const bool periodic[3]);

public:
  /**
   * @brief Constructor for the MetatomicPotential.
   *
   * @param params A shared pointer to the simulation parameters object.
   * This object should contain the settings needed for the metatomic model.
   */
  EON_MTA_POT_API MetatomicPotential(const eonc::Parameters &params);
  // The dlopen'd plugin cannot call Parameters::Parameters(): that
  // constructor lives in the client library, which is linked later.
  // random_seed is main.randomSeed; 0 and negative leave the torch RNG alone.
  MetatomicPotential(const eonc::Parameters::metatomic_options_t &opts,
                     long random_seed = 0);

  /**
   * @brief Destructor.
   */
  ~MetatomicPotential() override = default;

  [[nodiscard]] std::shared_ptr<eonc::Potential>
  clonePotential() const override;

  /**
   * @brief Calculates the energy and forces for a given atomic configuration.
   *
   * This is the core method of the potential. It takes the current atomic
   * positions, builds the necessary data structures for metatomic, executes the
   * model to get the potential energy, and uses PyTorch's autograd to compute
   * forces.
   *
   * @param nAtoms Number of atoms.
   * @param positions Flat array of atomic positions (size nAtoms * 3).
   * @param atomicNrs Flat array of atomic numbers (size nAtoms), used for
   * consistency checks.
   * @param forces Flat array to store the calculated forces (size nAtoms * 3).
   * @param energy Pointer to a double to store the calculated potential energy.
   * @param variance Pointer to a double to store the variance of the energy
   * (currently unused, set to NULL).
   * @param box The simulation box vectors (3x3 matrix).
   */
  void force(long nAtoms, const double *positions, const int *atomicNrs,
             double *forces, double *energy, double *variance,
             const double *box) override;

  /// Single shared instance, serialized via mutex. Sequential evaluation
  /// through computePotential() ensures correct force counting, removeNetForce,
  /// and PotRegistry bookkeeping. JIT profiling is disabled so all calls on
  /// the same instance produce deterministic results.
  [[nodiscard]] bool isThreadSafe() const noexcept override { return false; }
  [[nodiscard]] bool needsPerImageInstance() const noexcept override {
    return false;
  }

  /// Batched evaluation via a single shared model instance. Uses native
  /// batched model.forward() over all systems for nSystems > 1 (handling
  /// non-conservative forces, SO(3) rotations, and per-system uncertainties)
  /// and falls back to sequential force() if batched forward throws.
  [[nodiscard]] bool supportsBatchEvaluation() const noexcept override {
    return true;
  }
  void forceBatch(long nSystems, long nAtoms, const double *const *positions,
                  const int *const *atomicNrs, double *const *forces,
                  double *energies, double *variances,
                  const double *const *boxes) override;

  /// Number of forceBatch() calls completed via forceBatchNative().
  [[nodiscard]] size_t batchNativeCount() const noexcept {
    return batch_native_count_;
  }
  /// Number of forceBatch() calls that fell back to sequential force().
  [[nodiscard]] size_t batchFallbackCount() const noexcept {
    return batch_fallback_count_;
  }
  /// Last exception message captured when forceBatchNative() fell back.
  [[nodiscard]] const std::string &lastBatchFallbackError() const noexcept {
    return last_batch_fallback_error_;
  }

private:
  struct CloneTag {};
  MetatomicPotential(const MetatomicPotential &src, CloneTag);
  void forceBatchNative(long nSystems, long nAtoms,
                        const double *const *positions,
                        const int *const *atomicNrs, double *const *forces,
                        double *energies, double *variances,
                        const double *const *boxes);
  mutable std::mutex inference_mutex_;
  size_t batch_native_count_{0};
  size_t batch_fallback_count_{0};
  std::string last_batch_fallback_error_;
};
