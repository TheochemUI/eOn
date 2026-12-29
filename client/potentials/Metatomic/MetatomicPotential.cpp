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
#include "eon/potentials/Metatomic/MetatomicPotential.h"
#include "eon/Parameters.h"
#include "eon/fpe_handler.h"
#include "vesin.h"

#include <torch/csrc/jit/runtime/graph_executor.h>

#include <cstdint>
#include <memory>
#include <random>
#include <sstream>
#include <string>
#include <vector>

namespace {

// metatensor-torch 0.10.3 Module::to() walks every attribute when
// `_mts_buffer_names` is missing. Exported PET-MAD stores mixed dicts as
// ordinary attrs; empty containers count as non-metatensor and throw.
// Weights already moved. Swallow only that mixed-dict error. Do not
// register `_mts_buffer_names` on scripted modules (JIT slot assert).
bool is_mixed_mts_to_error(const c10::Error &e) {
  const std::string w = e.what_without_backtrace();
  return w.find("metatensor and non-metatensor") != std::string::npos;
}

void move_atomistic_model(metatensor_torch::Module &model,
                          torch::Device device) {
  try {
    model.to(device);
  } catch (const c10::Error &e) {
    if (!is_mixed_mts_to_error(e)) {
      throw;
    }
  }
}

} // namespace

static torch::optional<std::string> normalize_variant(const std::string &s) {
  if (s.empty() || s == "off")
    return torch::nullopt;
  return s;
}

MetatomicPotential::MetatomicPotential(const eonc::Parameters &params)
    : MetatomicPotential(params.metatomic_options(),
                         params.main_options().randomSeed) {}

MetatomicPotential::MetatomicPotential(
    const eonc::Parameters::metatomic_options_t &opts, long random_seed)
    : eonc::Potential(eonc::PotType::METATOMIC),
      m_metatomic_opts{opts},
      model_(torch::jit::Module()),
      device_type_(c10::DeviceType::CPU),
      device_(torch::Device(device_type_)) {

  // Determinism knobs (see
  // https://rgoswami.me/snippets/pytorch-deterministic-regression/): JIT
  // profiling specializes graphs after the first few forwards, so a fresh model
  // instance can differ at ULP level from a warm one — bad for parallel NEB.
  // cuBLAS / index_add_ on CUDA are likewise nondeterministic unless forced.
  // [Metatomic] deterministic=true (default) applies the safe defaults;
  // deterministic_strict=true requires CUBLAS_WORKSPACE_CONFIG (e.g. :4096:8)
  // and fails on nondeterministic ops instead of warning.
  if (m_metatomic_opts.deterministic) {
    torch::jit::getProfilingMode() = false;
    const bool strict = m_metatomic_opts.deterministic_strict ||
                        (std::getenv("CUBLAS_WORKSPACE_CONFIG") != nullptr);
    at::globalContext().setDeterministicAlgorithms(true,
                                                   /*warn_only=*/!strict);
    at::globalContext().setBenchmarkCuDNN(false);
    QUILL_LOG_INFO(m_log,
                   "[MetatomicPotential] Deterministic algorithms enabled "
                   "(strict={})",
                   strict);
  } else {
    QUILL_LOG_INFO(m_log,
                   "[MetatomicPotential] Deterministic algorithms disabled "
                   "(faster, may diverge across runs / NEB images)");
  }

  eonc::FPEGuard fpe_guard;

  QUILL_LOG_INFO(m_log, "[MetatomicPotential] Initializing...");

  // 1. Load the model from the path specified in parameters
  torch::optional<std::string> extensions_directory = torch::nullopt;
  if (!m_metatomic_opts.extensions_directory.empty()) {
    extensions_directory = m_metatomic_opts.extensions_directory;
  }

  try {
    QUILL_LOG_INFO(m_log, "[MetatomicPotential] Loading model from '{}'",
                   m_metatomic_opts.model_path);
    this->model_ = metatomic_torch::load_atomistic_model(
        m_metatomic_opts.model_path, extensions_directory);
  } catch (const std::exception &e) {
    QUILL_LOG_ERROR(m_log, "[MetatomicPotential] Failed to load model: {}",
                    e.what());
    throw;
  }

  // 2. Extract capabilities and neighbor list requests from the model
  this->capabilities_ =
      this->model_.run_method("capabilities")
          .toCustomClass<metatomic_torch::ModelCapabilitiesHolder>();
  auto requests_ivalue = this->model_.run_method("requested_neighbor_lists");
  for (const auto &request_ivalue : requests_ivalue.toList()) {
    auto request =
        request_ivalue.get()
            .toCustomClass<metatomic_torch::NeighborListOptionsHolder>();
    this->nl_requests_.push_back(request);
  }

  // 3. Determine and set up the device (CPU/CUDA/MPS)
  torch::optional<std::string> desired = torch::nullopt;
  if (!m_metatomic_opts.device.empty()) {
    desired = m_metatomic_opts.device;
  }
  device_type_ = metatomic_torch::pick_device(
      this->capabilities_->supported_devices, desired);

  device_ = torch::Device(device_type_);
  QUILL_LOG_INFO(m_log, "[MetatomicPotential] Using device: {}", device_.str());

  move_atomistic_model(this->model_, this->device_);

  // 4. Set data type (float32/float64) based on model capabilities
  if (this->capabilities_->dtype() == "float64") {
    this->dtype_ = torch::kFloat64;
  } else if (this->capabilities_->dtype() == "float32") {
    this->dtype_ = torch::kFloat32;
  } else {
    throw std::runtime_error("Unsupported dtype: " +
                             this->capabilities_->dtype());
  }
  QUILL_LOG_INFO(m_log, "[MetatomicPotential] Using dtype: {}",
                 this->capabilities_->dtype().c_str());

  // 5. Resolve energy / force output keys: explicit keys (#215) or variants
  // (#296 for non_conservative_force)
  auto outputs = this->capabilities_->outputs();

  auto v_base = normalize_variant(m_metatomic_opts.variant.base);
  auto v_energy = m_metatomic_opts.variant.energy.empty()
                      ? v_base
                      : normalize_variant(m_metatomic_opts.variant.energy);
  auto v_energy_uq =
      m_metatomic_opts.variant.energy_uncertainty.empty()
          ? v_energy
          : normalize_variant(m_metatomic_opts.variant.energy_uncertainty);
  auto v_force = m_metatomic_opts.variant.force.empty()
                     ? v_energy
                     : normalize_variant(m_metatomic_opts.variant.force);

  if (!m_metatomic_opts.energy_output.empty()) {
    this->energy_key_ = m_metatomic_opts.energy_output;
  } else {
    this->energy_key_ =
        metatomic_torch::pick_output("energy", outputs, v_energy);
  }

  this->non_conservative_ = m_metatomic_opts.non_conservative;
  this->random_rotation_ = m_metatomic_opts.random_rotation;
  this->n_symmetry_rotations_ = m_metatomic_opts.n_symmetry_rotations;
  if (this->non_conservative_) {
    if (!m_metatomic_opts.force_output.empty()) {
      this->nc_forces_key_ = m_metatomic_opts.force_output;
      if (!outputs.contains(this->nc_forces_key_)) {
        throw std::runtime_error(
            "Missing explicit force_output in metatomic model: " +
            this->nc_forces_key_);
      }
    } else {
      this->nc_forces_key_ = metatomic_torch::pick_output(
          "non_conservative_force", outputs, v_force);
    }
    QUILL_LOG_INFO(m_log,
                   "[MetatomicPotential] Non-conservative forces from '{}'",
                   this->nc_forces_key_);
  }
  if (this->n_symmetry_rotations_ > 0) {
    QUILL_LOG_INFO(m_log,
                   "[MetatomicPotential] Symmetry averaging over {} rotations",
                   this->n_symmetry_rotations_);
  } else if (this->random_rotation_) {
    QUILL_LOG_INFO(
        m_log, "[MetatomicPotential] Per-call random SO(3) rotation enabled");
  }
  if ((this->random_rotation_ || this->n_symmetry_rotations_ > 0) &&
      random_seed > 0) {
    torch::manual_seed(static_cast<uint64_t>(random_seed));
    QUILL_LOG_INFO(m_log,
                   "[MetatomicPotential] torch RNG seeded from "
                   "main.randomSeed={}",
                   random_seed);
  }

  if (!outputs.contains(this->energy_key_)) {
    QUILL_LOG_ERROR(
        m_log,
        "[MetatomicPotential] The model does not provide an '{}' output.",
        this->energy_key_);
    throw std::runtime_error("Missing energy output in metatomic model");
  }

  // 6. Set up evaluation options to request total energy
  this->evaluations_options_ =
      torch::make_intrusive<metatomic_torch::ModelEvaluationOptionsHolder>();
  evaluations_options_->set_length_unit(m_metatomic_opts.length_unit);

  auto model_output = outputs.at(this->energy_key_);
  auto requested_output =
      torch::make_intrusive<metatomic_torch::ModelOutputHolder>();

  // Per-atom granularity is sample_kind == "atom" (get/set_per_atom removed).
  requested_output->set_sample_kind(model_output->sample_kind());
  requested_output->explicit_gradients = {};
  requested_output->set_unit("eV");
  evaluations_options_->outputs.insert(this->energy_key_, requested_output);

  // Request non-conservative forces when enabled (#296)
  if (this->non_conservative_ && !this->nc_forces_key_.empty()) {
    auto nc_info = outputs.at(this->nc_forces_key_);
    auto requested_nc =
        torch::make_intrusive<metatomic_torch::ModelOutputHolder>();
    requested_nc->set_sample_kind(nc_info->sample_kind());
    requested_nc->explicit_gradients = {};
    requested_nc->set_unit("eV/Angstrom");
    evaluations_options_->outputs.insert(this->nc_forces_key_, requested_nc);
  }

  // 7. Optionally request energy uncertainty if threshold is positive
  if (m_metatomic_opts.uncertainty_threshold > 0) {
    this->uncertainty_threshold_ = m_metatomic_opts.uncertainty_threshold;
    const bool explicit_uq_key =
        !m_metatomic_opts.energy_uncertainty_output.empty();
    if (explicit_uq_key) {
      // User-specified key: hard fail if missing (not soft-disabled).
      this->energy_uncertainty_key_ =
          m_metatomic_opts.energy_uncertainty_output;
      if (!outputs.contains(this->energy_uncertainty_key_)) {
        QUILL_LOG_ERROR(m_log,
                        "[MetatomicPotential] energy_uncertainty_output '{}' "
                        "is not provided by the model.",
                        this->energy_uncertainty_key_);
        throw std::runtime_error(
            "Missing explicit energy_uncertainty_output in metatomic model: " +
            this->energy_uncertainty_key_);
      }
    } else {
      try {
        this->energy_uncertainty_key_ = metatomic_torch::pick_output(
            "energy_uncertainty", outputs, v_energy_uq);
      } catch (const std::exception &e) {
        QUILL_LOG_DEBUG(
            m_log, "[MetatomicPotential] No uncertainty output available: {}",
            e.what());
        this->uncertainty_threshold_ = -1.0;
      }
    }

    if (this->uncertainty_threshold_ > 0) {
      auto uncertainty_info = outputs.at(this->energy_uncertainty_key_);
      if (uncertainty_info->sample_kind() == "atom") {
        auto requested_uncertainty =
            torch::make_intrusive<metatomic_torch::ModelOutputHolder>();
        requested_uncertainty->set_sample_kind("atom");
        requested_uncertainty->explicit_gradients = {};
        requested_uncertainty->set_unit("eV");
        evaluations_options_->outputs.insert(this->energy_uncertainty_key_,
                                             requested_uncertainty);
        QUILL_LOG_INFO(m_log,
                       "[MetatomicPotential] Requested per-atom "
                       "'{}' from model (threshold = {})",
                       this->energy_uncertainty_key_,
                       this->uncertainty_threshold_);
      } else {
        QUILL_LOG_DEBUG(m_log,
                        "[MetatomicPotential] Model provides '{}' "
                        "but sample_kind is not \"atom\"; skipping uncertainty "
                        "checks.",
                        this->energy_uncertainty_key_);
        this->uncertainty_threshold_ = -1.0;
      }
    }
  }

  this->check_consistency_ = m_metatomic_opts.check_consistency;
  QUILL_LOG_INFO(m_log, "[MetatomicPotential] Initialization complete.");
}

MetatomicPotential::MetatomicPotential(const MetatomicPotential &src, CloneTag)
    : eonc::Potential(eonc::PotType::METATOMIC),
      m_metatomic_opts{src.m_metatomic_opts},
      model_(src.model_.clone(/*inplace=*/false)),
      capabilities_{src.capabilities_},
      nl_requests_{src.nl_requests_},
      evaluations_options_{src.evaluations_options_},
      dtype_{src.dtype_},
      device_type_{src.device_type_},
      device_{src.device_},
      check_consistency_{src.check_consistency_},
      energy_key_{src.energy_key_},
      energy_uncertainty_key_{src.energy_uncertainty_key_},
      nc_forces_key_{src.nc_forces_key_},
      non_conservative_{src.non_conservative_},
      random_rotation_{src.random_rotation_},
      n_symmetry_rotations_{src.n_symmetry_rotations_},
      uncertainty_threshold_{src.uncertainty_threshold_} {
  QUILL_LOG_INFO(m_log, "[MetatomicPotential] Cloned loaded model (no disk)");
}

std::shared_ptr<eonc::Potential> MetatomicPotential::clonePotential() const {
  return std::shared_ptr<eonc::Potential>(
      new MetatomicPotential(*this, CloneTag{}));
}

// --- helpers for random / symmetry rotations (#287, #292) ---

namespace {

// Uniform random rotation in SO(3) via QR of a Gaussian matrix with positive
// determinant (Arvo / Shoemake style, sufficient for stochastic averaging).
torch::Tensor random_so3(torch::Device device, torch::ScalarType dtype) {
  auto A =
      torch::randn({3, 3}, torch::TensorOptions().dtype(dtype).device(device));
  auto qr = torch::linalg_qr(A);
  auto Q = std::get<0>(qr);
  auto R = std::get<1>(qr);
  auto d = torch::sign(torch::diagonal(R));
  Q = Q * d.unsqueeze(0);
  if (torch::det(Q).item<double>() < 0) {
    Q.select(1, 0).mul_(-1);
  }
  return Q;
}

// Scatter a metatomic non_conservative_force TensorMap into one (nAtoms, 3)
// float64 CPU tensor per system using its (system, atom) sample labels.
std::vector<torch::Tensor>
extract_nc_forces_batch(const metatensor_torch::TensorMap &nc_map,
                        long nSystems, long nAtoms) {
  auto nc_block = metatensor_torch::TensorMapHolder::block_by_id(nc_map, 0);
  auto nc_vals = nc_block->values();
  auto nc_samples = nc_block->samples();
  const int64_t total_atoms = static_cast<int64_t>(nSystems) * nAtoms;
  if (nc_vals.numel() != total_atoms * 3) {
    throw std::runtime_error("[MetatomicPotential] NC force block has " +
                             std::to_string(nc_vals.numel()) +
                             " values, expected " +
                             std::to_string(total_atoms * 3));
  }
  if (nc_samples->count() != total_atoms) {
    throw std::runtime_error("[MetatomicPotential] NC force samples count (" +
                             std::to_string(nc_samples->count()) +
                             ") does not match expected " +
                             std::to_string(total_atoms));
  }

  auto f64_cpu =
      torch::TensorOptions().dtype(torch::kFloat64).device(torch::kCPU);
  std::vector<torch::Tensor> out(static_cast<size_t>(nSystems));
  for (long s = 0; s < nSystems; ++s) {
    out[static_cast<size_t>(s)] = torch::zeros({nAtoms, 3}, f64_cpu);
  }
  if (total_atoms == 0) {
    return out;
  }

  bool has_system_col = false;
  bool has_atom_col = false;
  for (const auto &name : nc_samples->names()) {
    if (name == "system") {
      has_system_col = true;
    } else if (name == "atom") {
      has_atom_col = true;
    }
  }
  if (nSystems > 1 && !has_system_col) {
    throw std::runtime_error(
        "[MetatomicPotential] NC force samples missing 'system' label");
  }

  auto vals_cpu = nc_vals.reshape({total_atoms, 3})
                      .to(torch::kCPU)
                      .to(torch::kFloat64)
                      .contiguous();
  auto vals_acc = vals_cpu.accessor<double, 2>();

  torch::Tensor sys_col;
  if (has_system_col) {
    sys_col = nc_samples->column("system")
                  .to(torch::kCPU)
                  .to(torch::kInt64)
                  .contiguous();
  }
  torch::Tensor atom_col;
  if (has_atom_col) {
    atom_col = nc_samples->column("atom")
                   .to(torch::kCPU)
                   .to(torch::kInt64)
                   .contiguous();
  }

  std::vector<uint8_t> seen(static_cast<size_t>(total_atoms), 0);
  std::vector<int64_t> next_atom(static_cast<size_t>(nSystems), 0);
  std::vector<double *> out_ptrs(static_cast<size_t>(nSystems));
  for (long s = 0; s < nSystems; ++s) {
    out_ptrs[static_cast<size_t>(s)] =
        out[static_cast<size_t>(s)].data_ptr<double>();
  }

  const int64_t *sys_ptr =
      has_system_col ? sys_col.data_ptr<int64_t>() : nullptr;
  const int64_t *atom_ptr =
      has_atom_col ? atom_col.data_ptr<int64_t>() : nullptr;

  for (int64_t i = 0; i < total_atoms; ++i) {
    const int64_t s = sys_ptr ? sys_ptr[i] : 0;
    if (s < 0 || s >= nSystems) {
      throw std::runtime_error(
          "[MetatomicPotential] NC force sample system index out of range: " +
          std::to_string(s));
    }
    const int64_t a =
        atom_ptr ? atom_ptr[i] : next_atom[static_cast<size_t>(s)]++;
    if (a < 0 || a >= nAtoms) {
      throw std::runtime_error(
          "[MetatomicPotential] NC force sample atom index out of range: " +
          std::to_string(a));
    }
    const size_t flat_idx =
        static_cast<size_t>(s) * static_cast<size_t>(nAtoms) +
        static_cast<size_t>(a);
    if (seen[flat_idx]) {
      throw std::runtime_error("[MetatomicPotential] Duplicate (system, atom) "
                               "entry in NC force samples");
    }
    seen[flat_idx] = 1;
    double *dst = out_ptrs[static_cast<size_t>(s)] + a * 3;
    dst[0] = vals_acc[i][0];
    dst[1] = vals_acc[i][1];
    dst[2] = vals_acc[i][2];
  }

  return out;
}

std::string format_atom_indices(const torch::Tensor &atom_indices_above) {
  std::ostringstream ss;
  ss << "atoms at index [";
  auto n_report = std::min<int64_t>(10, atom_indices_above.size(0));
  for (int64_t i = 0; i < n_report; ++i) {
    if (i > 0)
      ss << ", ";
    ss << atom_indices_above[i].item<int32_t>();
  }
  ss << "]";
  if (atom_indices_above.size(0) > n_report) {
    ss << " and " << (atom_indices_above.size(0) - n_report) << " more";
  }
  return ss.str();
}

} // namespace

// --- MetatomicPotential::force ---

void MetatomicPotential::force(long nAtoms, const double *positions,
                               const int *atomicNrs, double *forces,
                               double *energy, double *variance,
                               const double *box) {
  // Serialize concurrent calls -- PyTorch model inference on the same
  // Module instance is not thread-safe
  std::lock_guard<std::mutex> lock(inference_mutex_);

  eonc::FPEGuard fpe_guard;

  if (!atomicNrs) {
    throw std::runtime_error(
        "[MetatomicPotential] `atomicNrs` must be provided.");
  }

  const bool use_nc = this->non_conservative_ && !this->nc_forces_key_.empty();
  const bool use_rotation =
      this->random_rotation_ || this->n_symmetry_rotations_ > 0;
  // n_symmetry_rotations averages; random_rotation alone is one rotated eval
  const long n_passes =
      this->n_symmetry_rotations_ > 0 ? this->n_symmetry_rotations_ : 1;

  auto f64_options =
      torch::TensorOptions().dtype(torch::kFloat64).device(torch::kCPU);
  std::vector<int32_t> types_vec(atomicNrs, atomicNrs + nAtoms);
  auto atomic_types_cpu =
      torch::tensor(types_vec, torch::TensorOptions().dtype(torch::kInt32));

  double energy_acc = 0.0;
  auto forces_acc = torch::zeros({nAtoms, 3}, f64_options);
  bool variance_set = false;

  for (long i_pass = 0; i_pass < n_passes; ++i_pass) {
    torch::Tensor R = torch::eye(
        3, torch::TensorOptions().dtype(this->dtype_).device(this->device_));
    if (use_rotation) {
      R = random_so3(this->device_, this->dtype_);
    }
    // R is applied to row vectors: pos' = pos @ R^T  (equiv. R @ pos for cols)
    auto R_cpu = R.to(torch::kCPU).to(torch::kFloat64);

    auto pos_cpu = torch::from_blob(const_cast<double *>(positions),
                                    {nAtoms, 3}, f64_options)
                       .clone();
    auto cell_cpu =
        torch::from_blob(const_cast<double *>(box), {3, 3}, f64_options)
            .clone();
    if (use_rotation) {
      pos_cpu = pos_cpu.matmul(R_cpu.transpose(0, 1));
      // Rotate cell vectors (rows) the same way
      cell_cpu = cell_cpu.matmul(R_cpu.transpose(0, 1));
    }

    std::vector<double> pos_buf(static_cast<size_t>(nAtoms) * 3);
    std::vector<double> cell_buf(9);
    std::memcpy(pos_buf.data(), pos_cpu.contiguous().data_ptr<double>(),
                pos_buf.size() * sizeof(double));
    std::memcpy(cell_buf.data(), cell_cpu.contiguous().data_ptr<double>(),
                9 * sizeof(double));

    auto torch_positions =
        torch::from_blob(pos_buf.data(), {nAtoms, 3}, f64_options)
            .to(this->dtype_)
            .to(this->device_)
            .set_requires_grad(!use_nc);

    auto torch_cell = torch::from_blob(cell_buf.data(), {3, 3}, f64_options)
                          .to(this->dtype_)
                          .to(this->device_);

    auto cell_norms = torch::norm(torch_cell, 2, /*dim=*/1);
    auto torch_pbc = cell_norms.abs() > 1e-9;
    bool periodic[3] = {torch_pbc[0].item<bool>(), torch_pbc[1].item<bool>(),
                        torch_pbc[2].item<bool>()};

    auto atomic_types = atomic_types_cpu.to(this->device_);

    auto system = torch::make_intrusive<metatomic_torch::SystemHolder>(
        atomic_types, torch_positions, torch_cell, torch_pbc);

    for (const auto &request : this->nl_requests_) {
      auto neighbors = this->computeNeighbors(request, nAtoms, pos_buf.data(),
                                              cell_buf.data(), periodic);
      metatomic_torch::register_autograd_neighbors(system, neighbors,
                                                   this->check_consistency_);
      system->add_neighbor_list(request, neighbors);
    }

    torch::Tensor forces_tensor;
    try {
      auto ivalue_output = this->model_.forward({
          std::vector<metatomic_torch::System>{system},
          evaluations_options_,
          this->check_consistency_,
      });
      auto dict_output = ivalue_output.toGenericDict();
      auto output_map = dict_output.at(this->energy_key_)
                            .toCustomClass<metatensor_torch::TensorMapHolder>();

      if (this->uncertainty_threshold_ > 0 && i_pass == 0) {
        try {
          if (dict_output.contains(this->energy_uncertainty_key_)) {
            auto uncertainty_map =
                dict_output.at(this->energy_uncertainty_key_)
                    .toCustomClass<metatensor_torch::TensorMapHolder>();
            auto uncertainty_block =
                metatensor_torch::TensorMapHolder::block_by_id(uncertainty_map,
                                                               0);
            auto flat_uncertainty =
                uncertainty_block->values().reshape({-1}).to(torch::kCPU);
            if (variance != nullptr && flat_uncertainty.numel() > 0) {
              try {
                *variance =
                    flat_uncertainty.to(torch::kFloat64).mean().item<double>();
                variance_set = true;
              } catch (...) {
                QUILL_LOG_DEBUG(m_log,
                                "[MetatomicPotential] Failed to compute mean "
                                "uncertainty for variance.");
              }
            }
            auto atoms_above_threshold =
                flat_uncertainty > this->uncertainty_threshold_;
            if (torch::any(atoms_above_threshold).item<bool>()) {
              auto samples = uncertainty_block->samples();
              auto atom_indices_all = samples->column("atom").to(torch::kCPU);
              auto atom_indices_above =
                  atom_indices_all.index({atoms_above_threshold});
              QUILL_LOG_WARNING(
                  m_log,
                  "[MetatomicPotential] The uncertainty on atomic energies for "
                  "{} are larger than the threshold of {}. (Key: {}) Be "
                  "careful "
                  "when analyzing the results, and consider retraining the "
                  "model to better describe these configurations.",
                  format_atom_indices(atom_indices_above),
                  this->uncertainty_threshold_, this->energy_uncertainty_key_);
            }
          }
        } catch (const std::exception &e) {
          QUILL_LOG_WARNING(m_log,
                            "[MetatomicPotential] Failed to check {}: {}",
                            this->energy_uncertainty_key_, e.what());
        }
      }

      auto energy_block =
          metatensor_torch::TensorMapHolder::block_by_id(output_map, 0);
      auto energy_tensor = energy_block->values();
      energy_acc += energy_tensor.sum().item<double>();

      if (use_nc) {
        auto nc_map = dict_output.at(this->nc_forces_key_)
                          .toCustomClass<metatensor_torch::TensorMapHolder>();
        forces_tensor = extract_nc_forces_batch(nc_map, 1, nAtoms)[0];
      } else {
        energy_tensor.backward(torch::ones_like(energy_tensor));
        auto positions_grad = system->positions().grad();
        forces_tensor =
            positions_grad.defined()
                ? (-positions_grad).to(torch::kCPU).to(torch::kFloat64)
                : torch::zeros({nAtoms, 3}, f64_options);
      }
    } catch (const std::exception &e) {
      QUILL_LOG_ERROR(m_log, "[MetatomicPotential] Model evaluation failed: {}",
                      e.what());
      throw;
    }

    // Rotate forces back to original frame: F = F' @ R  (since pos' = pos @
    // R^T)
    if (use_rotation) {
      forces_tensor = forces_tensor.matmul(R_cpu);
    }
    forces_acc += forces_tensor;
  }

  const double inv_n = 1.0 / static_cast<double>(n_passes);
  *energy = energy_acc * inv_n;
  forces_acc = forces_acc * inv_n;
  static_cast<void>(variance_set);

  std::memcpy(forces, forces_acc.contiguous().data_ptr<double>(),
              nAtoms * 3 * sizeof(double));
}

// --- MetatomicPotential::computeNeighbors (helper) ---

metatensor_torch::TensorBlock MetatomicPotential::computeNeighbors(
    metatomic_torch::NeighborListOptions request, long nAtoms,
    const double *positions, const double *box, const bool periodic[3]) {

  auto cutoff = request->engine_cutoff(m_metatomic_opts.length_unit);

  // Zero-init so vesin 0.6 skin/n_threads stay 0 when compiling against 0.6
  // headers (must match linked libvesin — pin vesin>=0.6 for metatomic builds).
  VesinOptions options{};
  options.cutoff = cutoff;
  options.full = request->full_list();
  options.sorted = false;
  options.return_shifts = true;
  options.return_distances = false; // we don't need distances
  options.return_vectors = true;    // metatomic uses vectors for autograd

  auto owned_list = std::make_unique<VesinNeighborList>();
  VesinNeighborList *vesin_neighbor_list = owned_list.get();

  VesinDevice cpu{VesinCPU, 0};
  const char *error_message = nullptr;
  int status = vesin_neighbors(reinterpret_cast<const double (*)[3]>(positions),
                               static_cast<size_t>(nAtoms),
                               reinterpret_cast<const double (*)[3]>(box),
                               const_cast<bool *>(periodic), cpu, options,
                               vesin_neighbor_list, &error_message);

  if (status != EXIT_SUCCESS) {
    std::string err_str = "vesin_neighbors failed";
    if (error_message != nullptr) {
      err_str += ": " + std::string(error_message);
    } else {
      err_str += " (no message; vesin header/lib ABI mismatch? need vesin>=0.6 "
                 "with matching engine)";
    }
    throw std::runtime_error(err_str);
  }

  // Convert from vesin to metatomic format
  auto n_pairs = static_cast<int64_t>(vesin_neighbor_list->length);
  auto labels_options_cpu =
      torch::TensorOptions().dtype(torch::kInt32).device(torch::kCPU);

  auto pair_samples_values = torch::empty({n_pairs, 5}, labels_options_cpu);
  auto pair_samples_values_ptr = pair_samples_values.accessor<int32_t, 2>();
  for (int64_t i = 0; i < n_pairs; i++) {
    pair_samples_values_ptr[i][0] =
        static_cast<int32_t>(vesin_neighbor_list->pairs[i][0]);
    pair_samples_values_ptr[i][1] =
        static_cast<int32_t>(vesin_neighbor_list->pairs[i][1]);
    pair_samples_values_ptr[i][2] = vesin_neighbor_list->shifts[i][0];
    pair_samples_values_ptr[i][3] = vesin_neighbor_list->shifts[i][1];
    pair_samples_values_ptr[i][4] = vesin_neighbor_list->shifts[i][2];
  }

  // Custom deleter to free vesin's memory when the torch tensor is destroyed
  auto *raw_list = owned_list.release();
  auto deleter = [raw_list](void *) {
    vesin_free(raw_list);
    std::unique_ptr<VesinNeighborList> reclaim(raw_list);
  };
  vesin_neighbor_list = raw_list;

  auto pair_vectors = torch::from_blob(
      vesin_neighbor_list->vectors, {n_pairs, 3, 1}, deleter,
      torch::TensorOptions().dtype(torch::kFloat64).device(torch::kCPU));

  auto neighbor_samples = torch::make_intrusive<metatensor_torch::LabelsHolder>(
      std::vector<std::string>{"first_atom", "second_atom", "cell_shift_a",
                               "cell_shift_b", "cell_shift_c"},
      pair_samples_values.to(this->device_));

  auto labels_options_dev =
      torch::TensorOptions().dtype(torch::kInt32).device(this->device_);
  auto neighbor_component =
      torch::make_intrusive<metatensor_torch::LabelsHolder>(
          "xyz", torch::tensor({0, 1, 2}, labels_options_dev).reshape({3, 1}));
  auto neighbor_properties =
      torch::make_intrusive<metatensor_torch::LabelsHolder>(
          "distance", torch::zeros({1, 1}, labels_options_dev));

  return torch::make_intrusive<metatensor_torch::TensorBlockHolder>(
      pair_vectors.to(this->dtype_).to(this->device_), neighbor_samples,
      std::vector<metatensor_torch::Labels>{neighbor_component},
      neighbor_properties);
}

// --- MetatomicPotential::forceBatch ---
// Evaluates N systems through a single shared model instance. For nSystems > 1,
// uses native batched model.forward({sys0..sysN}) with full parity for
// non-conservative forces, SO(3) rotations, and per-system uncertainties, and
// falls back to sequential force() if batched forward throws.

void MetatomicPotential::forceBatch(long nSystems, long nAtoms,
                                    const double *const *positions,
                                    const int *const *atomicNrs,
                                    double *const *forces, double *energies,
                                    double *variances,
                                    const double *const *boxes) {
  if (nSystems > 1) {
    try {
      forceBatchNative(nSystems, nAtoms, positions, atomicNrs, forces, energies,
                       variances, boxes);
      ++batch_native_count_;
      for (long s = 0; s < nSystems; s++)
        recordForceCall();
      return;
    } catch (const std::exception &e) {
      ++batch_fallback_count_;
      last_batch_fallback_error_ = e.what();
      QUILL_LOG_WARNING(m_log,
                        "[MetatomicPotential] batched forward failed ({}); "
                        "falling back to sequential force()",
                        e.what());
    }
  }
  for (long s = 0; s < nSystems; s++) {
    double var = 0;
    force(nAtoms, positions[s], atomicNrs[s], forces[s], &energies[s], &var,
          boxes[s]);
    if (variances)
      variances[s] = var;
    recordForceCall();
  }
}

void MetatomicPotential::forceBatchNative(long nSystems, long nAtoms,
                                          const double *const *positions,
                                          const int *const *atomicNrs,
                                          double *const *forces,
                                          double *energies, double *variances,
                                          const double *const *boxes) {
  std::lock_guard<std::mutex> lock(inference_mutex_);

  eonc::FPEGuard fpe_guard;

  if (!atomicNrs) {
    throw std::runtime_error(
        "[MetatomicPotential] `atomicNrs` must be provided.");
  }
  for (long s = 0; s < nSystems; ++s) {
    if (!atomicNrs[s]) {
      throw std::runtime_error(
          "[MetatomicPotential] `atomicNrs` must be provided.");
    }
  }

  const bool use_nc = this->non_conservative_ && !this->nc_forces_key_.empty();
  const bool use_rotation =
      this->random_rotation_ || this->n_symmetry_rotations_ > 0;
  const long n_passes =
      this->n_symmetry_rotations_ > 0 ? this->n_symmetry_rotations_ : 1;

  auto f64_options =
      torch::TensorOptions().dtype(torch::kFloat64).device(torch::kCPU);

  std::vector<torch::Tensor> atomic_types_dev;
  atomic_types_dev.reserve(static_cast<size_t>(nSystems));
  for (long s = 0; s < nSystems; ++s) {
    std::vector<int32_t> types_vec(atomicNrs[s], atomicNrs[s] + nAtoms);
    atomic_types_dev.push_back(
        torch::tensor(types_vec, torch::TensorOptions().dtype(torch::kInt32))
            .to(this->device_));
  }

  // Pre-draw SO(3) matrices in (system, pass) order so a fixed seed matches
  // nSystems sequential force() calls.
  std::vector<std::vector<torch::Tensor>> rotations_cpu;
  if (use_rotation) {
    rotations_cpu.resize(static_cast<size_t>(nSystems));
    for (long s = 0; s < nSystems; ++s) {
      rotations_cpu[static_cast<size_t>(s)].reserve(
          static_cast<size_t>(n_passes));
      for (long i_pass = 0; i_pass < n_passes; ++i_pass) {
        auto R = random_so3(this->device_, this->dtype_);
        rotations_cpu[static_cast<size_t>(s)].push_back(
            R.to(torch::kCPU).to(torch::kFloat64));
      }
    }
  }

  std::vector<double> energy_acc(static_cast<size_t>(nSystems), 0.0);
  std::vector<torch::Tensor> forces_acc;
  forces_acc.reserve(static_cast<size_t>(nSystems));
  for (long s = 0; s < nSystems; ++s) {
    forces_acc.push_back(torch::zeros({nAtoms, 3}, f64_options));
  }

  if (variances) {
    for (long s = 0; s < nSystems; ++s) {
      variances[s] = 0.0;
    }
  }

  for (long i_pass = 0; i_pass < n_passes; ++i_pass) {
    std::vector<metatomic_torch::System> systems;
    systems.reserve(static_cast<size_t>(nSystems));

    for (long s = 0; s < nSystems; ++s) {
      auto pos_cpu = torch::from_blob(const_cast<double *>(positions[s]),
                                      {nAtoms, 3}, f64_options)
                         .clone();
      auto cell_cpu =
          torch::from_blob(const_cast<double *>(boxes[s]), {3, 3}, f64_options)
              .clone();
      if (use_rotation) {
        const auto &R_cpu =
            rotations_cpu[static_cast<size_t>(s)][static_cast<size_t>(i_pass)];
        pos_cpu = pos_cpu.matmul(R_cpu.transpose(0, 1));
        cell_cpu = cell_cpu.matmul(R_cpu.transpose(0, 1));
      }
      pos_cpu = pos_cpu.contiguous();
      cell_cpu = cell_cpu.contiguous();

      auto torch_positions =
          pos_cpu
              .to(this->device_, this->dtype_, /*non_blocking=*/false,
                  /*copy=*/true)
              .set_requires_grad(!use_nc);

      auto torch_cell = cell_cpu.to(this->device_, this->dtype_,
                                    /*non_blocking=*/false, /*copy=*/true);

      auto cell_norms = torch::norm(torch_cell, 2, /*dim=*/1);
      auto torch_pbc = cell_norms.abs() > 1e-9;
      bool periodic[3] = {torch_pbc[0].item<bool>(), torch_pbc[1].item<bool>(),
                          torch_pbc[2].item<bool>()};

      auto system = torch::make_intrusive<metatomic_torch::SystemHolder>(
          atomic_types_dev[static_cast<size_t>(s)], torch_positions, torch_cell,
          torch_pbc);

      for (const auto &request : this->nl_requests_) {
        auto neighbors =
            this->computeNeighbors(request, nAtoms, pos_cpu.data_ptr<double>(),
                                   cell_cpu.data_ptr<double>(), periodic);
        metatomic_torch::register_autograd_neighbors(system, neighbors,
                                                     this->check_consistency_);
        system->add_neighbor_list(request, neighbors);
      }

      systems.push_back(system);
    }

    std::vector<torch::Tensor> pass_forces;
    try {
      auto ivalue_output = this->model_.forward({
          systems,
          evaluations_options_,
          this->check_consistency_,
      });
      auto dict_output = ivalue_output.toGenericDict();
      auto output_map = dict_output.at(this->energy_key_)
                            .toCustomClass<metatensor_torch::TensorMapHolder>();

      if (this->uncertainty_threshold_ > 0 && i_pass == 0) {
        try {
          if (dict_output.contains(this->energy_uncertainty_key_)) {
            auto uncertainty_map =
                dict_output.at(this->energy_uncertainty_key_)
                    .toCustomClass<metatensor_torch::TensorMapHolder>();
            auto uncertainty_block =
                metatensor_torch::TensorMapHolder::block_by_id(uncertainty_map,
                                                               0);
            auto uq_samples = uncertainty_block->samples();
            auto uq_vals = uncertainty_block->values().detach().to(torch::kCPU);
            const int64_t uq_count = uq_samples->count();
            if (uq_count > 0 && uq_vals.numel() > 0) {
              auto uq_rows = uq_vals.reshape({uq_count, -1});
              auto sys_col = uq_samples->column("system").to(torch::kCPU);
              auto atom_col = uq_samples->column("atom").to(torch::kCPU);
              for (long s = 0; s < nSystems; ++s) {
                auto mask = (sys_col == s);
                auto sys_uq_rows = uq_rows.index({mask});
                auto sys_uq_flat = sys_uq_rows.reshape({-1});
                if (variances != nullptr && sys_uq_flat.numel() > 0) {
                  try {
                    variances[s] =
                        sys_uq_flat.to(torch::kFloat64).mean().item<double>();
                  } catch (...) {
                    QUILL_LOG_DEBUG(
                        m_log,
                        "[MetatomicPotential] Failed to compute mean "
                        "uncertainty for system {}.",
                        s);
                  }
                }
                if (sys_uq_rows.size(0) > 0) {
                  auto atoms_above =
                      (sys_uq_rows > this->uncertainty_threshold_)
                          .any(/*dim=*/1);
                  if (torch::any(atoms_above).item<bool>()) {
                    auto atom_indices_above =
                        atom_col.index({mask}).index({atoms_above});
                    QUILL_LOG_WARNING(
                        m_log,
                        "[MetatomicPotential] System {}: the uncertainty on "
                        "atomic energies for {} are larger than the threshold "
                        "of {}. (Key: {}) Be careful when analyzing the "
                        "results, and consider retraining the model to better "
                        "describe these configurations.",
                        s, format_atom_indices(atom_indices_above),
                        this->uncertainty_threshold_,
                        this->energy_uncertainty_key_);
                  }
                }
              }
            }
          }
        } catch (const std::exception &e) {
          QUILL_LOG_WARNING(m_log, "[MetatomicPotential] Failed to check {}: {}",
                            this->energy_uncertainty_key_, e.what());
        }
      }

      // Extract per-system energies by matching the "system" sample column for
      // both per-atom (["system", "atom"]) and per-system (["system"]) outputs.
      auto energy_block =
          metatensor_torch::TensorMapHolder::block_by_id(output_map, 0);
      auto energy_values = energy_block->values();
      auto samples = energy_block->samples();
      const int64_t n_energy_samples = samples->count();
      if (n_energy_samples == 0) {
        throw std::runtime_error(
            "[MetatomicPotential] Empty energy output in batched forward");
      }
      auto system_col = samples->column("system").to(torch::kCPU);
      auto row_energies = energy_values.detach()
                              .reshape({n_energy_samples, -1})
                              .to(torch::kCPU);
      for (long s = 0; s < nSystems; ++s) {
        auto mask = (system_col == s);
        auto sys_e = row_energies.index({mask});
        if (sys_e.numel() == 0) {
          throw std::runtime_error(
              "[MetatomicPotential] Missing energy output for system " +
              std::to_string(s));
        }
        energy_acc[static_cast<size_t>(s)] += sys_e.sum().item<double>();
      }

      if (use_nc) {
        auto nc_map = dict_output.at(this->nc_forces_key_)
                          .toCustomClass<metatensor_torch::TensorMapHolder>();
        pass_forces = extract_nc_forces_batch(nc_map, nSystems, nAtoms);
      } else {
        energy_values.sum().backward();
        pass_forces.resize(static_cast<size_t>(nSystems));
        for (long s = 0; s < nSystems; ++s) {
          auto positions_grad =
              systems[static_cast<size_t>(s)]->positions().grad();
          pass_forces[static_cast<size_t>(s)] =
              positions_grad.defined()
                  ? (-positions_grad).to(torch::kCPU).to(torch::kFloat64)
                  : torch::zeros({nAtoms, 3}, f64_options);
        }
      }
    } catch (const std::exception &e) {
      QUILL_LOG_ERROR(
          m_log, "[MetatomicPotential] Batched model evaluation failed: {}",
          e.what());
      throw;
    }

    for (long s = 0; s < nSystems; ++s) {
      if (use_rotation) {
        const auto &R_cpu =
            rotations_cpu[static_cast<size_t>(s)][static_cast<size_t>(i_pass)];
        pass_forces[static_cast<size_t>(s)] =
            pass_forces[static_cast<size_t>(s)].matmul(R_cpu);
      }
      forces_acc[static_cast<size_t>(s)] += pass_forces[static_cast<size_t>(s)];
    }
  }

  const double inv_n = 1.0 / static_cast<double>(n_passes);
  for (long s = 0; s < nSystems; ++s) {
    energies[s] = energy_acc[static_cast<size_t>(s)] * inv_n;
    forces_acc[static_cast<size_t>(s)] *= inv_n;
    std::memcpy(
        forces[s],
        forces_acc[static_cast<size_t>(s)].contiguous().data_ptr<double>(),
        static_cast<size_t>(nAtoms) * 3 * sizeof(double));
  }
}
