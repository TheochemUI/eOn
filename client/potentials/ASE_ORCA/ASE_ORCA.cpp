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

#include "eon/potentials/ASE_ORCA/ASE_ORCA.h"
#include "eon/EnvHelpers.hpp"
#include "eon/EonLogger.h"
#include "eon/Parameters.h"
#include "eon/PyGuard.h"
#include "eon/fpe_handler.h"

#include <atomic>
#include <format>
#include <stdexcept>
#include <string>
#include <system_error>

#ifdef _WIN32
#include <process.h>
#else
#include <unistd.h>
#endif

namespace {

std::filesystem::path makeAseWorkDir(const char *prefix) {
  static std::atomic<long> instanceCount{0};
#ifdef _WIN32
  const long pid = static_cast<long>(_getpid());
#else
  const long pid = static_cast<long>(getpid());
#endif
  std::error_code ec;
  auto dir = std::filesystem::temp_directory_path(ec);
  if (ec) {
    throw std::runtime_error(std::format(
        "ASE-ORCA: cannot resolve temp directory: {}", ec.message()));
  }
  dir /= std::format("{}_{}_{}", prefix, pid, instanceCount.fetch_add(1));
  std::filesystem::create_directories(dir, ec);
  if (ec) {
    throw std::runtime_error(
        std::format("ASE-ORCA: cannot create work directory {}: {}",
                    dir.string(), ec.message()));
  }
  return dir;
}

} // namespace

ASEOrcaPot::ASEOrcaPot(const eonc::Parameters &a_params)
    : eonc::Potential(eonc::PotType::ASE_ORCA, a_params) {
  using namespace pybind11::literals;
  eonc::ensure_interpreter();
  py::gil_scoped_acquire gil;
  counter = 0;
  py::module_ sys = py::module_::import("sys");
  // Fix for gh-184, see
  // https://github.com/numpy/numpy/issues/20504#issuecomment-985542508
  eonc::FPEHandler fpeh;
  fpeh.eat_fpe();
  ase = py::module_::import("ase");
  fpeh.restore_fpe();
  py::module_ ase_orca = py::module_::import("ase.calculators.orca");
  py::module_ psutil = py::module_::import("psutil");
  std::string orcpth = eonc::helpers::get_value_from_env_or_param(
      "ORCA_COMMAND", a_params.ase_orca_options().path, "", "", true);
  std::string orca_simpleinput = eonc::helpers::get_value_from_env_or_param(
      "ORCA_SIMPLEINPUT", a_params.ase_orca_options().simpleinput,
      "ENGRAD HF-3c",
      "Using ENGRAD HF-3c as a default input, set simpleinput or the "
      "environment variable ORCA_SIMPLEINPUT.\n");

  // Set up ORCA profile and calculator
  py::object OrcaProfile = ase_orca.attr("OrcaProfile");
  py::object ORCA = ase_orca.attr("ORCA");
  size_t nproc{0};

  if (a_params.ase_orca_options().nproc == "auto") {
    nproc = py::cast<int>(psutil.attr("cpu_count")(false));
  } else {
    nproc = std::stoi(a_params.ase_orca_options().nproc);
  }

  // One directory per calculator instance so two LocalInProcess jobs in
  // the same cwd do not share ORCA scratch and output files.
  workDir = makeAseWorkDir("eon_ase_orca");

  try {
    this->calc =
        ORCA("profile"_a = OrcaProfile(py::str(orcpth)),
             "orcasimpleinput"_a = orca_simpleinput,
             "orcablocks"_a = py::str(std::format("%pal nprocs {} end", nproc)),
             "charge"_a = a_params.ase_orca_options().charge,
             "mult"_a = a_params.ase_orca_options().multiplicity,
             "directory"_a = workDir.string());
  } catch (...) {
    std::error_code ec;
    std::filesystem::remove_all(workDir, ec);
    workDir.clear();
    throw;
  }
};

ASEOrcaPot::~ASEOrcaPot() {
  QUILL_LOG_INFO(eonc::log::get(), "[ASEOrca] called potential {} times",
                 counter);
  if (!workDir.empty()) {
    std::error_code ec;
    std::filesystem::remove_all(workDir, ec);
  }
}

void ASEOrcaPot::force(long nAtoms, const double *R, const int *atomicNrs,
                       double *F, double *U, double *variance,
                       const double *box) {
  using namespace pybind11::literals;
  if (variance != nullptr) {
    *variance = 0.0;
  }
  py::gil_scoped_acquire gil;
  try {
    const Eigen::Map<const AtomMatrix> positions(R, nAtoms, 3);
    const Eigen::Map<const RotationMatrix> boxx(box);
    const Eigen::Map<const Eigen::VectorXi> atmnmrs(atomicNrs, nAtoms);
    py::object atoms = this->ase.attr("Atoms")(
        "symbols"_a = atmnmrs, "positions"_a = positions, "cell"_a = boxx);
    atoms.attr("set_calculator")(this->calc);
    atoms.attr("set_pbc")(std::tuple<bool, bool, bool>(false, false, false));
    double py_e = py::cast<double>(atoms.attr("get_potential_energy")());
    Eigen::MatrixXd py_force =
        py::cast<Eigen::MatrixXd>(atoms.attr("get_forces")());

    // Populate the output parameters
    *U = py_e;
    for (long i = 0; i < nAtoms; ++i) {
      F[3 * i] = py_force(i, 0);
      F[3 * i + 1] = py_force(i, 1);
      F[3 * i + 2] = py_force(i, 2);
    }
  } catch (py::error_already_set &e) {
    throw std::runtime_error(std::string("ASE-ORCA Python error: ") + e.what());
  } catch (const std::exception &e) {
    throw std::runtime_error(std::string("ASE-ORCA C++ exception: ") +
                             e.what());
  }

  counter++;
  return;
}
