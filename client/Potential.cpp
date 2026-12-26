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
#include "eon/CellEdges.h"
#include "eon/EonLogger.h"
#include <cctype>
#include <csignal>
#include <cstdint>
#include <ctime>
#include <initializer_list>
#include <limits>
#include <memory>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "eon/HelperFunctions.h"
#include "eon/Parameters.h"
#include "eon/Potential.h"
#include "eon/Runtime.h"

#ifdef WITH_CATLEARN
#include "eon/potentials/CatLearnPot/CatLearnPot.h"
#endif

#include "eon/potentials/ExtPot/ExtPot.h"
#include "eon/potentials/PluginLoader.h"
#include "eon/potentials/RgpotAdapter/RgpotAdapter.h"
#include "rgpot/EMT/EMTPot.hpp"
#include "rgpot/LennardJones/LJClusterPot.hpp"
#include "rgpot/LennardJones/LJPot.hpp"
#include "rgpot/Morse/MorsePot.hpp"
#include "rgpot/ZBL/ZBLPot.hpp"
// An rgpot that has GPRPot always builds it: libgpridge is opened at run
// time, so there is no feature macro to test.
#if defined(__has_include) && __has_include("rgpot/GPRPot/GPRPot.hpp")
#include "rgpot/GPRPot/GPRPot.hpp"
#define EON_RGPOT_HAS_GPR
#endif
#ifdef RGPOT_HAS_DFTD3
#include "rgpot/D3Pot/D3Pot.hpp"
#endif
#ifdef RGPOT_HAS_DFTD4
#include "rgpot/D4Pot/D4Pot.hpp"
#endif
#ifdef RGPOT_HAS_EXPR
#include "rgpot/ExprPot/ExprPot.hpp"
#endif
#include "rgpot/MOPACPot/MOPACPot.hpp"
#include "rgpot/fortran/FortranPots.hpp"
#ifndef IS_WINDOWS
#include "eon/potentials/SocketNWChem/SocketNWChemPot.h"
#ifdef WITH_RGPOT
#include "eon/potentials/Rgpot/RgpotPot.h"
#endif
#endif

// Fortran potentials: always compiled, loaded at runtime via dlopen

#ifdef EMBED_PYTHON
#ifdef WITH_ASE_POT
#include "eon/potentials/ASE/ASE.h"
#endif
#endif

#ifdef EONMPI
#include "eon/potentials/MPIPot/MPIPot.h"
#endif

#include "eon/potentials/LAMMPS/LAMMPSPot.h"

#ifndef _WIN32
#ifdef WITH_VASP
#include "eon/potentials/VASP/VASP.h"
#endif
#endif

#ifdef WITH_AMS
#include "eon/potentials/AMS/AMS.h"
#include "eon/potentials/AMS_IO/AMS_IO.h"
#endif

#ifdef WITH_ASE_ORCA
#include "eon/potentials/ASE_ORCA/ASE_ORCA.h"
#endif

#ifdef WITH_ASE_NWCHEM
#include "eon/potentials/ASE_NWCHEM/ASE_NWCHEM.h"
#endif

#ifdef WITH_METATOMIC
#include "eon/potentials/Metatomic/MetatomicPotential.h"
#endif

#ifdef WITH_WATER
#include "rgpot/Water/WaterPots.hpp"
#endif

// Should respect Fortran availability

#ifdef WITH_XTB
#include "rgpot/XTBPot/XTBPot.hpp"
#endif

#include <cmath>
#include <limits>
#include <stdexcept>

std::tuple<double, AtomMatrix> eonc::Potential::get_ef(const AtomMatrix &pos,
                                                       const VectorXi &atmnrs,
                                                       const Matrix3d &box) {
  double energy{std::numeric_limits<double>::infinity()};
  long nAtoms = static_cast<long>(pos.rows());
  AtomMatrix forces{MatrixXd::Zero(nAtoms, 3)};
  double var{0}; // no variance for true potentials
  const auto n = static_cast<size_t>(nAtoms);
  const Matrix3d cell =
      forwardsStoredCell() ? box : turnNegativeEdges(box).cell;
  this->force(std::span<const double>(pos.data(), n * 3),
              std::span<const int>(atmnrs.data(), n),
              std::span<double>(forces.data(), n * 3), &energy, &var,
              std::span<const double>(cell.data(), 9));
  recordForceCall();
  if (!std::isfinite(energy) || !forces.allFinite()) {
    throw std::runtime_error("Potential::get_ef: non-finite energy or forces");
  }

  return std::make_tuple(energy, forces);
}

namespace eonc::helpers {
namespace {

std::string lower_copy(std::string s) {
  for (char &c : s) {
    c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
  }
  return s;
}

// A pair config with [Potential] pair_cutoff and pair_switch_width applied.
// A cutoff of 0 keeps the config's own. An rgpot older than the C^2 switch
// has no switch_width member; it accepts only width 0.
template <class Config> Config pair_config(const Parameters &params) {
  Config cfg{};
  const double cutoff = params.potential_options().pairCutoff;
  if (!(cutoff >= 0.0) || !std::isfinite(cutoff)) {
    throw std::runtime_error(
        "[Potential] pair_cutoff must be a finite length, or 0 for the "
        "potential's own cutoff");
  }
  if (cutoff > 0.0) {
    cfg.cutoff = cutoff;
  }
  const double width = params.potential_options().pairSwitchWidth;
  if constexpr (requires { cfg.switch_width; }) {
    cfg.switch_width = width;
  } else if (width != 0.0) {
    throw std::runtime_error(
        "[Potential] pair_switch_width needs an rgpot whose pair configs "
        "carry switch_width");
  }
  return cfg;
}

#ifdef EON_RGPOT_HAS_GPR
// The enumerator that a word of [GPRPot] names, in any case.
template <class Enum>
Enum gpr_choice(const char *key, const std::string &value,
                std::initializer_list<std::pair<const char *, Enum>> choices) {
  const std::string word = lower_copy(value);
  std::string known;
  for (const auto &[name, choice] : choices) {
    if (word == name) {
      return choice;
    }
    known += known.empty() ? "" : ", ";
    known += name;
  }
  throw std::runtime_error(std::string("[GPRPot] ") + key + " = " + value +
                           " is not one of " + known);
}

// GPRPot itself refuses numbers out of range and keys that exclude each
// other.
rgpot::GPRConfig gpr_config(const Parameters &params) {
  const auto &o = params.gpr_pot_options();
  if (o.max_iterations < 1) {
    throw std::runtime_error("[GPRPot] max_iterations must be at least 1");
  }
  return rgpot::GPRConfig{
      .model_path = o.model_path,
      .training_path = o.training_path,
      .library_path = o.library_path,
      .process = gpr_choice<rgpot::GPRProcess>(
          "process", o.process,
          {{"gaussian", rgpot::GPRProcess::Gaussian},
           {"student_t", rgpot::GPRProcess::StudentT}}),
      .fit_objective = gpr_choice<rgpot::GPRFitObjective>(
          "fit_objective", o.fit_objective,
          {{"maximum_a_posteriori", rgpot::GPRFitObjective::MaximumAPosteriori},
           {"marginal_likelihood",
            rgpot::GPRFitObjective::MarginalLikelihood}}),
      .prior_mean = gpr_choice<rgpot::GPRPriorMean>(
          "prior_mean", o.prior_mean,
          {{"constant", rgpot::GPRPriorMean::Constant},
           {"zbl", rgpot::GPRPriorMean::ZBL},
           {"morse", rgpot::GPRPriorMean::Morse}}),
      .likelihood_noise_variance = o.likelihood_noise_variance,
      .max_iterations = static_cast<std::uint32_t>(o.max_iterations),
      .function_tolerance = o.function_tolerance,
      .solution_tolerance = o.solution_tolerance,
      .student_t_shape = o.student_t_shape,
      .student_t_scale = o.student_t_scale,
      .frozen_activation_radius = o.frozen_activation_radius,
      .rff_features = o.rff_features,
      .rff_force_tolerance_fraction = o.rff_force_tolerance_fraction,
      .use_rigid_null_deflation = o.use_rigid_null_deflation,
      .posterior_solver = gpr_choice<rgpot::GPRPosteriorSolver>(
          "posterior_solver", o.posterior_solver,
          {{"library_default", rgpot::GPRPosteriorSolver::LibraryDefault},
           {"hs_svd", rgpot::GPRPosteriorSolver::HsSvd},
           {"cholesky", rgpot::GPRPosteriorSolver::Cholesky}}),
      .jitter_variance = o.jitter_variance,
      .answer_outside_support = o.answer_outside_support,
      .predict_variance = o.predict_variance,
  };
}
#endif

#ifdef RGPOT_HAS_EXPR
#ifdef RGPOT_HAS_DFTD3
rgpot::D3Damping d3_damping_from_params(const Parameters &params) {
  rgpot::D3Damping damp = rgpot::D3Damping::BJ;
  if (lower_copy(params.dftd_options().d3_damping) == "zero") {
    damp = rgpot::D3Damping::Zero;
  }
  return damp;
}
#endif

std::unique_ptr<rgpot::PotentialBase> make_expr_term(const std::string &raw,
                                                     const Parameters &params) {
  const std::string name = lower_copy(raw);
  if (name == "lj") {
    return std::make_unique<rgpot::LJPot>(pair_config<rgpot::LJConfig>(params));
  }
  if (name == "ljcluster") {
    return std::make_unique<rgpot::LJClusterPot>(
        pair_config<rgpot::LJClusterConfig>(params));
  }
  if (name == "morse" || name == "morse_pt") {
    return std::make_unique<rgpot::MorsePot>(
        pair_config<rgpot::MorseConfig>(params));
  }
  if (name == "zbl") {
    return std::make_unique<rgpot::ZBLPot>(rgpot::ZBLConfig{
        .cut_inner = params.zbl_options().cut_inner,
        .cut_global = params.zbl_options().cut_global,
    });
  }
#ifdef RGPOT_HAS_DFTD3
  if (name == "d3" || name == "dftd3") {
    return std::make_unique<rgpot::D3Pot>(rgpot::D3Config{
        .damping = d3_damping_from_params(params),
        .functional = params.dftd_options().functional,
        .atm = params.dftd_options().atm,
    });
  }
#endif
#ifdef RGPOT_HAS_DFTD4
  if (name == "d4" || name == "dftd4") {
    return std::make_unique<rgpot::D4Pot>(rgpot::D4Config{
        .functional = params.dftd_options().functional,
        .charge = params.dftd_options().d4_charge,
        .atm = params.dftd_options().atm,
    });
  }
#endif
  if (name == "mopac") {
    return std::make_unique<rgpot::MOPACPot>(rgpot::MOPACPot::Config{
        .charge = params.mopac_options().charge,
        .spin = params.mopac_options().spin,
        .model = params.mopac_options().model,
        .engine_path = params.mopac_options().engine_path,
    });
  }
  throw std::runtime_error(
      "ExprPot unknown term '" + raw +
      "' (lj, ljcluster, morse, zbl, d3/dftd3, d4/dftd4, mopac)");
}

std::vector<rgpot::ExprPot::Term> parse_expr_terms(const Parameters &params) {
  std::vector<rgpot::ExprPot::Term> terms;
  std::string buf = params.expr_options().terms;
  std::string token;
  auto flush = [&]() {
    while (!token.empty() &&
           std::isspace(static_cast<unsigned char>(token.front()))) {
      token.erase(token.begin());
    }
    while (!token.empty() &&
           std::isspace(static_cast<unsigned char>(token.back()))) {
      token.pop_back();
    }
    if (!token.empty()) {
      terms.emplace_back(token, make_expr_term(token, params));
      token.clear();
    }
  };
  for (char c : buf) {
    if (c == ',') {
      flush();
    } else {
      token.push_back(c);
    }
  }
  flush();
  if (terms.empty()) {
    throw std::runtime_error(
        "ExprPot needs [ExprPot] terms (comma-separated names used in "
        "expression)");
  }
  return terms;
}
#endif

} // namespace

std::unique_ptr<Potential> makePotential(const Parameters &params) {
  return makePotential(params.potential_options().potential, params);
}
std::shared_ptr<Potential> makeImagePotential(const Potential &pot,
                                              const Parameters &params) {
  PotentialConstructionScope scope(pot.registry());
  if (auto cloned = pot.clonePotential()) {
    return cloned;
  }
  if (const auto *source = dynamic_cast<const RgpotImageProvider *>(&pot)) {
    if (auto image = source->makeImage(params)) {
      return image;
    }
  }
  return sharePotential(makePotential(pot.getType(), params));
}
std::unique_ptr<Potential>
makePotential(PotType ptype, const Parameters &params, Runtime &runtime) {
  PotentialConstructionScope scope(runtime.pots());
  runtime.plugins().add_config_paths(params.potential_options().potentialsPath);
  return makePotential(ptype, params);
}
std::unique_ptr<Potential> makePotential(PotType ptype,
                                         const Parameters &params) {
  // Inject config-file path before any potential constructor runs.
  // Called on every code path including Job::Job which uses this overload.
  PluginLoader::instance().add_config_paths(
      params.potential_options().potentialsPath);
  switch (ptype) {
  // TODO: Every potential must know their own type
  case PotType::EMT: {
    return makeRgpot<rgpot::EMTPot>(
        PotType::EMT, params,
        rgpot::EMTConfig{.rasmussen = params.potential_options().EMTRasmussen});
    break;
  }
  case PotType::EXT_POT: {
    return (std::make_unique<ExtPot>(params));
    break;
  }
  case PotType::LJ: {
    return makeRgpot<rgpot::LJPot>(PotType::LJ, params,
                                   pair_config<rgpot::LJConfig>(params));
    break;
  }
  case PotType::LJCLUSTER: {
    return makeRgpot<rgpot::LJClusterPot>(
        PotType::LJCLUSTER, params,
        pair_config<rgpot::LJClusterConfig>(params));
    break;
  }
  case PotType::MORSE_PT: {
    return makeRgpot<rgpot::MorsePot>(PotType::MORSE_PT, params,
                                      pair_config<rgpot::MorseConfig>(params));
    break;
  }
#ifdef CUH2_POT
  case PotType::CUH2: {
    return makeRgpotDefault<rgpot::fortranpots::CuH2Pot>(PotType::CUH2, params);
    break;
  }
#endif
#ifdef WITH_WATER
  case PotType::TIP4P: {
    return makeRgpot<rgpot::TIP4PPot>(PotType::TIP4P, params,
                                      rgpot::WaterConfig{});
    break;
  }
  case PotType::SPCE: {
    return makeRgpot<rgpot::SPCEPot>(PotType::SPCE, params,
                                     rgpot::WaterConfig{});
    break;
  }
  case PotType::TIP4P_PT: {
    return makeRgpot<rgpot::TIP4PPtPot>(PotType::TIP4P_PT, params,
                                        rgpot::WaterConfig{});
    break;
  }
#endif
#ifdef WITH_FORTRAN
  case PotType::TIP4P_H: {
    return makeRgpotDefault<rgpot::fortranpots::WaterHPot>(PotType::TIP4P_H,
                                                           params);
    break;
  }
#endif
  // Fortran potentials: always available, loaded at runtime via dlopen
  case PotType::EAM_AL: {
    return makeRgpotDefault<rgpot::fortranpots::EAMAlPot>(PotType::EAM_AL,
                                                          params);
    break;
  }
  case PotType::EDIP: {
    return makeRgpotDefault<rgpot::fortranpots::EDIPPot>(PotType::EDIP, params);
    break;
  }
  case PotType::FEHE: {
    return makeRgpotDefault<rgpot::fortranpots::FeHePot>(PotType::FEHE, params);
    break;
  }
  case PotType::LENOSKY_SI: {
    return makeRgpotDefault<rgpot::fortranpots::LenoskyPot>(PotType::LENOSKY_SI,
                                                            params);
    break;
  }
  case PotType::SW_SI: {
    return makeRgpotDefault<rgpot::fortranpots::SWPot>(PotType::SW_SI, params);
    break;
  }
  case PotType::TERSOFF_SI: {
    return makeRgpotDefault<rgpot::fortranpots::TersoffPot>(PotType::TERSOFF_SI,
                                                            params);
    break;
  }
#ifndef _WIN32
#ifdef WITH_VASP
  case PotType::VASP: {
    return (std::make_unique<VASP>(params));
    break;
  }
#endif
#endif
  case PotType::LAMMPS: {
    return std::make_unique<LAMMPSPot>(params);
  }
#ifdef EONMPI
  case PotType::MPI: {
    return (std::make_unique<MPIPot>(params));
    break;
  }
#endif
#ifdef EMBED_PYTHON
#ifdef WITH_ASE_POT
  case PotType::ASE_POT: {
    return (std::make_unique<ASE>(params));
    break;
  }
#endif
#endif
#ifdef WITH_AMS
  case PotType::AMS: {
    return (std::make_unique<AMS>(params));
    break;
  }
  case PotType::AMS_IO: {
    return (std::make_unique<AMS_IO>(params));
    break;
  }
#endif
#ifdef WITH_CATLEARN
  case PotType::CatLearn: {
    return (std::make_unique<CatLearnPot>(params));
    break;
  }
#endif
// TODO: Handle Fortran interaction
#ifdef WITH_XTB
  case PotType::XTB: {
    const auto &o = params.xtb_options();
    rgpot::GFNMethod method = rgpot::GFNMethod::GFN2xTB;
    if (o.paramset == "GFNFF") {
      method = rgpot::GFNMethod::GFNFF;
    } else if (o.paramset == "GFN0xTB") {
      method = rgpot::GFNMethod::GFN0xTB;
    } else if (o.paramset == "GFN1xTB") {
      method = rgpot::GFNMethod::GFN1xTB;
    } else if (o.paramset == "GFN2xTB") {
      method = rgpot::GFNMethod::GFN2xTB;
    } else {
      throw std::runtime_error(
          "Parameter set for XTB must be one of GFNFF, GFN0xTB, GFN1xTB or "
          "GFN2xTB.\n");
    }
    return makeRgpot<rgpot::XTBPot>(
        PotType::XTB, params,
        rgpot::XTBConfig{
            .method = method,
            .accuracy = o.acc,
            .electronic_temperature = o.elec_temperature,
            .max_iterations = static_cast<int>(o.maxiter),
            .charge = o.charge,
            .uhf = o.uhf,
        });
    break;
  }
#endif
#ifdef WITH_ASE_ORCA
  case PotType::ASE_ORCA: {
    return (std::make_unique<ASEOrcaPot>(params));
    break;
  }
#endif
#ifdef WITH_ASE_NWCHEM
  case PotType::ASE_NWCHEM: {
    return (std::make_unique<ASENwchemPot>(params));
    break;
  }
#endif
#ifdef WITH_METATOMIC
  case PotType::METATOMIC: {
    return (std::make_unique<MetatomicPotential>(params));
    break;
  }
#endif
#ifdef RGPOT_HAS_DFTD3
  case PotType::DFTD3: {
    rgpot::D3Damping damp = rgpot::D3Damping::BJ;
    std::string dname = params.dftd_options().d3_damping;
    for (char &c : dname) {
      c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    }
    if (dname == "zero") {
      damp = rgpot::D3Damping::Zero;
    }
    return makeRgpot<rgpot::D3Pot>(
        PotType::DFTD3, params,
        rgpot::D3Config{.damping = damp,
                        .functional = params.dftd_options().functional,
                        .atm = params.dftd_options().atm});
    break;
  }
#endif
#ifdef RGPOT_HAS_DFTD4
  case PotType::DFTD4: {
    return makeRgpot<rgpot::D4Pot>(
        PotType::DFTD4, params,
        rgpot::D4Config{.functional = params.dftd_options().functional,
                        .charge = params.dftd_options().d4_charge,
                        .atm = params.dftd_options().atm});
    break;
  }
#endif
  case PotType::ZBL: {
    return makeRgpot<rgpot::ZBLPot>(
        PotType::ZBL, params,
        rgpot::ZBLConfig{
            .cut_inner = params.zbl_options().cut_inner,
            .cut_global = params.zbl_options().cut_global,
        });
    break;
  }
#ifndef IS_WINDOWS
  case PotType::SocketNWChem: {
    return (std::make_unique<SocketNWChemPot>(params));
    break;
  }
#endif
#ifdef WITH_RGPOT
  case PotType::RGPOT: {
    return (std::make_unique<RgpotPot>(params));
    break;
  }
#endif
  case PotType::MOPAC: {
    return makeRgpot<rgpot::MOPACPot>(
        PotType::MOPAC, params,
        rgpot::MOPACPot::Config{
            .charge = params.mopac_options().charge,
            .spin = params.mopac_options().spin,
            .model = params.mopac_options().model,
            .engine_path = params.mopac_options().engine_path,
        });
    break;
  }
  case PotType::GPR: {
#ifdef EON_RGPOT_HAS_GPR
    return makeRgpot<rgpot::GPRPot>(PotType::GPR, params, gpr_config(params));
#else
    throw std::runtime_error(
        "potential = gpr needs an rgpot with GPRPot, and this client was "
        "compiled against one without it");
#endif
    break;
  }
#ifdef RGPOT_HAS_EXPR
  case PotType::EXPR: {
    if (params.expr_options().expression.empty()) {
      throw std::runtime_error(
          "ExprPot needs [ExprPot] expression, e.g. 0.5*lj + d3");
    }
    rgpot::ExprPot expr(params.expr_options().expression,
                        parse_expr_terms(params));
    return std::make_unique<RgpotAdapter<rgpot::ExprPot>>(PotType::EXPR, params,
                                                          std::move(expr));
    break;
  }
#endif
  default:
    EONC_LOG_ERROR("No known potential could be constructed from {}",
                   magic_enum::enum_name(ptype));
    eonc::log::flush(eonc::log::get());
    throw std::runtime_error("Terminating");
    break;
  }
}

} // namespace eonc::helpers
