/*
** Apply defaults originating from schema/eon_params.capnp (via codegen).
*/
#include "eon/ParametersSSOT.h"
#include "eon/BaseStructures.h"
#include "eon/generated/ParametersSSOTDefaults.h"

#include <cmath>
#include <nlohmann/json.hpp>
#if defined(EON_HAS_RGCONF) || defined(WITH_RGINSTANTON_SEARCH)
#include <memory>
#include <rgconf.h>
#endif
#include <stdexcept>
#include <string>
#include <unordered_set>

namespace eonc::config {
namespace {

// Catalog field index for ssot_has_field (mirrors generated catalog sections).
const std::unordered_set<std::string> &field_index() {
  static const std::unordered_set<std::string> idx = {
#include "eon/generated/ParametersSSOTFieldIndex.inc"
  };
  return idx;
}

} // namespace

JobType job_from_ssot(std::string_view j) {
  if (j == "process_search")
    return JobType::Process_Search;
  if (j == "minimization")
    return JobType::Minimization;
  if (j == "saddle_search")
    return JobType::Saddle_Search;
  if (j == "basin_hopping")
    return JobType::Basin_Hopping;
  if (j == "parallel_replica" || j == "unbiased_parallel_replica")
    return JobType::Parallel_Replica;
  if (j == "nudged_elastic_band")
    return JobType::Nudged_Elastic_Band;
  if (j == "dynamics" || j == "molecular_dynamics")
    return JobType::Dynamics;
  if (j == "hessian")
    return JobType::Hessian;
  if (j == "point")
    return JobType::Point;
  if (j == "prefactor")
    return JobType::Prefactor;
  if (j == "monte_carlo")
    return JobType::Monte_Carlo;
  if (j == "structure_comparison")
    return JobType::Structure_Comparison;
  if (j == "gp_surrogate")
    return JobType::GP_Surrogate;
  if (j == "safe_hyperdynamics")
    return JobType::Safe_Hyperdynamics;
  if (j == "tad")
    return JobType::TAD;
  if (j == "replica_exchange")
    return JobType::Replica_Exchange;
  if (j == "finite_difference" || j == "finite_differences")
    return JobType::Finite_Difference;
  if (j == "global_optimization")
    return JobType::Global_Optimization;
  if (j == "instanton")
    return JobType::Instanton;
  if (j == "lineb")
    return JobType::Lineb;
  return JobType::Process_Search;
}

PotType pot_from_ssot(std::string_view pot) {
  if (pot == "lj")
    return PotType::LJ;
  if (pot == "eam_al")
    return PotType::EAM_AL;
  if (pot == "emt")
    return PotType::EMT;
  if (pot == "lammps")
    return PotType::LAMMPS;
  if (pot == "morse_pt")
    return PotType::MORSE_PT;
  if (pot == "metatomic")
    return PotType::METATOMIC;
  if (pot == "xtb")
    return PotType::XTB;
  if (pot == "rgpot")
    return PotType::RGPOT;
  if (pot == "ext_pot")
    return PotType::EXT_POT;
  return PotType::LJ;
}

OptType opt_from_ssot(std::string_view m) {
  if (m == "cg")
    return OptType::CG;
  if (m == "lbfgs")
    return OptType::LBFGS;
  if (m == "qm" || m == "quickmin")
    return OptType::QM;
  if (m == "sd")
    return OptType::SD;
  if (m == "fire")
    return OptType::FIRE;
  if (m == "xtsci")
    return OptType::XTSCI;
  return OptType::CG;
}

using GD = eonc::params_ssot::GeneratedDefaults;

void apply_ssot_defaults(Parameters &p) {
  ParametersLoadAccess::main_options(p).job = job_from_ssot(GD::MAIN_JOB);
  ParametersLoadAccess::main_options(p).randomSeed = GD::MAIN_RANDOM_SEED;
  ParametersLoadAccess::main_options(p).temperature = GD::MAIN_TEMPERATURE;
  ParametersLoadAccess::main_options(p).quiet = GD::MAIN_QUIET;
  ParametersLoadAccess::main_options(p).writeLog = GD::MAIN_WRITE_LOG;
  ParametersLoadAccess::main_options(p).checkpoint = GD::MAIN_CHECKPOINT;
  ParametersLoadAccess::main_options(p).iniFilename =
      std::string(GD::MAIN_INI_FILENAME);
  ParametersLoadAccess::main_options(p).conFilename =
      std::string(GD::MAIN_CON_FILENAME);
  ParametersLoadAccess::main_options(p).finiteDifference =
      GD::MAIN_FINITE_DIFFERENCE;
  ParametersLoadAccess::main_options(p).maxForceCalls =
      GD::MAIN_MAX_FORCE_CALLS;
  ParametersLoadAccess::main_options(p).removeNetForce =
      GD::MAIN_REMOVE_NET_FORCE;
  ParametersLoadAccess::main_options(p).writeConForces =
      GD::MAIN_WRITE_CON_FORCES;
  ParametersLoadAccess::main_options(p).parallel = GD::MAIN_PARALLEL;
  ParametersLoadAccess::main_options(p).inputFormat =
      std::string(GD::MAIN_INPUT_FORMAT);
  ParametersLoadAccess::main_options(p).cell = std::string(GD::MAIN_CELL);
  ParametersLoadAccess::main_options(p).pbc = GD::MAIN_PBC;
  ParametersLoadAccess::main_options(p).defaultVacuum = GD::MAIN_DEFAULT_VACUUM;
  ParametersLoadAccess::main_options(p).singleThreadedClient =
      GD::MAIN_SINGLE_THREADED_CLIENT;

  ParametersLoadAccess::potential_options(p).potential =
      pot_from_ssot(GD::POTENTIAL_POTENTIAL);
  ParametersLoadAccess::potential_options(p).MPIPollPeriod =
      GD::POTENTIAL_MPI_POLL_PERIOD;
  ParametersLoadAccess::potential_options(p).LAMMPSLogging =
      GD::POTENTIAL_LAMMPS_LOGGING;
  ParametersLoadAccess::potential_options(p).LAMMPSThreads =
      GD::POTENTIAL_LAMMPS_THREADS;
  ParametersLoadAccess::potential_options(p).EMTRasmussen =
      GD::POTENTIAL_EMT_RASMUSSEN;
  ParametersLoadAccess::potential_options(p).LogPotential =
      GD::POTENTIAL_LOG_POTENTIAL;
  ParametersLoadAccess::potential_options(p).extPotPath =
      std::string(GD::POTENTIAL_EXT_POT_PATH);
  ParametersLoadAccess::potential_options(p).potentialsPath =
      std::string(GD::POTENTIAL_POTENTIALS_PATH);
  ParametersLoadAccess::potential_options(p).pairSwitchWidth =
      GD::POTENTIAL_PAIR_SWITCH_WIDTH;
  ParametersLoadAccess::potential_options(p).pairCutoff =
      GD::POTENTIAL_PAIR_CUTOFF;

  ParametersLoadAccess::structure_comparison_options(p).distance_difference =
      GD::STRUCTURE_COMPARISON_DISTANCE_DIFFERENCE;
  ParametersLoadAccess::structure_comparison_options(p).neighbor_cutoff =
      GD::STRUCTURE_COMPARISON_NEIGHBOR_CUTOFF;
  ParametersLoadAccess::structure_comparison_options(p).check_rotation =
      GD::STRUCTURE_COMPARISON_CHECK_ROTATION;
  ParametersLoadAccess::structure_comparison_options(p)
      .indistinguishable_atoms =
      GD::STRUCTURE_COMPARISON_INDISTINGUISHABLE_ATOMS;
  ParametersLoadAccess::structure_comparison_options(p).energy_difference =
      GD::STRUCTURE_COMPARISON_ENERGY_DIFFERENCE;
  ParametersLoadAccess::structure_comparison_options(p).remove_translation =
      GD::STRUCTURE_COMPARISON_REMOVE_TRANSLATION;

  ParametersLoadAccess::process_search_options(p).minimize_first =
      GD::PROCESS_SEARCH_MINIMIZE_FIRST;
  ParametersLoadAccess::process_search_options(p).minimization_offset =
      GD::PROCESS_SEARCH_MINIMIZATION_OFFSET;
  ParametersLoadAccess::process_search_options(p).known_saddles =
      GD::PROCESS_SEARCH_KNOWN_SADDLES;

  ParametersLoadAccess::optimizer_options(p).method =
      opt_from_ssot(GD::OPTIMIZER_OPT_METHOD);
  ParametersLoadAccess::optimizer_options(p).convergence_metric =
      std::string(GD::OPTIMIZER_CONVERGENCE_METRIC);
  ParametersLoadAccess::optimizer_options(p).max_iterations =
      GD::OPTIMIZER_MAX_ITERATIONS;
  ParametersLoadAccess::optimizer_options(p).max_move = GD::OPTIMIZER_MAX_MOVE;
  ParametersLoadAccess::optimizer_options(p).converged_force =
      GD::OPTIMIZER_CONVERGED_FORCE;
  ParametersLoadAccess::optimizer_options(p).time_step_input =
      GD::OPTIMIZER_TIME_STEP;
  ParametersLoadAccess::optimizer_options(p).max_time_step_input =
      GD::OPTIMIZER_MAX_TIME_STEP;

  ParametersLoadAccess::optimizer_options(p).lbfgs.memory =
      GD::OPTIMIZER_LBFGS_MEMORY;
  ParametersLoadAccess::optimizer_options(p).lbfgs.inverse_curvature =
      GD::OPTIMIZER_LBFGS_INVERSE_CURVATURE;
  ParametersLoadAccess::optimizer_options(p).lbfgs.max_inverse_curvature =
      GD::OPTIMIZER_LBFGS_MAX_INVERSE_CURVATURE;
  ParametersLoadAccess::optimizer_options(p).lbfgs.auto_scale =
      GD::OPTIMIZER_LBFGS_AUTO_SCALE;
  ParametersLoadAccess::optimizer_options(p).lbfgs.angle_reset =
      GD::OPTIMIZER_LBFGS_ANGLE_RESET;
  ParametersLoadAccess::optimizer_options(p).lbfgs.distance_reset =
      GD::OPTIMIZER_LBFGS_DISTANCE_RESET;
  ParametersLoadAccess::optimizer_options(p).lbfgs.curvature =
      std::string(GD::OPTIMIZER_LBFGS_CURVATURE);
  ParametersLoadAccess::optimizer_options(p).lbfgs.project_rigid =
      GD::OPTIMIZER_LBFGS_PROJECT_RIGID;
  ParametersLoadAccess::optimizer_options(p).lbfgs.secant =
      std::string(GD::OPTIMIZER_LBFGS_SECANT);
  ParametersLoadAccess::optimizer_options(p).lbfgs.precon =
      std::string(GD::OPTIMIZER_LBFGS_PRECON);
  ParametersLoadAccess::optimizer_options(p).lbfgs.step =
      std::string(GD::OPTIMIZER_LBFGS_STEP);
  ParametersLoadAccess::optimizer_options(p).lbfgs.h0 =
      std::string(GD::OPTIMIZER_LBFGS_H0);
  ParametersLoadAccess::optimizer_options(p).lbfgs.accept =
      std::string(GD::OPTIMIZER_LBFGS_ACCEPT);
  ParametersLoadAccess::optimizer_options(p).lbfgs.extra_updates =
      GD::OPTIMIZER_LBFGS_EXTRA_UPDATES;
  ParametersLoadAccess::optimizer_options(p).lbfgs.cautious_eps =
      GD::OPTIMIZER_LBFGS_CAUTIOUS_EPS;
  ParametersLoadAccess::optimizer_options(p).lbfgs.cautious_alpha =
      GD::OPTIMIZER_LBFGS_CAUTIOUS_ALPHA;
  ParametersLoadAccess::optimizer_options(p).lbfgs.precon_A =
      GD::OPTIMIZER_LBFGS_PRECON_A;
  ParametersLoadAccess::optimizer_options(p).lbfgs.precon_mu =
      GD::OPTIMIZER_LBFGS_PRECON_MU;
  ParametersLoadAccess::optimizer_options(p).lbfgs.precon_rcut =
      GD::OPTIMIZER_LBFGS_PRECON_RCUT;
  ParametersLoadAccess::optimizer_options(p).xtsci.method =
      std::string(GD::OPTIMIZER_XTSCI_METHOD);
  ParametersLoadAccess::optimizer_options(p).xtsci.qn_step =
      std::string(GD::OPTIMIZER_XTSCI_QN_STEP);
  ParametersLoadAccess::optimizer_options(p).xtsci.precon =
      std::string(GD::OPTIMIZER_XTSCI_PRECON);
  ParametersLoadAccess::optimizer_options(p).xtsci.accept =
      std::string(GD::OPTIMIZER_XTSCI_ACCEPT);
  ParametersLoadAccess::optimizer_options(p).xtsci.highs =
      GD::OPTIMIZER_XTSCI_HIGHS;
  ParametersLoadAccess::optimizer_options(p).xtsci.manifold =
      std::string(GD::OPTIMIZER_XTSCI_MANIFOLD);
  ParametersLoadAccess::optimizer_options(p).xtsci_method =
      std::string(GD::OPTIMIZER_XTSCI_METHOD);
  ParametersLoadAccess::optimizer_options(p).backend =
      std::string(GD::OPTIMIZER_OPT_BACKEND);

  ParametersLoadAccess::optimizer_options(p).cg.no_overshooting =
      GD::OPTIMIZER_CG_NO_OVERSHOOTING;
  ParametersLoadAccess::optimizer_options(p).cg.knock_out_max_move =
      GD::OPTIMIZER_CG_KNOCK_OUT_MAX_MOVE;
  ParametersLoadAccess::optimizer_options(p).cg.line_search =
      GD::OPTIMIZER_CG_LINE_SEARCH;
  ParametersLoadAccess::optimizer_options(p).cg.line_converged =
      GD::OPTIMIZER_CG_LINE_CONVERGED;
  ParametersLoadAccess::optimizer_options(p).cg.line_search_max_iter =
      GD::OPTIMIZER_CG_LINE_SEARCH_MAX_ITER;
  ParametersLoadAccess::optimizer_options(p).cg.max_iter_before_reset =
      GD::OPTIMIZER_CG_MAX_ITER_BEFORE_RESET;

  ParametersLoadAccess::optimizer_options(p).quickmin.steepest_descent =
      GD::OPTIMIZER_QUICKMIN_STEEPEST_DESCENT;
  ParametersLoadAccess::optimizer_options(p).sd.alpha = GD::OPTIMIZER_SD_ALPHA;
  ParametersLoadAccess::optimizer_options(p).sd.two_point =
      GD::OPTIMIZER_SD_TWO_POINT;
#include "eon/generated/ParametersSSOTApply.inc"
}

bool rgconf_runtime_available() noexcept {
#ifdef EON_HAS_RGCONF
  return true;
#else
  return false;
#endif
}

#ifdef EON_HAS_RGCONF
namespace {

std::string take_rgconf_text(int rc, char *raw) {
  std::unique_ptr<char, decltype(&rgconf_free)> owned(raw, rgconf_free);
  if (rc != 0) {
    const char *err = rgconf_last_error();
    throw std::invalid_argument(
        err != nullptr && err[0] != '\0' ? err : "rgconf call failed");
  }
  if (owned.get() == nullptr)
    return {};
  return std::string(owned.get());
}

} // namespace

std::string resolve_ini_fields_via_rgconf(const std::string &ini_text,
                                          const std::string &path) {
  char *raw = nullptr;
  const int rc = rgconf_resolve_ini_fields_json(
      "eonLegacyIni", ini_text.c_str(), path.c_str(), &raw);
  return take_rgconf_text(rc, raw);
}

std::string resolve_ini_detailed_via_rgconf(const std::string &ini_text,
                                            const std::string &path) {
  char *raw = nullptr;
  const int rc = rgconf_resolve_ini_detailed_json(
      "eonLegacyIni", ini_text.c_str(), path.c_str(), &raw);
  return take_rgconf_text(rc, raw);
}

std::string rgconf_profile_defaults_json_str(const std::string &profile) {
  char *raw = nullptr;
  const int rc = rgconf_profile_defaults_json(profile.c_str(), &raw);
  return take_rgconf_text(rc, raw);
}
#endif

bool ssot_has_field(const char *section, const char *key) {
  if (!section || !key)
    return false;
  std::string id = std::string(section) + "." + key;
  return field_index().count(id) > 0;
}

void resolve_lineb_search_fields(Parameters &params,
                                 const nlohmann::json &sections) {
  auto &options = ParametersLoadAccess::lineb_options(params);
  options.resolved_search_fields.clear();
  if (options.search_model != "gpridge")
    return;
#ifdef WITH_RGINSTANTON_SEARCH
  char *raw = nullptr;
  if (rgconf_resolve_lineb_sections_json(
          "eonLegacyIni", sections.dump().c_str(), "eOn parameters", &raw) != 0)
    throw std::invalid_argument(rgconf_last_error());
  const std::unique_ptr<char, decltype(&rgconf_free)> fields(raw, rgconf_free);
  options.resolved_search_fields = fields.get();
#else
  static_cast<void>(sections);
  throw std::invalid_argument(
      "[Lineb] gpridge search requires rgconf and an rginstanton build with "
      "configured search support");
#endif
}

void validate_lineb_options(const Parameters &params, bool energy_present) {
  const auto &o = params.lineb_options();
  if (o.search_model != "direct" && o.search_model != "gpridge") {
    throw std::invalid_argument(
        "[Lineb] search_model must be direct or gpridge");
  }
  if (!std::isfinite(o.energy)) {
    throw std::invalid_argument("[Lineb] energy must be finite");
  }
  if (o.adjacent_alignment && !o.molecular) {
    throw std::invalid_argument(
        "[Lineb] adjacent_alignment requires molecular");
  }
  if (!(o.opt_tol >= 0.0) || !std::isfinite(o.opt_tol) ||
      !(o.perp_tol >= 0.0) || !std::isfinite(o.perp_tol)) {
    throw std::invalid_argument(
        "[Lineb] opt_tol and perp_tol must be finite and non-negative");
  }
  if (!std::isfinite(o.image_hessian_step) || o.image_hessian_step < 0.0) {
    throw std::invalid_argument(
        "[Lineb] image_hessian_step must be finite and non-negative");
  }
  if (o.image_hessian_step > 0.0 && !o.interpolated_hessian) {
    throw std::invalid_argument(
        "[Lineb] image_hessian_step requires interpolated_hessian");
  }
  if (!std::isfinite(o.endpoint_kappa) || o.endpoint_kappa < 0.0) {
    throw std::invalid_argument(
        "[Lineb] endpoint_kappa must be finite and non-negative");
  }
  if (!(o.spring > 0.0) || !std::isfinite(o.spring) ||
      !(o.endpoint_scale > 0.0) || !std::isfinite(o.endpoint_scale)) {
    throw std::invalid_argument(
        "[Lineb] spring and endpoint_scale must be finite and positive");
  }
  if (!(o.time_step > 0.0) || !std::isfinite(o.time_step) ||
      !(o.max_move >= 0.0) || !std::isfinite(o.max_move)) {
    throw std::invalid_argument(
        "[Lineb] time_step must be positive and max_move non-negative");
  }
  if (!(o.turning_width > 0.0 && o.turning_width < 1.0)) {
    throw std::invalid_argument(
        "[Lineb] turning_width must be a fraction strictly between 0 and 1");
  }
  if (!(o.hbar > 0.0) || !std::isfinite(o.hbar) || !(o.boltzmann > 0.0) ||
      !std::isfinite(o.boltzmann)) {
    throw std::invalid_argument(
        "[Lineb] hbar and boltzmann must be finite and positive");
  }
  if (o.quadrature_pairs < 1) {
    throw std::invalid_argument("[Lineb] quadrature_pairs must be at least 1");
  }
  if (o.max_steps < 1) {
    throw std::invalid_argument("[Lineb] max_steps must be at least 1");
  }
  if (o.beads < 0) {
    throw std::invalid_argument(
        "[Lineb] beads must be nonnegative (0 is path only)");
  }
  if (o.beads == 1) {
    throw std::invalid_argument(
        "[Lineb] beads must be 0 (path only) or at least 2 (harmonic QTST)");
  }
  if (params.main_options().job == JobType::Lineb && !energy_present) {
    throw std::invalid_argument("[Lineb] energy must be set when job = lineb");
  }
}

} // namespace eonc::config
