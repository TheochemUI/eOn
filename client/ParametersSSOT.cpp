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
#include <algorithm>
#include <cctype>
#include <cerrno>
#include <cstdlib>
#include <limits>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "eon/EonLogger.h"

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
  if (j == "line_integral_tunneling")
    return JobType::Line_Integral_Tunneling;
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

std::string json_string(const nlohmann::json &object, const char *key) {
  const auto it = object.find(key);
  if (it == object.end() || !it->is_string())
    return {};
  return it->get<std::string>();
}

struct IniAlias {
  std::string section;
  std::string key;
};

using IniAliasMap = std::unordered_map<std::string, IniAlias>;

std::string fold_ini_token(std::string_view text) {
  std::string out;
  out.reserve(text.size());
  for (unsigned char ch : text)
    out.push_back(static_cast<char>(std::tolower(ch)));
  return out;
}

std::string ini_alias_id(std::string_view section, std::string_view key) {
  return fold_ini_token(section) + "\n" + fold_ini_token(key);
}

std::string_view trim_ws(std::string_view text) {
  while (!text.empty() &&
         std::isspace(static_cast<unsigned char>(text.front())) != 0)
    text.remove_prefix(1);
  while (!text.empty() &&
         std::isspace(static_cast<unsigned char>(text.back())) != 0)
    text.remove_suffix(1);
  return text;
}

// inih treats ';' as an inline comment only when whitespace precedes it.
// '#' starts a full-line comment and is not an inline comment.
std::string_view strip_ini_inline_comment(std::string_view text) {
  bool was_space = false;
  for (std::size_t i = 0; i < text.size(); ++i) {
    const unsigned char ch = static_cast<unsigned char>(text[i]);
    if (was_space && ch == ';')
      return trim_ws(text.substr(0, i));
    was_space = std::isspace(ch) != 0;
  }
  return trim_ws(text);
}

// The value as rgconf has to see it. A '#', and a ';' without whitespace
// before it, belong to an inih value. rgconf 0.7.0 and newer start a comment
// at one that stands outside quotes, and every version takes a pair of quotes
// around the value off again. Nothing is returned for a value that has both
// kinds of quotes itself.
std::optional<std::string> quote_for_rgconf(const std::string &value) {
  if (value.find_first_of("#;") == std::string::npos)
    return value;
  for (const char quote : {'"', '\''}) {
    if (value.front() == quote && value.back() == quote &&
        std::count(value.begin(), value.end(), quote) == 2)
      return value;
  }
  for (const char quote : {'"', '\''}) {
    if (value.find(quote) == std::string::npos)
      return quote + value + quote;
  }
  return std::nullopt;
}

// INIReader::GetInteger uses strtol(..., 0): leading zeros are octal, a
// fractional tail is truncated toward zero, and the conversion stops at the
// first unconverted character.
bool legacy_strtol(std::string_view text, long &out) {
  if (text.empty())
    return false;
  const std::string tmp(text);
  char *end = nullptr;
  errno = 0;
  const long number = std::strtol(tmp.c_str(), &end, 0);
  if (end == tmp.c_str())
    return false;
  out = number;
  return true;
}

std::shared_ptr<const IniAliasMap> known_ini_aliases() {
  static std::mutex mu;
  static std::shared_ptr<const IniAliasMap> cached;
  static bool noted_failure = false;
  std::lock_guard<std::mutex> lock(mu);
  if (cached && !cached->empty())
    return cached;
  auto out = std::make_shared<IniAliasMap>();
  try {
    char *raw = nullptr;
    const int rc = rgconf_catalog_json(&raw);
    const auto text = take_rgconf_text(rc, raw);
    const auto cat = nlohmann::json::parse(text);
    const auto params = cat.find("params");
    if (params != cat.end() && params->is_array()) {
      for (const auto &param : *params) {
        const auto aliases = param.find("aliases");
        if (aliases == param.end() || !aliases->is_array())
          continue;
        for (const auto &alias : *aliases) {
          if (!alias.is_object() || json_string(alias, "format") != "ini")
            continue;
          const auto section = json_string(alias, "section");
          const auto key = json_string(alias, "key");
          if (section.empty() || key.empty())
            continue;
          out->emplace(ini_alias_id(section, key), IniAlias{section, key});
        }
      }
    }
  } catch (const std::exception &err) {
    out->clear();
    if (!noted_failure) {
      noted_failure = true;
      EONC_LOG_WARNING("rgconf INI alias catalog is unavailable: {}",
                       err.what());
    }
  }
  if (out->empty()) {
    if (!noted_failure) {
      noted_failure = true;
      EONC_LOG_WARNING("rgconf INI alias catalog is empty");
    }
    return out;
  }
  cached = out;
  return cached;
}

// Rewrite catalog aliases into the spelling rgconf matches, using the same
// INIReader/inih view of the document: ASCII case-insensitive sections and
// keys, ':' or '=' separators, full-line '#' and ';' comments, and inline
// ';' comments preceded by whitespace. A second assignment of the same
// folded key is omitted so Get()'s newline concatenation and GetReal's
// first value stay as the legacy loader left them. divisor_t_dimer is the
// exception: it is stored with GetInteger, so the first strtol result is
// what the overlay may repeat.
std::string filter_known_ini(const std::string &text,
                             const IniAliasMap &known) {
  struct Kept {
    std::string section;
    std::string key;
    std::string value;
    bool conflict = false;
  };
  std::vector<Kept> kept;
  std::unordered_map<std::string, std::size_t> index;
  std::string section;
  int prev = -1;
  bool prev_was_key = false;

  std::string_view source(text);
  if (source.size() >= 3 && static_cast<unsigned char>(source[0]) == 0xEF &&
      static_cast<unsigned char>(source[1]) == 0xBB &&
      static_cast<unsigned char>(source[2]) == 0xBF)
    source.remove_prefix(3);

  std::size_t cursor = 0;
  while (cursor < source.size()) {
    std::size_t end = source.find('\n', cursor);
    if (end == std::string_view::npos)
      end = source.size();
    std::string_view raw(source.data() + cursor, end - cursor);
    if (!raw.empty() && raw.back() == '\r')
      raw.remove_suffix(1);
    cursor = end < source.size() ? end + 1 : source.size();

    const bool indented =
        !raw.empty() &&
        std::isspace(static_cast<unsigned char>(raw.front())) != 0;
    const auto line = trim_ws(raw);
    if (line.empty() || line.front() == '#' || line.front() == ';')
      continue;
    // inih checks continuation before section headers, and only while the
    // previous name is still open. A multiline value is left with the
    // legacy loader so a partial first line cannot replace it.
    if (indented && prev_was_key) {
      if (prev >= 0)
        kept[static_cast<std::size_t>(prev)].conflict = true;
      continue;
    }

    if (line.front() == '[') {
      prev = -1;
      prev_was_key = false;
      bool was_space = false;
      bool parsed = false;
      for (std::size_t i = 1; i < line.size(); ++i) {
        const unsigned char ch = static_cast<unsigned char>(line[i]);
        if (was_space && ch == ';')
          break;
        if (ch == ']') {
          const auto inner = trim_ws(line.substr(1, i - 1));
          if (!inner.empty()) {
            section.assign(inner);
            parsed = true;
          }
          break;
        }
        was_space = std::isspace(ch) != 0;
      }
      if (!parsed)
        section.clear();
      continue;
    }

    bool was_space = false;
    std::string_view key;
    std::string_view value;
    bool split = false;
    for (std::size_t i = 0; i < line.size(); ++i) {
      const unsigned char ch = static_cast<unsigned char>(line[i]);
      if (was_space && ch == ';')
        break;
      if (ch == '=' || ch == ':') {
        key = trim_ws(line.substr(0, i));
        value = strip_ini_inline_comment(line.substr(i + 1));
        split = !key.empty();
        break;
      }
      was_space = std::isspace(ch) != 0;
    }
    prev_was_key = true;
    if (!split || section.empty()) {
      prev = -1;
      continue;
    }
    const auto id = ini_alias_id(section, key);
    const auto alias = known.find(id);
    if (alias == known.end()) {
      prev = -1;
      continue;
    }

    std::string stored(value);
    bool bad_integer = false;
    if (alias->second.key == "divisor_t_dimer") {
      long parsed = 0;
      if (!legacy_strtol(stored, parsed))
        bad_integer = true;
      else
        stored = std::to_string(parsed);
    }

    const auto found = index.find(id);
    if (found == index.end()) {
      index.emplace(id, kept.size());
      Kept slot;
      slot.section = alias->second.section;
      slot.key = alias->second.key;
      slot.value = std::move(stored);
      slot.conflict = bad_integer;
      kept.push_back(std::move(slot));
      prev = static_cast<int>(kept.size() - 1);
      continue;
    }
    prev = static_cast<int>(found->second);
    auto &slot = kept[found->second];
    if (slot.key == "divisor_t_dimer")
      continue;
    slot.conflict = true;
  }

  std::string out;
  std::string open_section;
  bool wrote = false;
  for (const auto &slot : kept) {
    if (slot.conflict)
      continue;
    // The legacy loader keeps a value that rgconf cannot be given.
    const auto value = quote_for_rgconf(slot.value);
    if (!value)
      continue;
    if (!wrote || open_section != slot.section) {
      out.push_back('[');
      out += slot.section;
      out += "]\n";
      open_section = slot.section;
      wrote = true;
    }
    out += slot.key;
    out += " = ";
    out += *value;
    out.push_back('\n');
  }
  return out;
}

bool user_set(const nlohmann::json &field) {
  const auto status = json_string(field, "status");
  return status == "explicitlySet" || status == "deprecatedAlias" ||
         status == "layeredOverride" || status == "mutatedMidRun";
}

const nlohmann::json *user_value(const nlohmann::json &fields,
                                 const char *key) {
  const auto it = fields.find(key);
  if (it == fields.end() || !it->is_object() || !user_set(*it))
    return nullptr;
  const auto value = it->find("value");
  if (value == it->end() || value->is_null())
    return nullptr;
  return &(*value);
}

bool as_double(const nlohmann::json &value, double &out) {
  if (!value.is_number())
    return false;
  out = value.get<double>();
  return std::isfinite(out);
}

void assign_gpr_method(std::string &slot, const nlohmann::json &value) {
  if (!value.is_string())
    return;
  const auto token = value.get<std::string>();
  // Canonical renames such as mapLbfgs and quickMin are not the spellings
  // the GPR dimer stores. Leave the legacy loader's token in that case.
  if (token == "cg" || token == "lbfgs" || token == "fire" || token == "sd" ||
      token == "qm")
    slot = token;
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

std::string resolve_toml_fields_via_rgconf(const std::string &toml_text,
                                           const std::string &path) {
  char *raw = nullptr;
  const int rc = rgconf_resolve_toml_fields_json(
      "eonLegacyIni", toml_text.c_str(), path.c_str(), &raw);
  return take_rgconf_text(rc, raw);
}

std::string resolve_toml_detailed_via_rgconf(const std::string &toml_text,
                                             const std::string &path) {
  char *raw = nullptr;
  const int rc = rgconf_resolve_toml_detailed_json(
      "eonLegacyIni", toml_text.c_str(), path.c_str(), &raw);
  return take_rgconf_text(rc, raw);
}

int apply_rgconf_detailed_json(const std::string &detailed_json,
                               Parameters &params) {
  const auto detailed = nlohmann::json::parse(detailed_json);
  const auto fields_it = detailed.find("fields");
  if (fields_it == detailed.end() || !fields_it->is_object())
    return 0;
  const auto &fields = *fields_it;
  if (const auto *value = user_value(fields, "runtime.temperatureK")) {
    double number = 0.0;
    if (as_double(*value, number))
      ParametersLoadAccess::main_options(params).temperature = number;
  }
  if (const auto *value = user_value(fields, "lineb.energyEv")) {
    double number = 0.0;
    if (as_double(*value, number))
      ParametersLoadAccess::lineb_options(params).energy = number;
  }
  if (const auto *value =
          user_value(fields, "saddleSearch.gprDimer.divisorT")) {
    double number = 0.0;
    // The eOn field is a long filled by INIReader::GetInteger (strtol),
    // which truncates toward zero. llround would store 5 for 4.6.
    // ldexp(1, digits) is the first magnitude that does not fit.
    if (as_double(*value, number)) {
      const double truncated = std::trunc(number);
      const double lowest =
          static_cast<double>(std::numeric_limits<long>::min());
      if (truncated >= lowest &&
          truncated < std::ldexp(1.0, std::numeric_limits<long>::digits))
        ParametersLoadAccess::gpr_dimer_options(params).divisor_t_dimer_gp =
            static_cast<long>(truncated);
    }
  }
  if (const auto *value = user_value(
          fields, "saddleSearch.gprDimer.gp.covarianceNoiseVariance")) {
    double number = 0.0;
    if (as_double(*value, number))
      ParametersLoadAccess::gpr_dimer_options(params).gpr_params.sigma2 =
          number;
  }
  if (const auto *value =
          user_value(fields, "saddleSearch.gprDimer.rotationOptMethod"))
    assign_gpr_method(
        ParametersLoadAccess::gpr_dimer_options(params).rot_opt_method, *value);
  if (const auto *value =
          user_value(fields, "saddleSearch.gprDimer.translationOptMethod"))
    assign_gpr_method(
        ParametersLoadAccess::gpr_dimer_options(params).trans_opt_method,
        *value);
  if (const auto *value =
          user_value(fields, "eonLegacy.socketNwchem.unixSocket")) {
    if (value->is_string())
      ParametersLoadAccess::socket_nwchem_options(params).unix_socket_path =
          value->get<std::string>();
  }
  return 0;
}

int apply_rgconf_overlay(const std::string &ini_text, std::string_view source,
                         Parameters &params) {
  const auto known = known_ini_aliases();
  if (!known || known->empty())
    return 0;
  const std::string covered = filter_known_ini(ini_text, *known);
  if (covered.empty())
    return 0;
  try {
    const std::string path =
        source.empty() ? std::string("<ini>") : std::string(source);
    const std::string detailed = resolve_ini_detailed_via_rgconf(covered, path);
    return apply_rgconf_detailed_json(detailed, params);
  } catch (const std::exception &err) {
    // The legacy loader already accepted this document. A catalog rejection
    // (negative pair cutoff, an enum the client still stores raw) must not
    // turn that success into a load error.
    EONC_LOG_WARNING("rgconf overlay left the legacy INI values in place: {}",
                     err.what());
    return 0;
  }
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
  const int rc = rgconf_resolve_lineb_sections_json(
      "eonLegacyIni", sections.dump().c_str(), "eOn parameters", &raw);
  // Own the buffer before throwing. rgconf_last_error() is copied only when
  // it is a non-empty string; invalid_argument(const char*) requires one.
  const std::unique_ptr<char, decltype(&rgconf_free)> fields(raw, rgconf_free);
  if (rc != 0) {
    const char *err = rgconf_last_error();
    throw std::invalid_argument(
        err != nullptr && err[0] != '\0' ? err : "rgconf call failed");
  }
  if (fields.get() == nullptr)
    throw std::invalid_argument("rgconf returned no lineb resolution");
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
  if (o.quadrature_pairs > kLinebMaxQuadraturePairs) {
    throw std::invalid_argument("[Lineb] quadrature_pairs must be at most " +
                                std::to_string(kLinebMaxQuadraturePairs));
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
  if (o.beads > kLinebMaxBeads) {
    throw std::invalid_argument("[Lineb] beads must be at most " +
                                std::to_string(kLinebMaxBeads));
  }
  if (params.main_options().job == JobType::Lineb && !energy_present) {
    throw std::invalid_argument("[Lineb] energy must be set when job = lineb");
  }
}

} // namespace eonc::config
