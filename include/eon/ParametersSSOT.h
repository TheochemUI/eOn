/*
** Cap'n Proto L0 field-graph defaults for covered Parameters groups.
** Generated defaults live in generated/ParametersSSOTDefaults.h (from
** schema/eon_params.capnp). INI/JSON remain adapters into Parameters.
*/
#pragma once

#include "Parameters.h"
#include <nlohmann/json_fwd.hpp>
#include <string>

namespace eonc::config {

/// Apply SSoT defaults for covered groups (Main, Potential, Optimizer,
/// Structure Comparison, Process Search, RgpotPot, Lineb). Safe to call
/// after construction; does not clear uncovered groups.
void apply_ssot_defaults(Parameters &params);

/// Return true if *section*/*key* (snake_case INI name) is declared in the
/// Cap'n Proto L0 catalog for covered groups.
bool ssot_has_field(const char *section, const char *key);

/// Validate projected [Lineb] values after INI or JSON load.
/// *energy_present* is true when the adapter saw an explicit energy key.
/// When job is lineb, energy must be present. beads must be 0 (path only)
/// or at least 2 (harmonic QTST); beads = 1 is refused.
void resolve_lineb_search_fields(Parameters &params,
                                 const nlohmann::json &sections);

void validate_lineb_options(const Parameters &params, bool energy_present);

/// True when this binary was built against the rgconf C ABI.
bool rgconf_runtime_available() noexcept;

#ifdef EON_HAS_RGCONF
/// Resolve an eOn INI document to canonical parameter names (eonLegacyIni).
std::string
resolve_ini_fields_via_rgconf(const std::string &ini_text,
                              const std::string &path = "config.ini");

/// Resolve an eOn INI document to the provenance envelope (eonLegacyIni).
std::string
resolve_ini_detailed_via_rgconf(const std::string &ini_text,
                                const std::string &path = "config.ini");

/// Resolved default values for a named rgconf compatibility profile.
std::string
rgconf_profile_defaults_json_str(const std::string &profile = "eonLegacyIni");
#endif

} // namespace eonc::config
