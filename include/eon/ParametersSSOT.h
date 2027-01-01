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

/// Upper limits of rginstanton for [Lineb] beads and quadrature_pairs.
inline constexpr long kLinebMaxBeads = 65536;
inline constexpr long kLinebMaxQuadraturePairs = 4096;

/// Validate projected [Lineb] values after INI or JSON load.
/// *energy_present* is true when the adapter saw an explicit energy key.
/// When job is lineb, energy must be present. beads must be 0 (path only)
/// or from 2 to kLinebMaxBeads (harmonic QTST); beads = 1 is refused.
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

/// Resolve an eOn TOML document to canonical parameter names (eonLegacyIni).
std::string
resolve_toml_fields_via_rgconf(const std::string &toml_text,
                               const std::string &path = "<toml>");

/// Resolve an eOn TOML document to the provenance envelope (eonLegacyIni).
std::string
resolve_toml_detailed_via_rgconf(const std::string &toml_text,
                                 const std::string &path = "<toml>");

/// Apply canonical fields the user set in a detailed rgconf envelope.
/// Profile defaults are not written onto Parameters.
int apply_rgconf_detailed_json(const std::string &detailed_json,
                               Parameters &params);

/// Resolve catalog INI aliases through rgconf and apply fields the user set.
/// Section and key matching follows INIReader: ASCII case-insensitive, ':'
/// or '=', and an inline ';' comment (whitespace before the semicolon) is
/// not part of the value. Profile defaults are not written. A repeated key,
/// a multiline value, and a catalog rejection stay with the legacy loader,
/// and the return is 0 so load_ini_text keeps its existing codes.
int apply_rgconf_overlay(const std::string &ini_text, std::string_view source,
                         Parameters &params);
#endif

} // namespace eonc::config
