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
#include "catch2/catch_amalgamated.hpp"
#include "eon/JobResult.h"
#include "eon/Parameters.h"
#include "version.h"

#ifdef WITH_EINDIR
#include <eindir-core.h>
#endif

TEST_CASE("legacy optimizer provenance omits xtsci and eindir stamps",
          "[jobresult][provenance]") {
  eonc::JobResultEnvelope env;
  env.job_type = "minimization";
  env.provenance.backend = "cg";
  env.provenance.engine_version = "3.3.1";
  env.provenance.engine_build_identity = "abc123";
  env.provenance.rgpot_name = "lj";
  const std::string text = env.toString();
  REQUIRE(text.find("cg optimizer_backend\n") != std::string::npos);
  REQUIRE(text.find("eon.optimizer.v1 optimizer_provenance_schema\n") !=
          std::string::npos);
  REQUIRE(text.find("eon engine_id\n") != std::string::npos);
  REQUIRE(text.find("lj rgpot_name\n") != std::string::npos);
  REQUIRE(text.find("optimizer_xts_abi_major") == std::string::npos);
  REQUIRE(text.find("optimizer_eindir_abi_major") == std::string::npos);
  REQUIRE(text.find("compatibility_engine_protocol_family") ==
          std::string::npos);
}

TEST_CASE("xtsci optimizer provenance records xts and eindir ABI",
          "[jobresult][provenance]") {
  eonc::JobResultProvenance provenance;
  provenance.backend = "xtsci";
  provenance.xtsci = true;
  provenance.xts_abi_major = 1;
  provenance.xts_abi_minor = 10;
  provenance.xts_abi_layout = 2;
  provenance.engine_version = "3.3.1";
  provenance.engine_build_identity = "abc123";
  provenance.rgpot_name = "morse_pt";
  provenance.rgpot_version = "3.2.0";
  provenance.has_eindir = true;
  provenance.eindir_abi_major = 1;
  provenance.eindir_abi_minor = 0;
  provenance.eindir_objective_layout = 1;
  provenance.eindir_objective_size = 64;
  provenance.eindir_objective_align = 8;
  provenance.eindir_dlpack_major = 1;
  provenance.eindir_dlpack_minor = 0;
  provenance.eindir_features = 3;
  const std::string text = provenance.text();
  REQUIRE(text.find("xtsci optimizer_backend\n") != std::string::npos);
  REQUIRE(text.find("1 optimizer_xts_abi_major\n") != std::string::npos);
  REQUIRE(text.find("10 optimizer_xts_abi_minor\n") != std::string::npos);
  REQUIRE(text.find("2 optimizer_xts_abi_layout\n") != std::string::npos);
  REQUIRE(text.find("eon.objective compatibility_engine_protocol_family\n") !=
          std::string::npos);
  REQUIRE(text.find("1 optimizer_eindir_abi_major\n") != std::string::npos);
  REQUIRE(text.find("64 optimizer_eindir_objective_size\n") !=
          std::string::npos);
  REQUIRE(text.find("3 optimizer_eindir_features\n") != std::string::npos);
  REQUIRE(text.find("eon.rgpot.v1 rgpot_schema\n") != std::string::npos);
  REQUIRE(text.find("3.2.0 rgpot_version\n") != std::string::npos);
  REQUIRE(text.find("4 compatibility_readcon_spec_version\n") !=
          std::string::npos);
  REQUIRE(text.find("0.25.0 compatibility_readcon_min_version\n") !=
          std::string::npos);
}

TEST_CASE("a job envelope takes optimizer provenance from Parameters",
          "[jobresult][provenance]") {
  eonc::Parameters params;
  eonc::ParametersLoadAccess::optimizer_options(params).method =
      eonc::OptType::CG;
  eonc::ParametersLoadAccess::potential_options(params).potential =
      eonc::PotType::LJ;
  auto env = eonc::JobResultEnvelope::fromMinimization(
      eonc::RunStatus::GOOD, eonc::PotType::LJ, 3, true, -1.5);
  env.provenance = eonc::provenanceForJob(params);
  const std::string text = env.toString();
  REQUIRE(text.find("cg optimizer_backend\n") != std::string::npos);
  REQUIRE(text.find("lj rgpot_name\n") != std::string::npos);
  REQUIRE(text.find("eon engine_id\n") != std::string::npos);
  REQUIRE_FALSE(env.provenance.engine_version.empty());
  REQUIRE_FALSE(env.provenance.engine_build_identity.empty());
  REQUIRE(text.find("optimizer_xts_abi_major") == std::string::npos);
  REQUIRE(text.find("optimizer_eindir_abi_major") == std::string::npos);

  eonc::ParametersLoadAccess::optimizer_options(params).method =
      eonc::OptType::XTSCI;
  const auto xts = eonc::provenanceForJob(params);
  REQUIRE(xts.backend == "xtsci");
  const std::string xts_text = xts.text();
  REQUIRE(xts_text.find("xtsci optimizer_backend\n") != std::string::npos);
#ifdef WITH_RGMIN
  REQUIRE(xts.xtsci);
  REQUIRE(xts_text.find("optimizer_xts_abi_major\n") != std::string::npos);
#else
  REQUIRE_FALSE(xts.xtsci);
  REQUIRE(xts_text.find("optimizer_xts_abi_major") == std::string::npos);
#endif
  REQUIRE(xts.rgpot_version == LINKED_RGPOT_VERSION);
  REQUIRE(xts_text.find(LINKED_RGPOT_VERSION + " rgpot_version\n") !=
          std::string::npos);

  eonc::JobResultEnvelope search;
  search.process_search_layout = true;
  search.status_code = 0;
  REQUIRE(search.toString().find("optimizer_backend") == std::string::npos);
  search.provenance = xts;
  REQUIRE(search.toString().find("xtsci optimizer_backend\n") !=
          std::string::npos);
}

TEST_CASE("an optimizer of rgmin records the eindir ABI it reads through",
          "[jobresult][provenance]") {
  // [Optimizer] opt_method = xtsci, and an eOn method moved to rgmin.
  const auto [method, backend] = GENERATE(table<eonc::OptType, std::string>(
      {{eonc::OptType::XTSCI, "eon"}, {eonc::OptType::LBFGS, "rgmin"}}));
  CAPTURE(magic_enum::enum_name(method), backend);
  eonc::Parameters params;
  eonc::ParametersLoadAccess::optimizer_options(params).method = method;
  eonc::ParametersLoadAccess::optimizer_options(params).backend = backend;
  const auto provenance = eonc::provenanceForJob(params);
  const std::string text = provenance.text();
#ifdef WITH_EINDIR
  const auto stamp = eindir_core_abi_stamp();
  CHECK(provenance.has_eindir);
  const auto holds = [&text](auto value, const std::string &key) {
    return text.find(std::to_string(value) + " optimizer_eindir_" + key +
                     "\n") != std::string::npos;
  };
  CHECK(holds(stamp.abi_major, "abi_major"));
  CHECK(holds(stamp.abi_minor, "abi_minor"));
  CHECK(holds(stamp.objective_layout, "objective_layout"));
  CHECK(holds(stamp.objective_size, "objective_size"));
  CHECK(holds(stamp.objective_align, "objective_align"));
  CHECK(holds(stamp.dlpack_major, "dlpack_major"));
  CHECK(holds(stamp.dlpack_minor, "dlpack_minor"));
  CHECK(holds(stamp.features, "features"));
#else
  CHECK_FALSE(provenance.has_eindir);
  CHECK(text.find("optimizer_eindir_") == std::string::npos);
#endif
}

TEST_CASE("native job results retain the configured rgpot engine",
          "[jobresult][provenance]") {
  eonc::Parameters params;
  eonc::ParametersLoadAccess::potential_options(params).potential =
      eonc::PotType::RGPOT;
  eonc::ParametersLoadAccess::rgpot_options(params).backend = "ORCA";
  auto provenance = eonc::provenanceForJob(params);
  REQUIRE(provenance.rgpot_backend == "orca");
  REQUIRE(provenance.text().find("orca rgpot_backend\n") != std::string::npos);
}
