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

#include "ReadconDbMirror.h"
#include "TestUtils.hpp"
#include "catch2/catch_amalgamated.hpp"
#include "eon/ConFileIO.h"
#include "eon/HelperFunctions.h"
#include "eon/Matter.h"
#include "eon/Parameters.h"

#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <string>

namespace tests {
namespace {

void set_library_override(const char *path) {
#if defined(_WIN32)
  _putenv_s("EON_READCON_DB_LIBRARY", path == nullptr ? "" : path);
#else
  if (path == nullptr) {
    unsetenv("EON_READCON_DB_LIBRARY");
  } else {
    setenv("EON_READCON_DB_LIBRARY", path, 1);
  }
#endif
}

} // namespace

static eonc::helpers::test::QuillTestLogger _quill_setup;

TEST_CASE("loaded rkrdb_open matches the python package version",
          "[readcon-db]") {
  set_library_override(nullptr);
  eonc::io::readcon_db_mirror_reset();
  REQUIRE(eonc::io::readcon_db_mirror_ok());
  REQUIRE(std::string(eonc::io::readcon_db_loaded_version()) == "0.1.6");
}

TEST_CASE("missing readcon-db leaves IoStatus unchanged", "[readcon-db]") {
#if defined(_WIN32)
  set_library_override("C:/no/such/readcon_db.dll");
#else
  set_library_override("/no/such/libreadcon_db.so");
#endif
  eonc::io::readcon_db_mirror_reset();

  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::LJ;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  Matter matter(pot, params);
  const eonc::io::IoStatus status =
      matter.con2matter(std::string("reactant.con"));
  REQUIRE(status == eonc::io::IoStatus::Ok);
  REQUIRE_FALSE(eonc::io::readcon_db_mirror_ok());
}

TEST_CASE("release_job_corpus closes the job LMDB handle after flush",
          "[readcon-db]") {
  namespace fs = std::filesystem;
  set_library_override(nullptr);
  eonc::io::readcon_db_mirror_reset();
  REQUIRE(eonc::io::readcon_db_mirror_ok());

  const auto suffix = std::to_string(
      std::chrono::steady_clock::now().time_since_epoch().count());
  const auto dir = fs::temp_directory_path() / ("eon-release-job-" + suffix);
  std::error_code ec;
  REQUIRE(fs::create_directory(dir));
  std::ofstream(dir / "config.ini") << "[Main]\n";

  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::LJ;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  Matter matter(pot, params);
  matter.resize(1);
  matter.setPeriodic(false);
  matter.setCell(Matrix3d::Identity() * 10.0);
  matter.setAtomicNr(0, 29);
  matter.setMass(0, 63.546);
  matter.setAtomIndex(0, 1);
  matter.setFixed(0, false);
  matter.setPosition(0, 0, 1.0);
  matter.setPosition(0, 1, 2.0);
  matter.setPosition(0, 2, 3.0);

  const auto con = (dir / "movie.con").string();
  REQUIRE(eonc::io::io_ok(matter.matter2con(con, false)));
  REQUIRE(fs::is_regular_file(dir / "readcon.db" / "data.mdb"));

  // A second job keeps its own handle so release is path-scoped.
  const auto other = fs::temp_directory_path() / ("eon-other-job-" + suffix);
  REQUIRE(fs::create_directory(other));
  std::ofstream(other / "config.ini") << "[Main]\n";
  const auto other_con = (other / "movie.con").string();
  REQUIRE(eonc::io::io_ok(matter.matter2con(other_con, false)));
  REQUIRE(fs::is_regular_file(other / "readcon.db" / "data.mdb"));

  eonc::io::release_job_corpus(dir.string());
  // Idempotent when the handle is already gone.
  eonc::io::release_job_corpus(dir.string());

  fs::remove_all(dir, ec);
  REQUIRE_FALSE(ec);
  REQUIRE_FALSE(fs::exists(dir));
  // The other job's corpus stays mapped and readable.
  REQUIRE(fs::is_regular_file(other / "readcon.db" / "data.mdb"));
  eonc::io::release_job_corpus(other.string());
  fs::remove_all(other, ec);
  REQUIRE_FALSE(ec);
}

} // namespace tests
