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

/// Catch2 mock for the PluginLoader path. Does not mutate the process
/// singleton search path or lib_present probe.

#include "eon/potentials/PluginLoader.h"
#include "TestUtils.hpp"
#include "catch2/catch_amalgamated.hpp"
#include "eon/potentials/RgpotAdapter/RgpotAdapter.h"
#include "rgpot/LennardJones/LJPot.hpp"

#include <algorithm>
#include <atomic>
#include <future>
#include <stdexcept>
#include <thread>
#include <vector>

namespace tests {

static eonc::helpers::test::QuillTestLogger _quill_setup;

namespace {
class MockPluginLoader : public eonc::IPluginLoader {
public:
  int add_calls{0};
  void add_config_paths(const std::string &) override { ++add_calls; }
  [[nodiscard]] bool lib_present(const char *) const override { return false; }
  [[nodiscard]] std::vector<std::string> search_paths() const override {
    return paths_;
  }
  [[noreturn]] void throw_not_found(const char *, const char *) const override {
    throw std::runtime_error("mock plugin not found");
  }

protected:
  eonc::dynlib::Handle open_lib(const char *) override { return {}; }

private:
  std::vector<std::string> paths_{};
};
template <int Id> struct ProcessKernel {
  rgpot::PotCaps caps() const {
    return {.reentrancy = rgpot::Reentrancy::ProcessSerial};
  }
  void forceBatch(const rgpot::ForceBatch &batch) const {
    batch.out[0].energy =
        std::async(std::launch::async, [] {
          std::unique_lock lock(eonc::rgpotProcessMutex(), std::try_to_lock);
          return lock.owns_lock() ? 0 : Id;
        }).get();
  }
#ifdef RGPOT_HAS_CACHE
  void setCache(rgpot::cache::PotentialCache *) {}
#endif
};
} // namespace

TEST_CASE("RgpotAdapter constructs with injected plugin loader mock",
          "[plugin][loader][inject]") {
  auto &singleton = eonc::PluginLoader::instance();
  const auto paths_before = singleton.search_paths();
  const bool present_before =
      singleton.lib_present("eon_no_such_potential_zzzz");

  MockPluginLoader mock;
  Parameters params;
  RgpotAdapter<rgpot::LJPot> pot(PotType::LJ, params, rgpot::LJConfig{}, mock);
  REQUIRE(mock.add_calls == 1);
  REQUIRE(singleton.search_paths() == paths_before);
  REQUIRE(singleton.lib_present("eon_no_such_potential_zzzz") ==
          present_before);
}

TEST_CASE("Process-serial rgpot backends share one evaluation lock",
          "[plugin][parallel]") {
  Parameters params;
  RgpotAdapter<ProcessKernel<1>> a(PotType::LJ, params);
  RgpotAdapter<ProcessKernel<2>> b(PotType::MORSE_PT, params);
  const AtomMatrix pos = AtomMatrix::Zero(1, 3);
  const VectorXi numbers = VectorXi::Ones(1);
  const Matrix3d cell = Matrix3d::Identity();
  REQUIRE(std::get<0>(a.get_ef(pos, numbers, cell)) == 1);
  REQUIRE(std::get<0>(b.get_ef(pos, numbers, cell)) == 2);
}

TEST_CASE("PluginLoader: singleton lib_present does not dlopen",
          "[plugin][loader]") {
  auto &loader = eonc::PluginLoader::instance();
  const auto paths_before = loader.search_paths();
  REQUIRE_FALSE(loader.lib_present("eon_no_such_potential_zzzz"));
  REQUIRE(loader.search_paths() == paths_before);
}

TEST_CASE("PluginLoader: search_paths snapshot is safe under concurrent adds",
          "[plugin][loader][concurrency]") {
  auto &loader = eonc::PluginLoader::instance();
  std::atomic<bool> stop{false};
  std::atomic<bool> saw_empty{false};
  std::thread reader([&] {
    while (!stop.load(std::memory_order_relaxed)) {
      const auto paths = loader.search_paths();
      for (const auto &dir : paths) {
        if (dir.empty()) {
          saw_empty.store(true, std::memory_order_relaxed);
        }
      }
    }
  });
  for (int i = 0; i < 64; ++i) {
    loader.add_config_paths("");
    const auto snapshot = loader.search_paths();
    for (const auto &dir : snapshot) {
      REQUIRE_FALSE(dir.empty());
    }
  }
  stop.store(true, std::memory_order_relaxed);
  reader.join();
  REQUIRE_FALSE(saw_empty.load(std::memory_order_relaxed));
}

TEST_CASE("PluginLoader: add_config_paths promotes existing path to front",
          "[plugin][loader][priority]") {
  auto &loader = eonc::PluginLoader::instance();
  const std::string dirA = "/tmp/eon_plugin_order_test_A";
  const std::string dirB = "/tmp/eon_plugin_order_test_B";
  loader.add_config_paths(dirA + ":" + dirB);
  // Now configure dirB alone: it must move ahead of dirA with no duplicate.
  loader.add_config_paths(dirB);
  const auto paths = loader.search_paths();
  auto itA = std::find(paths.begin(), paths.end(), dirA);
  auto itB = std::find(paths.begin(), paths.end(), dirB);
  REQUIRE(itA != paths.end());
  REQUIRE(itB != paths.end());
  REQUIRE(itB < itA);
  REQUIRE(std::count(paths.begin(), paths.end(), dirB) == 1);
}

} // namespace tests
