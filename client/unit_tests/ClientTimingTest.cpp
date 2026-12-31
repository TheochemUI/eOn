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

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#ifndef _WIN32
#include <fcntl.h>
#include <spawn.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace fs = std::filesystem;

namespace {

double readTimeSeconds(const fs::path &path) {
  std::ifstream in(path);
  if (!in) {
    return -1.0;
  }
  std::string line;
  double found = -1.0;
  while (std::getline(in, line)) {
    std::istringstream row(line);
    double value = 0.0;
    std::string key;
    if (row >> value >> key && key == "time_seconds") {
      found = value;
    }
  }
  return found;
}

void writeText(const fs::path &path, const std::string &text) {
  std::ofstream out(path);
  REQUIRE(out.is_open());
  out << text;
}

struct CwdGuard {
  fs::path previous;
  explicit CwdGuard(const fs::path &next)
      : previous(fs::current_path()) {
    fs::current_path(next);
  }
  ~CwdGuard() {
    std::error_code ec;
    fs::current_path(previous, ec);
  }
};

} // namespace

TEST_CASE("bundled jobs record their own time_seconds", "[client][timing]") {
#ifndef _WIN32
  const char *client = std::getenv("EONCLIENT");
  const char *systems = std::getenv("EON_TEST_SYSTEMS_DIR");
  if (client == nullptr || systems == nullptr) {
    SKIP("EONCLIENT and EON_TEST_SYSTEMS_DIR are set by meson test");
  }

  const fs::path reactant = fs::path(systems) / "neb_morse" / "reactant.con";
  REQUIRE(fs::is_regular_file(reactant));

  const fs::path dir =
      fs::temp_directory_path() /
      ("eon_job_wall_" + std::to_string(static_cast<long long>(::getpid())));
  std::error_code ec;
  fs::remove_all(dir, ec);
  fs::create_directories(dir);
  fs::copy_file(reactant, dir / "pos_0.con");
  fs::copy_file(reactant, dir / "pos_1.con");

  // Slot 0 is a real dynamics run. Slot 1 is one force evaluation. A clock
  // started before the bundle loop makes the second time_seconds larger.
  writeText(dir / "config_0.ini", "[Main]\n"
                                  "job = dynamics\n"
                                  "temperature = 300\n"
                                  "quiet = true\n"
                                  "random_seed = 42\n"
                                  "[Potential]\n"
                                  "potential = lj\n"
                                  "[Dynamics]\n"
                                  "time_step = 1.0\n"
                                  "time = 10000\n");
  writeText(dir / "config_1.ini", "[Main]\n"
                                  "job = point\n"
                                  "quiet = true\n"
                                  "random_seed = 42\n"
                                  "[Potential]\n"
                                  "potential = lj\n");

  const fs::path log = dir / "spawn.log";
  const std::string log_name = log.string();
  extern char **environ;
  char *argv[] = {const_cast<char *>(client), nullptr};
  posix_spawn_file_actions_t actions;
  posix_spawn_file_actions_init(&actions);
  posix_spawn_file_actions_addopen(&actions, STDOUT_FILENO, log_name.c_str(),
                                   O_WRONLY | O_CREAT | O_TRUNC, 0644);
  posix_spawn_file_actions_adddup2(&actions, STDOUT_FILENO, STDERR_FILENO);

  pid_t pid = 0;
  int spawned = 0;
  int status = 1;
  {
    const CwdGuard cwd(dir);
    spawned = posix_spawn(&pid, client, &actions, nullptr, argv, environ);
    if (spawned == 0) {
      if (waitpid(pid, &status, 0) < 0) {
        status = 1;
      }
    }
  }
  posix_spawn_file_actions_destroy(&actions);

  if (spawned != 0 || !WIFEXITED(status) || WEXITSTATUS(status) != 0) {
    std::ifstream in(log);
    std::stringstream buffer;
    buffer << in.rdbuf();
    INFO(buffer.str());
    REQUIRE(spawned == 0);
    REQUIRE(WIFEXITED(status));
    REQUIRE(WEXITSTATUS(status) == 0);
  }

  const double first = readTimeSeconds(dir / "results_0.dat");
  const double second = readTimeSeconds(dir / "results_1.dat");
  INFO("time_seconds first=" << first << " second=" << second);
  REQUIRE(first > 0.0);
  REQUIRE(second > 0.0);
  REQUIRE(second < first);
  fs::remove_all(dir, ec);
#else
  SKIP("eonclient spawn covers the POSIX client");
#endif
}

TEST_CASE("eonclient prints version and help", "[client][timing]") {
#ifndef _WIN32
  const char *client = std::getenv("EONCLIENT");
  if (client == nullptr) {
    SKIP("EONCLIENT is set by meson test");
  }
  extern char **environ;
  auto run = [&](const char *flag) {
    char *argv[] = {const_cast<char *>(client), const_cast<char *>(flag),
                    nullptr};
    posix_spawn_file_actions_t actions;
    posix_spawn_file_actions_init(&actions);
    const fs::path sink = fs::temp_directory_path() / "eon-client-flag.out";
    posix_spawn_file_actions_addopen(&actions, STDOUT_FILENO,
                                     sink.string().c_str(),
                                     O_WRONLY | O_CREAT | O_TRUNC, 0644);
    pid_t pid = 0;
    const int spawned =
        posix_spawn(&pid, client, &actions, nullptr, argv, environ);
    posix_spawn_file_actions_destroy(&actions);
    REQUIRE(spawned == 0);
    int status = 1;
    REQUIRE(waitpid(pid, &status, 0) > 0);
    REQUIRE(WIFEXITED(status));
    REQUIRE(WEXITSTATUS(status) == 0);
    std::ifstream in(sink);
    std::stringstream buffer;
    buffer << in.rdbuf();
    fs::remove(sink);
    return buffer.str();
  };
  REQUIRE_FALSE(run("--version").empty());
  REQUIRE(run("--help").find("eOn") != std::string::npos);
#else
  SKIP("eonclient spawn covers the POSIX client");
#endif
}

TEST_CASE("eonclient evaluates, minimizes, and compares a structure",
          "[client][timing]") {
#ifndef _WIN32
  const char *client = std::getenv("EONCLIENT");
  const char *systems = std::getenv("EON_TEST_SYSTEMS_DIR");
  if (client == nullptr || systems == nullptr) {
    SKIP("EONCLIENT and EON_TEST_SYSTEMS_DIR are set by meson test");
  }
  const fs::path reactant = fs::path(systems) / "neb_morse" / "reactant.con";
  REQUIRE(fs::is_regular_file(reactant));
  const fs::path dir =
      fs::temp_directory_path() /
      ("eon-cli-" + std::to_string(static_cast<long long>(::getpid())));
  std::error_code ec;
  fs::remove_all(dir, ec);
  fs::create_directories(dir);
  fs::copy_file(reactant, dir / "reactant.con");
  fs::copy_file(reactant, dir / "copy.con");

  extern char **environ;
  auto spawn = [&](const std::vector<std::string> &args) {
    std::vector<char *> argv;
    argv.push_back(const_cast<char *>(client));
    for (const auto &arg : args) {
      argv.push_back(const_cast<char *>(arg.c_str()));
    }
    argv.push_back(nullptr);
    const fs::path sink = dir / "cli.out";
    posix_spawn_file_actions_t actions;
    posix_spawn_file_actions_init(&actions);
    posix_spawn_file_actions_addopen(&actions, STDOUT_FILENO,
                                     sink.string().c_str(),
                                     O_WRONLY | O_CREAT | O_TRUNC, 0644);
    posix_spawn_file_actions_adddup2(&actions, STDOUT_FILENO, STDERR_FILENO);
    pid_t pid = 0;
    int status = 1;
    {
      const CwdGuard cwd(dir);
      const int spawned =
          posix_spawn(&pid, client, &actions, nullptr, argv.data(), environ);
      posix_spawn_file_actions_destroy(&actions);
      REQUIRE(spawned == 0);
      REQUIRE(waitpid(pid, &status, 0) > 0);
    }
    std::ifstream in(sink);
    std::stringstream buffer;
    buffer << in.rdbuf();
    return std::pair<int, std::string>{
        WIFEXITED(status) ? WEXITSTATUS(status) : -1, buffer.str()};
  };

  const auto features = spawn({"--features"});
  REQUIRE(features.first == 0);
  REQUIRE(features.second.find("disabled") != std::string::npos);

  const auto point = spawn({"-s", "-p", "lj", "reactant.con"});
  REQUIRE(point.first == 0);
  REQUIRE(point.second.find("Energy:") != std::string::npos);

  const auto minimized =
      spawn({"-m", "-p", "lj", "-f", "1.0", "reactant.con", "relaxed.con"});
  REQUIRE(minimized.first == 0);
  REQUIRE(fs::is_regular_file(dir / "relaxed.con"));

  const auto same = spawn({"-c", "reactant.con", "copy.con"});
  REQUIRE(same.first == 0);
  REQUIRE(same.second.find("Structures match") != std::string::npos);

  // Ethanol and a rotated copy with two hydrogen numbers exchanged.
  const fs::path pair = fs::path(systems) / "../../../tests/comparison";
  const auto rotated = spawn(
      {"-c", (pair / "matter1.con").string(), (pair / "matter2.con").string()});
  REQUIRE(rotated.first == 0);
  REQUIRE(rotated.second.find("Structures match") != std::string::npos);

  writeText(dir / "config.ini", "[Main]\n"
                                "job = point\n"
                                "[Potential]\n"
                                "potential = lj\n");
  fs::copy_file(reactant, dir / "pos.con");
  const auto silent = spawn({"--no-cite"});
  REQUIRE(silent.first == 0);
  REQUIRE(silent.second.find("Please cite") == std::string::npos);
  REQUIRE_FALSE(fs::exists(dir / "eon_citations.bib"));
  REQUIRE(fs::is_regular_file(dir / "results.dat"));

  const auto both = spawn({"-s", "-m", "-p", "lj", "reactant.con"});
  REQUIRE(both.first == 1);
  fs::remove_all(dir, ec);
#else
  SKIP("eonclient spawn covers the POSIX client");
#endif
}
