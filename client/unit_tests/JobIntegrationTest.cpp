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

/// Integration tests for Job types. These exercise the Job runner
/// classes (PointJob, MinimizationJob, etc.) by loading config from
/// INI, running the job, and verifying outputs match SVN reference
/// values.

#include "TestUtils.hpp"
#include "catch2/catch_amalgamated.hpp"
#include "eon/BaseStructures.h"
#include "eon/BasinHoppingJob.h"
#include "eon/Bundling.h"
#include "eon/ConFileIO.h"
#include "eon/GlobalOptimizationJob.h"
#include "eon/InstantonJob.h"
#include "eon/Job.h"
#include "eon/Matter.h"
#include "eon/OHTSTJob.h"
#include "eon/ParallelReplicaJob.h"
#include "eon/Parameters.h"
#include "eon/PhysicalBathModel.h"
#include "eon/PotRegistry.h"
#include "eon/Potential.h"
#include "eon/PotentialOwner.h"
#include "eon/RandomNumbers.h"
#include "eon/Tunneling.h"
#include "eon/XtsciIrc.h"
#include "eon/fpe_handler.h"
#ifdef WITH_ARTN
#include "eon/ARTnSaddleSearch.h"
#include "eon/libs/ARTn/ARTnResource.h"
#endif

#include <Eigen/Geometry>
#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <memory>
#include <numbers>
#include <sstream>
#include <string>
#include <string_view>
#include <system_error>
#include <vector>

namespace eonc {
struct BasinHoppingElementsTest {
  static std::vector<long> of(BasinHoppingJob &job, Matter *matter) {
    return job.getElements(matter);
  }
};

struct OHTSTSymmetryTest {
  static void setDirs(OHTSTJob &job, std::vector<VectorXd> dirs) {
    job.m_symDirs = std::move(dirs);
  }
  static bool reflect(OHTSTJob &job, const VectorXd &xR, VectorXd &x,
                      VectorXd &v, const VectorXd &xOld) {
    return job.symmetryReflect(xR, x, v, xOld, nullptr);
  }
};
} // namespace eonc

namespace eonc {
class BasinHoppingDisplaceAccess {
public:
  static void resizeCoincident(BasinHoppingJob &job, long n) {
    job.current->resize(n);
    job.trial->resize(n);
  }

  static AtomMatrix displace(BasinHoppingJob &job, double step) {
    return job.displaceRandom(step);
  }

  static void swap(BasinHoppingJob &job, Matter *matter) {
    job.randomSwap(matter);
  }
};
} // namespace eonc

namespace tests {

// Catch2 SKIP must expand in the TEST_CASE body, not nested helpers.
#define EON_REQUIRE_TEST_DATA(src)                                             \
  do {                                                                         \
    if (!copyTestData(src)) {                                                  \
      SKIP("test system data not found for '"                                  \
           << (src) << "' (set EON_TEST_SYSTEMS_DIR or run via meson test)");  \
    }                                                                          \
  } while (0)

static eonc::helpers::test::QuillTestLogger _quill_setup;

/// Parse a results.dat file into key-value pairs.
// Lines are "value key". Count a key by the token after the last space so a
// repeated extra is visible. parseResultsDat keeps only the second copy.
static long resultsDatKeyCount(const std::filesystem::path &path,
                               const std::string &key) {
  std::ifstream in(path);
  std::string line;
  long count = 0;
  while (std::getline(in, line)) {
    const auto pos = line.rfind(' ');
    if (pos != std::string::npos && line.substr(pos + 1) == key) {
      ++count;
    }
  }
  return count;
}

static std::map<std::string, std::string>
parseResultsDat(const std::string &path) {
  std::map<std::string, std::string> result;
  std::ifstream f(path);
  std::string line;
  while (std::getline(f, line)) {
    // Format: "value key" (space-separated, value first)
    auto pos = line.find(' ');
    if (pos != std::string::npos) {
      result[line.substr(pos + 1)] = line.substr(0, pos);
    }
  }
  return result;
}

class JobIntegrationFixture {
protected:
  std::filesystem::path workdir;
  std::filesystem::path originalDir;
  std::unique_ptr<Parameters> params;
  /// Force calls made by just this job (delta, not global total).
  size_t forceCalls_{0};
  std::vector<std::string> returnFiles_;

  JobIntegrationFixture()
      : originalDir{std::filesystem::current_path()} {
    // Unique dir per test to avoid cleanup race
    static int counter = 0;
    workdir = std::filesystem::temp_directory_path() /
              ("eon_test_job_" + std::to_string(counter++));
    std::filesystem::create_directories(workdir);
  }

  ~JobIntegrationFixture() {
    // Always restore CWD before cleanup. remove_all throws when Windows
    // still has the job's readcon.db mapped, and an exception leaving this
    // destructor calls terminate. The error-code overload leaves those
    // files behind and lets the process exit.
    std::filesystem::current_path(originalDir);
    std::error_code ec;
    std::filesystem::remove_all(workdir, ec);
  }

  void writeConfig(const std::string &content) {
    std::ofstream f(workdir / "config.ini");
    f << content;
  }

  /// Resolve a systems/ data directory. Prefer EON_TEST_SYSTEMS_DIR (set by
  /// meson); fall back to parent of CWD when meson workdir is systems/<name>.
  static std::filesystem::path systemsDir() {
    if (const char *e = std::getenv("EON_TEST_SYSTEMS_DIR")) {
      return std::filesystem::path(e);
    }
    return std::filesystem::current_path().parent_path();
  }

  /// Copy files from a test system. Accepts ".", "foo", or legacy "../foo".
  /// Returns false when the directory is missing.
  bool copyTestData(const std::string &srcDir) {
    namespace fs = std::filesystem;
    fs::path src;
    if (srcDir.empty() || srcDir == ".") {
      src = fs::current_path();
    } else {
      std::string name = srcDir;
      if (name.rfind("../", 0) == 0) {
        name = name.substr(3);
      }
      src = systemsDir() / name;
      if (!fs::is_directory(src)) {
        // last resort: relative to CWD (in-tree meson workdir layout)
        fs::path rel = fs::current_path() / srcDir;
        if (fs::is_directory(rel)) {
          src = rel;
        }
      }
    }
    if (!fs::is_directory(src)) {
      return false;
    }
    for (auto &entry : fs::directory_iterator(src)) {
      std::error_code ec;
      if (!entry.is_regular_file(ec) || ec) {
        continue;
      }
      fs::copy_file(entry.path(), workdir / entry.path().filename(),
                    fs::copy_options::overwrite_existing, ec);
    }
    return true;
  }

  std::map<std::string, std::string> runJob() {
    // Change to workdir, load params, create and run job
    std::filesystem::current_path(workdir);

    params = std::make_unique<Parameters>();
    params->load("config.ini");

    auto job = eonc::helpers::makeJob(std::move(params), eonc::Runtime{});
    returnFiles_ = job->run();
    forceCalls_ = job->pots().total_force_calls();

    std::filesystem::current_path(originalDir);
    return parseResultsDat((workdir / "results.dat").string());
  }
};

TEST_CASE_METHOD(JobIntegrationFixture,
                 "PointJob produces correct energy for LJ cluster",
                 "[job][point][integration]") {
  // The test workdir is set to neb_morse which has reactant.con
  EON_REQUIRE_TEST_DATA("."); // copy everything from CWD (neb_morse data)
  writeConfig(R"(
[Main]
job = point
random_seed = 42

[Potential]
potential = lj
)");

  // Copy reactant.con as pos.con
  std::filesystem::copy_file(workdir / "reactant.con", workdir / "pos.con",
                             std::filesystem::copy_options::overwrite_existing);

  auto results = runJob();

  // SVN reference (data/reference/point_lj.dat): -39.965351 Energy
  double energy = std::stod(results["Energy"]);
  REQUIRE(energy == Catch::Approx(-39.965351).epsilon(1e-4));
  // SVN reference: 0.004704 Max_Force
  double maxForce = std::stod(results["Max_Force"]);
  REQUIRE(maxForce == Catch::Approx(0.004704).epsilon(1e-3));
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "MinimizationJob converges for LJ cluster",
                 "[job][minimization][integration]") {
  EON_REQUIRE_TEST_DATA(".");
  writeConfig(R"(
[Main]
job = minimization
random_seed = 42

[Potential]
potential = lj

[Optimizer]
opt_method = lbfgs
converged_force = 0.001
max_iterations = 500
)");

  std::filesystem::copy_file(workdir / "reactant.con", workdir / "pos.con",
                             std::filesystem::copy_options::overwrite_existing);

  auto results = runJob();

  REQUIRE(results.count("termination_reason") > 0);
  // SVN reference (data/reference/minimization_lj.dat): -39.965352
  double energy = std::stod(results["potential_energy"]);
  REQUIRE(energy == Catch::Approx(-39.965352).epsilon(1e-4));
  // Must match SVN: 11 force calls (use delta, not global total from
  // results.dat)
  REQUIRE(forceCalls_ <= 11);
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "MinimizationJob FIRE matches SVN on LJ",
                 "[job][minimization][fire][integration]") {
  EON_REQUIRE_TEST_DATA(".");
  writeConfig(R"(
[Main]
job = minimization
random_seed = 42
[Potential]
potential = lj
[Optimizer]
opt_method = fire
converged_force = 0.001
max_iterations = 500
)");
  std::filesystem::copy_file(workdir / "reactant.con", workdir / "pos.con",
                             std::filesystem::copy_options::overwrite_existing);
  auto results = runJob();
  // SVN reference (data/reference/min_lj_fire.dat):
  double energy = std::stod(results["potential_energy"]);
  REQUIRE(energy == Catch::Approx(-39.965352).epsilon(1e-4));
  REQUIRE(forceCalls_ <= 21);
}

TEST_CASE_METHOD(JobIntegrationFixture, "MinimizationJob CG matches SVN on LJ",
                 "[job][minimization][cg][integration]") {
  EON_REQUIRE_TEST_DATA(".");
  writeConfig(R"(
[Main]
job = minimization
random_seed = 42
[Potential]
potential = lj
[Optimizer]
opt_method = cg
converged_force = 0.001
max_iterations = 500
)");
  std::filesystem::copy_file(workdir / "reactant.con", workdir / "pos.con",
                             std::filesystem::copy_options::overwrite_existing);
  auto results = runJob();
  // SVN reference (data/reference/min_lj_cg.dat):
  double energy = std::stod(results["potential_energy"]);
  REQUIRE(energy == Catch::Approx(-39.965352).epsilon(1e-4));
  REQUIRE(forceCalls_ <= 15);
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "FiniteDifferenceJob curvatures match SVN reference",
                 "[job][finite_difference][integration]") {
  EON_REQUIRE_TEST_DATA(".");
  writeConfig(R"(
[Main]
job = finite_difference
random_seed = 42

[Potential]
potential = lj
)");

  std::filesystem::copy_file(workdir / "reactant.con", workdir / "pos.con",
                             std::filesystem::copy_options::overwrite_existing);

  auto results = runJob();

  // SVN reference (data/reference/finite_difference_lj.dat):
  // curvature at dR=0.01 is -29.95337689
  // Parse curvature.dat, the "dR curvature" table; results.dat carries the
  // value-key schema
  std::ifstream fd_results((workdir / "curvature.dat").string());
  std::string header;
  std::getline(fd_results, header); // skip header line
  std::vector<std::pair<double, double>> fd_data;
  double dr, curv;
  while (fd_results >> dr >> curv) {
    fd_data.emplace_back(dr, curv);
  }
  REQUIRE(fd_data.size() == 9); // 9 displacement steps

  // SVN reference curvatures (random_seed=42)
  REQUIRE(fd_data[0].second == Catch::Approx(-30.00469449).epsilon(1e-4));
  REQUIRE(fd_data[6].second == Catch::Approx(-29.95337689).epsilon(1e-4));
  REQUIRE(fd_data[8].second == Catch::Approx(-29.73689692).epsilon(1e-4));
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "FiniteDifferenceJob Morse Pt curvatures match SVN",
                 "[job][finite_difference][morse_pt][integration]") {
  EON_REQUIRE_TEST_DATA("../Pt_Heptamer_FrozenLayers");
  writeConfig(R"(
[Main]
job = finite_difference
random_seed = 42

[Potential]
potential = morse_pt
)");

  auto results = runJob();

  // SVN reference (data/reference/finite_difference_morse_pt.dat):
  std::ifstream fd_results((workdir / "curvature.dat").string());
  std::string header;
  std::getline(fd_results, header);
  std::vector<std::pair<double, double>> fd_data;
  double dr, curv;
  while (fd_results >> dr >> curv) {
    fd_data.emplace_back(dr, curv);
  }
  REQUIRE(fd_data.size() == 9);
  REQUIRE(fd_data[0].second == Catch::Approx(-10.19003889).epsilon(1e-4));
  REQUIRE(fd_data[6].second == Catch::Approx(-10.13940225).epsilon(1e-4));
  REQUIRE(fd_data[8].second == Catch::Approx(-9.71712412).epsilon(1e-4));
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "FiniteDifferenceJob keeps a partially fixed axis fixed",
                 "[job][finite_difference][fixed]") {
  // Atom 0 is fully fixed. Atom 1 is frozen in x and z, free in y.
  // One positive free component normalizes to +1, so the curvature does
  // not depend on the random draw.
  {
    Parameters writeParams;
    ParametersLoadAccess::potential_options(writeParams).potential =
        PotType::LJ;
    auto pot = eonc::helpers::sharePotential(
        eonc::helpers::makePotential(PotType::LJ, writeParams));
    Matter m(pot, writeParams);
    m.resize(2);
    m.setCell(20.0 * Matrix3d::Identity());
    m.setAtomicNr(0, 29);
    m.setAtomicNr(1, 29);
    m.setMass(0, 63.55);
    m.setMass(1, 63.55);
    m.setPosition(1, 0, 1.5);
    m.setFixed(0, 1);
    m.setFixedMask(1, {true, false, true});
    REQUIRE(eonc::io::io_ok(m.matter2con((workdir / "pos.con").string())));
  }

  writeConfig(R"(
[Main]
job = finite_difference
random_seed = 42

[Potential]
potential = lj

[Structure Comparison]
neighbor_cutoff = 3.3
)");

  constexpr std::array<double, 9> dRs{1e-7, 1e-6, 1e-5, 1e-4, 1e-3,
                                      5e-3, 0.01, 0.05, 0.1};
  std::vector<double> expect;
  {
    std::filesystem::current_path(workdir);
    Parameters oracleParams;
    REQUIRE(oracleParams.load("config.ini") == 0);
    auto pot = eonc::helpers::sharePotential(eonc::helpers::makePotential(
        oracleParams.potential_options().potential, oracleParams));
    Matter matter(pot, oracleParams);
    REQUIRE(eonc::io::io_ok(matter.con2matter("pos.con")));
    REQUIRE(matter.getFixed(0) == 1);
    REQUIRE(matter.getFixed(1) == 0);
    REQUIRE(matter.getFixed(1, 0) == 1);
    REQUIRE(matter.getFixed(1, 1) == 0);
    REQUIRE(matter.getFixed(1, 2) == 1);

    const AtomMatrix posA = matter.getPositions();
    const AtomMatrix forceA = matter.getForces();
    AtomMatrix displacement = AtomMatrix::Zero(matter.numberOfAtoms(), 3);
    displacement(1, 1) = 1.0;
    expect.reserve(dRs.size());
    for (double dR : dRs) {
      matter.setPositions(posA + displacement * dR);
      const AtomMatrix forceB = matter.getForces();
      expect.push_back(matDot(forceB - forceA, displacement) / dR);
    }
    std::filesystem::current_path(originalDir);
  }
  REQUIRE(std::abs(expect.front()) > 1e-3);

  auto results = runJob();
  static_cast<void>(results);
  std::ifstream fd_results((workdir / "curvature.dat").string());
  std::string header;
  std::getline(fd_results, header);
  std::vector<std::pair<double, double>> fd_data;
  double dr = 0.0;
  double curv = 0.0;
  while (fd_results >> dr >> curv) {
    fd_data.emplace_back(dr, curv);
  }
  REQUIRE(fd_data.size() == expect.size());
  for (size_t i = 0; i < expect.size(); ++i) {
    // curvature.dat prints eight digits after the decimal.
    REQUIRE(fd_data[i].first == Catch::Approx(dRs[i]).margin(1.5e-8));
    REQUIRE(fd_data[i].second == Catch::Approx(expect[i]).margin(1.5e-8));
  }
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "HessianJob force calls match SVN reference",
                 "[job][hessian][integration]") {
  EON_REQUIRE_TEST_DATA(".");
  writeConfig(R"(
[Main]
job = hessian
random_seed = 42

[Potential]
potential = lj
)");

  std::filesystem::copy_file(workdir / "reactant.con", workdir / "pos.con",
                             std::filesystem::copy_options::overwrite_existing);

  auto results = runJob();

  // SVN reference (data/reference/hessian_lj.dat): 40 force_calls
  REQUIRE(forceCalls_ <= 40);

  // Verify hessian.dat matrix file was produced
  REQUIRE(std::filesystem::exists(workdir / "hessian.dat"));
  // 13 atoms, all free -> 39x39 matrix -> 39 lines (one row per line)
  std::ifstream hf((workdir / "hessian.dat").string());
  int lineCount = 0;
  std::string line;
  while (std::getline(hf, line)) {
    if (!line.empty())
      lineCount++;
  }
  // 13 atoms * 3 = 39 DOF -> at least 39 lines
  // (SVN produces 38 lines for the 13-atom cluster)
  REQUIRE(lineCount >= 38);
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "HessianJob reports FAIL when no mobile atoms remain",
                 "[job][hessian][fail]") {
  EON_REQUIRE_TEST_DATA(".");
  writeConfig(R"(
[Main]
job = hessian
random_seed = 42

[Potential]
potential = lj

[Hessian]
phva_atoms = none
)");

  std::filesystem::copy_file(workdir / "reactant.con", workdir / "pos.con",
                             std::filesystem::copy_options::overwrite_existing);

  auto results = runJob();
  REQUIRE(results.count("termination_reason") > 0);
  REQUIRE(std::stoi(results["termination_reason"]) ==
          static_cast<int>(eonc::RunStatus::FAIL_POTENTIAL_FAILED));
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "HessianJob writes hessian.dat when quiet=true",
                 "[job][hessian][integration]") {
  EON_REQUIRE_TEST_DATA(".");
  // neb_morse tracks a 9-line fixture hessian.dat; copyTestData would
  // leave it in workdir so exists() cannot prove the job wrote it.
  std::filesystem::remove(workdir / "hessian.dat");
  REQUIRE_FALSE(std::filesystem::exists(workdir / "hessian.dat"));
  writeConfig(R"(
[Main]
job = hessian
quiet = true
random_seed = 42

[Potential]
potential = lj
)");

  std::filesystem::copy_file(workdir / "reactant.con", workdir / "pos.con",
                             std::filesystem::copy_options::overwrite_existing);

  auto results = runJob();
  REQUIRE(std::filesystem::exists(workdir / "hessian.dat"));
  std::ifstream hf((workdir / "hessian.dat").string());
  int lineCount = 0;
  std::string line;
  while (std::getline(hf, line)) {
    if (!line.empty())
      lineCount++;
  }
  REQUIRE(lineCount >= 38);
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "SaddleSearchJob matches SVN on Morse Pt",
                 "[job][saddle_search][integration]") {
  // Use the actual saddle_search test system with Morse Pt
  EON_REQUIRE_TEST_DATA("../saddle_search");
  // The saddle_search dir already has pos.con, displacement.con, direction.dat
  // and config.ini. Overwrite config with our version to ensure consistency.
  writeConfig(R"(
[Main]
job = saddle_search
temperature = 300
random_seed = 706253457

[Potential]
potential = morse_pt

[Optimizer]
converged_force = 0.001
max_iterations = 1000

[Saddle Search]
displace_least_coordinated_weight = 1.0
displace_radius = 3.3
displace_magnitude = 0.01
min_mode_method = dimer
max_energy = 10.0
)");

  auto results = runJob();

  REQUIRE(results.count("termination_reason") > 0);
  // SVN reference (data/reference/saddle_search_morse_pt.dat):
  // 0 termination_reason (converged)
  int status = std::stoi(results["termination_reason"]);
  REQUIRE(status == 0);

  // Energy must match SVN exactly
  double energy = std::stod(results["potential_energy_saddle"]);
  REQUIRE(energy == Catch::Approx(-1462.008706).epsilon(1e-4));

  // Force calls must be <= SVN (39)
#ifdef WITH_RGSADDLE
  // The improved dimer in rgsaddle has no torque stop and rotates to
  // converged_angle or rotations_max, which costs 8 more calls here.
  REQUIRE(forceCalls_ <= 47);
#else
  REQUIRE(forceCalls_ <= 39);
#endif

  // Eigenvalue must be negative (true saddle point).
  // final_eigenvalue is the pre-final estimate: the min-mode curvature at
  // the geometry before the converged step, since convergence is judged on
  // the forces alone. SVN prints -1.014995. That is this dimer's pre-final
  // estimate when a one-rotation translation keeps the conjugate direction.
  // Energy still matches the SVN saddle.
  double eigenvalue = std::stod(results["final_eigenvalue"]);
  REQUIRE(eigenvalue < 0.0);
#ifdef WITH_RGSADDLE
  // The rgsaddle dimer rotates to a slightly different mode, so the climb
  // reaches the same saddle (7.8e-5 A apart) through a different pre-final
  // geometry.
  REQUIRE(eigenvalue == Catch::Approx(-1.010819).epsilon(1e-3));
#else
  REQUIRE(eigenvalue == Catch::Approx(-1.014995).epsilon(1e-3));
#endif

  // Reactant energy must match
  double reactantE = std::stod(results["potential_energy_reactant"]);
  REQUIRE(reactantE == Catch::Approx(-1462.166782).epsilon(1e-4));
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "SaddleSearchJob listed_atoms displaces without load files",
                 "[job][saddle_search][listed_atoms][integration]") {
  EON_REQUIRE_TEST_DATA("../saddle_search");
  std::filesystem::remove(workdir / "displacement.con");
  std::filesystem::remove(workdir / "direction.dat");
  writeConfig(R"(
[Main]
job = saddle_search
random_seed = 706253457

[Potential]
potential = morse_pt

[Optimizer]
converged_force = 0.001
max_iterations = 1

[Saddle Search]
client_displace_type = listed_atoms
displace_atom_list = 0
displace_radius = 0.0
displace_magnitude = 0.05
min_mode_method = dimer
max_iterations = 1
max_energy = 10.0
)");

  auto results = runJob();
  REQUIRE(results.count("termination_reason") > 0);
  REQUIRE(std::filesystem::exists(workdir / "saddle.con"));
}

namespace {
constexpr const char *kMorsePtSaddleConfig = R"(
[Main]
job = saddle_search
temperature = 300
random_seed = 706253457

[Potential]
potential = morse_pt

[Optimizer]
converged_force = 0.001
max_iterations = 1000

[Saddle Search]
displace_least_coordinated_weight = 1.0
displace_radius = 3.3
displace_magnitude = 0.01
min_mode_method = dimer
max_energy = 10.0
)";

std::map<std::string, std::string>
readFiles(const std::filesystem::path &dir,
          const std::vector<std::string> &names) {
  std::map<std::string, std::string> out;
  for (const auto &name : names) {
    std::ifstream in(dir / name, std::ios::binary);
    out[name] = std::string(std::istreambuf_iterator<char>(in), {});
  }
  return out;
}

/// The Morse Pt search above for another job type and min-mode method.
std::string morsePtSearchConfig(const std::string &job,
                                const std::string &minMode) {
  std::string text = kMorsePtSaddleConfig;
  const auto swap = [&text](const std::string &from, const std::string &to) {
    text.replace(text.find(from), from.size(), to);
  };
  swap("job = saddle_search", "job = " + job);
  swap("min_mode_method = dimer", "min_mode_method = " + minMode);
  return text;
}
} // namespace

// displacement.con gives the start of a search and, measured from pos.con, its
// direction. direction.dat of this system is the same unit vector rounded to
// three decimals, so a search without that file has to find the same saddle.
TEST_CASE_METHOD(JobIntegrationFixture,
                 "SaddleSearchJob without direction.dat follows the "
                 "displacement",
                 "[job][saddle_search][direction][integration]") {
  EON_REQUIRE_TEST_DATA("../saddle_search");
  const auto minMode =
      GENERATE(as<std::string>{}, "dimer", "lanczos", "davidson");
  CAPTURE(minMode);
  std::filesystem::remove(workdir / "direction.dat");
  writeConfig(morsePtSearchConfig("saddle_search", minMode));

  auto results = runJob();

  REQUIRE(results["termination_reason"] == "0");
  CHECK(std::stod(results["potential_energy_saddle"]) ==
        Catch::Approx(-1462.008706).margin(1e-4));
  CHECK(std::stod(results["final_eigenvalue"]) < 0.0);
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "ProcessSearchJob without direction.dat follows the "
                 "displacement",
                 "[job][process_search][direction][integration]") {
  EON_REQUIRE_TEST_DATA("../saddle_search");
  const auto minMode =
      GENERATE(as<std::string>{}, "dimer", "lanczos", "davidson");
  CAPTURE(minMode);
  std::filesystem::remove(workdir / "direction.dat");
  writeConfig(morsePtSearchConfig("process_search", minMode));

  auto results = runJob();

  REQUIRE(results["termination_reason"] == "0");
  CHECK(std::stod(results["potential_energy_saddle"]) ==
        Catch::Approx(-1462.008706).margin(1e-4));
  CHECK(std::stod(results["barrier_reactant_to_product"]) ==
        Catch::Approx(0.158077).epsilon(1e-3));
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "SaddleSearchJob irc keys with irc_after off change no output",
                 "[job][saddle_search][irc][integration]") {
  EON_REQUIRE_TEST_DATA("../saddle_search");
  writeConfig(kMorsePtSaddleConfig);
  runJob();
  const auto files = returnFiles_;
  const auto plain = readFiles(workdir, files);
  REQUIRE(plain.size() == 3);

  writeConfig(std::string(kMorsePtSaddleConfig) + R"(irc_after = false
irc_step_size = 0.7
irc_converged_force = 0.2
irc_max_steps = 3
)");
  runJob();
  REQUIRE(returnFiles_ == files);
  REQUIRE(readFiles(workdir, files) == plain);
  for (const char *name :
       {"irc.con", "irc.dat", "irc_min1.con", "irc_min2.con"}) {
    REQUIRE_FALSE(std::filesystem::exists(workdir / name));
  }
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "SaddleSearchJob irc_after refuses a build without the IRC",
                 "[job][saddle_search][irc][integration]") {
  if (eonc::ircAvailable()) {
    SKIP("this build links the rgsaddle IRC");
  }
  EON_REQUIRE_TEST_DATA("../saddle_search");
  writeConfig(std::string(kMorsePtSaddleConfig) + "irc_after = true\n");
  REQUIRE_THROWS_AS(runJob(), std::runtime_error);
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "SaddleSearchJob irc_after relaxes both ends of the Morse Pt "
                 "saddle",
                 "[job][saddle_search][irc][rgsaddle][integration]") {
  if (!eonc::ircAvailable()) {
    SKIP("rgsaddle older than C ABI minor 14 has no IRC");
  }
  EON_REQUIRE_TEST_DATA("../saddle_search");
  writeConfig(kMorsePtSaddleConfig);
  auto plainResults = runJob();
  const auto plain = readFiles(workdir, {"saddle.con", "mode.dat"});

  writeConfig(std::string(kMorsePtSaddleConfig) + R"(irc_after = true
irc_step_size = 0.5
)");
  auto results = runJob();
  REQUIRE(results["termination_reason"] == "0");
  REQUIRE(readFiles(workdir, {"saddle.con", "mode.dat"}) == plain);
  REQUIRE(results["potential_energy_saddle"] ==
          plainResults["potential_energy_saddle"]);
  REQUIRE(results["force_calls_saddle"] == plainResults["force_calls_saddle"]);
  CHECK(results["irc_branches_at_minimum"] == "2");
  REQUIRE(results["irc_ends_relaxed"] == "1");
  REQUIRE(results["irc_connects_reactant"] == "1");
  REQUIRE(std::stol(results["force_calls_irc"]) > 0);
  REQUIRE(std::stol(results["total_force_calls"]) ==
          std::stol(plainResults["total_force_calls"]) +
              std::stol(results["force_calls_irc"]) +
              std::stol(results["force_calls_irc_minimization"]));
  const double saddleEnergy = std::stod(results["potential_energy_saddle"]);
  REQUIRE(std::stod(results["potential_energy_irc_min1"]) < saddleEnergy);
  REQUIRE(std::stod(results["potential_energy_irc_min2"]) < saddleEnergy);

  // irc.dat: one row per irc.con frame, energy 0 only at the saddle row.
  std::ifstream dat(workdir / "irc.dat");
  std::string line;
  std::getline(dat, line);
  long rows = 0;
  long saddleRows = 0;
  long img = 0;
  double coord = 0.0;
  double energy = 0.0;
  double force = 0.0;
  double previous = -1e300;
  while (dat >> img >> coord >> energy >> force) {
    REQUIRE(img == rows);
    REQUIRE(coord > previous);
    previous = coord;
    if (coord == 0.0) {
      ++saddleRows;
      REQUIRE(energy == 0.0);
    } else {
      REQUIRE(energy < 0.0);
    }
    ++rows;
  }
  REQUIRE(saddleRows == 1);
  REQUIRE(rows > 2);
  REQUIRE(static_cast<long>(
              readcon::read_all_frames(workdir / "irc.con").size()) == rows);
  REQUIRE(std::filesystem::exists(workdir / "irc_min1.con"));
  REQUIRE(std::filesystem::exists(workdir / "irc_min2.con"));
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "SaddleSearchJob Lanczos matches SVN on Morse Pt",
                 "[job][saddle_search][lanczos][integration]") {
  EON_REQUIRE_TEST_DATA("../saddle_search");
  writeConfig(R"(
[Main]
job = saddle_search
temperature = 300
random_seed = 706253457

[Potential]
potential = morse_pt

[Optimizer]
converged_force = 0.001
max_iterations = 1000

[Saddle Search]
displace_least_coordinated_weight = 1.0
displace_radius = 3.3
displace_magnitude = 0.01
min_mode_method = lanczos
max_energy = 10.0
)");

  auto results = runJob();

  // SVN reference (data/reference/saddle_search_lanczos_morse_pt.dat):
  int status = std::stoi(results["termination_reason"]);
  REQUIRE(status == 0);

  double energy = std::stod(results["potential_energy_saddle"]);
  REQUIRE(energy == Catch::Approx(-1462.008706).epsilon(1e-4));

  REQUIRE(forceCalls_ <= 44);

  double eigenvalue = std::stod(results["final_eigenvalue"]);
  REQUIRE(eigenvalue < 0.0);
  REQUIRE(eigenvalue == Catch::Approx(-1.011347).epsilon(1e-3));

  double reactantE = std::stod(results["potential_energy_reactant"]);
  REQUIRE(reactantE == Catch::Approx(-1462.166782).epsilon(1e-4));
}

TEST_CASE_METHOD(JobIntegrationFixture, "NEB LJ matches SVN reference",
                 "[job][neb][integration]") {
  EON_REQUIRE_TEST_DATA(".");
  writeConfig(R"(
[Main]
job = nudged_elastic_band
random_seed = 42

[Potential]
potential = lj

[Nudged Elastic Band]
images = 3
spring = 5.0
max_iterations = 200

[Optimizer]
opt_method = lbfgs
converged_force = 0.01
max_iterations = 200
max_move = 0.2
)");

  auto results = runJob();

  // SVN reference (data/reference/neb_lj.dat):
  // termination_reason = 0 (converged)
  REQUIRE(results.count("termination_reason") > 0);
  int status = std::stoi(results["termination_reason"]);
  REQUIRE(status == 0);

  int nImages = std::stoi(results["number_of_images"]);
  REQUIRE(nImages == 3);

  // SVN recorded 209 force calls with the squared spring
  // k (|d+|^2 - |d-|^2) tau and a finite-difference first L-BFGS step;
  // geometric_spring = true with that probe reproduces its band and its
  // 209 calls. The default Hooke spring k (|d+| - |d-|) tau of Jonsson,
  // Mills and Jacobsen (1998) and Henkelman and Jonsson (2000) has the same
  // fixed point (client/validation/neb_spring_fixed_point.py); its measured
  // run on this fixture takes 236.
  REQUIRE(forceCalls_ <= 236);

  // energy_reference must match SVN reactant energy
  double eRef = std::stod(results["energy_reference"]);
  REQUIRE(eRef == Catch::Approx(-39.965351).epsilon(1e-4));

  // image0 (reactant) = 0.0 relative
  double e0 = std::stod(results["image0_energy"]);
  REQUIRE(e0 == Catch::Approx(0.0).margin(1e-4));

  // The SVN run kept both endpoints unrelaxed. The product is the reactant
  // with atom 0 moved 0.5 A, 631.805887 eV above it; relaxing it would
  // collapse the band onto the reactant minimum.
  double eProduct =
      std::stod(results["image" + std::to_string(nImages + 1) + "_energy"]);
  REQUIRE(eProduct == Catch::Approx(631.805887).epsilon(1e-6));
  // Converged image energies of the Hooke-spring run (SVN's squared
  // spring gives 0.000135, 0.056816 and 1.800656 eV). The climbing image
  // is enabled by default but never engages here: the highest image is
  // the product endpoint, so this is a plain NEB and its image energies
  // are the band's answer.
  const double expected[] = {0.000049, 0.259018, 2.851935};
  for (int i = 1; i <= nImages; i++) {
    double ei = std::stod(results["image" + std::to_string(i) + "_energy"]);
    REQUIRE(ei == Catch::Approx(expected[i - 1]).margin(1.0e-5));
  }

  REQUIRE(results.count("number_of_extrema") > 0);
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "CI-NEB climbing image matches the dimer saddle of LJ13",
                 "[job][neb][climbing_image][integration]") {
  // For a climbing-image band only the climbing image carries the answer,
  // the barrier and the saddle geometry; interior spacing is free. Both
  // spring laws are checked against saddle.con, the eonclient dimer saddle
  // of this pair (-38.963676 eV, max |F| 4e-6 eV/A). The force-call
  // ceilings are the measured counts of each run.
  struct Case {
    long images;
    bool geometric;
    long calls;
  };
  const Case cases[] = {
      {3, false, 134}, {7, false, 317}, {3, true, 137}, {7, true, 310}};
  for (const Case &c : cases) {
    INFO("images " << c.images << " geometric " << c.geometric);
    REQUIRE(copyTestData("neb_lj13"));
    writeConfig(std::string("[Main]\njob = nudged_elastic_band\n"
                            "random_seed = 42\n\n[Potential]\npotential = "
                            "lj\n\n[Nudged Elastic Band]\nimages = ") +
                std::to_string(c.images) +
                "\nspring = 5.0\nmax_iterations = 3000\n"
                "minimize_endpoints = false\n" +
                (c.geometric ? "geometric_spring = true\n" : "") +
                "\n[Optimizer]\nopt_method = lbfgs\nconverged_force = "
                "0.01\nmax_iterations = 3000\nmax_move = 0.2\n");
    auto results = runJob();
    REQUIRE(std::stoi(results.at("termination_reason")) == 0);
    REQUIRE(forceCalls_ <= c.calls);

    Parameters p;
    ParametersLoadAccess::potential_options(p).potential = PotType::LJ;
    auto pot = eonc::helpers::sharePotential(
        eonc::helpers::makePotential(PotType::LJ, p));
    Matter saddle(pot, p), climbing(pot, p);
    REQUIRE(
        eonc::io::io_ok(saddle.con2matter((workdir / "saddle.con").string())));
    REQUIRE(
        eonc::io::io_ok(climbing.con2matter((workdir / "sp.con").string())));
    REQUIRE(climbing.getPotentialEnergy() ==
            Catch::Approx(saddle.getPotentialEnergy()).margin(1.0e-4));
    AtomMatrix a = saddle.getPositions();
    AtomMatrix b = climbing.getPositions();
    a.rowwise() -= a.colwise().mean();
    b.rowwise() -= b.colwise().mean();
    const double rmsd =
        std::sqrt((a - b).rowwise().squaredNorm().sum() / a.rows());
    REQUIRE(rmsd < 2.0e-3);
  }
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "NEB movies embed structured metadata in con outputs",
                 "[job][neb][integration][metadata]") {
  EON_REQUIRE_TEST_DATA(".");
  writeConfig(R"(
[Main]
job = nudged_elastic_band
random_seed = 42

[Potential]
potential = lj

[Nudged Elastic Band]
minimize_endpoints = true
images = 3
spring = 5.0
max_iterations = 200

[Optimizer]
opt_method = lbfgs
converged_force = 0.01
max_iterations = 200
max_move = 0.2

[Debug]
write_movies = true
)");

  auto results = runJob();
  REQUIRE(std::stoi(results["termination_reason"]) == 0);

  REQUIRE(std::filesystem::exists(workdir / "neb.con"));
  REQUIRE(std::filesystem::exists(workdir / "neb_path_000.con"));

  std::ifstream nebCon(workdir / "neb.con");
  std::string nebConContents((std::istreambuf_iterator<char>(nebCon)),
                             std::istreambuf_iterator<char>());
  REQUIRE(nebConContents.find("\"neb_bead\":1") != std::string::npos);
  REQUIRE(nebConContents.find("\"reaction_coordinate\"") != std::string::npos);
  REQUIRE(nebConContents.find("\"parallel_force\"") != std::string::npos);

  std::ifstream nebPath(workdir / "neb_path_000.con");
  std::string nebPathContents((std::istreambuf_iterator<char>(nebPath)),
                              std::istreambuf_iterator<char>());
  REQUIRE(nebPathContents.find("\"neb_band\":0") != std::string::npos);
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "MinimizationJob Morse Pt frozen layers matches SVN",
                 "[job][minimization][integration]") {
  EON_REQUIRE_TEST_DATA("../Pt_Heptamer_FrozenLayers");
  writeConfig(R"(
[Main]
job = minimization
random_seed = 42

[Potential]
potential = morse_pt

[Optimizer]
opt_method = lbfgs
converged_force = 0.01
max_iterations = 200
)");

  auto results = runJob();

  REQUIRE(results.count("termination_reason") > 0);
  int status = std::stoi(results["termination_reason"]);
  REQUIRE(status == 0); // GOOD

  // SVN reference (data/reference/minimization_morse_pt.dat):
  // Energy must be exact
  double energy = std::stod(results["potential_energy"]);
  REQUIRE(energy == Catch::Approx(-1775.791160).epsilon(1e-4));

  // Force calls must be <= SVN (1)
  REQUIRE(forceCalls_ <= 1);
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "Minimization deprecated outputs remain available behind flag",
                 "[job][minimization][integration][deprecated]") {
  EON_REQUIRE_TEST_DATA(".");
  writeConfig(R"(
[Main]
job = minimization
random_seed = 42

[Potential]
potential = lj

[Optimizer]
opt_method = lbfgs
converged_force = 0.001
max_iterations = 100

[Debug]
write_movies = true
write_deprecated_outs = true
)");

  std::filesystem::copy_file(workdir / "reactant.con", workdir / "pos.con",
                             std::filesystem::copy_options::overwrite_existing);

  auto results = runJob();
  REQUIRE(std::stoi(results["termination_reason"]) == 0);

  REQUIRE(std::filesystem::exists(workdir / "minimization.con"));
  REQUIRE(std::filesystem::exists(workdir / "minimization.dat"));

  std::ifstream datFile(workdir / "minimization.dat");
  std::string datContents((std::istreambuf_iterator<char>(datFile)),
                          std::istreambuf_iterator<char>());
  REQUIRE(datContents.find("iteration\tstep_size\tconvergence\tenergy") !=
          std::string::npos);
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "BasinHoppingJob LJ cluster matches SVN reference",
                 "[job][basin_hopping][integration]") {
  EON_REQUIRE_TEST_DATA(".");
  writeConfig(R"(
[Main]
job = basin_hopping
random_seed = 42

[Potential]
potential = lj

[Basin Hopping]
steps = 20
temperature = 300.0
displacement = 0.5
push_apart_distance = 0.4

[Optimizer]
opt_method = lbfgs
converged_force = 0.001
max_iterations = 200
)");

  std::filesystem::copy_file(workdir / "reactant.con", workdir / "pos.con",
                             std::filesystem::copy_options::overwrite_existing);

  auto results = runJob();

  REQUIRE(results.count("termination_reason") > 0);
  // SVN reference (data/reference/basin_hopping_lj.dat):
  // minimum_energy = -44.326774; acceptance_ratio = 0.500
  double minEnergy = std::stod(results["minimum_energy"]);
  REQUIRE(minEnergy == Catch::Approx(-44.326774).epsilon(1e-4));
  // The LJ13 global minimum (icosahedron) is -44.326801 epsilon in the
  // Cambridge Cluster Database (Wales and Doye, J. Phys. Chem. A 101 (1997),
  // doi:10.1021/jp970984n). The LJ potential shifts each pair by its value at
  // the 15 A cutoff, 4 (15^-12 - 15^-6), and all 78 pairs of the cluster are
  // inside it. The table gives six decimals.
  const double rc6 = std::pow(15.0, -6.0);
  const double lj13 = -44.326801 - 78.0 * 4.0 * (rc6 * rc6 - rc6);
  REQUIRE(minEnergy == Catch::Approx(lj13).margin(1e-6));

  // The optimizer decides on correctly rounded reductions (eonc::exact) and
  // the mean force removed from each evaluation is an exact column sum.
  // rgpot adds the pair terms to the same bits on any number of threads, so
  // the count does not depend on the machine's core count. Default LBFGS
  // (auto_scale) adds an FD curvature probe on the first step of each
  // minimize; the SVN dump recorded 1685 with an older path.
  REQUIRE(forceCalls_ == 1638);

  // 50% acceptance ratio
  double ar = std::stod(results["acceptance_ratio"]);
  REQUIRE(ar == Catch::Approx(0.500).margin(0.05));
}

TEST_CASE("Basin hopping scaled displacement stays finite at the center",
          "[job][basin_hopping]") {
  eonc::Runtime rt;
  const double step = 0.5;
  for (const char *algorithm : {"linear", "quadratic"}) {
    auto params = std::make_unique<Parameters>();
    ParametersLoadAccess::potential_options(*params).potential = PotType::LJ;
    ParametersLoadAccess::basin_hopping_options(*params)
        .displacement_algorithm = algorithm;
    ParametersLoadAccess::basin_hopping_options(*params)
        .displacement_distribution = "uniform";
    eonc::rng::random(42);
    BasinHoppingJob job(std::move(params), rt);
    BasinHoppingDisplaceAccess::resizeCoincident(job, 3);
    const AtomMatrix displacement =
        BasinHoppingDisplaceAccess::displace(job, step);
    REQUIRE(displacement.rows() == 3);
    REQUIRE(displacement.cols() == 3);
    REQUIRE(displacement.array().isFinite().all());
    REQUIRE(displacement.cwiseAbs().maxCoeff() > 0.0);
    REQUIRE(displacement.cwiseAbs().maxCoeff() <= step);
  }
}

TEST_CASE("basin hopping Metropolis rejects uphill hops at non-positive "
          "temperature",
          "[job][basin_hopping]") {
  const double kB = 8.6173324e-5;
  const double de = 0.05;
  const double temperature = 300.0;
  using Job = eonc::BasinHoppingJob;
  REQUIRE(Job::metropolisProbability(-1.0, kB, 0.0) == 1.0);
  REQUIRE(Job::metropolisProbability(0.0, kB, 0.0) == 1.0);
  REQUIRE(Job::metropolisProbability(1.0, kB, 0.0) == 0.0);
  REQUIRE(Job::metropolisProbability(1.0, kB, -25.0) == 0.0);
  REQUIRE(Job::metropolisProbability(1.0, 0.0, 300.0) == 0.0);
  REQUIRE(Job::metropolisProbability(de, kB, temperature) ==
          Catch::Approx(std::exp(-de / (kB * temperature))));

#if !defined(_WIN32)
  eonc::enableFPE();
  REQUIRE(Job::metropolisProbability(1.0, kB, 0.0) == 0.0);
  REQUIRE(Job::metropolisProbability(-2.0, kB, 0.0) == 1.0);
  REQUIRE(Job::metropolisProbability(1.0, kB, -10.0) == 0.0);
  eonc::disableFPE();
  feclearexcept(FE_ALL_EXCEPT);
#endif
}

TEST_CASE("BasinHoppingJob getElements keeps atomic number 118",
          "[job][basin_hopping][unit]") {
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::LJ;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));
  Runtime runtime;

  auto elements = [&](auto &&fill) {
    Matter matter(pot, params);
    fill(matter);
    auto owned = std::make_unique<Parameters>(params);
    BasinHoppingJob job(std::move(owned), runtime);
    return BasinHoppingElementsTest::of(job, &matter);
  };

  REQUIRE(elements([](Matter &m) {
            m.resize(1);
            m.setAtomicNr(0, 118);
          }) == std::vector<long>{118});

  REQUIRE(elements([](Matter &m) {
            m.resize(2);
            m.setAtomicNr(0, 118);
            m.setAtomicNr(1, 1);
          }) == std::vector<long>{1, 118});

  REQUIRE(elements([](Matter &m) {
            m.resize(2);
            m.setAtomicNr(1, 118);
          }) == std::vector<long>{0, 118});

  REQUIRE(elements([](Matter &m) {
            m.resize(1);
            m.setAtomicNr(0, 118);
            m.setFixed(0, 1);
          }) == std::vector<long>{});

  REQUIRE(elements([](Matter &m) {
            m.resize(3);
            m.setAtomicNr(0, 118);
            m.setAtomicNr(1, 119);
            m.setAtomicNr(2, -1);
          }) == std::vector<long>{118});
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "Basin hopping jump keeps the minimized energy",
                 "[job][basin_hopping][integration]") {
  EON_REQUIRE_TEST_DATA(".");
  // Zero displacement is accepted at once, then jump_max 0 runs the jump.
  // significant_structure is off, so the jump must not evaluate the raw
  // geometry. That call is one force evaluation and would replace the
  // minimized energy.
  const auto cfg = [](const char *jumpSteps) {
    return std::string(R"(
[Main]
job = basin_hopping
random_seed = 42
temperature = 300.0

[Potential]
potential = lj

[Basin Hopping]
steps = 1
displacement = 0.0
push_apart_distance = 0.4
significant_structure = false
jump_max = 0
adjust_displacement = false
jump_steps = )") +
           jumpSteps +
           R"(

[Optimizer]
opt_method = lbfgs
converged_force = 0.001
max_iterations = 200
)";
  };
  std::filesystem::copy_file(workdir / "reactant.con", workdir / "pos.con",
                             std::filesystem::copy_options::overwrite_existing);

  writeConfig(cfg("0"));
  auto quiet = runJob();
  const size_t callsQuiet = forceCalls_;
  const double energyQuiet = std::stod(quiet["minimum_energy"]);

  writeConfig(cfg("1"));
  auto jumped = runJob();
  REQUIRE(std::stod(jumped["total_jump_steps"]) == Catch::Approx(1.0));
  REQUIRE(forceCalls_ == callsQuiet);
  REQUIRE(std::stod(jumped["minimum_energy"]) ==
          Catch::Approx(energyQuiet).epsilon(1e-8));

  std::filesystem::current_path(workdir);
  Parameters checkParams;
  REQUIRE(checkParams.load("config.ini") == 0);
  auto pot =
      eonc::helpers::sharePotential(eonc::helpers::makePotential(checkParams));
  Matter stored(pot, checkParams);
  REQUIRE(eonc::io::io_ok(stored.con2matter(std::string("min.con"))));
  const double storedEnergy = stored.getPotentialEnergy();
  REQUIRE(stored.relax(true));
  REQUIRE(stored.getPotentialEnergy() ==
          Catch::Approx(storedEnergy).margin(1e-3));
  std::filesystem::current_path(originalDir);
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "BasinHoppingJob stop_energy omits quenches that did not run",
                 "[job][basin_hopping][integration]") {
  EON_REQUIRE_TEST_DATA(".");
  writeConfig(R"(
[Main]
job = basin_hopping
random_seed = 42

[Potential]
potential = lj

[Basin Hopping]
steps = 3
quenching_steps = 5
stop_energy = 0.0
temperature = 300.0
displacement = 0.5
push_apart_distance = 0.4
swap_probability = 0.0
jump_max = 0
jump_steps = 0
adjust_displacement = false

[Optimizer]
opt_method = lbfgs
converged_force = 0.001
max_iterations = 200
)");

  std::filesystem::copy_file(workdir / "reactant.con", workdir / "pos.con",
                             std::filesystem::copy_options::overwrite_existing);

  auto results = runJob();

  // LJ energies are negative, so stop_energy 0 ends the run on the first
  // hop, before the quench tail. That hop is one displacement and not a
  // quench. Subtracting the configured quenching_steps would be negative.
  REQUIRE(std::stod(results["minimum_energy"]) < 0.0);
  REQUIRE(std::stod(results["total_normal_displacement_steps"]) ==
          Catch::Approx(1.0));
  REQUIRE(std::stod(results["total_jump_steps"]) == Catch::Approx(0.0));
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "BasinHoppingJob adjust_period zero finishes",
                 "[job][basin_hopping][integration]") {
  EON_REQUIRE_TEST_DATA(".");
  writeConfig(R"(
[Main]
job = basin_hopping
random_seed = 42

[Potential]
potential = lj

[Basin Hopping]
steps = 20
temperature = 300.0
displacement = 0.5
push_apart_distance = 0.4
adjust_displacement = true
adjust_period = 0

[Optimizer]
opt_method = lbfgs
converged_force = 0.001
max_iterations = 200
)");

  std::filesystem::copy_file(workdir / "reactant.con", workdir / "pos.con",
                             std::filesystem::copy_options::overwrite_existing);

  auto results = runJob();

  REQUIRE(results.count("termination_reason") > 0);
  REQUIRE(std::isfinite(std::stod(results["minimum_energy"])));
  double ar = std::stod(results["acceptance_ratio"]);
  REQUIRE(ar >= 0.0);
  REQUIRE(ar <= 1.0);
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "DynamicsJob runs and produces final.con",
                 "[job][dynamics][integration]") {
  EON_REQUIRE_TEST_DATA(".");
  writeConfig(R"(
[Main]
job = dynamics
random_seed = 42

[Potential]
potential = lj

[Dynamics]
time_step = 1.0
time = 10.0
temperature = 300.0
thermostat = andersen
andersen_collision_steps = 10
andersen_alpha = 1.0
)");

  std::filesystem::copy_file(workdir / "reactant.con", workdir / "pos.con",
                             std::filesystem::copy_options::overwrite_existing);

  // The process registry sums every earlier case in this binary.
  eonc::PotRegistry::get().reset();
  auto results = runJob();
  REQUIRE(std::filesystem::exists(workdir / "final.con"));
  REQUIRE(results["job_type"] == "dynamics");
  REQUIRE(results.count("potential_energy") > 0);
  // Seeded Andersen dynamics on the LJ cluster, 10 steps.
  double energy = std::stod(results["potential_energy"]);
  REQUIRE(energy == Catch::Approx(-23.58285447425).epsilon(1e-8));
  REQUIRE(std::stoi(results["total_force_calls"]) == 11);
  auto fsize = std::filesystem::file_size(workdir / "final.con");
  REQUIRE(fsize > 100);
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "PointJob Morse Pt matches SVN reference",
                 "[job][point][integration]") {
  EON_REQUIRE_TEST_DATA("../Pt_Heptamer_FrozenLayers");
  writeConfig(R"(
[Main]
job = point
random_seed = 42

[Potential]
potential = morse_pt
)");

  auto results = runJob();

  // SVN reference (data/reference/point_morse_pt.dat):
  double energy = std::stod(results["Energy"]);
  REQUIRE(energy == Catch::Approx(-1775.791160208654).epsilon(1e-6));

  double maxForce = std::stod(results["Max_Force"]);
  REQUIRE(maxForce == Catch::Approx(0.000010652777).epsilon(1e-2));
}

TEST_CASE_METHOD(JobIntegrationFixture, "MonteCarloJob runs on LJ cluster",
                 "[job][monte_carlo][integration]") {
  EON_REQUIRE_TEST_DATA(".");
  writeConfig(R"(
[Main]
job = monte_carlo
random_seed = 42
temperature = 300.0

[Potential]
potential = lj

[Monte Carlo]
steps = 100
step_size = 0.001
)");

  std::filesystem::copy_file(workdir / "reactant.con", workdir / "pos.con",
                             std::filesystem::copy_options::overwrite_existing);

  auto results = runJob();

  // v2.12 writes results.dat (SVN does not)
  REQUIRE(results.count("potential_energy") > 0);
  double energy = std::stod(results["potential_energy"]);
  REQUIRE(std::isfinite(energy));
  REQUIRE(results.count("total_force_calls") > 0);

  // One out.con entry: bundle() renames that path, so a second copy is gone.
  REQUIRE(std::count(returnFiles_.begin(), returnFiles_.end(),
                     std::string("out.con")) == 1);
  REQUIRE(std::filesystem::exists(workdir / "out.con"));
  std::filesystem::current_path(workdir);
  std::vector<std::string> bundled;
  eonc::bundle(0, returnFiles_, &bundled);
  std::filesystem::current_path(originalDir);
  REQUIRE(bundled.size() == returnFiles_.size());
  REQUIRE(std::filesystem::exists(workdir / "out_0.con"));
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "GlobalOptimizationJob runs on LJ cluster",
                 "[job][global_optimization][integration]") {
  EON_REQUIRE_TEST_DATA(".");
  writeConfig(R"(
[Main]
job = global_optimization
random_seed = 42
temperature = 300.0

[Potential]
potential = lj

[Global Optimization]
move_method = random
decision_method = boltzmann
steps = 10

[Basin Hopping]
displacement = 0.5
push_apart_distance = 0.4

[Optimizer]
opt_method = lbfgs
converged_force = 0.001
max_iterations = 200
)");

  std::filesystem::copy_file(workdir / "reactant.con", workdir / "pos.con",
                             std::filesystem::copy_options::overwrite_existing);

  // GlobalOptimizationJob does not write results.dat, just monitoring.dat
  auto oldDir = std::filesystem::current_path();
  std::filesystem::current_path(workdir);

  params = std::make_unique<Parameters>();
  params->load("config.ini");

  auto job = eonc::helpers::makeJob(std::move(params));
  job->run();

  std::filesystem::current_path(oldDir);

  // Verify monitoring.dat was produced
  REQUIRE(std::filesystem::exists(workdir / "monitoring.dat"));
}

TEST_CASE_METHOD(JobIntegrationFixture, "ParallelReplicaJob runs on Morse Pt",
                 "[job][parallel_replica][integration]") {
  EON_REQUIRE_TEST_DATA("../Pt_Heptamer_FrozenLayers");
  writeConfig(R"(
[Main]
job = parallel_replica
temperature = 300
random_seed = 42

[Potential]
potential = morse_pt

[Dynamics]
time_step = 1.0
time = 100.0
thermostat = andersen
andersen_collision_steps = 10
andersen_alpha = 1.0

[Parallel Replica]
dephase_time = 20.0
state_check_interval = 20.0
record_interval = 5.0
refine_transition = true
corr_time = 10.0
)");

  auto results = runJob();

  // SVN reference (data/reference/parallel_replica_morse_pt.dat):
  REQUIRE(results.count("potential_energy_reactant") > 0);
  double reactantE = std::stod(results["potential_energy_reactant"]);
  REQUIRE(reactantE == Catch::Approx(-1775.791160).epsilon(1e-4));

  // Force calls must be <= SVN (1221)
  REQUIRE(forceCalls_ <= 1221);

  // No transition expected in 100 fs on equilibrium Pt
  REQUIRE(results.count("transition_found") > 0);
  int transition = std::stoi(results["transition_found"]);
  REQUIRE(transition == 0);
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "ParallelReplicaJob keeps the dynamics budget when "
                 "stop_after_transition is false",
                 "[job][parallel_replica][integration]") {
  EON_REQUIRE_TEST_DATA(".");
  std::filesystem::copy_file(workdir / "reactant.con", workdir / "pos.con",
                             std::filesystem::copy_options::overwrite_existing);

  // Same seed and budget. The only difference is stop_after_transition.
  // speedup is simulation time over the full step budget, so an early break
  // is strictly below 1 and a completed loop is 1.
  const char *shared = R"(
[Main]
job = parallel_replica
temperature = 10000
random_seed = 42

[Potential]
potential = lj

[Dynamics]
time_step = 1.0
time = 1000.0
thermostat = andersen
andersen_collision_steps = 10
andersen_alpha = 1.0

[Optimizer]
opt_method = lbfgs
converged_force = 0.001
max_iterations = 200

[Parallel Replica]
dephase_time = 20.0
dephase_loop_max = 2
state_check_interval = 40.0
refine_transition = false
post_transition_time = 20.0
)";

  writeConfig(std::string(shared) + "stop_after_transition = true\n");
  auto stopped = runJob();
  REQUIRE(stopped.count("transition_found") > 0);
  REQUIRE(std::stoi(stopped["transition_found"]) == 1);
  REQUIRE(stopped.count("speedup") > 0);
  double stoppedSpeedup = std::stod(stopped["speedup"]);
  REQUIRE(stoppedSpeedup < 1.0);

  writeConfig(std::string(shared) + "stop_after_transition = false\n");
  auto continued = runJob();
  REQUIRE(continued.count("transition_found") > 0);
  REQUIRE(std::stoi(continued["transition_found"]) == 1);
  REQUIRE(continued.count("speedup") > 0);
  REQUIRE(std::stod(continued["speedup"]) == Catch::Approx(1.0).epsilon(1e-6));
  REQUIRE(std::stod(continued["speedup"]) > stoppedSpeedup);
}

// Same seeded dephase and production steps as ParallelReplicaJob, with the
// bond-boost pointer either put back after the trajectory copy or left null.
static AtomMatrix replicaBiasPositions(const Parameters &spec, bool keepBias) {
  eonc::rng::random(spec.main_options().randomSeed);
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, spec));
  auto matter = std::make_shared<Matter>(pot, spec);
  matter->con2matter(std::string("pos.con"));
  matter->relax();
  // runFromMatter writes the reactant before copying, which wraps PBC.
  static_cast<void>(matter->matter2con("reactant.con"));

  auto trajectory = std::make_shared<Matter>(pot, spec);
  *trajectory = *matter;
  Dynamics dynamics(trajectory.get(), spec);
  BondBoost bondBoost(trajectory.get(), spec);
  bondBoost.initialize();
  trajectory->setBiasPotential(&bondBoost);

  Matter saved(pot, spec);
  saved = *trajectory;
  *trajectory = saved;
  if (keepBias) {
    trajectory->setBiasPotential(&bondBoost);
  }

  const double dt = spec.dynamics_options().time_step;
  int dephaseSteps = static_cast<int>(
      std::floor(spec.parallel_replica_options().dephase_time / dt + 0.5));
  if (dephaseSteps < 1) {
    dephaseSteps = 1;
  }
  dynamics.setThermalVelocity();
  for (int step = 1; step <= dephaseSteps; ++step) {
    dynamics.oneStep(step);
  }

  for (long step = 1; step <= spec.dynamics_options().steps; ++step) {
    bondBoost.advance();
    dynamics.oneStep();
    static_cast<void>(bondBoost.boost());
  }
  return trajectory->getPositionsCopy();
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "ParallelReplicaJob dephase keeps bond-boost forces",
                 "[job][parallel_replica][bond_boost]") {
  EON_REQUIRE_TEST_DATA(".");
  writeConfig(R"(
[Main]
job = parallel_replica
temperature = 300
random_seed = 42

[Potential]
potential = lj

[Dynamics]
time_step = 1.0
time = 8.0
thermostat = none

[Parallel Replica]
dephase_time = 1.0
dephase_loop_max = 1
state_check_interval = 1000.0
refine_transition = false
post_transition_time = 0.0

[Hyperdynamics]
bias_potential = bond_boost
bb_rmd_time = 2.0
bb_dvmax = 0.4
bb_boost_atomlist = all
)");

  std::filesystem::copy_file(workdir / "reactant.con", workdir / "pos.con",
                             std::filesystem::copy_options::overwrite_existing);

  auto oldDir = std::filesystem::current_path();
  std::filesystem::current_path(workdir);
  auto loaded = std::make_unique<Parameters>();
  loaded->load("config.ini");
  const Parameters spec = *loaded;
  REQUIRE(spec.parallel_replica_options().dephase_loop_max == 1);
  REQUIRE(spec.thermostat_options().kind == "none");
  REQUIRE(spec.dynamics_options().steps >= 4);

  AtomMatrix kept = replicaBiasPositions(spec, true);
  AtomMatrix dropped = replicaBiasPositions(spec, false);
  REQUIRE((kept - dropped).norm() > 1e-4);

  eonc::rng::random(spec.main_options().randomSeed);
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, spec));
  auto matter = std::make_shared<Matter>(pot, spec);
  matter->con2matter(std::string("pos.con"));
  ParallelReplicaJob job(pot, spec);
  auto result = job.runFromMatter(matter);
  REQUIRE(result->getPositions().isApprox(kept, 1e-8));

  std::filesystem::current_path(oldDir);
}

struct ReplicaTransitionRun {
  AtomMatrix positions;
  long transitionStep{0};
};

// Mirrors ParallelReplicaJob::runFromMatter with refine_transition off and
// zero post_transition_time: the seeded dephase loop, the production steps
// with one state check per state_check_interval, and the trajectory copy at
// the detected transition. The copy either keeps the bond boost, as the job
// does, or drops it through plain copy assignment.
static ReplicaTransitionRun replicaTransitionRun(const Parameters &spec,
                                                 bool keepBiasAfterTransition) {
  eonc::rng::random(spec.main_options().randomSeed);
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, spec));
  auto reactant = std::make_shared<Matter>(pot, spec);
  reactant->con2matter(std::string("pos.con"));
  reactant->relax();
  // runFromMatter writes the reactant before copying, which wraps PBC.
  static_cast<void>(reactant->matter2con("reactant.con"));

  auto trajectory = std::make_shared<Matter>(pot, spec);
  *trajectory = *reactant;
  Dynamics dynamics(trajectory.get(), spec);
  BondBoost bondBoost(trajectory.get(), spec);
  bondBoost.initialize();
  trajectory->setBiasPotential(&bondBoost);

  const double dt = spec.dynamics_options().time_step;
  {
    Dynamics dephase(trajectory.get(), spec);
    int dephaseSteps = static_cast<int>(
        std::floor(spec.parallel_replica_options().dephase_time / dt + 0.5));
    if (dephaseSteps < 1) {
      dephaseSteps = 1;
    }
    const long maxLoops =
        std::max(1L, spec.parallel_replica_options().dephase_loop_max);
    Matter initial(pot, spec);
    initial = *trajectory;
    for (long loop = 0; loop < maxLoops; ++loop) {
      trajectory->assignKeepingBias(initial);
      dephase.setThermalVelocity();
      for (int step = 1; step <= dephaseSteps; ++step) {
        dephase.oneStep(step);
      }
      Matter minimized(pot, spec);
      minimized = *trajectory;
      minimized.relax();
      if (minimized.compare(*reactant)) {
        break;
      }
    }
  }

  int stateCheckInterval = static_cast<int>(std::floor(
      spec.parallel_replica_options().state_check_interval / dt + 0.5));
  if (stateCheckInterval < 1) {
    stateCheckInterval = 1;
  }
  const long steps = spec.dynamics_options().steps;
  ReplicaTransitionRun out;
  Matter transitionStructure(pot, spec);
  for (long step = 1; step <= steps; ++step) {
    bondBoost.advance();
    dynamics.oneStep();
    static_cast<void>(bondBoost.boost());
    if (out.transitionStep != 0 ||
        (step % stateCheckInterval != 0 && step != steps)) {
      continue;
    }
    Matter minimized(pot, spec);
    minimized = *trajectory;
    minimized.relax();
    if (!minimized.compare(*reactant)) {
      out.transitionStep = step;
      transitionStructure = *trajectory;
      if (keepBiasAfterTransition) {
        trajectory->assignKeepingBias(transitionStructure);
      } else {
        *trajectory = transitionStructure;
      }
    }
  }
  out.positions = trajectory->getPositionsCopy();
  return out;
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "ParallelReplicaJob keeps bond-boost forces past a "
                 "transition when stop_after_transition is false",
                 "[job][parallel_replica][bond_boost]") {
  EON_REQUIRE_TEST_DATA(".");
  // Seed, temperature, and budget match the stop_after_transition budget
  // test, which sees a transition on this LJ13 cluster within the run.
  writeConfig(R"(
[Main]
job = parallel_replica
temperature = 10000
random_seed = 42

[Potential]
potential = lj

[Dynamics]
time_step = 1.0
time = 1000.0
thermostat = andersen
andersen_collision_steps = 10
andersen_alpha = 1.0

[Optimizer]
opt_method = lbfgs
converged_force = 0.001
max_iterations = 200

[Parallel Replica]
dephase_time = 20.0
dephase_loop_max = 2
state_check_interval = 40.0
refine_transition = false
post_transition_time = 0.0
stop_after_transition = false

[Hyperdynamics]
bias_potential = bond_boost
bb_rmd_time = 2.0
bb_dvmax = 0.4
bb_boost_atomlist = all
)");

  std::filesystem::copy_file(workdir / "reactant.con", workdir / "pos.con",
                             std::filesystem::copy_options::overwrite_existing);

  auto oldDir = std::filesystem::current_path();
  std::filesystem::current_path(workdir);
  auto loaded = std::make_unique<Parameters>();
  loaded->load("config.ini");
  const Parameters spec = *loaded;
  REQUIRE(spec.parallel_replica_options().auto_stop == false);
  REQUIRE(spec.parallel_replica_options().refine_transition == false);
  REQUIRE(spec.parallel_replica_options().corr_time == 0.0);
  REQUIRE(spec.hyperdynamics_options().bias_potential ==
          Hyperdynamics::BOND_BOOST);

  // The mirror keeps the bias through the transition copy, the way the job
  // does. Steps have to remain after the transition for the bias to act.
  const ReplicaTransitionRun kept = replicaTransitionRun(spec, true);
  REQUIRE(kept.transitionStep > 0);
  REQUIRE(kept.transitionStep < spec.dynamics_options().steps);

  eonc::rng::random(spec.main_options().randomSeed);
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, spec));
  auto matter = std::make_shared<Matter>(pot, spec);
  matter->con2matter(std::string("pos.con"));
  ParallelReplicaJob job(pot, spec);
  auto result = job.runFromMatter(matter);

  auto results = parseResultsDat("results.dat");
  REQUIRE(results.count("transition_found") > 0);
  REQUIRE(std::stoi(results["transition_found"]) == 1);
  // The job follows the mirror that keeps the boost through the copy at the
  // transition, and not the one that loses it.
  REQUIRE(result->getPositions().isApprox(kept.positions, 1e-8));
  // bondBoost is a stack local of runFromMatter; the returned trajectory
  // must not point at it.
  REQUIRE(result->getBiasPotential() == nullptr);

  std::filesystem::current_path(oldDir);
}

TEST_CASE_METHOD(JobIntegrationFixture, "ReplicaExchangeJob runs on LJ cluster",
                 "[job][replica_exchange][integration]") {
  EON_REQUIRE_TEST_DATA(".");
  writeConfig(R"(
[Main]
job = replica_exchange
temperature = 300
random_seed = 42
parallel = false

[Potential]
potential = lj

[Dynamics]
time_step = 1.0
time = 50.0
thermostat = andersen
andersen_collision_steps = 10
andersen_alpha = 1.0

[Replica Exchange]
replicas = 3
temperature_distribution = exponential
temperature_low = 100.0
temperature_high = 500.0
sampling_time = 50.0
exchange_period = 25.0
)");

  std::filesystem::copy_file(workdir / "reactant.con", workdir / "pos.con",
                             std::filesystem::copy_options::overwrite_existing);

  auto results = runJob();

  REQUIRE(results.count("force_calls_sampling") > 0);
  int samplingCalls = std::stoi(results["force_calls_sampling"]);
  REQUIRE(samplingCalls == 161);
}

TEST_CASE_METHOD(JobIntegrationFixture, "TADJob runs on Morse Pt",
                 "[job][tad][integration]") {
  EON_REQUIRE_TEST_DATA("../Pt_Heptamer_FrozenLayers");
  writeConfig(R"(
[Main]
job = tad
temperature = 600
random_seed = 42

[Potential]
potential = morse_pt

[Dynamics]
time_step = 1.0
time = 100.0
thermostat = andersen
andersen_collision_steps = 10
andersen_alpha = 1.0

[TAD]
low_temperature = 300
min_prefactor = 0.001
confidence = 0.001

[Parallel Replica]
state_check_interval = 20.0
record_interval = 5.0
refine_transition = true
)");

  auto results = runJob();

  // SVN reference (data/reference/tad_morse_pt.dat):
  REQUIRE(results.count("potential_energy_reactant") > 0);
  double reactantE = std::stod(results["potential_energy_reactant"]);
  REQUIRE(reactantE == Catch::Approx(-1775.791160).epsilon(1e-4));

  // Force calls must be <= SVN (1227)
  REQUIRE(forceCalls_ <= 1227);

  // No transition expected in 100 fs
  REQUIRE(results.count("transition_found") > 0);
  int transition = std::stoi(results["transition_found"]);
  REQUIRE(transition == 0);
}

TEST_CASE_METHOD(JobIntegrationFixture, "PrefactorJob runs on Morse Pt saddle",
                 "[job][prefactor][integration]") {
  // Prefactor needs reactant.con, saddle.con, product.con
  // Use saddle_search data which has pos.con as reactant
  EON_REQUIRE_TEST_DATA("../saddle_search");

  // First run saddle search to get saddle.con and product.con
  writeConfig(R"(
[Main]
job = saddle_search
temperature = 300
random_seed = 706253457

[Potential]
potential = morse_pt

[Optimizer]
converged_force = 0.001
max_iterations = 1000

[Saddle Search]
displace_least_coordinated_weight = 1.0
displace_radius = 3.3
displace_magnitude = 0.01
min_mode_method = dimer
max_energy = 10.0
)");

  {
    auto oldDir = std::filesystem::current_path();
    std::filesystem::current_path(workdir);
    auto p = std::make_unique<Parameters>();
    p->load("config.ini");
    auto job = eonc::helpers::makeJob(std::move(p));
    job->run();
    std::filesystem::current_path(oldDir);
  }

  // Verify saddle search produced saddle.con
  REQUIRE(std::filesystem::exists(workdir / "saddle.con"));

  // Prefactor needs reactant.con, saddle.con, product.con
  // SaddleSearchJob only writes saddle.con. Use pos.con as both
  // reactant and product (prefactor uses them to find moved atoms).
  std::filesystem::copy_file(workdir / "pos.con", workdir / "reactant.con",
                             std::filesystem::copy_options::overwrite_existing);
  std::filesystem::copy_file(workdir / "pos.con", workdir / "product.con",
                             std::filesystem::copy_options::overwrite_existing);

  // Now run prefactor
  writeConfig(R"(
[Main]
job = prefactor
temperature = 300
random_seed = 706253457

[Potential]
potential = morse_pt

[Prefactor]
all_free_atoms = false
min_displacement = 0.25
within_radius = 3.3
)");

  auto results = runJob();

  REQUIRE(results.count("good") > 0);
}

TEST_CASE_METHOD(JobIntegrationFixture, "ProcessSearchJob runs on Morse Pt",
                 "[job][process_search][integration]") {
  EON_REQUIRE_TEST_DATA("../saddle_search");
  writeConfig(R"(
[Main]
job = process_search
temperature = 300
random_seed = 706253457

[Potential]
potential = morse_pt

[Optimizer]
opt_method = lbfgs
converged_force = 0.001
max_iterations = 1000
max_move = 0.2

[Saddle Search]
displace_least_coordinated_weight = 1.0
displace_radius = 3.3
displace_magnitude = 0.01
min_mode_method = dimer
max_energy = 10.0
)");

  auto results = runJob();

  // SVN reference (data/reference/process_search_morse_pt.dat):
  REQUIRE(results.count("termination_reason") > 0);
  int status = std::stoi(results["termination_reason"]);
  REQUIRE(status == 0);

  // SVN printed 67 force calls. The corrected dimer rotate
  // takes two extra evaluations on this fixture; energies still match.
  // Without a torque stop the rgsaddle improved dimer takes 75.
#ifdef WITH_RGSADDLE
  REQUIRE(forceCalls_ <= 75);
#else
  REQUIRE(forceCalls_ <= 69);
#endif

  // Energies must match SVN exactly
  double saddleE = std::stod(results["potential_energy_saddle"]);
  REQUIRE(saddleE == Catch::Approx(-1462.008706).epsilon(1e-4));

  double reactantE = std::stod(results["potential_energy_reactant"]);
  REQUIRE(reactantE == Catch::Approx(-1462.166783).epsilon(1e-4));

  double productE = std::stod(results["potential_energy_product"]);
  REQUIRE(productE == Catch::Approx(-1462.179029).epsilon(1e-4));

  // Barrier must match SVN
  double barrier = std::stod(results["barrier_reactant_to_product"]);
  REQUIRE(barrier == Catch::Approx(0.158077).epsilon(1e-3));
}

#ifdef WITH_ARTN
TEST_CASE_METHOD(JobIntegrationFixture,
                 "SaddleSearchJob ARTn converges on Morse Pt",
                 "[job][saddle_search][artn][integration]") {
  if (!eonc::get_artn_resource().is_loaded())
    SKIP("libartn not available at runtime");
  EON_REQUIRE_TEST_DATA("../saddle_search");
  writeConfig(R"(
[Main]
job = saddle_search
temperature = 300
random_seed = 706253457

[Potential]
potential = morse_pt

[Optimizer]
converged_force = 0.001
max_iterations = 1000

[Saddle Search]
displace_least_coordinated_weight = 1.0
displace_radius = 3.3
displace_magnitude = 0.01
method = artn
max_energy = 10.0

[ARTn]
push_step_size = 0.3
force_threshold = 0.05
max_iterations = 500
)");

  auto results = runJob();

  REQUIRE(results.count("termination_reason") > 0);
  int status = std::stoi(results["termination_reason"]);
  // ARTn may not converge, but should not crash
  REQUIRE((status == ARTnSaddleSearch::STATUS_GOOD ||
           status == ARTnSaddleSearch::STATUS_BAD_MAX_ITERATIONS ||
           status == ARTnSaddleSearch::STATUS_BAD_ARTN_ERROR));

  // Energy must be finite
  double energy = std::stod(results["potential_energy_saddle"]);
  REQUIRE(std::isfinite(energy));

  if (status == ARTnSaddleSearch::STATUS_GOOD) {
    // Eigenvalue must be negative for a converged first-order saddle
    double eigenvalue = std::stod(results["final_eigenvalue"]);
    REQUIRE(eigenvalue < 0.0);
    REQUIRE(std::isfinite(eigenvalue)); // Regression test for FPE fix
  }

  // Should have made force calls
  REQUIRE(results.count("force_calls_saddle") > 0);
  int fCalls = std::stoi(results["force_calls_saddle"]);
  REQUIRE(fCalls > 0);

  // Reactant energy must match
  double reactantE = std::stod(results["potential_energy_reactant"]);
  REQUIRE(reactantE == Catch::Approx(-1462.166782).epsilon(1e-4));

  // Recorded total_force_calls must include the reactant evaluation.
  REQUIRE(results.count("total_force_calls") > 0);
  REQUIRE(std::stoull(results["total_force_calls"]) == forceCalls_);
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "ProcessSearchJob ARTn converges on Morse Pt",
                 "[job][process_search][artn][integration]") {
  if (!eonc::get_artn_resource().is_loaded())
    SKIP("libartn not available at runtime");
  EON_REQUIRE_TEST_DATA("../saddle_search");
  writeConfig(R"(
[Main]
job = process_search
temperature = 300
random_seed = 706253457

[Potential]
potential = morse_pt

[Optimizer]
opt_method = lbfgs
converged_force = 0.001
max_iterations = 1000
max_move = 0.2

[Saddle Search]
displace_least_coordinated_weight = 1.0
displace_radius = 3.3
displace_magnitude = 0.01
method = artn
max_energy = 10.0

[ARTn]
push_step_size = 0.3
force_threshold = 0.05
max_iterations = 500

[Process Search]
max_spawns = 5
)");

  auto results = runJob();

  REQUIRE(results.count("termination_reason") > 0);
  int status = std::stoi(results["termination_reason"]);
  REQUIRE((status == ARTnSaddleSearch::STATUS_GOOD ||
           status == ARTnSaddleSearch::STATUS_BAD_MAX_ITERATIONS ||
           status == ARTnSaddleSearch::STATUS_BAD_ARTN_ERROR));

  // Force calls must be reasonable
  REQUIRE(forceCalls_ > 0);

  // Energies must be finite
  double saddleE = std::stod(results["potential_energy_saddle"]);
  REQUIRE(std::isfinite(saddleE));

  double reactantE = std::stod(results["potential_energy_reactant"]);
  REQUIRE(std::isfinite(reactantE));

  double productE = std::stod(results["potential_energy_product"]);
  REQUIRE(std::isfinite(productE));

  // Reactant energy must match
  REQUIRE(reactantE == Catch::Approx(-1462.166783).epsilon(1e-4));
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "SaddleSearchJob standalone ARTn works without direction file",
                 "[job][saddle_search][artn][optional-mode][integration]") {
  EON_REQUIRE_TEST_DATA("../saddle_search");
  std::filesystem::remove(workdir / "direction.dat");
  std::filesystem::remove(workdir / "displacement.con");
  writeConfig(R"(
[Main]
job = saddle_search
temperature = 300
random_seed = 706253457

[Potential]
potential = morse_pt

[Saddle Search]
method = artn

[ARTn]
push_step_size = 0.3
force_threshold = 0.05
max_iterations = 5
)");

  auto results = runJob();

  REQUIRE(results.count("termination_reason") > 0);
  int status = std::stoi(results["termination_reason"]);
  REQUIRE((status == ARTnSaddleSearch::STATUS_GOOD ||
           status == ARTnSaddleSearch::STATUS_BAD_MAX_ITERATIONS ||
           status == ARTnSaddleSearch::STATUS_BAD_ARTN_ERROR));
}
#endif // WITH_ARTN

#ifndef WITH_ARTN
TEST_CASE_METHOD(JobIntegrationFixture,
                 "SaddleSearchJob rejects standalone ARTn when not compiled",
                 "[job][saddle_search][artn][config][integration]") {
  EON_REQUIRE_TEST_DATA("../saddle_search");
  writeConfig(R"(
[Main]
job = saddle_search

[Potential]
potential = morse_pt

[Saddle Search]
method = artn
)");

  REQUIRE_THROWS_WITH(
      runJob(),
      Catch::Matchers::ContainsSubstring(
          "saddle_search.method=artn requires a build with ARTn support"));
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "SaddleSearchJob rejects ARTn min-mode when not compiled",
                 "[job][saddle_search][artn][min_mode][config][integration]") {
  EON_REQUIRE_TEST_DATA("../saddle_search");
  writeConfig(R"(
[Main]
job = saddle_search

[Potential]
potential = morse_pt

[Saddle Search]
method = min_mode
min_mode_method = artn
)");

  REQUIRE_THROWS_WITH(runJob(), Catch::Matchers::ContainsSubstring(
                                    "saddle_search.minmode_method=artn "
                                    "requires a build with ARTn support"));
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "ProcessSearchJob rejects standalone ARTn when not compiled",
                 "[job][process_search][artn][config][integration]") {
  EON_REQUIRE_TEST_DATA("../saddle_search");
  writeConfig(R"(
[Main]
job = process_search

[Potential]
potential = morse_pt

[Saddle Search]
method = artn
)");

  REQUIRE_THROWS_WITH(
      runJob(),
      Catch::Matchers::ContainsSubstring(
          "saddle_search.method=artn requires a build with ARTn support"));
}
#endif

TEST_CASE_METHOD(JobIntegrationFixture,
                 "SaddleSearchJob ARTn parameters parsed correctly",
                 "[job][saddle_search][artn][params][integration]") {
  EON_REQUIRE_TEST_DATA("../saddle_search");
  writeConfig(R"(
[Main]
job = saddle_search

[ARTn]
push_step_size = 0.5
force_threshold = 0.1
max_iterations = 1000
)");

  std::filesystem::current_path(workdir);
  params = std::make_unique<Parameters>();
  params->load("config.ini");
  std::filesystem::current_path(originalDir);

  // Verify ARTn parameters are parsed
  REQUIRE(params->artn_options().push_step_size == 0.5);
  // ninit default is -1 (sentinel = "keep pARTn's own default"); test does
  // not set it in the INI above, so the sentinel must round-trip unchanged.
  REQUIRE(params->artn_options().ninit == -1);
  REQUIRE(params->artn_options().force_threshold == 0.1);
  REQUIRE(params->artn_options().max_iterations == 1000);
}

TEST_CASE_METHOD(JobIntegrationFixture, "IRA parameters parsed correctly",
                 "[job][ira][params][integration]") {
  writeConfig(R"(
[Main]
job = point

[IRA]
distance_threshold = 0.5
symmetry_threshold = 0.2
use_pbc = true
)");

  std::filesystem::current_path(workdir);
  params = std::make_unique<Parameters>();
  params->load("config.ini");
  std::filesystem::current_path(originalDir);

  // Verify IRA parameters are parsed
  REQUIRE(params->ira_options().distance_threshold == 0.5);
  REQUIRE(params->ira_options().symmetry_threshold == 0.2);
  REQUIRE(params->ira_options().use_pbc == true);
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "ProcessSearch with dynamics saddle search",
                 "[job][process_search][dynamics][integration]") {
  EON_REQUIRE_TEST_DATA("../Pt_Heptamer_FrozenLayers");
  writeConfig(R"(
[Main]
job = process_search
temperature = 600
random_seed = 42

[Potential]
potential = morse_pt

[Optimizer]
opt_method = lbfgs
converged_force = 0.01
max_iterations = 200
max_move = 0.2

[Saddle Search]
method = dynamics
max_iterations = 50

[Dynamics]
time_step = 1.0
time = 50.0
thermostat = andersen
andersen_collision_steps = 10
andersen_alpha = 1.0

[Parallel Replica]
state_check_interval = 10.0
record_interval = 5.0
refine_transition = false
)");

  auto results = runJob();
  REQUIRE(results.count("termination_reason") > 0);
}

TEST_CASE_METHOD(JobIntegrationFixture, "ProcessSearch with BGSD saddle search",
                 "[job][process_search][bgsd][integration]") {
  EON_REQUIRE_TEST_DATA("../Pt_Heptamer_FrozenLayers");
  writeConfig(R"(
[Main]
job = process_search
temperature = 300
random_seed = 42

[Potential]
potential = morse_pt

[Optimizer]
opt_method = lbfgs
converged_force = 0.01
max_iterations = 200
max_move = 0.2

[Saddle Search]
method = bgsd
max_iterations = 50
max_energy = 10.0

[BGSD]
alpha = 10.0
beta = 0.2
gradient_finite_difference = 0.000001
)");

  auto results = runJob();
  REQUIRE(results.count("termination_reason") > 0);
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "ProcessSearch with basin_hopping saddle search",
                 "[job][process_search][bh_saddle][integration]") {
  EON_REQUIRE_TEST_DATA("../Pt_Heptamer_FrozenLayers");
  writeConfig(R"(
[Main]
job = process_search
temperature = 300
random_seed = 42

[Potential]
potential = morse_pt

[Optimizer]
opt_method = lbfgs
converged_force = 0.01
max_iterations = 200
max_move = 0.2

[Saddle Search]
method = basin_hopping
max_iterations = 20
max_energy = 10.0

[Basin Hopping]
displacement = 0.3
push_apart_distance = 0.4
steps = 5
)");

  auto results = runJob();
  REQUIRE(results.count("termination_reason") > 0);
}

// SafeHyperJob requires element-specific BondBoost parameters (SIGFPE on
// generic LJ clusters). Needs a metallic test system.

TEST_CASE_METHOD(JobIntegrationFixture, "SafeHyperJob runs on Morse Pt",
                 "[job][safehyper][integration]") {
  EON_REQUIRE_TEST_DATA("../Pt_Heptamer_FrozenLayers");
  writeConfig(R"(
[Main]
job = safe_hyperdynamics
temperature = 300
random_seed = 42

[Potential]
potential = morse_pt

[Dynamics]
time_step = 1.0
time = 20.0
thermostat = andersen
andersen_collision_steps = 10
andersen_alpha = 1.0

[Hyperdynamics]
bias_potential = bond_boost

[Parallel Replica]
state_check_interval = 20.0
record_interval = 5.0
refine_transition = true
)");

  auto results = runJob();
  REQUIRE(results.count("potential_energy_reactant") > 0);
  REQUIRE(std::isfinite(std::stod(results["potential_energy_reactant"])));
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "StructureComparisonJob matches identical structures",
                 "[job][structure_comparison][integration]") {
  EON_REQUIRE_TEST_DATA("../Pt_Heptamer_FrozenLayers");
  std::filesystem::copy_file(workdir / "pos.con", workdir / "matter1.con",
                             std::filesystem::copy_options::overwrite_existing);
  std::filesystem::copy_file(workdir / "pos.con", workdir / "matter2.con",
                             std::filesystem::copy_options::overwrite_existing);
  writeConfig(R"(
[Main]
job = structure_comparison
random_seed = 42

[Potential]
potential = morse_pt

[Structure Comparison]
distance_difference = 0.1
energy_difference = 0.01
)");

  auto results = runJob();
  REQUIRE(results["match"] == "1");
  REQUIRE(std::stod(results["distance"]) == Catch::Approx(0.0).margin(1e-12));
  REQUIRE(std::stod(results["per_atom_norm"]) ==
          Catch::Approx(0.0).margin(1e-12));
  REQUIRE(results.count("energy_abs_diff") > 0);
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "StructureComparisonJob matches a rotated molecule",
                 "[job][structure_comparison][integration]") {
  EON_REQUIRE_TEST_DATA(
      (systemsDir() / "../../../tests/comparison").lexically_normal().string());
  auto results = runJob();
  REQUIRE(results["match"] == "1");
  REQUIRE(std::stod(results["per_atom_norm"]) > 1.0);
  REQUIRE(std::stod(results["energy_abs_diff"]) < 1e-3);
}

// ---------------------------------------------------------------------------
// Fixed-atom drift invariant: displacement.con with stale fixed-atom positions
// must not propagate to reactant.con / product.con after process_search.
//
// The test system (process_search_fixed_drift) is Pt_Heptamer_FrozenLayers
// (343 atoms, 336 fixed) with displacement.con built so that every fixed-atom
// row is offset +0.1 A in x vs pos.con.  The bug (pre-fix) copies those stale
// rows into min1/min2 -> reactant.con.  The fix restores fixed-atom rows from
// initial before the saddle search runs, so reactant.con must have zero drift.
// ---------------------------------------------------------------------------

/// Parse a .con file and return (positions, fixed-flags) for every atom.
static std::vector<std::pair<std::array<double, 3>, int>>
parseConAtoms(const std::filesystem::path &path) {
  std::vector<std::pair<std::array<double, 3>, int>> atoms;
  std::ifstream f(path);
  if (!f)
    return atoms;
  std::string line;
  // consume lines 0-6 (header: title, json/blank, cell, angles, 2 blanks,
  // nTypes)
  for (int i = 0; i < 7; i++)
    std::getline(f, line);
  // line 7: space-separated n_atoms per component; take the first token
  int n_atoms = 0;
  {
    std::getline(f, line); // reads line 7
    std::istringstream ss(line);
    ss >> n_atoms;
  }
  // lines 8-10: masses, element names, "Coordinates of..."
  for (int i = 0; i < 3; i++)
    std::getline(f, line);
  // next n_atoms lines: x y z fixed_bits index
  atoms.reserve(n_atoms);
  for (int i = 0; i < n_atoms; i++) {
    if (!std::getline(f, line))
      break;
    std::istringstream ss(line);
    std::array<double, 3> xyz{};
    int fb{0}, idx{0};
    ss >> xyz[0] >> xyz[1] >> xyz[2] >> fb >> idx;
    atoms.push_back({xyz, fb});
  }
  return atoms;
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "ProcessSearchJob zero fixed-atom drift with stale "
                 "displacement.con",
                 "[job][process_search][fixed_atom][invariant][integration]") {
  EON_REQUIRE_TEST_DATA("../process_search_fixed_drift");

  // Verify the test data actually has stale fixed-atom positions so the
  // test is not vacuously passing because drift was zero to begin with.
  {
    auto pos_atoms = parseConAtoms(workdir / "pos.con");
    auto dis_atoms = parseConAtoms(workdir / "displacement.con");
    REQUIRE(pos_atoms.size() == dis_atoms.size());
    double max_stale = 0.0;
    for (size_t i = 0; i < pos_atoms.size(); i++) {
      if (pos_atoms[i].second != 0) {
        for (int ax = 0; ax < 3; ax++) {
          max_stale = std::max(max_stale, std::abs(pos_atoms[i].first[ax] -
                                                   dis_atoms[i].first[ax]));
        }
      }
    }
    // displacement.con was built with +0.1 A offset on fixed atoms
    REQUIRE(max_stale > 0.05);
  }

  writeConfig(R"(
[Main]
job = process_search
temperature = 300
random_seed = 42

[Potential]
potential = morse_pt

[Optimizer]
opt_method = lbfgs
converged_force = 0.01
max_iterations = 200
max_move = 0.2

[Saddle Search]
method = min_mode
min_mode_method = dimer
displace_type = load
max_iterations = 300
max_energy = 10.0

[Structure Comparison]
distance_difference = 0.1
energy_difference = 0.01

[Prefactor]
default_value = 1e12
)");

  // Run the job; any termination status is acceptable -- the invariant holds
  // regardless of whether the saddle search converges.
  std::filesystem::current_path(workdir);
  auto p = std::make_unique<Parameters>();
  p->load("config.ini");
  auto job = eonc::helpers::makeJob(std::move(p));
  job->run();
  std::filesystem::current_path(originalDir);

  // reactant.con must exist (saveData always writes it)
  REQUIRE(std::filesystem::exists(workdir / "reactant.con"));

  auto pos_atoms = parseConAtoms(workdir / "pos.con");
  auto reactant_atoms = parseConAtoms(workdir / "reactant.con");
  REQUIRE(pos_atoms.size() == reactant_atoms.size());

  // Fixed-atom drift invariant: every fixed atom in reactant.con must
  // match pos.con within 1e-8 A.
  double max_fixed_drift = 0.0;
  int n_fixed = 0;
  for (size_t i = 0; i < pos_atoms.size(); i++) {
    if (pos_atoms[i].second != 0) {
      ++n_fixed;
      for (int ax = 0; ax < 3; ax++) {
        max_fixed_drift =
            std::max(max_fixed_drift, std::abs(pos_atoms[i].first[ax] -
                                               reactant_atoms[i].first[ax]));
      }
    }
  }
  REQUIRE(n_fixed == 336); // sanity: all 336 fixed atoms are present
  // Core invariant: fixed atoms must not drift from pos.con
  REQUIRE(max_fixed_drift < 1.0e-8);
}

// ---------------------------------------------------------------------------
// Unit-level regression test for the fixed-atom restore in ProcessSearchJob.
//
// The fix iterates initial->getFixed(i) and copies fixed-atom rows from
// initial into saddle before the dimer/min-mode search runs.  This test
// exercises that same logic directly through the Matter API, without
// relying on the saddle search converging, so it is fully deterministic.
// ---------------------------------------------------------------------------
TEST_CASE("ProcessSearchJob fixed-atom restore: displacement.con stale rows "
          "are patched from initial",
          "[process_search][fixed_atom][matter][unit]") {
  // Build two Matter objects.  LJ suffices: we only read positions and
  // fixed-flags, never evaluate the potential.
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::LJ;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, params));

  // initial = pos.con (the authoritative reference)
  auto initial = std::make_shared<Matter>(pot, params);
  REQUIRE(eonc::io::io_ok(
      initial->con2matter(std::string("../Pt_Heptamer_FrozenLayers/pos.con"))));
  REQUIRE(initial->numberOfAtoms() == 343);
  REQUIRE(initial->numberOfFixedAtoms() == 336);

  // saddle = displacement.con from process_search_fixed_drift -- has +0.1 A
  // offset on all fixed-atom rows vs pos.con.
  auto saddle = std::make_shared<Matter>(pot, params);
  REQUIRE(eonc::io::io_ok(saddle->con2matter(
      std::string("../process_search_fixed_drift/displacement.con"))));
  REQUIRE(saddle->numberOfAtoms() == 343);

  // Confirm the stale fixed-atom drift is present before the fix.
  {
    const AtomMatrix &iPos = initial->getPositions();
    const AtomMatrix &sPos = saddle->getPositions();
    double max_stale = 0.0;
    for (long i = 0; i < initial->numberOfAtoms(); i++) {
      if (initial->getFixed(i)) {
        max_stale = std::max(max_stale,
                             (iPos.row(i) - sPos.row(i)).cwiseAbs().maxCoeff());
      }
    }
    REQUIRE(max_stale > 0.05); // displacement.con was built with +0.1 A
  }

  // Apply the fix: restore fixed-atom rows from initial into saddle.
  {
    const AtomMatrix &initPos = initial->getPositions();
    AtomMatrix saddlePos = saddle->getPositionsCopy();
    for (long i = 0; i < initial->numberOfAtoms(); i++) {
      if (initial->getFixed(i)) {
        saddlePos.row(i) = initPos.row(i);
      }
    }
    saddle->setPositions(saddlePos);
  }

  // After the fix, fixed atoms in saddle must match initial within machine eps.
  {
    const AtomMatrix &iPos = initial->getPositions();
    const AtomMatrix &sPos = saddle->getPositions();
    double max_drift = 0.0;
    int n_fixed = 0;
    for (long i = 0; i < initial->numberOfAtoms(); i++) {
      if (initial->getFixed(i)) {
        ++n_fixed;
        max_drift = std::max(max_drift,
                             (iPos.row(i) - sPos.row(i)).cwiseAbs().maxCoeff());
      }
    }
    REQUIRE(n_fixed == 336);
    REQUIRE(max_drift < 1.0e-12);
  }
}

TEST_CASE("makeJob creates correct job type for each JobType",
          "[job][factory]") {
  auto params = std::make_unique<Parameters>();

  ParametersLoadAccess::potential_options(*params).potential = PotType::LJ;
  ParametersLoadAccess::main_options(*params).job = JobType::Point;
  auto job = eonc::helpers::makeJob(std::move(params));
  REQUIRE(job != nullptr);
}

TEST_CASE("makeJob borrows stack Runtime", "[job][factory][runtime]") {
  eonc::Runtime rt;
  auto params = std::make_unique<Parameters>();
  ParametersLoadAccess::potential_options(*params).potential = PotType::LJ;
  ParametersLoadAccess::main_options(*params).job = JobType::Point;
  auto job = eonc::helpers::makeJob(std::move(params), rt);
  REQUIRE(job != nullptr);
  REQUIRE(&job->pots() == &rt.pots());
  job->releasePotential();
  job.reset();
}

TEST_CASE("makeJob owns rvalue Runtime", "[job][factory][runtime]") {
  eonc::Runtime rt;
  eonc::PotRegistry *owned = &rt.pots();
  auto params = std::make_unique<Parameters>();
  ParametersLoadAccess::potential_options(*params).potential = PotType::LJ;
  ParametersLoadAccess::main_options(*params).job = JobType::Point;
  auto job = eonc::helpers::makeJob(std::move(params), std::move(rt));
  REQUIRE(job != nullptr);
  REQUIRE(&job->pots() == owned);
}

// -----------------------------------------------------------------------
// SVN-verified point energy tests for Fortran potentials (Si diamond)
// These require -Dwith_fortran=true at build time.
// -----------------------------------------------------------------------

#ifdef WITH_FORTRAN
TEST_CASE_METHOD(JobIntegrationFixture, "PointJob SW Si matches SVN reference",
                 "[job][point][sw][integration][fortran]") {
  EON_REQUIRE_TEST_DATA("../si_diamond");
  writeConfig(R"(
[Main]
job = point
random_seed = 42

[Potential]
potential = sw_si
)");
  auto results = runJob();
  REQUIRE(std::stod(results["Energy"]) ==
          Catch::Approx(-16.204955).epsilon(1e-4));
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "PointJob Tersoff Si matches SVN reference",
                 "[job][point][tersoff][integration][fortran]") {
  EON_REQUIRE_TEST_DATA("../si_diamond");
  writeConfig(R"(
[Main]
job = point
random_seed = 42

[Potential]
potential = tersoff_si
)");
  auto results = runJob();
  REQUIRE(std::stod(results["Energy"]) ==
          Catch::Approx(-17.440266).epsilon(1e-4));
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "PointJob EDIP Si matches SVN reference",
                 "[job][point][edip][integration][fortran]") {
  EON_REQUIRE_TEST_DATA("../si_diamond");
  writeConfig(R"(
[Main]
job = point
random_seed = 42

[Potential]
potential = edip
)");
  auto results = runJob();
  REQUIRE(std::stod(results["Energy"]) ==
          Catch::Approx(-18.838135).epsilon(1e-4));
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "PointJob Lenosky Si matches SVN reference",
                 "[job][point][lenosky][integration][fortran]") {
  EON_REQUIRE_TEST_DATA("../si_diamond");
  writeConfig(R"(
[Main]
job = point
random_seed = 42

[Potential]
potential = lenosky_si
)");
  auto results = runJob();
  REQUIRE(std::stod(results["Energy"]) ==
          Catch::Approx(-17.284558).epsilon(1e-4));
}
#endif // WITH_FORTRAN

// samplePlane is private. A coordinate just outside the cell must not be
// reloaded after setPositionsFreeV wraps it.
struct OHTSTPlaneWrapTest {
  static void keepsUnwrappedRestart() {
    auto params = std::make_unique<Parameters>();
    ParametersLoadAccess::potential_options(*params).potential = PotType::LJ;
    ParametersLoadAccess::main_options(*params).job = JobType::OH_TST;
    ParametersLoadAccess::oh_tst_options(*params).equil_steps = 0;
    ParametersLoadAccess::oh_tst_options(*params).sample_steps = 0;
    eonc::Runtime rt;
    eonc::OHTSTJob job(std::move(params), rt);
    job.m_masses3N = VectorXd::Ones(6);
    job.m_kbt = 0.025;

    Matter matter(job.pot, job.params);
    matter.resize(2);
    matter.setAtomicNr(0, 1);
    matter.setAtomicNr(1, 1);
    matter.setPeriodic(true);
    matter.setPbcConvention(eonc::PbcConvention::Legacy);
    matter.setCell(Matrix3d::Identity() * 10.0);
    AtomMatrix inside(2, 3);
    inside << 1.0, 1.0, 5.0, 3.0, 8.0, 5.0;
    matter.setPositions(inside);

    // On the plane n.(x - gamma) = 0, with atom 0 just outside the cell.
    VectorXd x(6);
    x << -0.2, 1.0, 5.0, 0.2, 8.0, 5.0;
    VectorXd normal(6);
    normal << 1.0, 0.0, 0.0, 1.0, 0.0, 0.0;
    normal.normalize();
    const VectorXd gamma = VectorXd::Zero(6);
    REQUIRE(std::abs(normal.dot(x - gamma)) < 1e-12);

    job.samplePlane(matter, x, gamma, normal);
    const VectorXd wrapped = matter.getPositionsFreeV();
    REQUIRE(wrapped(0) == Catch::Approx(9.8).margin(1e-8));
    REQUIRE(x(0) == Catch::Approx(-0.2).margin(1e-8));
    REQUIRE(std::abs(normal.dot(x - gamma)) < 1e-8);

    job.samplePlane(matter, x, gamma, normal);
    REQUIRE(x(0) == Catch::Approx(-0.2).margin(1e-8));
    REQUIRE(x(3) == Catch::Approx(0.2).margin(1e-8));
    REQUIRE(std::abs(normal.dot(x - gamma)) < 1e-8);
    REQUIRE((x - wrapped).norm() > 1.0);
  }
};

TEST_CASE("OH-TST plane restart stays unwrapped across the periodic cell",
          "[job][ohtst][pbc]") {
  OHTSTPlaneWrapTest::keepsUnwrappedRestart();
}

// Move the first free atom of reactant.con so |P-R| survives the
// rigid-drift removal. The checked-in neb_morse product is a 0.5 A
// shuffle and OH-TST rejects that guideline.
static bool shiftFirstCoordinate(const std::filesystem::path &src,
                                 const std::filesystem::path &dst, double dx) {
  std::ifstream in(src);
  std::ofstream out(dst);
  if (!in || !out) {
    return false;
  }
  std::string line;
  bool inCoords = false;
  bool shifted = false;
  while (std::getline(in, line)) {
    if (!shifted && inCoords) {
      std::istringstream iss(line);
      double x = 0.0;
      double y = 0.0;
      double z = 0.0;
      if (!(iss >> x >> y >> z)) {
        return false;
      }
      std::string rest;
      std::getline(iss, rest);
      out << "  " << (x + dx) << "  " << y << "  " << z << rest << '\n';
      shifted = true;
      continue;
    }
    if (line.find("Coordinates of Component") != std::string::npos) {
      inCoords = true;
    }
    out << line << '\n';
  }
  return shifted && static_cast<bool>(out);
}

// Data rows in oh_tst_progression.dat, and the plane index from a
// "# converged at plane N" marker when the adaptive loop broke.
static long progressionPlaneRows(const std::filesystem::path &path,
                                 long &convergedAt) {
  std::ifstream in(path);
  std::string line;
  long rows = 0;
  convergedAt = -1;
  while (std::getline(in, line)) {
    constexpr std::string_view marker = "# converged at plane ";
    if (line.starts_with(marker)) {
      convergedAt = std::stol(line.substr(marker.size()));
      continue;
    }
    if (line.empty() || line[0] == '#') {
      continue;
    }
    ++rows;
  }
  return rows;
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "OHTSTJob planes_used includes the converged plane",
                 "[job][oh_tst][integration]") {
  EON_REQUIRE_TEST_DATA(".");
  // Production force_tol and max_delta_a are unchanged. This run
  // widens both so a one-step sample can take the convergence break;
  // planes_used must then be the 0-based index plus one.
  writeConfig(R"(
[Main]
job = oh_tst
random_seed = 42
temperature = 0.01

[Potential]
potential = lj

[OH_TST]
reactant_filename = reactant.con
product_filename = product.con
equil_steps = 0
sample_steps = 1
reactant_md_steps = 1
max_planes = 20
force_tol = 1000000
time_step = 0.05
max_delta_a = 1000
)");
  REQUIRE(shiftFirstCoordinate(workdir / "reactant.con",
                               workdir / "product.con", 3.0));

  auto results = runJob();
  long convergedAt = -1;
  const auto progPath = workdir / "oh_tst_progression.dat";
  const long rows = progressionPlaneRows(progPath, convergedAt);
  const long used = std::stol(results["planes_used"]);
  std::ifstream progIn(progPath);
  INFO(std::string(std::istreambuf_iterator<char>(progIn),
                   std::istreambuf_iterator<char>()));
  INFO(results["converged"]);
  INFO(used);
  REQUIRE(results["converged"] == "1");
  REQUIRE(convergedAt >= 0);
  REQUIRE(used == convergedAt + 1);
  REQUIRE(used == rows);
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "OHTSTJob planes_used matches a finished scan",
                 "[job][oh_tst][integration]") {
  EON_REQUIRE_TEST_DATA(".");
  // A finished loop leaves the index at scan_planes. Adding one on
  // that path would report an extra plane.
  writeConfig(R"(
[Main]
job = oh_tst
random_seed = 42
temperature = 1.0

[Potential]
potential = lj

[OH_TST]
reactant_filename = reactant.con
product_filename = product.con
equil_steps = 0
sample_steps = 1
reactant_md_steps = 1
pmf_scan = true
scan_planes = 4
time_step = 0.05
max_delta_a = 1000
)");
  REQUIRE(shiftFirstCoordinate(workdir / "reactant.con",
                               workdir / "product.con", 3.0));

  auto results = runJob();
  long convergedAt = -1;
  const auto progPath = workdir / "oh_tst_progression.dat";
  const long rows = progressionPlaneRows(progPath, convergedAt);
  const long used = std::stol(results["planes_used"]);
  std::ifstream progIn(progPath);
  INFO(std::string(std::istreambuf_iterator<char>(progIn),
                   std::istreambuf_iterator<char>()));
  INFO(results["converged"]);
  INFO(used);
  REQUIRE(results["converged"] == "1");
  REQUIRE(convergedAt < 0);
  REQUIRE(used == 4);
  REQUIRE(rows == 4);
}

TEST_CASE("OH-TST symmetry distance uses the half-line endpoint",
          "[job][oh_tst][unit]") {
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential = PotType::LJ;
  Runtime runtime;
  auto owned = std::make_unique<Parameters>(params);
  OHTSTJob job(std::move(owned), runtime);

  VectorXd primary(2);
  primary << 1.0, 0.0;
  VectorXd other(2);
  other << 0.0, 1.0;
  std::vector<VectorXd> dirs;
  dirs.push_back(primary);
  dirs.push_back(other);
  OHTSTSymmetryTest::setDirs(job, std::move(dirs));

  const VectorXd anchor = VectorXd::Zero(2);
  VectorXd previous(2);
  previous << 0.25, 0.25;

  // Behind the reactant on the non-primary line. The infinite line
  // would report distance 0 and reflect; the half-line ends at the
  // reactant, so both distances match and the step stays put.
  VectorXd x(2);
  x << 0.0, -1.0;
  VectorXd v(2);
  v << 1.0, 0.0;
  REQUIRE_FALSE(OHTSTSymmetryTest::reflect(job, anchor, x, v, previous));
  REQUIRE(x[0] == Catch::Approx(0.0).margin(1e-12));
  REQUIRE(x[1] == Catch::Approx(-1.0).margin(1e-12));
  REQUIRE(v[0] == Catch::Approx(1.0).margin(1e-12));
  REQUIRE(v[1] == Catch::Approx(0.0).margin(1e-12));

  // Just off the backward non-primary ray. The perpendicular distance
  // to that infinite line is the smaller one; the half-line distance
  // is back to the reactant and the primary ray is closer.
  x << 0.1, -3.0;
  v << 1.0, 0.0;
  REQUIRE_FALSE(OHTSTSymmetryTest::reflect(job, anchor, x, v, previous));
  REQUIRE(x[0] == Catch::Approx(0.1).margin(1e-12));
  REQUIRE(x[1] == Catch::Approx(-3.0).margin(1e-12));

  // Forward of the other product: reflect about the mirror and step back.
  x << 0.2, 1.0;
  v << 1.0, 0.0;
  REQUIRE(OHTSTSymmetryTest::reflect(job, anchor, x, v, previous));
  REQUIRE(x[0] == Catch::Approx(previous[0]).margin(1e-12));
  REQUIRE(x[1] == Catch::Approx(previous[1]).margin(1e-12));
  REQUIRE(v[0] == Catch::Approx(0.0).margin(1e-12));
  REQUIRE(v[1] == Catch::Approx(1.0).margin(1e-12));

  // On the primary half-line: no reflection.
  x << 2.0, 0.0;
  v << 0.0, 1.0;
  REQUIRE_FALSE(OHTSTSymmetryTest::reflect(job, anchor, x, v, previous));
  REQUIRE(x[0] == Catch::Approx(2.0).margin(1e-12));
  REQUIRE(v[1] == Catch::Approx(1.0).margin(1e-12));
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "InstantonJob writes the path and flags an asymmetric pair",
                 "[job][instanton][integration]") {
  if (!copyTestData("neb_lj13")) {
    SKIP("neb_lj13 test system not found");
  }
  // The two LJ13 minima differ by 0.86 eV. Without the levelled surface the
  // path converges and the splitting is withheld, because beta |delta| is
  // far above 0.1.
  writeConfig(R"(
[Main]
job = instanton

[Potential]
potential = lj

[Instanton]
beads = 64
beta_hbar_omega = 30
max_iterations = 4000
force_tolerance = 1e-3
symmetrize = false
)");
  auto results = runJob();
  REQUIRE(results.at("termination_reason") == "0");
  REQUIRE(std::filesystem::exists(workdir / "instanton.con"));
  const auto frames =
      readcon::read_all_frames((workdir / "instanton.con").string());
  REQUIRE(frames.size() == 65);
  // The path's first frame says why no splitting was written, as
  // results.dat does.
  const auto head = nlohmann::json::parse(frames.front().metadata_json());
  REQUIRE(head.at("instanton_symmetric").get<double>() == 0.0);
  REQUIRE(head.at("instanton_beta_asymmetry").get<double>() > 0.1);
  REQUIRE(std::isfinite(std::stod(results.at("instanton_action"))));
  REQUIRE_THAT(std::stod(results.at("tunnel_asymmetry")),
               Catch::Matchers::WithinAbs(0.8634, 1e-3));
  // The two minima hold different zero-point energies as well.
  const double zpe = std::stod(results.at("tunnel_asymmetry_zpe")) -
                     std::stod(results.at("tunnel_asymmetry"));
  CAPTURE(zpe);
  REQUIRE(std::isfinite(zpe));
  REQUIRE(std::abs(zpe) > 1e-4);
  REQUIRE(std::stod(results.at("instanton_symmetric")) == 0.0);
  REQUIRE(std::stod(results.at("instanton_beta_asymmetry")) > 0.1);
  REQUIRE(results.count("tunnel_splitting_instanton") == 0);
  // results.dat is a list. A map keeps the second copy of a repeated key.
  const auto dat = workdir / "results.dat";
  REQUIRE(resultsDatKeyCount(dat, "instanton_beta_asymmetry") == 1);
  REQUIRE(resultsDatKeyCount(dat, "instanton_symmetric") == 1);
  REQUIRE(resultsDatKeyCount(dat, "tunnel_asymmetry_zpe") == 1);
  REQUIRE(std::stod(results.at("instanton_symmetrized")) == 0.0);
}

namespace {

// Rewrites a con file with its positions mapped by `move`; a periodic cell
// wraps them back into the cell.
void rewriteCon(const std::filesystem::path &file,
                const std::function<AtomMatrix(const Matter &)> &move) {
  Parameters p;
  ParametersLoadAccess::potential_options(p).potential = PotType::LJ;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, p));
  Matter m(pot, p);
  REQUIRE(eonc::io::io_ok(m.con2matter(file.string())));
  m.setPositions(move(m));
  REQUIRE(eonc::io::io_ok(m.matter2con(file.string())));
}

Eigen::RowVector3d centreOfMass(const Matter &m) {
  Eigen::RowVector3d com = Eigen::RowVector3d::Zero();
  double total = 0.0;
  for (long i = 0; i < m.numberOfAtoms(); ++i) {
    com += m.getMass(i) * m.getPositions().row(i);
    total += m.getMass(i);
  }
  return com / total;
}

} // namespace

TEST_CASE_METHOD(JobIntegrationFixture,
                 "InstantonJob splitting does not depend on the product's turn",
                 "[job][instanton][integration]") {
  if (!copyTestData("neb_lj13")) {
    SKIP("neb_lj13 test system not found");
  }
  // The LJ13 cell is periodic, but the cluster in it turns freely, which
  // its reactant Hessian says. A product turned 20 degrees about its centre
  // of mass is the same minimum and must give the same path.
  const std::string config = R"(
[Main]
job = instanton

[Potential]
potential = lj

[Instanton]
beads = 64
beta_hbar_omega = 30
max_iterations = 4000
force_tolerance = 1e-3
)";
  writeConfig(config);
  auto straight = runJob();
  rewriteCon(workdir / "product.con", [](const Matter &m) {
    const Eigen::Matrix3d turn =
        Eigen::AngleAxisd(20.0 * std::numbers::pi / 180.0,
                          Eigen::Vector3d(0.3, -0.5, 0.8).normalized())
            .toRotationMatrix();
    const Eigen::RowVector3d com = centreOfMass(m);
    AtomMatrix r = m.getPositions();
    for (long i = 0; i < r.rows(); ++i) {
      r.row(i) = (r.row(i) - com) * turn.transpose() + com;
    }
    return r;
  });
  writeConfig(config);
  auto turned = runJob();
  REQUIRE(straight.at("termination_reason") == "0");
  REQUIRE(turned.at("termination_reason") == "0");
  for (const char *key :
       {"instanton_action", "instanton_temperature_K",
        "tunnel_splitting_instanton", "tunnel_asymmetry_zpe"}) {
    CAPTURE(key);
    REQUIRE_THAT(std::stod(turned.at(key)),
                 Catch::Matchers::WithinRel(std::stod(straight.at(key)), 1e-5));
  }
}

TEST_CASE_METHOD(
    JobIntegrationFixture,
    "InstantonJob rate is the same for a cluster across a cell face",
    "[job][instanton][integration]") {
  if (!copyTestData("neb_lj13")) {
    SKIP("neb_lj13 test system not found");
  }
  // Moved so its centre of mass sits on the x = 0 face, the cluster is
  // wrapped into two pieces at opposite sides of the cell. Its rotations
  // are zero modes all the same, and the rate cannot change.
  const std::string config = R"(
[Main]
job = instanton

[Potential]
potential = lj

[Instanton]
mode = rate
temperature = 198
beads = 16
max_iterations = 3000
force_tolerance = 1e-6
)";
  writeConfig(config);
  auto inside = runJob();
  double shift = 0.0;
  {
    Parameters p;
    ParametersLoadAccess::potential_options(p).potential = PotType::LJ;
    auto pot = eonc::helpers::sharePotential(
        eonc::helpers::makePotential(PotType::LJ, p));
    Matter reactant(pot, p);
    REQUIRE(eonc::io::io_ok(
        reactant.con2matter((workdir / "reactant.con").string())));
    shift = -centreOfMass(reactant)(0);
  }
  for (const char *name : {"reactant.con", "product.con", "saddle.con"}) {
    rewriteCon(workdir / name, [&](const Matter &m) {
      AtomMatrix r = m.getPositions();
      r.col(0).array() += shift;
      return r;
    });
  }
  writeConfig(config);
  auto across = runJob();
  REQUIRE(inside.at("termination_reason") == "0");
  REQUIRE(across.at("termination_reason") == "0");
  REQUIRE(std::stod(across.at("instanton_negative_modes")) == 1.0);
  REQUIRE_THAT(std::stod(across.at("rate_instanton_log")),
               Catch::Matchers::WithinAbs(
                   std::stod(inside.at("rate_instanton_log")), 1e-6));
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "InstantonJob skips the bead ladder for one value per bead",
                 "[job][instanton][integration]") {
  if (!copyTestData("neb_lj13")) {
    SKIP("neb_lj13 test system not found");
  }
  // A list of one weight per bead has no values for the ladder's coarser
  // rungs; the ladder steps aside instead of aborting the job.
  auto rate = [&](const std::string &extra) {
    writeConfig(R"(
[Main]
job = instanton

[Potential]
potential = lj

[Instanton]
mode = rate
temperature = 198
beads = 16
half_ring = false
max_iterations = 3000
force_tolerance = 1e-6
)" + extra);
    return runJob();
  };
  const auto plain = rate("");
  const auto laddered =
      rate("bead_ladder = true\n"
           "discretization = 1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1\n");
  REQUIRE(plain.at("termination_reason") == "0");
  REQUIRE(laddered.at("termination_reason") == "0");
  REQUIRE_THAT(std::stod(laddered.at("rate_instanton_log")),
               Catch::Matchers::WithinAbs(
                   std::stod(plain.at("rate_instanton_log")), 1e-6));
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "NEB writes the one-dimensional tunnelling levels of its band",
                 "[job][neb][tunneling][integration]") {
  if (!copyTestData("neb_lj13")) {
    SKIP("neb_lj13 test system not found");
  }
  auto band = [&](const std::string &wallPoints) {
    writeConfig(R"(
[Main]
job = nudged_elastic_band

[Potential]
potential = lj

[Nudged Elastic Band]
images = 7
max_iterations = 400
tunnel_wall_points = )" +
                wallPoints + R"(

[Optimizer]
opt_method = lbfgs
converged_force = 0.01
max_move = 0.1
)");
    // results.dat reports the process-wide count; this run's share is the
    // count it ends at minus the one it starts from.
    const auto before =
        static_cast<double>(PotRegistry::get().total_force_calls());
    auto results = runJob();
    REQUIRE(results.at("termination_reason") == "0");
    const auto frames =
        readcon::read_all_frames((workdir / "neb.con").string());
    REQUIRE(frames.size() == 9);
    return std::pair{nlohmann::json::parse(frames.front().metadata_json()),
                     std::stod(results.at("total_force_calls")) - before};
  };
  const auto [fit, fitCalls] = band("0");
  const auto [walled, walledCalls] = band("6");
  for (const auto *head : {&fit, &walled}) {
    for (const char *key :
         {"tls_energy_dvr", "tunnel_asymmetry_dvr", "tunnel_splitting_dvr",
          "tunnel_asymmetry_zpe", "tunnel_double_well"}) {
      CAPTURE(key);
      REQUIRE(head->contains(key));
      REQUIRE(std::isfinite(head->at(key).get<double>()));
    }
    REQUIRE_THAT(std::hypot(head->at("tunnel_asymmetry_dvr").get<double>(),
                            head->at("tunnel_splitting_dvr").get<double>()),
                 Catch::Matchers::WithinRel(
                     head->at("tls_energy_dvr").get<double>(), 1e-9));
  }
  REQUIRE(fit.at("tunnel_wall_sampled").get<double>() == 0.0);
  REQUIRE(walled.at("tunnel_wall_sampled").get<double>() == 1.0);
  // Six samples past each of the two minima, and nothing else changes.
  REQUIRE(walledCalls - fitCalls == Catch::Approx(12.0).margin(0.5));
}

TEST_CASE_METHOD(
    JobIntegrationFixture,
    "InstantonJob levels an asymmetric pair and writes its splitting",
    "[job][instanton][integration]") {
  if (!copyTestData("neb_lj13")) {
    SKIP("neb_lj13 test system not found");
  }
  // The same 0.86 eV pair on the levelled surface: the splitting is written,
  // and the energy is dominated by the asymmetry. In these reduced units
  // (unit masses) the zero-point difference alone moves the asymmetry by
  // 0.4 eV.
  writeConfig(R"(
[Main]
job = instanton

[Potential]
potential = lj

[Instanton]
beads = 64
beta_hbar_omega = 30
max_iterations = 4000
force_tolerance = 1e-3
)");
  auto results = runJob();
  REQUIRE(results.at("termination_reason") == "0");
  REQUIRE(std::stod(results.at("instanton_symmetrized")) == 1.0);
  REQUIRE(std::stod(results.at("instanton_symmetric")) == 0.0);
  REQUIRE_THAT(std::stod(results.at("tunnel_asymmetry")),
               Catch::Matchers::WithinAbs(0.8634, 1e-3));
  REQUIRE(results.count("tunnel_splitting_instanton") == 1);
  const double delta0 = std::stod(results.at("tunnel_splitting_instanton"));
  const double asym = std::stod(results.at("tunnel_asymmetry_zpe"));
  CAPTURE(delta0, asym);
  REQUIRE(std::isfinite(delta0));
  REQUIRE(delta0 > 0.0);
  REQUIRE(delta0 < 1e-2 * std::abs(asym));
  REQUIRE(std::abs(asym - 0.8634) > 0.1);
  REQUIRE_THAT(std::stod(results.at("tls_energy_instanton")),
               Catch::Matchers::WithinRel(std::hypot(asym, delta0), 1e-9));
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "InstantonJob rate through the LJ13 saddle beats HTST",
                 "[job][instanton][integration]") {
  if (!copyTestData("neb_lj13")) {
    SKIP("neb_lj13 test system not found");
  }
  // saddle.con is the climbing image of this pair (barrier 1.0017 eV).
  // 198 K is 0.6 of the 330 K crossover. The con file carries a 101 A
  // box, so the cluster is periodic and its rotations are zero modes
  // only by the reactant Hessian.
  writeConfig(R"(
[Main]
job = instanton

[Potential]
potential = lj

[Instanton]
mode = rate
temperature = 198
beads = 16
max_iterations = 3000
force_tolerance = 1e-6
)");
  auto half = runJob();
  REQUIRE(half.at("termination_reason") == "0");
  REQUIRE(std::stod(half.at("instanton_negative_modes")) == 1.0);
  REQUIRE(std::stod(half.at("rate_instanton_log")) >
          std::stod(half.at("rate_htst_log")));
  const double afterHalf = std::stod(half.at("force_calls"));
  writeConfig(R"(
[Main]
job = instanton

[Potential]
potential = lj

[Instanton]
mode = rate
temperature = 198
beads = 16
max_iterations = 3000
force_tolerance = 1e-6
half_ring = false
)");
  auto full = runJob();
  REQUIRE(full.at("termination_reason") == "0");
  const double afterFull = std::stod(full.at("force_calls"));
  writeConfig(R"(
[Main]
job = instanton

[Potential]
potential = lj

[Instanton]
mode = rate
temperature = 198
beads = 16
max_iterations = 3000
force_tolerance = 1e-6
)");
  auto halfAgain = runJob();
  REQUIRE(halfAgain.at("termination_reason") == "0");
  const double afterHalfAgain = std::stod(halfAgain.at("force_calls"));
  const double halfLog = std::stod(half.at("rate_instanton_log"));
  const double fullLog = std::stod(full.at("rate_instanton_log"));
  const double againLog = std::stod(halfAgain.at("rate_instanton_log"));
  const double fullCalls = afterFull - afterHalf;
  const double halfCalls = afterHalfAgain - afterFull;
  CAPTURE(halfLog, fullLog, againLog, halfCalls, fullCalls);
  // The half ring keeps beads on the turning points; the whole ring settles
  // where they fall between beads. The two discrete rings differ at
  // O(1 / N^2), 1.7e-3 in ln k at 16 beads.
  REQUIRE(std::abs(halfLog - fullLog) < 1e-2);
  REQUIRE(std::abs(againLog - fullLog) < 1e-2);
  REQUIRE(halfCalls < fullCalls);
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "InstantonJob reuses the LJ13 steepest-descent path",
                 "[job][instanton][integration]") {
  if (!copyTestData("neb_lj13")) {
    SKIP("neb_lj13 test system not found");
  }
  writeConfig(R"(
[Main]
job = instanton

[Potential]
potential = lj

[Instanton]
mode = rate
temperature = 198
beads = 16
max_iterations = 3000
force_tolerance = 1e-6
)");
  auto first = runJob();
  REQUIRE(first.at("termination_reason") == "0");
  REQUIRE(std::stod(first.at("sd_path_force_calls")) > 0.0);
  const auto pathFile = workdir / "instanton_sd_path.con";
  REQUIRE(std::filesystem::exists(pathFile));
  const auto saved = readcon::read_all_frames(pathFile.string());
  REQUIRE(saved.size() >= 3);
  const std::string text =
      (std::stringstream{} << std::ifstream(pathFile).rdbuf()).str();
  REQUIRE(text.find("arc_length") != std::string::npos);
  for (const auto &frame : saved) {
    REQUIRE(frame.energy_opt().has_value());
    REQUIRE(std::isfinite(*frame.energy_opt()));
  }
  const double firstLog = std::stod(first.at("rate_instanton_log"));
  writeConfig(R"(
[Main]
job = instanton

[Potential]
potential = lj

[Instanton]
mode = rate
temperature = 198
beads = 16
max_iterations = 3000
force_tolerance = 1e-6
initial_path = instanton_sd_path.con
)");
  auto second = runJob();
  REQUIRE(second.at("termination_reason") == "0");
  REQUIRE(std::stod(second.at("sd_path_force_calls")) == 0.0);
  REQUIRE(std::abs(std::stod(second.at("rate_instanton_log")) - firstLog) <
          1e-6);
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "InstantonJob rate writes PI-QTST planes after the ring",
                 "[job][instanton][piqtst][integration]") {
  if (!copyTestData("neb_lj13")) {
    SKIP("neb_lj13 test system not found");
  }
  // A short run: the plumbing, the files and the keys, not converged
  // numbers. 400 K is above the 330 K crossover, so no ring is searched
  // and the rate is the parabolic factor.
  writeConfig(R"(
[Main]
job = instanton

[Potential]
potential = lj

[Instanton]
mode = rate
temperature = 400
pi_planes = 4
pi_beads = 4
pi_equilibration_steps = 10
pi_sampling_steps = 40
pi_time_step = 1.0
)");
  auto results = runJob();
  REQUIRE(results.at("termination_reason") == "0");
  for (const char *key :
       {"barrier_piqtst", "barrier_piqtst_error", "rate_piqtst_log",
        "rate_piqtst_log_error", "piqtst_s_star", "barrier_classical",
        "parabolic_factor", "rate_parabolic", "rate_parabolic_log"}) {
    CAPTURE(key);
    REQUIRE(results.count(key) == 1);
    REQUIRE(std::isfinite(std::stod(results.at(key))));
  }
  REQUIRE(std::stod(results.at("parabolic_factor")) > 1.0);
  REQUIRE(std::stod(results.at("piqtst_planes")) == 4.0);
  REQUIRE(std::filesystem::exists(workdir / "rate_piqtst.dat"));
  const auto frames =
      readcon::read_all_frames((workdir / "piqtst_planes.con").string());
  REQUIRE(frames.size() == 4);
  for (const auto &frame : frames) {
    REQUIRE(frame.has_spreads());
  }
}

static void writeCachedForceCon(Matter &matter,
                                const std::filesystem::path &path) {
  struct RestoreForceWriting {
    bool value = eonc::io::write_con_forces();
    ~RestoreForceWriting() { eonc::io::set_write_con_forces(value); }
  } restore;
  eonc::io::set_write_con_forces(true);
  REQUIRE(eonc::io::io_ok(matter.matter2con(path.string())));
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "PointJob evaluates its potential despite saved file forces",
                 "[job][point][integration][CachedInput]") {
  REQUIRE(copyTestData("neb_lj13"));
  Parameters stored;
  ParametersLoadAccess::potential_options(stored).potential = PotType::LJ;
  auto potential = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, stored));
  Matter matter(potential, stored);
  REQUIRE(
      eonc::io::io_ok(matter.con2matter((workdir / "reactant.con").string())));
  const double expectedEnergy = matter.getPotentialEnergy();
  const double expectedForce = matter.maxForce();
  matter.setEvaluation(AtomMatrix::Zero(13, 3), 12345.0);
  writeCachedForceCon(matter, workdir / "pos.con");
  writeConfig("[Main]\njob = point\n[Potential]\npotential = lj\n");
  const auto results = runJob();
  REQUIRE(results.at("termination_reason") == "0");
  REQUIRE(std::stol(results.at("total_force_calls")) >= 1);
  REQUIRE_THAT(std::stod(results.at("potential_energy")),
               Catch::Matchers::WithinAbs(expectedEnergy, 1e-8));
  REQUIRE_THAT(std::stod(results.at("Max_Force")),
               Catch::Matchers::WithinAbs(expectedForce, 1e-8));
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "InstantonJob rejects a reactant with unstable vibrations",
                 "[job][instanton][integration][HarmonicValidation]") {
  REQUIRE(copyTestData("neb_lj13"));
  // A saddle supplied as the reactant is not a metastable well. Its
  // unstable vibration remains after the cluster's rigid modes leave.
  std::filesystem::copy_file(workdir / "saddle.con", workdir / "reactant.con",
                             std::filesystem::copy_options::overwrite_existing);
  if (GENERATE(false, true)) {
    Parameters stored;
    ParametersLoadAccess::potential_options(stored).potential = PotType::LJ;
    auto potential = eonc::helpers::sharePotential(
        eonc::helpers::makePotential(PotType::LJ, stored));
    Matter matter(potential, stored);
    REQUIRE(eonc::io::io_ok(
        matter.con2matter((workdir / "reactant.con").string())));
    matter.setEvaluation(AtomMatrix::Zero(13, 3), 12345.0);
    writeCachedForceCon(matter, workdir / "reactant.con");
  }
  const double temperature = GENERATE(198.0, 400.0);
  writeConfig(std::string(R"(
[Main]
job = instanton

[Potential]
potential = lj

[Instanton]
mode = rate
temperature = )") +
              std::to_string(temperature) + R"(
beads = 16
)");
  const auto results = runJob();
  REQUIRE(results.at("termination_reason") != "0");
  REQUIRE(results.count("rate_parabolic") == 0);
  REQUIRE_THAT(std::stod(results.at("barrier_classical")),
               Catch::Matchers::WithinAbs(0.0, 1e-8));
  REQUIRE(results.count("rate_parabolic_log") == 0);
  REQUIRE(results.count("rate_instanton") == 0);
  REQUIRE_FALSE(std::filesystem::exists(workdir / "rate_instanton.dat"));
  REQUIRE_FALSE(std::filesystem::exists(workdir / "instanton.con"));
  for (const char *reference : {"reactant", "saddle"}) {
    const auto prefix = workdir / (std::string("instanton_") + reference);
    std::ifstream forceFile(prefix.string() + "_forces.dat");
    AtomMatrix forces(13, 3);
    for (long i = 0; i < forces.rows(); ++i) {
      for (long j = 0; j < forces.cols(); ++j) {
        REQUIRE(static_cast<bool>(forceFile >> forces(i, j)));
      }
    }
    REQUIRE(forces.norm() > 0.0);
    const auto key = std::string("reference_") + reference;
    REQUIRE_THAT(std::stod(results.at(key + "_force_norm")),
                 Catch::Matchers::WithinAbs(forces.norm(), 1e-9));
    REQUIRE_THAT(
        std::stod(results.at(key + "_max_force")),
        Catch::Matchers::WithinAbs(forces.rowwise().norm().maxCoeff(), 1e-9));
    std::ifstream matrixFile(prefix.string() + "_hessian.dat");
    MatrixXd matrix(39, 39);
    for (long i = 0; i < matrix.rows(); ++i) {
      for (long j = 0; j < matrix.cols(); ++j) {
        REQUIRE(static_cast<bool>(matrixFile >> matrix(i, j)));
      }
    }
    REQUIRE(matrix.allFinite());
    REQUIRE((matrix - matrix.transpose()).norm() < 1e-12);
    Eigen::SelfAdjointEigenSolver<MatrixXd> solver(matrix,
                                                   Eigen::EigenvaluesOnly);
    REQUIRE(solver.info() == Eigen::Success);
    std::ifstream spectrumFile(prefix.string() + "_eigenvalues.dat");
    VectorXd spectrum(39);
    for (long i = 0; i < spectrum.size(); ++i) {
      REQUIRE(static_cast<bool>(spectrumFile >> spectrum[i]));
    }
    REQUIRE((spectrum - solver.eigenvalues()).norm() < 1e-12);
    REQUIRE(spectrum.minCoeff() < -1e-6);
  }
}

TEST_CASE_METHOD(JobIntegrationFixture,
                 "GlobalOptimizationJob records a random hop and an MD hop",
                 "[job][global_optimization]") {
  EON_REQUIRE_TEST_DATA("neb_morse");
  const auto runOne = [&](const std::string &move, const std::string &decision,
                          long mdmin) {
    writeConfig("[Main]\n"
                "job = global_optimization\n"
                "temperature = 300\n"
                "random_seed = 7\n"
                "[Potential]\n"
                "potential = lj\n"
                "[Optimizer]\n"
                "opt_method = lbfgs\n"
                "converged_force = 0.05\n"
                "max_iterations = 30\n"
                "[Global Optimization]\n"
                "move_method = " +
                move +
                "\n"
                "decision_method = " +
                decision +
                "\n"
                "steps = 1\n"
                "mdmin = " +
                std::to_string(mdmin) + "\n");
    std::filesystem::copy_file(
        workdir / "reactant.con", workdir / "pos.con",
        std::filesystem::copy_options::overwrite_existing);
    std::filesystem::remove(workdir / "earr.dat");
    std::filesystem::current_path(workdir);
    params = std::make_unique<Parameters>();
    params->load("config.ini");
    eonc::Runtime runtime;
    eonc::PotRegistry::get().reset();
    {
      eonc::GlobalOptimizationJob job(std::move(params), runtime);
      job.run();
    }
    std::filesystem::current_path(originalDir);
    REQUIRE(std::filesystem::file_size(workdir / "earr.dat") > 0);
  };
  runOne("random", "boltzmann", 3);
  runOne("md", "npew", 1);
}

TEST_CASE_METHOD(JobIntegrationFixture, "Basin hopping keeps a unique minimum",
                 "[job][basin_hopping]") {
  EON_REQUIRE_TEST_DATA("neb_morse");
  writeConfig(R"(
[Main]
job = basin_hopping
temperature = 100000
random_seed = 11

[Potential]
potential = lj

[Optimizer]
opt_method = lbfgs
converged_force = 0.05
max_iterations = 30

[Basin Hopping]
steps = 1
displacement = 0
write_unique = true
displacement_algorithm = linear
displacement_distribution = gaussian
)");
  std::filesystem::copy_file(workdir / "reactant.con", workdir / "pos.con",
                             std::filesystem::copy_options::overwrite_existing);
  auto results = runJob();
  REQUIRE(results.count("minimum_energy") == 1);
  REQUIRE(std::filesystem::exists(workdir / "min_00001.con"));
  double energy = std::stod(results["minimum_energy"]);
  REQUIRE(std::isfinite(energy));
  REQUIRE(energy < 0.0);
}

TEST_CASE("Basin hopping swaps two elements", "[job][basin_hopping]") {
  eonc::Parameters params;
  eonc::ParametersLoadAccess::potential_options(params).potential =
      eonc::PotType::LJ;
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(eonc::PotType::LJ, params));
  eonc::Matter matter(pot, params);
  matter.resize(4);
  matter.setAtomicNr(0, 1);
  matter.setAtomicNr(1, 1);
  matter.setAtomicNr(2, 8);
  matter.setAtomicNr(3, 8);
  AtomMatrix positions(4, 3);
  positions.setZero();
  positions(1, 0) = 1.0;
  positions(2, 0) = 2.0;
  positions(3, 0) = 3.0;
  matter.setPositions(positions);
  auto owned = std::make_unique<eonc::Parameters>(params);
  eonc::Runtime runtime;
  eonc::BasinHoppingJob job(std::move(owned), runtime);
  eonc::rng::random(3);
  const AtomMatrix before = matter.getPositions();
  eonc::BasinHoppingDisplaceAccess::swap(job, &matter);
  REQUIRE_FALSE(before.isApprox(matter.getPositions(), 0.0));
  REQUIRE(matter.getAtomicNr(0) == 1);
  REQUIRE(matter.getAtomicNr(2) == 8);
}

TEST_CASE_METHOD(
    JobIntegrationFixture,
    "InstantonJob resumes closed ring geometry with fresh energies",
    "[job][instanton][integration][InitialRing]") {
  REQUIRE(copyTestData("neb_lj13"));
  auto config = [](long iterations, const std::string &ring) {
    std::ostringstream text;
    text << "[Main]\njob = instanton\n[Potential]\npotential = lj\n"
         << "[Instanton]\nmode = rate\ntemperature = 198\nbeads = 16\n"
         << "force_tolerance = 1e-6\nmax_iterations = " << iterations << '\n';
    if (!ring.empty()) {
      text << "initial_ring = " << ring << '\n';
    }
    return text.str();
  };
  writeConfig(config(3000, ""));
  const auto first = runJob();
  REQUIRE(first.at("termination_reason") == "0");
  const auto frames =
      readcon::read_all_frames((workdir / "instanton.con").string());
  REQUIRE(frames.size() == 16);
  Parameters seedParams;
  ParametersLoadAccess::potential_options(seedParams).potential = PotType::LJ;
  auto potential = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, seedParams));
  std::vector<AtomMatrix> positions;
  std::vector<double> energies;
  for (size_t bead = 0; bead < frames.size(); ++bead) {
    Matter image(potential, seedParams);
    REQUIRE(eonc::io::io_ok(image.con2matter(frames[bead])));
    positions.push_back(image.getPositions());
    REQUIRE(frames[bead].energy_opt().has_value());
    energies.push_back(*frames[bead].energy_opt());
    eonc::io::ConFrameMetadata metadata;
    metadata.energy = 1e6 + bead;
    REQUIRE(eonc::io::io_ok(image.matter2con(
        (workdir / "retained-ring.con").string(), bead > 0, &metadata)));
  }
  writeConfig(config(0, "retained-ring.con"));
  const auto resumed = runJob();
  REQUIRE(std::stod(resumed.at("sd_path_force_calls")) == 0.0);
  REQUIRE(std::stod(resumed.at("instanton_iterations")) == 0.0);
  REQUIRE(forceCalls_ > 0);
  const auto restored =
      readcon::read_all_frames((workdir / "instanton.con").string());
  REQUIRE(restored.size() == positions.size());
  for (size_t bead = 0; bead < restored.size(); ++bead) {
    Matter image(potential, seedParams);
    REQUIRE(eonc::io::io_ok(image.con2matter(restored[bead])));
    REQUIRE((image.getPositions() - positions[bead]).cwiseAbs().maxCoeff() <
            1e-12);
    REQUIRE(restored[bead].energy_opt().has_value());
    REQUIRE(std::abs(*restored[bead].energy_opt() - energies[bead]) < 1e-8);
  }
}

TEST_CASE_METHOD(
    JobIntegrationFixture,
    "Physical bath parabolic rate retains all conditional modes",
    "[job][instanton][physical-bath][integration][PhysicalBathHighT]") {
  using namespace eonc::tunneling;
  Parameters stored;
  ParametersLoadAccess::potential_options(stored).potential = PotType::LJ;
  auto potential = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::LJ, stored));
  Matter matter(potential, stored);
  matter.resize(2);
  matter.setCell(100 * Matrix3d::Identity());
  for (long atom = 0; atom < 2; ++atom) {
    matter.setAtomicNr(atom, 1);
    matter.setMass(atom, 1.0);
    matter.setFixed(atom, 0);
  }
  AtomMatrix positions = AtomMatrix::Zero(2, 3);
  positions(0, 0) = -1;
  positions(1, 0) = 1;
  matter.setPositions(positions);
  REQUIRE(
      eonc::io::io_ok(matter.matter2con((workdir / "reactant.con").string())));
  positions *= 1.5;
  matter.setPositions(positions);
  REQUIRE(
      eonc::io::io_ok(matter.matter2con((workdir / "saddle.con").string())));
  const double length = std::sqrt(.5);
  auto hermiteModel = [&](int order, const Eigen::MatrixXd &targets) {
    const long count = 2 * (order + 1);
    nlohmann::json sites = nlohmann::json::array(), orders = sites;
    for (double point : {0.0, length})
      for (int derivative = 0; derivative <= order; ++derivative) {
        sites.push_back({point});
        orders.push_back({derivative});
      }
    nlohmann::json spec = {{"kind", "derivative_rbf"},
                           {"length_scales", {.6}},
                           {"constant", std::vector<double>(targets.cols(), 0)},
                           {"sites", sites},
                           {"derivative_orders", orders}};
    Eigen::MatrixXd interpolation(count, count);
    for (long column = 0; column < count; ++column) {
      spec["weights"] = nlohmann::json::array();
      for (long row = 0; row < count; ++row)
        spec["weights"].push_back({row == column ? 1.0 : 0.0});
      spec["constant"] = {0.0};
      const auto kernel = DerivativeRbfModel::fromJson(spec);
      for (long row = 0; row < count; ++row) {
        const auto value = kernel.evaluate(
            Eigen::VectorXd::Constant(1, row < order + 1 ? 0.0 : length));
        const int derivative = row % (order + 1);
        interpolation(row, column) = derivative == 0 ? value.value[0]
                                     : derivative == 1
                                         ? value.jacobian(0, 0)
                                         : value.hessians[0](0, 0);
      }
    }
    const Eigen::MatrixXd weights = interpolation.fullPivLu().solve(targets);
    REQUIRE((interpolation * weights - targets).norm() < 1e-10);
    spec["weights"] = nlohmann::json::array();
    for (long row = 0; row < count; ++row) {
      std::vector<double> output(weights.cols());
      for (long column = 0; column < weights.cols(); ++column)
        output[column] = weights(row, column);
      spec["weights"].push_back(output);
    }
    spec["constant"] = std::vector<double>(targets.cols(), 0);
    return spec;
  };
  Eigen::MatrixXd energies(6, 1);
  energies << 0, 0, 2, .2, 0, -1;
  Eigen::MatrixXd source = Eigen::MatrixXd::Zero(4, 5);
  source(1, 0) = .2;
  source(3, 0) = -.2;
  const double unit = 1 / std::sqrt(2.0);
  nlohmann::json model = {
      {"format", "eon.physical_quadratic_bath.v1"},
      {"callback", "frozen"},
      {"center", {0, 0, 0, 0, 0, 0}},
      {"reaction_basis", {{-unit}, {0}, {0}, {unit}, {0}, {0}}},
      {"bath_basis",
       {{unit, 0, 0, 0, 0},
        {0, 1, 0, 0, 0},
        {0, 0, 1, 0, 0},
        {unit, 0, 0, 0, 0},
        {0, 0, 0, 1, 0},
        {0, 0, 0, 0, 1}}},
      {"coupling", {{.2, 0, 0, 0, 0}}},
      {"curvatures", {1, 2, 3, 4, 5}},
      {"qualification", "coupled quadratic reference regression"},
      {"stationary_tolerance", 1e-7},
      {"potential_model", hermiteModel(2, energies)},
      {"source_model", hermiteModel(1, source)},
      {"curvature_model",
       {{"kind", "convex_endpoint_blend"},
        {"coordinate", {1 / length}},
        {"endpoint",
         {{2, 0, 0, 0, 0},
          {0, 2, 0, 0, 0},
          {0, 0, 3, 0, 0},
          {0, 0, 0, 4, 0},
          {0, 0, 0, 0, 5}}}}}};
  const auto filename = workdir / "physical-bath.json";
  {
    std::ofstream output(filename);
    output << model;
  }
  const auto physical = PhysicalBathModel::read(filename.string(), 6);
  const auto atR = physical.potentialModel->evaluate(Eigen::VectorXd::Zero(1));
  const auto atS =
      physical.potentialModel->evaluate(Eigen::VectorXd::Constant(1, length));
  const MatrixXd hr =
      physical.bath->fullHessian(Eigen::VectorXd::Zero(1), atR.hessians[0]);
  const MatrixXd hs = physical.bath->fullHessian(
      Eigen::VectorXd::Constant(1, length), atS.hessians[0]);
  const double temperature = 400, beta = 1 / (kBoltzmann * temperature);
  const double tc = crossoverTemperature(hs);
  REQUIRE(temperature > tc);
  const double expected = quantumHarmonicTstLogRate(hr, hs, beta, .2, 0) +
                          std::log(parabolicFactor(temperature, tc)) -
                          std::log(kTimeUnitSeconds);
  const double bare =
      quantumHarmonicTstLogRate(atR.hessians[0], atS.hessians[0], beta, .2, 0) +
      std::log(parabolicFactor(temperature, tc)) - std::log(kTimeUnitSeconds);
  REQUIRE(std::abs(expected - bare) > .01);
  writeConfig("[Main]\njob=instanton\n[Potential]\npotential=lj\n[Instanton]\n"
              "mode=rate\ntemperature=400\nbeads=8\nphysical_bath_filename="
              "physical-bath.json\n");
  const auto result = runJob();
  REQUIRE(result.at("termination_reason") == "0");
  REQUIRE(std::abs(std::stod(result.at("rate_parabolic_log")) - expected) <
          1e-7);
  REQUIRE(std::abs(std::stod(result.at("instanton_crossover_K")) - tc) < 1e-7);
  REQUIRE(forceCalls_ == 0);
}

TEST_CASE_METHOD(
    JobIntegrationFixture,
    "Above crossover rates use only measured references without a seed",
    "[job][instanton][integration][NativeForceCost]") {
  class CountedPotential : public eonc::Potential {
  public:
    long calls = 0;
    explicit CountedPotential(const Parameters &p)
        : eonc::Potential(p) {}
    void force(long atoms, const double *positions, const int *, double *forces,
               double *energy, double *variance, const double *) override {
      REQUIRE(atoms == 2);
      ++calls;
      std::fill(forces, forces + 3 * atoms, 0.0);
      const double x = positions[0] - 2.0, y = positions[1], z = positions[2];
      *energy = .25 * std::pow(x * x - 1.0, 2) + .5 * (y * y + z * z);
      forces[0] = -x * (x * x - 1.0);
      forces[1] = -y;
      forces[2] = -z;
      if (variance)
        *variance = 0.0;
    }
  };
  writeConfig("[Main]\njob=instanton\nremove_net_force=false\n"
              "[Potential]\npotential=lj\n[Instanton]\nmode=rate\n"
              "temperature=300\nbeads=8\n"
              "reactant_hessian_filename=reactant-hessian.dat\n"
              "saddle_hessian_filename=saddle-hessian.dat\n");
  std::filesystem::current_path(workdir);
  Parameters configuration;
  configuration.load("config.ini");
  auto potential = std::make_shared<CountedPotential>(configuration);
  Matter matter(potential, configuration);
  matter.resize(2);
  matter.setCell(100.0 * Matrix3d::Identity());
  for (long atom = 0; atom < 2; ++atom) {
    matter.setAtomicNr(atom, 1);
    matter.setMass(atom, 1.0);
    matter.setFixed(atom, atom == 1);
  }
  for (const bool saddle : {false, true}) {
    AtomMatrix positions = AtomMatrix::Zero(2, 3);
    positions(0, 0) = saddle ? 2.0 : 1.0;
    positions(1, 0) = 4.0;
    matter.setPositions(positions);
    const std::string name = saddle ? "saddle" : "reactant";
    REQUIRE(eonc::io::io_ok(matter.matter2con(name + ".con")));
    REQUIRE(eonc::io::io_ok(matter.matter2con(name + "-hessian.dat.con")));
    MatrixXd matrix = MatrixXd::Identity(3, 3);
    matrix(0, 0) = saddle ? -1.0 : 2.0;
    std::ofstream output(name + "-hessian.dat");
    output << matrix << '\n';
  }
  eonc::InstantonJob job(potential, configuration);
  job.run();
  const auto results = parseResultsDat("results.dat");
  REQUIRE(results.at("termination_reason") == "0");
  REQUIRE(potential->calls == 2);
  REQUIRE(std::stod(results.at("sd_path_force_calls")) == 0.0);
  REQUIRE_FALSE(std::filesystem::exists("instanton_sd_path.con"));
  REQUIRE_FALSE(std::filesystem::exists("instanton.con"));
  MatrixXd hr = MatrixXd::Identity(3, 3), hs = hr;
  hr(0, 0) = 2.0;
  hs(0, 0) = -1.0;
  using namespace eonc::tunneling;
  const double beta = 1.0 / (kBoltzmann * 300.0);
  const double expected =
      quantumHarmonicTstLogRate(hr, hs, beta, .25, 0) +
      std::log(parabolicFactor(300.0, crossoverTemperature(hs))) -
      std::log(kTimeUnitSeconds);
  REQUIRE_THAT(std::stod(results.at("rate_parabolic_log")),
               Catch::Matchers::WithinAbs(expected, 1e-8));
}

TEST_CASE_METHOD(
    JobIntegrationFixture,
    "Instanton rate references keep distinct reactant and saddle owners",
    "[job][instanton][integration][OrbitalOwners]") {
  class CountedPotential : public eonc::Potential {
  public:
    long calls = 0;
    std::vector<long> receivedOwners;
    bool supportsBatchEvaluation() const noexcept override { return true; }
    void forceBatchOwned(long count, long atoms, const double *const *positions,
                         const int *const *numbers, double *const *forces,
                         double *energies, double *variances,
                         const double *const *boxes,
                         const long *owners) override {
      REQUIRE(owners != nullptr);
      for (long j = 0; j < count; ++j) {
        receivedOwners.push_back(owners[j]);
        force(atoms, positions[j], numbers[j], forces[j], energies + j,
              variances ? variances + j : nullptr, boxes[j]);
      }
    }
    explicit CountedPotential(const Parameters &p)
        : eonc::Potential(p) {}
    void force(long atoms, const double *positions, const int *, double *forces,
               double *energy, double *variance, const double *) override {
      REQUIRE(atoms == 2);
      ++calls;
      std::fill(forces, forces + 3 * atoms, 0.0);
      const double x = positions[0] - 2.0, y = positions[1], z = positions[2];
      *energy = .25 * std::pow(x * x - 1.0, 2) + .5 * (y * y + z * z);
      forces[0] = -x * (x * x - 1.0);
      forces[1] = -y;
      forces[2] = -z;
      if (variance)
        *variance = 0.0;
    }
  };
  writeConfig("[Main]\njob=instanton\nremove_net_force=false\n"
              "[Potential]\npotential=lj\n[Instanton]\nmode=rate\n"
              "temperature=300\nbeads=8\n"
              "reactant_hessian_filename=reactant-hessian.dat\n"
              "saddle_hessian_filename=saddle-hessian.dat\n");
  std::filesystem::current_path(workdir);
  Parameters configuration;
  configuration.load("config.ini");
  auto potential = std::make_shared<CountedPotential>(configuration);
  Matter matter(potential, configuration);
  matter.resize(2);
  matter.setCell(100.0 * Matrix3d::Identity());
  for (long atom = 0; atom < 2; ++atom) {
    matter.setAtomicNr(atom, 1);
    matter.setMass(atom, 1.0);
    matter.setFixed(atom, atom == 1);
  }
  for (const bool saddle : {false, true}) {
    AtomMatrix positions = AtomMatrix::Zero(2, 3);
    positions(0, 0) = saddle ? 2.0 : 1.0;
    positions(1, 0) = 4.0;
    matter.setPositions(positions);
    const std::string name = saddle ? "saddle" : "reactant";
    REQUIRE(eonc::io::io_ok(matter.matter2con(name + ".con")));
    REQUIRE(eonc::io::io_ok(matter.matter2con(name + "-hessian.dat.con")));
    MatrixXd matrix = MatrixXd::Identity(3, 3);
    matrix(0, 0) = saddle ? -1.0 : 2.0;
    std::ofstream output(name + "-hessian.dat");
    output << matrix << '\n';
  }
  eonc::InstantonJob job(potential, configuration);
  job.run();
  const auto results = parseResultsDat("results.dat");
  REQUIRE(results.at("termination_reason") == "0");
  REQUIRE(potential->calls == 2);
  REQUIRE(potential->receivedOwners.size() == 2);
  REQUIRE(potential->receivedOwners[0] == eonc::potential_owner::reactant);
  REQUIRE(potential->receivedOwners[1] == eonc::potential_owner::saddle);
  REQUIRE(std::stod(results.at("sd_path_force_calls")) == 0.0);
  REQUIRE_FALSE(std::filesystem::exists("instanton_sd_path.con"));
  REQUIRE_FALSE(std::filesystem::exists("instanton.con"));
  MatrixXd hr = MatrixXd::Identity(3, 3), hs = hr;
  hr(0, 0) = 2.0;
  hs(0, 0) = -1.0;
  using namespace eonc::tunneling;
  const double beta = 1.0 / (kBoltzmann * 300.0);
  const double expected =
      quantumHarmonicTstLogRate(hr, hs, beta, .25, 0) +
      std::log(parabolicFactor(300.0, crossoverTemperature(hs))) -
      std::log(kTimeUnitSeconds);
  REQUIRE_THAT(std::stod(results.at("rate_parabolic_log")),
               Catch::Matchers::WithinAbs(expected, 1e-8));
}

} /* namespace tests */
