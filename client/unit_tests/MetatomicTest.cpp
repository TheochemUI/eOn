#include "TestUtils.hpp"
#include "catch2/catch_amalgamated.hpp"
#include "eon/Matter.h"
#include "eon/potentials/Metatomic/MetatomicPotential.h"

#include <cmath>
#include <cstdlib>
#include <string>
#include <vector>

namespace tests {

static eonc::helpers::test::QuillTestLogger _quill_setup;

namespace {

std::vector<std::shared_ptr<Matter>>
makePerturbedBatch(const std::shared_ptr<eonc::Potential> &pot,
                   const Parameters &params, const std::string &conPath,
                   long nSystems) {
  std::vector<std::shared_ptr<Matter>> batch;
  batch.reserve(static_cast<size_t>(nSystems));
  for (long s = 0; s < nSystems; ++s) {
    auto m = std::make_shared<Matter>(pot, params);
    m->con2matter(conPath);
    if (s > 0) {
      AtomMatrix pos = m->getPositions();
      for (long a = 0; a < m->numberOfAtoms(); ++a) {
        pos(a, 0) += 0.03 * static_cast<double>(s) * (1.0 + 0.1 * a);
        pos(a, 1) -= 0.02 * static_cast<double>(s) * (1.0 + 0.05 * a);
        pos(a, 2) += 0.015 * static_cast<double>(s) * ((a % 3) - 1.0);
      }
      m->setPositions(pos);
    }
    batch.push_back(std::move(m));
  }
  return batch;
}

struct BatchEvalResult {
  std::vector<double> energies;
  std::vector<double> variances;
  std::vector<AtomMatrix> forces;
};

BatchEvalResult runSequential(const std::shared_ptr<eonc::Potential> &pot,
                              const std::vector<std::shared_ptr<Matter>> &sys) {
  const size_t n = sys.size();
  BatchEvalResult res;
  res.energies.assign(n, 0.0);
  res.variances.assign(n, 0.0);
  res.forces.resize(n);
  for (size_t s = 0; s < n; ++s) {
    const long nAtoms = sys[s]->numberOfAtoms();
    res.forces[s] = AtomMatrix::Zero(nAtoms, 3);
    auto nrs = sys[s]->getAtomicNrs();
    auto cell = sys[s]->getCell();
    pot->force(nAtoms, sys[s]->getPositions().data(), nrs.data(),
               res.forces[s].data(), &res.energies[s], &res.variances[s],
               cell.data());
  }
  return res;
}

BatchEvalResult runBatched(const std::shared_ptr<eonc::Potential> &pot,
                           const std::vector<std::shared_ptr<Matter>> &sys) {
  const size_t n = sys.size();
  const long nAtoms = sys.front()->numberOfAtoms();
  BatchEvalResult res;
  res.energies.assign(n, 0.0);
  res.variances.assign(n, -1.0);
  res.forces.resize(n);

  std::vector<VectorXi> nrs(n);
  std::vector<Matrix3d> boxes(n);
  std::vector<const double *> posPtr(n);
  std::vector<const int *> nrsPtr(n);
  std::vector<double *> frcPtr(n);
  std::vector<const double *> boxPtr(n);

  for (size_t s = 0; s < n; ++s) {
    res.forces[s] = AtomMatrix::Zero(nAtoms, 3);
    nrs[s] = sys[s]->getAtomicNrs();
    boxes[s] = sys[s]->getCell();
    posPtr[s] = sys[s]->getPositions().data();
    nrsPtr[s] = nrs[s].data();
    frcPtr[s] = res.forces[s].data();
    boxPtr[s] = boxes[s].data();
  }

  pot->forceBatch(static_cast<long>(n), nAtoms, posPtr.data(), nrsPtr.data(),
                  frcPtr.data(), res.energies.data(), res.variances.data(),
                  boxPtr.data());
  return res;
}

void requireParity(const BatchEvalResult &seq, const BatchEvalResult &bat,
                   double tol = 1e-11) {
  REQUIRE(seq.energies.size() == bat.energies.size());
  for (size_t s = 0; s < seq.energies.size(); ++s) {
    INFO("system " << s);
    REQUIRE(std::isfinite(bat.energies[s]));
    REQUIRE(bat.forces[s].allFinite());
    REQUIRE_THAT(bat.energies[s],
                 Catch::Matchers::WithinAbs(
                     seq.energies[s], tol * (1.0 + std::abs(seq.energies[s]))));
    REQUIRE_THAT(
        bat.variances[s],
        Catch::Matchers::WithinAbs(seq.variances[s],
                                   tol * (1.0 + std::abs(seq.variances[s]))));
    const double max_diff =
        (bat.forces[s] - seq.forces[s]).cwiseAbs().maxCoeff();
    const double f_scale = 1.0 + seq.forces[s].cwiseAbs().maxCoeff();
    REQUIRE(max_diff <= tol * f_scale);
  }
}

std::string envOrEmpty(const char *name) {
  const char *v = std::getenv(name);
  return (v && *v) ? std::string(v) : std::string();
}

} // namespace

TEST_CASE("Metatomic LJ model evaluates finite energy and forces",
          "[PotTest]") {
  Parameters params;
  ParametersLoadAccess::potential_options(params).potential =
      PotType::METATOMIC;
  ParametersLoadAccess::metatomic_options(params).model_path =
      "lennard-jones.pt";
  auto pot = eonc::helpers::sharePotential(
      eonc::helpers::makePotential(PotType::METATOMIC, params));
  auto m1 = std::make_shared<Matter>(pot, params);
  m1->con2matter(std::string("pos.con"));
  double e_mta = 0.0;
  AtomMatrix f_mta = AtomMatrix::Zero(m1->numberOfAtoms(), 3);
  REQUIRE_NOTHROW(pot->force(m1->numberOfAtoms(), m1->getPositions().data(),
                             m1->getAtomicNrs().data(), f_mta.data(), &e_mta,
                             nullptr, m1->getCell().data()));
  REQUIRE(std::isfinite(e_mta));
  REQUIRE(f_mta.allFinite());
}

TEST_CASE("Metatomic LJ forceBatch matches sequential force and rotations",
          "[PotTest][MetatomicBatch]") {
  for (const long n_sym : {0L, 1L, 3L}) {
    const bool rand_rot = (n_sym == 1L);
    const long sym_rot = (n_sym == 3L) ? 3L : 0L;
    DYNAMIC_SECTION("random_rotation=" << rand_rot
                                       << " n_symmetry_rotations=" << sym_rot) {
      Parameters p_seq;
      ParametersLoadAccess::main_options(p_seq).randomSeed = 424242;
      ParametersLoadAccess::potential_options(p_seq).potential =
          PotType::METATOMIC;
      auto &m_seq = ParametersLoadAccess::metatomic_options(p_seq);
      m_seq.model_path = "lennard-jones.pt";
      m_seq.random_rotation = rand_rot;
      m_seq.n_symmetry_rotations = sym_rot;

      auto pot_seq = eonc::helpers::sharePotential(
          eonc::helpers::makePotential(PotType::METATOMIC, p_seq));
      auto sys = makePerturbedBatch(pot_seq, p_seq, "pos.con", 3);
      auto seq = runSequential(pot_seq, sys);

      Parameters p_bat = p_seq;
      auto pot_bat = eonc::helpers::sharePotential(
          eonc::helpers::makePotential(PotType::METATOMIC, p_bat));
      auto *mta_bat = dynamic_cast<MetatomicPotential *>(pot_bat.get());
      REQUIRE(mta_bat != nullptr);
      const size_t calls_before = pot_bat->forceCallCounter.load();
      auto bat = runBatched(pot_bat, sys);

      INFO("fallback_error: " << mta_bat->lastBatchFallbackError());
      REQUIRE(mta_bat->batchNativeCount() == 1);
      REQUIRE(mta_bat->batchFallbackCount() == 0);
      REQUIRE(pot_bat->forceCallCounter.load() == calls_before + 3);
      requireParity(seq, bat, 1e-10);
    }
  }
}

TEST_CASE("Metatomic forceBatchNative handles NC forces, SO(3) rotations, and "
          "per-system uncertainties",
          "[PotTest][MetatomicBatch]") {
  const std::string std_model = envOrEmpty("EON_MTA_BATCH_FIXTURE");
  const std::string perm_model = envOrEmpty("EON_MTA_BATCH_PERM_FIXTURE");
  if (std_model.empty()) {
    WARN("EON_MTA_BATCH_FIXTURE unset (Python metatomic.torch unavailable); "
         "skipping synthetic NC/rotation/uncertainty fixture checks");
    return;
  }

  std::vector<std::pair<std::string, std::string>> models = {
      {"standard-system-energy", std_model},
  };
  if (!perm_model.empty()) {
    models.emplace_back("permuted-atom-energy", perm_model);
  }

  for (const auto &[label, model_path] : models) {
    DYNAMIC_SECTION(label) {
      // Build 3 clearly separated systems so per-system energies, NC forces,
      // and uncertainties are all distinct and span uncertainty_threshold.
      auto build_systems = [&](const std::shared_ptr<eonc::Potential> &pot,
                               const Parameters &params) {
        std::vector<std::shared_ptr<Matter>> sys;
        const std::vector<std::vector<double>> coords = {
            {0.5, -0.3, 0.2, -0.4, 0.6, -0.1, 0.2, 0.1, -0.5},
            {4.0, -3.0, 2.0, -2.5, 5.0, -1.5, 3.0, 2.0, -4.0},
            {12.0, -8.0, 6.0, -10.0, 9.0, -7.0, 11.0, 4.0, -9.0},
        };
        for (const auto &c : coords) {
          auto m = std::make_shared<Matter>(pot, params);
          m->resize(3);
          Matrix3d cell = Matrix3d::Zero();
          m->setCell(cell);
          AtomMatrix pos(3, 3);
          for (long a = 0; a < 3; ++a) {
            pos(a, 0) = c[static_cast<size_t>(a * 3 + 0)];
            pos(a, 1) = c[static_cast<size_t>(a * 3 + 1)];
            pos(a, 2) = c[static_cast<size_t>(a * 3 + 2)];
            m->setAtomicNr(a, 1);
          }
          m->setPositions(pos);
          sys.push_back(std::move(m));
        }
        return sys;
      };

      // Reference conservative forces (no NC, no rotation) to prove NC forces
      // actually differ from -dE/dr.
      Parameters p_cons;
      ParametersLoadAccess::potential_options(p_cons).potential =
          PotType::METATOMIC;
      auto &m_cons = ParametersLoadAccess::metatomic_options(p_cons);
      m_cons.model_path = model_path;
      m_cons.non_conservative = false;
      m_cons.uncertainty_threshold = 0.5;
      m_cons.check_consistency = true;
      auto pot_cons = eonc::helpers::sharePotential(
          eonc::helpers::makePotential(PotType::METATOMIC, p_cons));
      auto sys_cons = build_systems(pot_cons, p_cons);
      auto cons_seq = runSequential(pot_cons, sys_cons);
      auto cons_bat = runBatched(pot_cons, sys_cons);
      auto *mta_cons = dynamic_cast<MetatomicPotential *>(pot_cons.get());
      REQUIRE(mta_cons != nullptr);
      INFO("fallback_error: " << mta_cons->lastBatchFallbackError());
      REQUIRE(mta_cons->batchNativeCount() == 1);
      REQUIRE(mta_cons->batchFallbackCount() == 0);
      requireParity(cons_seq, cons_bat, 1e-12);

      // Verify uncertainties are non-zero and distinct across systems.
      REQUIRE(cons_bat.variances[0] > 0.01);
      REQUIRE(cons_bat.variances[1] > cons_bat.variances[0] + 0.1);
      REQUIRE(cons_bat.variances[2] > cons_bat.variances[1] + 0.3);

      // Test NC forces without rotation, with random_rotation, and with
      // n_symmetry_rotations = 3.
      struct Mode {
        const char *name;
        bool non_conservative;
        bool random_rotation;
        long n_symmetry_rotations;
      };
      const std::vector<Mode> modes = {
          {"nc-no-rot", true, false, 0},
          {"cons-random-rot", false, true, 0},
          {"cons-sym-rot-3", false, false, 3},
          {"nc-random-rot", true, true, 0},
          {"nc-sym-rot-3", true, false, 3},
      };

      for (const auto &mode : modes) {
        DYNAMIC_SECTION(mode.name) {
          Parameters p_seq;
          ParametersLoadAccess::main_options(p_seq).randomSeed = 135791;
          ParametersLoadAccess::potential_options(p_seq).potential =
              PotType::METATOMIC;
          auto &mo = ParametersLoadAccess::metatomic_options(p_seq);
          mo.model_path = model_path;
          mo.non_conservative = mode.non_conservative;
          mo.random_rotation = mode.random_rotation;
          mo.n_symmetry_rotations = mode.n_symmetry_rotations;
          mo.uncertainty_threshold = 0.5;
          mo.check_consistency = true;

          auto pot_seq = eonc::helpers::sharePotential(
              eonc::helpers::makePotential(PotType::METATOMIC, p_seq));
          auto sys = build_systems(pot_seq, p_seq);
          auto seq = runSequential(pot_seq, sys);

          Parameters p_bat = p_seq;
          auto pot_bat = eonc::helpers::sharePotential(
              eonc::helpers::makePotential(PotType::METATOMIC, p_bat));
          auto *mta_bat = dynamic_cast<MetatomicPotential *>(pot_bat.get());
          REQUIRE(mta_bat != nullptr);
          auto bat = runBatched(pot_bat, sys);

          INFO("fallback_error: " << mta_bat->lastBatchFallbackError());
          REQUIRE(mta_bat->batchNativeCount() == 1);
          REQUIRE(mta_bat->batchFallbackCount() == 0);
          requireParity(seq, bat, 1e-11);

          // Non-conservative forces must genuinely differ from conservative
          // forces (proving NC output was read, not autograd).
          if (mode.non_conservative && !mode.random_rotation &&
              mode.n_symmetry_rotations == 0) {
            const double diff =
                (bat.forces[1] - cons_bat.forces[1]).cwiseAbs().maxCoeff();
            REQUIRE(diff > 1.0);
          }

          // Rotated anisotropic energies must genuinely differ from unrotated
          // energies (proving SO(3) rotations actually ran in batch mode).
          if (mode.random_rotation || mode.n_symmetry_rotations > 0) {
            const double e_diff =
                std::abs(bat.energies[2] - cons_bat.energies[2]);
            REQUIRE(e_diff > 1.0);
          }

          // Per-system uncertainties must be populated and non-zero.
          for (size_t s = 0; s < 3; ++s) {
            REQUIRE(bat.variances[s] > 0.01);
          }
        }
      }
    }
  }
}

} // namespace tests
