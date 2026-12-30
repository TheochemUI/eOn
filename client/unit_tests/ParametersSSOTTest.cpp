#include "eon/ParametersSSOT.h"
#include "TestUtils.hpp"
#include "catch2/catch_amalgamated.hpp"
#include "eon/Parameters.h"
#include "eon/ParametersJSON.h"
#include "eon/Potential.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <nlohmann/json.hpp>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

namespace eonc::config {
JobType job_from_ssot(std::string_view);
PotType pot_from_ssot(std::string_view);
OptType opt_from_ssot(std::string_view);
} // namespace eonc::config

namespace tests {
static eonc::helpers::test::QuillTestLogger _quill_setup;

TEST_CASE("Parameters constructor applies Cap'n Proto SSoT defaults",
          "[params][ssot]") {
  Parameters p;
  // From schema/eon_params.capnp MainOptions / PotentialOptions
  REQUIRE(p.main_options().temperature == Catch::Approx(300.0));
  REQUIRE(p.main_options().finiteDifference == Catch::Approx(0.01));
  REQUIRE(p.main_options().job == JobType::Process_Search);
  REQUIRE(p.potential_options().potential == PotType::LJ);
  REQUIRE(p.optimizer_options().method == OptType::CG);
  REQUIRE(p.optimizer_options().max_iterations == 1000);
  REQUIRE(p.process_search_options().minimize_first == true);
  REQUIRE(p.process_search_options().known_saddles == true);
  REQUIRE(p.structure_comparison_options().distance_difference ==
          Catch::Approx(0.1));
  REQUIRE(p.rgpot_options().backend == "nwchemc");
  REQUIRE(p.rgpot_options().cutoff_ry == Catch::Approx(70.0));
}

TEST_CASE("schema names map onto job, potential, and optimizer types",
          "[params][ssot][names]") {
  using eonc::config::job_from_ssot;
  using eonc::config::opt_from_ssot;
  using eonc::config::pot_from_ssot;
  REQUIRE(job_from_ssot("process_search") == JobType::Process_Search);
  REQUIRE(job_from_ssot("minimization") == JobType::Minimization);
  REQUIRE(job_from_ssot("saddle_search") == JobType::Saddle_Search);
  REQUIRE(job_from_ssot("basin_hopping") == JobType::Basin_Hopping);
  REQUIRE(job_from_ssot("parallel_replica") == JobType::Parallel_Replica);
  REQUIRE(job_from_ssot("unbiased_parallel_replica") ==
          JobType::Parallel_Replica);
  REQUIRE(job_from_ssot("nudged_elastic_band") == JobType::Nudged_Elastic_Band);
  REQUIRE(job_from_ssot("dynamics") == JobType::Dynamics);
  REQUIRE(job_from_ssot("molecular_dynamics") == JobType::Dynamics);
  REQUIRE(job_from_ssot("hessian") == JobType::Hessian);
  REQUIRE(job_from_ssot("point") == JobType::Point);
  REQUIRE(job_from_ssot("prefactor") == JobType::Prefactor);
  REQUIRE(job_from_ssot("monte_carlo") == JobType::Monte_Carlo);
  REQUIRE(job_from_ssot("structure_comparison") ==
          JobType::Structure_Comparison);
  REQUIRE(job_from_ssot("gp_surrogate") == JobType::GP_Surrogate);
  REQUIRE(job_from_ssot("safe_hyperdynamics") == JobType::Safe_Hyperdynamics);
  REQUIRE(job_from_ssot("tad") == JobType::TAD);
  REQUIRE(job_from_ssot("replica_exchange") == JobType::Replica_Exchange);
  REQUIRE(job_from_ssot("finite_difference") == JobType::Finite_Difference);
  REQUIRE(job_from_ssot("finite_differences") == JobType::Finite_Difference);
  REQUIRE(job_from_ssot("global_optimization") == JobType::Global_Optimization);
  REQUIRE(job_from_ssot("instanton") == JobType::Instanton);
  REQUIRE(job_from_ssot("lineb") == JobType::Lineb);
  REQUIRE(job_from_ssot("no-such-job") == JobType::Process_Search);
  REQUIRE(pot_from_ssot("lj") == PotType::LJ);
  REQUIRE(pot_from_ssot("eam_al") == PotType::EAM_AL);
  REQUIRE(pot_from_ssot("emt") == PotType::EMT);
  REQUIRE(pot_from_ssot("lammps") == PotType::LAMMPS);
  REQUIRE(pot_from_ssot("morse_pt") == PotType::MORSE_PT);
  REQUIRE(pot_from_ssot("metatomic") == PotType::METATOMIC);
  REQUIRE(pot_from_ssot("xtb") == PotType::XTB);
  REQUIRE(pot_from_ssot("rgpot") == PotType::RGPOT);
  REQUIRE(pot_from_ssot("ext_pot") == PotType::EXT_POT);
  REQUIRE(pot_from_ssot("no-such-pot") == PotType::LJ);
  REQUIRE(opt_from_ssot("cg") == OptType::CG);
  REQUIRE(opt_from_ssot("lbfgs") == OptType::LBFGS);
  REQUIRE(opt_from_ssot("qm") == OptType::QM);
  REQUIRE(opt_from_ssot("quickmin") == OptType::QM);
  REQUIRE(opt_from_ssot("sd") == OptType::SD);
  REQUIRE(opt_from_ssot("fire") == OptType::FIRE);
  REQUIRE(opt_from_ssot("xtsci") == OptType::XTSCI);
  REQUIRE(opt_from_ssot("no-such-opt") == OptType::CG);
}

TEST_CASE("ssot_has_field knows covered catalog keys", "[params][ssot]") {
  REQUIRE(eonc::config::ssot_has_field("Main", "temperature"));
  REQUIRE(eonc::config::ssot_has_field("Potential", "potential"));
  REQUIRE(eonc::config::ssot_has_field("RgpotPot", "cutoff_ry"));
  REQUIRE(eonc::config::ssot_has_field("RgpotPot", "cutOffRy"));
  REQUIRE(eonc::config::ssot_has_field("RgpotPot", "params_path"));
  REQUIRE(eonc::config::ssot_has_field("Lineb", "energy"));
  REQUIRE(eonc::config::ssot_has_field("Lineb", "beads"));
  REQUIRE_FALSE(eonc::config::ssot_has_field("Main", "not_a_real_field"));
  REQUIRE_FALSE(eonc::config::ssot_has_field("Dimer", "rotation_angle"));
}

TEST_CASE("Parameters::load INI still overrides SSoT defaults",
          "[params][ssot][ini]") {
  namespace fs = std::filesystem;
  auto dir = fs::temp_directory_path() / "eon_ssot_ini_XXXXXX";
  // unique path
  dir = fs::temp_directory_path() /
        ("eon_ssot_ini_" + std::to_string(std::rand()));
  fs::create_directories(dir);
  auto ini = dir / "config.ini";
  {
    std::ofstream out(ini);
    out << "[Main]\njob = minimization\ntemperature = 450.0\n"
           "random_seed = 7\n"
           "[Potential]\npotential = eam_al\n"
           "[Optimizer]\nopt_method = lbfgs\nmax_iterations = 42\n";
  }
  Parameters p;
  REQUIRE(p.load(ini.string()) == 0);
  REQUIRE(p.main_options().job == JobType::Minimization);
  REQUIRE(p.main_options().temperature == Catch::Approx(450.0));
  REQUIRE(p.main_options().randomSeed == 7);
  REQUIRE(p.potential_options().potential == PotType::EAM_AL);
  REQUIRE(p.optimizer_options().method == OptType::LBFGS);
  REQUIRE(p.optimizer_options().max_iterations == 42);
  REQUIRE(p.last_load_source() == ini.string());
  REQUIRE(p.last_load_error() == 0);
  Parameters copied = p;
  REQUIRE(copied.last_load_source() == p.last_load_source());
  REQUIRE(copied.last_load_error() == 0);
  REQUIRE(copied.main_options().temperature == Catch::Approx(450.0));
  Parameters assigned;
  assigned = p;
  REQUIRE(assigned.last_load_source() == p.last_load_source());
  fs::remove_all(dir);
}

TEST_CASE("Parameters::load accepts AMS DFTB and FORCEFIELD engines",
          "[params][ams]") {
  namespace fs = std::filesystem;
  auto dir = fs::temp_directory_path() /
             ("eon_ams_engine_" + std::to_string(std::rand()));
  fs::create_directories(dir);
  const auto ini = dir / "config.ini";
  const auto load_body = [&](const char *body) {
    {
      std::ofstream out(ini);
      out << body;
    }
    Parameters loaded;
    const int rc = loaded.load(ini.string());
    return std::make_pair(rc, std::move(loaded));
  };

  {
    const auto [rc, loaded] = load_body("[Potential]\n"
                                        "potential = ams\n"
                                        "[AMS]\n"
                                        "engine = DFTB\n"
                                        "resources = DFTB\n");
    REQUIRE(rc == 0);
    REQUIRE(loaded.potential_options().potential == PotType::AMS);
    REQUIRE(loaded.ams_options().engine == "DFTB");
    REQUIRE(loaded.ams_options().resources == "DFTB");
    REQUIRE(loaded.ams_options().forcefield.empty());
    REQUIRE(loaded.ams_options().model.empty());
    REQUIRE(loaded.ams_options().xc.empty());
    REQUIRE(loaded.last_load_error() == 0);
  }
  {
    const auto [rc, loaded] = load_body("[Potential]\n"
                                        "potential = ams\n"
                                        "[AMS]\n"
                                        "engine = forcefield\n");
    REQUIRE(rc == 0);
    REQUIRE(loaded.ams_options().engine == "forcefield");
    REQUIRE(loaded.last_load_error() == 0);
  }
  {
    const auto [rc, loaded] = load_body("[Potential]\n"
                                        "potential = ams_io\n"
                                        "[AMS_IO]\n"
                                        "engine = FORCEFIELD\n");
    REQUIRE(rc == 0);
    REQUIRE(loaded.potential_options().potential == PotType::AMS_IO);
    REQUIRE(loaded.ams_options().engine == "FORCEFIELD");
    REQUIRE(loaded.last_load_error() == 0);
  }
  {
    const auto [rc, loaded] = load_body("[Potential]\n"
                                        "potential = ams\n"
                                        "[AMS]\n"
                                        "engine = DFTB\n");
    REQUIRE(rc != 0);
    REQUIRE(loaded.last_load_error() != 0);
  }
  {
    const auto rejected = load_body("[Potential]\n"
                                    "potential = ams\n"
                                    "[AMS]\n"
                                    "engine = MOPAC\n");
    REQUIRE(rejected.first != 0);
  }
  {
    const auto [rc, loaded] = load_body("[Potential]\n"
                                        "potential = ams\n"
                                        "[AMS]\n"
                                        "engine = MOPAC\n"
                                        "model = PM3\n");
    REQUIRE(rc == 0);
    REQUIRE(loaded.ams_options().model == "PM3");
  }
  {
    const auto rejected = load_body("[Potential]\n"
                                    "potential = ams\n"
                                    "[AMS]\n"
                                    "engine = MOPAC\n"
                                    "forcefield = ff\n"
                                    "model = PM3\n"
                                    "xc = LDA\n");
    REQUIRE(rejected.first != 0);
  }
  fs::remove_all(dir);
}

TEST_CASE("Parameters load-state Impl records a missing file",
          "[params][pimpl]") {
  Parameters p;
  REQUIRE(p.last_load_source().empty());
  REQUIRE(p.last_load_error() == 0);
  REQUIRE(p.load("no-such-eon-config.ini") != 0);
  REQUIRE(p.last_load_source() == "no-such-eon-config.ini");
  REQUIRE(p.last_load_error() != 0);
  Parameters moved = std::move(p);
  REQUIRE(moved.last_load_source() == "no-such-eon-config.ini");
  REQUIRE(p.last_load_source().empty());
}

TEST_CASE("Parameters::load rejects INI parse errors", "[params][ini]") {
  Parameters memory;
  const std::string missing_equals =
      "[Main]\ntemperature 450\njob = minimization\n";
  REQUIRE(memory.load_ini_text(missing_equals) != 0);
  REQUIRE(memory.last_load_source() == "<ini>");
  REQUIRE(memory.last_load_error() != 0);
  REQUIRE(memory.main_options().job == JobType::Process_Search);
  REQUIRE(memory.main_options().temperature == Catch::Approx(300.0));

  namespace fs = std::filesystem;
  const auto dir = fs::temp_directory_path() /
                   ("eon_ini_parse_" + std::to_string(std::rand()));
  fs::create_directories(dir);
  const auto path = dir / "config.ini";
  {
    std::ofstream out(path);
    out << "[Main]\njob minimization\n";
  }
  Parameters from_path;
  REQUIRE(from_path.load(path.string()) != 0);
  REQUIRE(from_path.last_load_error() != 0);
  REQUIRE(from_path.main_options().job == JobType::Process_Search);

  {
    std::ofstream out(path);
    // Longer than INI_MAX_LINE (65536).
    out << "[Main]\ntemperature = 450" << std::string(70000, '0') << '\n';
  }
  Parameters overlong;
  REQUIRE(overlong.load(path.string()) != 0);
  REQUIRE(overlong.last_load_error() != 0);
  REQUIRE(overlong.main_options().temperature == Catch::Approx(300.0));

  FILE *handle = std::fopen(path.string().c_str(), "rb");
  REQUIRE(handle != nullptr);
  Parameters from_file;
  REQUIRE(from_file.load(handle) != 0);
  REQUIRE(from_file.last_load_source() == "<FILE*>");
  REQUIRE(from_file.last_load_error() != 0);
  REQUIRE(from_file.main_options().temperature == Catch::Approx(300.0));
  std::fclose(handle);
  fs::remove_all(dir);
}

TEST_CASE("Parameters INI reads instanton, OH-TST, and socket keys",
          "[params][ini]") {
  Parameters p;
  REQUIRE(p.load_ini_text("[Main]\n"
                          "job = instanton\n"
                          "temperature = 250\n"
                          "[Potential]\n"
                          "potential = lj\n"
                          "lammps_threads = 2\n"
                          "lammps_logging = true\n"
                          "[Instanton]\n"
                          "mode = rate\n"
                          "springs = eco\n"
                          "initial_hessians = finite_difference\n"
                          "friction = explicit\n"
                          "temperatures = 200, 300\n"
                          "discretization = 1, 2\n"
                          "friction_eta_beads = 0.1, 0.2\n"
                          "beads = 16\n"
                          "[OH_TST]\n"
                          "thermostat = gle\n"
                          "equil_steps = 12\n"
                          "sample_steps = 24\n"
                          "gle_a_file = drift.txt\n"
                          "[SocketNWChemPot]\n"
                          "unix_socket_mode = true\n"
                          "unix_socket_path = eon_sock\n"
                          "mem_in_gb = 2\n"
                          "[Hyperdynamics]\n"
                          "bias_potential = bond_boost\n") == 0);
  REQUIRE(p.instanton_options().beads == 16);
  REQUIRE(p.instanton_options().springs == "eco");
  REQUIRE(p.instanton_options().temperatures.size() == 2);
  REQUIRE(p.oh_tst_options().equil_steps == 12);
  REQUIRE(p.oh_tst_options().gle_a_file == "drift.txt");
  REQUIRE(p.socket_nwchem_options().unix_socket_mode);
  REQUIRE(p.socket_nwchem_options().unix_socket_path == "eon_sock");
  REQUIRE(p.potential_options().LAMMPSThreads == 2);
}

TEST_CASE("Parameters INI reads the optional potential sections",
          "[params][ini]") {
  Parameters xtb;
  REQUIRE(xtb.load_ini_text("[Potential]\npotential = xtb\n"
                            "[XTBPot]\nparamset = GFN1\naccuracy = 0.2\n"
                            "charge = 1\n") == 0);
  REQUIRE(xtb.xtb_options().paramset == "GFN1");
  REQUIRE(xtb.xtb_options().acc == Catch::Approx(0.2));

  Parameters zbl;
  REQUIRE(zbl.load_ini_text("[Potential]\npotential = zbl\n"
                            "[ZBLPot]\ncut_inner = 0.5\ncut_global = 2.5\n") ==
          0);
  REQUIRE(zbl.zbl_options().cut_inner == Catch::Approx(0.5));
  REQUIRE(zbl.zbl_options().cut_global == Catch::Approx(2.5));

  Parameters crossed;
  REQUIRE_THROWS_AS(
      crossed.load_ini_text("[Potential]\npotential = zbl\n"
                            "[ZBLPot]\ncut_inner = 3\ncut_global = 1\n"),
      std::runtime_error);

  Parameters dispersion;
  REQUIRE(dispersion.load_ini_text("[Potential]\npotential = dftd3\n"
                                   "[D3Pot]\nfunctional = blyp\natm = false\n"
                                   "damping = zero\n") == 0);
  REQUIRE(dispersion.dftd_options().functional == "blyp");
  REQUIRE_FALSE(dispersion.dftd_options().atm);
  REQUIRE(dispersion.dftd_options().d3_damping == "zero");

  Parameters expr;
  REQUIRE(expr.load_ini_text("[Potential]\npotential = expr\n"
                             "[ExprPot]\nexpression = lj\nterms = pair\n") ==
          0);
  REQUIRE(expr.expr_options().expression == "lj");
  REQUIRE(expr.expr_options().terms == "pair");

  Parameters mopac;
  REQUIRE(mopac.load_ini_text("[Potential]\npotential = mopac\n"
                              "[MOPACPot]\ncharge = -1\nspin = 1\nmodel = 2\n"
                              "engine_path = libmopac.so\n") == 0);
  REQUIRE(mopac.mopac_options().charge == -1);
  REQUIRE(mopac.mopac_options().engine_path == "libmopac.so");

  Parameters ams;
  REQUIRE(ams.load_ini_text("[Potential]\npotential = ams\n"
                            "[AMS]\nengine = dftb\nforcefield = uff\n"
                            "[AMS_ENV]\namshome = /opt/ams\n") == 0);
  REQUIRE(ams.ams_options().engine == "dftb");
  REQUIRE(ams.ams_options().env.amshome == "/opt/ams");

  Parameters sections;
  REQUIRE(sections.load_ini_text(
              "[Potential]\npotential = lj\n"
              "[CG]\ncg_line_search = true\ncg_max_iter_line_search = 7\n"
              "[FIRE]\ntime_step = 0.5\ntime_step_max = 2\n"
              "[Xtsci]\nmethod = lbfgs\nqn_step = full\nprecon = none\n"
              "accept = ratio\nhighs = true\nmanifold = off\n"
              "[ASE_ORCA]\norca_path = orca\nnproc = 2\ncharge = -1\n"
              "[ASE_NWCHEM]\nnwchem_path = nwchem\nbasis = 6-31g\n"
              "memory = 400\n"
              "[Metatomic]\nmodel_path = model.pt\ndevice = cpu\n"
              "check_consistency = true\nn_symmetry_rotations = 3\n"
              "variant_base = base\n"
              "[Serve]\nhost = 127.0.0.1\nport = 4321\nreplicas = 2\n"
              "endpoints = lj:1\n"
              "[Saddle Search]\ndisplace_atom_list = 1, 2\n"
              "confine_positive = true\nbowl_active_atoms = 4\n"
              "confine_positive_min_active = 2\n") == 0);
  REQUIRE(sections.optimizer_options().cg.line_search);
  REQUIRE(sections.optimizer_options().cg.line_search_max_iter == 7);
  REQUIRE(sections.optimizer_options().time_step_input == Catch::Approx(0.5));
  REQUIRE(sections.optimizer_options().xtsci.method == "lbfgs");
  REQUIRE(sections.optimizer_options().xtsci.highs);
  REQUIRE(sections.ase_orca_options().charge == -1);
  REQUIRE(sections.ase_nwchem_options().basis == "6-31g");
  REQUIRE(sections.metatomic_options().model_path == "model.pt");
  REQUIRE(sections.metatomic_options().n_symmetry_rotations == 3);
  REQUIRE(sections.serve_options().host == "127.0.0.1");
  REQUIRE(sections.serve_options().port == 4321);
  REQUIRE(sections.saddle_search_options().displace_atom_list.size() == 2);
  REQUIRE(sections.saddle_search_options().confine_positive.enabled);
  REQUIRE(sections.saddle_search_options().confine_positive.min_active == 2);
}

TEST_CASE("pair_switch_width reaches the pair potentials",
          "[params][ssot][potential]") {
  Parameters defaults;
  REQUIRE(defaults.potential_options().pairSwitchWidth == 0.0);
  REQUIRE(eonc::config::ssot_has_field("Potential", "pair_switch_width"));

  Parameters p;
  REQUIRE(p.load_ini_text("[Potential]\npotential = morse_pt\n"
                          "pair_switch_width = 1.0\n") == 0);
  REQUIRE(p.potential_options().pairSwitchWidth == Catch::Approx(1.0));

  Parameters round;
  eonc::config::from_json(eonc::config::to_json(p), round);
  REQUIRE(round.potential_options().pairSwitchWidth == Catch::Approx(1.0));

  // Two atoms 9 Angstrom apart: halfway through the switch that runs from
  // 8.5 to the 9.5 Angstrom Morse cutoff, where S = 1/2 and
  // dS/dr = -30 t^2 (1 - t)^2 / width = -15/8 per Angstrom.
  const double De = 0.7102, a = 1.6047, re = 2.8970, r = 9.0;
  const double d = 1.0 - std::exp(-a * (r - re));
  const double v = De * d * d - De;
  const double dv = 2.0 * De * a * d * (1.0 - d);
  const double s = 0.5, dsdr = -15.0 / 8.0;
  const double energy = v * s;
  const double fx0 = (v * dsdr + dv * s); // -dE/dx0 with x0 - x1 = -r

  auto evaluate = [&](const Parameters &params) {
    auto pot = eonc::helpers::makePotential(PotType::MORSE_PT, params);
    AtomMatrix pos = AtomMatrix::Zero(2, 3);
    pos(1, 0) = r;
    Matrix3d cell = Matrix3d::Identity() * 30.0;
    VectorXi z(2);
    z << 78, 78;
    return pot->get_ef(pos, z, cell);
  };
  const auto [switched_e, switched_f] = evaluate(p);
  REQUIRE_THAT(switched_e, Catch::Matchers::WithinRel(energy, 1e-12));
  REQUIRE_THAT(switched_f(0, 0), Catch::Matchers::WithinRel(fx0, 1e-10));
  REQUIRE_THAT(switched_f(1, 0), Catch::Matchers::WithinRel(-fx0, 1e-10));

  Parameters shifted;
  REQUIRE(shifted.load_ini_text("[Potential]\npotential = morse_pt\n") == 0);
  const auto [shifted_e, shifted_f] = evaluate(shifted);
  REQUIRE(std::abs(shifted_e - switched_e) > 1e-6 * std::abs(energy));

  Parameters negative;
  REQUIRE(negative.load_ini_text("[Potential]\npotential = morse_pt\n"
                                 "pair_switch_width = -1.0\n") == 0);
  REQUIRE_THROWS(eonc::helpers::makePotential(PotType::MORSE_PT, negative));
}

TEST_CASE("pair_cutoff reaches the pair potentials",
          "[params][ssot][potential]") {
  Parameters defaults;
  REQUIRE(defaults.potential_options().pairCutoff == 0.0);
  REQUIRE(eonc::config::ssot_has_field("Potential", "pair_cutoff"));

  Parameters p;
  REQUIRE(p.load_ini_text("[Potential]\npotential = lj\n"
                          "pair_cutoff = 3.0\n") == 0);
  REQUIRE(p.potential_options().pairCutoff == Catch::Approx(3.0));

  Parameters round;
  eonc::config::from_json(eonc::config::to_json(p), round);
  REQUIRE(round.potential_options().pairCutoff == Catch::Approx(3.0));

  // Two LJ atoms (u0 1 eV, psi 1 Angstrom) 2.5 Angstrom apart. With the
  // cutoff at 3 the pair energy is shifted by V(3); with the cutoff at
  // 2.2 the pair is outside it; the default 15 shifts by V(15).
  auto lj = [](double r) {
    const double s6 = std::pow(1.0 / r, 6.0);
    return 4.0 * (s6 * s6 - s6);
  };
  auto evaluate = [](const Parameters &params) {
    auto pot = eonc::helpers::makePotential(PotType::LJ, params);
    AtomMatrix pos = AtomMatrix::Zero(2, 3);
    pos(1, 0) = 2.5;
    Matrix3d cell = Matrix3d::Identity() * 40.0;
    VectorXi z(2);
    z << 18, 18;
    return pot->get_ef(pos, z, cell);
  };
  const auto [at3, f3] = evaluate(p);
  REQUIRE_THAT(at3, Catch::Matchers::WithinRel(lj(2.5) - lj(3.0), 1e-12));

  Parameters inside;
  REQUIRE(inside.load_ini_text("[Potential]\npotential = lj\n"
                               "pair_cutoff = 2.2\n") == 0);
  const auto [at22, f22] = evaluate(inside);
  REQUIRE(at22 == 0.0);
  REQUIRE(f22.norm() == 0.0);

  Parameters own;
  REQUIRE(own.load_ini_text("[Potential]\npotential = lj\n") == 0);
  const auto [at15, f15] = evaluate(own);
  REQUIRE_THAT(at15, Catch::Matchers::WithinRel(lj(2.5) - lj(15.0), 1e-12));

  Parameters negative;
  REQUIRE(negative.load_ini_text("[Potential]\npotential = lj\n"
                                 "pair_cutoff = -1.0\n") == 0);
  REQUIRE_THROWS(eonc::helpers::makePotential(PotType::LJ, negative));
}

TEST_CASE("Lineb projection loads defaults and refuses beads=1",
          "[params][ssot][lineb]") {
  Parameters defaults;
  REQUIRE(defaults.lineb_options().beads == 0);
  REQUIRE(defaults.lineb_options().spring == Catch::Approx(0.1));
  REQUIRE(defaults.lineb_options().endpoint_scale == Catch::Approx(0.2));
  REQUIRE_FALSE(defaults.lineb_options().molecular);
  REQUIRE(defaults.lineb_options().adjacent_alignment);
  REQUIRE(eonc::config::ssot_has_field("Lineb", "initial_path"));

  // The fit to the first image only on request.
  Parameters molecule;
  REQUIRE(molecule.load_ini_text(
              "[Main]\njob = lineb\n"
              "[Lineb]\nenergy = 0.25\nmolecular = true\n") == 0);
  REQUIRE(molecule.lineb_options().adjacent_alignment);
  Parameters first;
  REQUIRE(first.load_ini_text("[Main]\njob = lineb\n"
                              "[Lineb]\nenergy = 0.25\nmolecular = true\n"
                              "adjacent_alignment = false\n") == 0);
  REQUIRE_FALSE(first.lineb_options().adjacent_alignment);

  Parameters pathOnly;
  REQUIRE(pathOnly.load_ini_text("[Main]\njob = minimization\n"
                                 "[Lineb]\nbeads = 0\nenergy = 0.25\n") == 0);
  REQUIRE(pathOnly.lineb_options().beads == 0);
  REQUIRE(pathOnly.lineb_options().energy == Catch::Approx(0.25));

  Parameters qtst;
  REQUIRE(qtst.load_ini_text("[Main]\njob = minimization\n"
                             "[Lineb]\nbeads = 2\nenergy = 0.1\n") == 0);
  REQUIRE(qtst.lineb_options().beads == 2);

  Parameters beadsOne;
  REQUIRE_THROWS_AS(
      beadsOne.load_ini_text("[Main]\njob = minimization\n"
                             "[Lineb]\nbeads = 1\nenergy = 0.1\n"),
      std::invalid_argument);

  Parameters missingEnergy;
  REQUIRE_THROWS_AS(missingEnergy.load_ini_text("[Main]\njob = lineb\n"
                                                "[Lineb]\nbeads = 0\n"),
                    std::invalid_argument);

  Parameters linebOk;
  REQUIRE(linebOk.load_ini_text("[Main]\njob = lineb\n"
                                "[Lineb]\nbeads = 0\nenergy = 0.15\n") == 0);
  REQUIRE(linebOk.main_options().job == JobType::Lineb);
  REQUIRE(linebOk.lineb_options().energy == Catch::Approx(0.15));

  Parameters round;
  eonc::config::from_json(eonc::config::to_json(linebOk), round);
  REQUIRE(round.lineb_options().energy == Catch::Approx(0.15));
  REQUIRE(round.lineb_options().beads == 0);

  auto j = eonc::config::to_json(defaults);
  j["Main"]["job"] = "lineb";
  j["Lineb"].erase("energy");
  Parameters missingJson;
  REQUIRE_THROWS_AS(eonc::config::from_json(j, missingJson),
                    std::invalid_argument);

  j = eonc::config::to_json(defaults);
  j["Lineb"]["beads"] = 1;
  Parameters beadsOneJson;
  REQUIRE_THROWS_AS(eonc::config::from_json(j, beadsOneJson),
                    std::invalid_argument);
}

TEST_CASE("opt_backend reads, round-trips and rejects unknown backends",
          "[params][ssot][optimizer]") {
  Parameters defaults;
  REQUIRE(defaults.optimizer_options().backend == "eon");
  REQUIRE(eonc::config::ssot_has_field("Optimizer", "opt_backend"));

  Parameters p;
  REQUIRE(p.load_ini_text("[Optimizer]\nopt_method = fire\n"
                          "opt_backend = RGMIN\n") == 0);
  REQUIRE(p.optimizer_options().backend == "rgmin");
  REQUIRE(p.optimizer_options().method == OptType::FIRE);

  Parameters round;
  eonc::config::from_json(eonc::config::to_json(p), round);
  REQUIRE(round.optimizer_options().backend == "rgmin");

  Parameters bad;
  REQUIRE(bad.load_ini_text("[Optimizer]\nopt_backend = scipy\n") != 0);
  auto j = eonc::config::to_json(defaults);
  j["Optimizer"]["opt_backend"] = "scipy";
  Parameters badJson;
  REQUIRE_THROWS_AS(eonc::config::from_json(j, badJson), std::invalid_argument);
}

TEST_CASE("validate_and_link converts replica_exchange exchange_period",
          "[params][ssot][replica_exchange]") {
  Parameters defaults;
  const double tu = defaults.constants().timeUnit;
  REQUIRE(defaults.replica_exchange_options().exchange_period_input ==
          Catch::Approx(100.0));
  REQUIRE(defaults.replica_exchange_options().exchange_period ==
          Catch::Approx(100.0 / tu));
  REQUIRE(defaults.replica_exchange_options().sampling_time ==
          Catch::Approx(1000.0 / tu));

  Parameters fromIni;
  REQUIRE(fromIni.load_ini_text("[Main]\njob = replica_exchange\n") == 0);
  REQUIRE(fromIni.replica_exchange_options().exchange_period ==
          Catch::Approx(defaults.replica_exchange_options().exchange_period));

  Parameters fromJson;
  REQUIRE(fromJson.load_json(R"({"Main": {"job": "replica_exchange"}})") == 0);
  REQUIRE(fromJson.replica_exchange_options().exchange_period ==
          Catch::Approx(100.0 / tu));

  Parameters custom;
  ParametersLoadAccess::replica_exchange_options(custom).exchange_period_input =
      250.0;
  eonc::config::validate_and_link(custom);
  REQUIRE(custom.replica_exchange_options().exchange_period ==
          Catch::Approx(250.0 / tu));
}

#ifndef EON_HAS_RGCONF
TEST_CASE("rgconf runtime is absent without the C ABI",
          "[params][ssot][rgconf]") {
  REQUIRE_FALSE(eonc::config::rgconf_runtime_available());
}
#endif

#ifdef EON_HAS_RGCONF
TEST_CASE("rgconf resolves eonLegacyIni fields and profile defaults",
          "[params][ssot][rgconf]") {
  using eonc::config::resolve_ini_detailed_via_rgconf;
  using eonc::config::resolve_ini_fields_via_rgconf;
  using eonc::config::rgconf_profile_defaults_json_str;
  REQUIRE(eonc::config::rgconf_runtime_available());

  const char *ini = "[Main]\n"
                    "job = minimization\n"
                    "temperature = 250\n"
                    "[Optimizer]\n"
                    "opt_method = fire\n"
                    "converged_force = 0.03\n"
                    "[Potential]\n"
                    "potential = lj\n"
                    "[Lineb]\n"
                    "energy = 0.25\n"
                    "interpolated_force_clock = true\n";

  const auto fields = nlohmann::json::parse(resolve_ini_fields_via_rgconf(ini));
  REQUIRE(fields.at("runtime.job") == "minimization");
  REQUIRE(fields.at("runtime.temperatureK").get<double>() ==
          Catch::Approx(250.0));
  REQUIRE(fields.at("optimizer.method") == "fire");
  REQUIRE(fields.at("optimizer.convergence.forceToleranceEvPerAngstrom")
              .get<double>() == Catch::Approx(0.03));
  REQUIRE(fields.at("potential.arm") == "lj");
  REQUIRE(fields.at("lineb.energyEv").get<double>() == Catch::Approx(0.25));
  REQUIRE(fields.at("lineb.interpolatedForceClock") == true);

  const auto detailed =
      nlohmann::json::parse(resolve_ini_detailed_via_rgconf(ini));
  REQUIRE(detailed.at("profile") == "eonLegacyIni");
  const auto &temperature = detailed.at("fields").at("runtime.temperatureK");
  REQUIRE(temperature.at("value").get<double>() == Catch::Approx(250.0));
  REQUIRE(temperature.at("status") == "explicitlySet");
  REQUIRE(temperature.contains("layer"));
  REQUIRE(temperature.contains("origin"));
  REQUIRE(temperature.contains("via"));
  REQUIRE(temperature.contains("unit"));
  REQUIRE(temperature.contains("mutability"));
  const auto &method = detailed.at("fields").at("optimizer.method");
  REQUIRE(method.at("value") == "fire");
  REQUIRE(method.at("status") == "explicitlySet");
  REQUIRE(
      detailed.at("fields").at("lineb.interpolatedForceClock").at("value") ==
      true);
  REQUIRE(detailed.at("fields").at("potential.arm").at("value") == "lj");

  const auto defaults =
      nlohmann::json::parse(rgconf_profile_defaults_json_str("eonLegacyIni"));
  REQUIRE(defaults.at("runtime.job") == "minimization");
  REQUIRE(defaults.at("runtime.temperatureK").get<double>() ==
          Catch::Approx(300.0));
  REQUIRE(defaults.at("optimizer.method") == "cg");
  REQUIRE(defaults.at("optimizer.backend") == "eonLegacy");
}

TEST_CASE("rgconf v0.6.0 resolves GPR Dimer, socket, and lineb image aliases",
          "[params][ssot][rgconf]") {
  using eonc::config::resolve_ini_detailed_via_rgconf;
  using eonc::config::resolve_ini_fields_via_rgconf;
  using eonc::config::resolve_toml_detailed_via_rgconf;
  using eonc::config::resolve_toml_fields_via_rgconf;

  const char *ini = "[GPR Dimer]\n"
                    "rotation_opt_method = cg\n"
                    "translation_opt_method = lbfgs\n"
                    "divisor_t_dimer = 4\n"
                    "gpr_variance = 0.02\n"
                    "[SocketNWChemPot]\n"
                    "unix_socket_path = /tmp/nwchem.sock\n"
                    "[Lineb]\n"
                    "images = 3\n"
                    "energy = 0.25\n";

  const auto fields = nlohmann::json::parse(resolve_ini_fields_via_rgconf(ini));
  REQUIRE(fields.at("saddleSearch.gprDimer.rotationOptMethod") == "cg");
  REQUIRE(fields.at("saddleSearch.gprDimer.translationOptMethod") == "lbfgs");
  REQUIRE(fields.at("saddleSearch.gprDimer.divisorT").get<double>() ==
          Catch::Approx(4.0));
  REQUIRE(fields.at("saddleSearch.gprDimer.gp.covarianceNoiseVariance")
              .get<double>() == Catch::Approx(0.02));
  REQUIRE(fields.at("eonLegacy.socketNwchem.unixSocket") == "/tmp/nwchem.sock");
  REQUIRE(fields.at("lineb.images").get<double>() == Catch::Approx(3.0));
  REQUIRE(fields.at("lineb.energyEv").get<double>() == Catch::Approx(0.25));

  const auto detailed =
      nlohmann::json::parse(resolve_ini_detailed_via_rgconf(ini));
  REQUIRE(detailed.at("fields")
              .at("saddleSearch.gprDimer.rotationOptMethod")
              .at("status") == "explicitlySet");
  REQUIRE(detailed.at("fields")
              .at("eonLegacy.socketNwchem.unixSocket")
              .at("value") == "/tmp/nwchem.sock");
  REQUIRE(detailed.at("fields").at("lineb.images").at("status") ==
          "explicitlySet");

  const char *toml = "[runtime]\n"
                     "job = \"minimization\"\n"
                     "temperatureK = 250\n"
                     "[lineb]\n"
                     "images = 3\n"
                     "energyEv = 0.25\n"
                     "[saddleSearch.gprDimer]\n"
                     "rotationOptMethod = \"cg\"\n"
                     "translationOptMethod = \"lbfgs\"\n"
                     "divisorT = 4\n"
                     "[saddleSearch.gprDimer.gp]\n"
                     "covarianceNoiseVariance = 0.02\n"
                     "[eonLegacy.socketNwchem]\n"
                     "unixSocket = \"/tmp/nwchem.sock\"\n";
  const auto toml_fields =
      nlohmann::json::parse(resolve_toml_fields_via_rgconf(toml));
  REQUIRE(toml_fields.at("runtime.job") == "minimization");
  REQUIRE(toml_fields.at("runtime.temperatureK").get<double>() ==
          Catch::Approx(250.0));
  REQUIRE(toml_fields.at("lineb.images").get<double>() == Catch::Approx(3.0));
  REQUIRE(toml_fields.at("saddleSearch.gprDimer.rotationOptMethod") == "cg");
  REQUIRE(toml_fields.at("saddleSearch.gprDimer.gp.covarianceNoiseVariance")
              .get<double>() == Catch::Approx(0.02));
  REQUIRE(toml_fields.at("eonLegacy.socketNwchem.unixSocket") ==
          "/tmp/nwchem.sock");
  const auto toml_detailed =
      nlohmann::json::parse(resolve_toml_detailed_via_rgconf(toml));
  REQUIRE(toml_detailed.at("profile") == "eonLegacyIni");
  REQUIRE(toml_detailed.at("fields")
              .at("saddleSearch.gprDimer.translationOptMethod")
              .at("value") == "lbfgs");

  Parameters mixed;
  REQUIRE(mixed.load_ini_text("[Main]\n"
                              "temperature = 275\n"
                              "[Instanton]\n"
                              "beads = 16\n"
                              "[GPR Dimer]\n"
                              "rotation_opt_method = cg\n"
                              "divisor_t_dimer = 4\n"
                              "gpr_variance = 0.02\n"
                              "not_a_real_gpr_key = 1\n"
                              "[SocketNWChemPot]\n"
                              "unix_socket_path = eon_sock\n") == 0);
  REQUIRE(mixed.main_options().job == JobType::Unknown);
  REQUIRE(mixed.main_options().temperature == Catch::Approx(275.0));
  REQUIRE(mixed.instanton_options().beads == 16);
  REQUIRE(mixed.gpr_dimer_options().rot_opt_method == "cg");
  REQUIRE(mixed.gpr_dimer_options().divisor_t_dimer_gp == 4);
  REQUIRE(mixed.gpr_dimer_options().gpr_params.sigma2 == Catch::Approx(0.02));
  REQUIRE(mixed.socket_nwchem_options().unix_socket_path == "eon_sock");

  Parameters from_toml;
  REQUIRE(from_toml.load_rgconf_toml("[saddleSearch.gprDimer]\n"
                                     "divisorT = 4\n"
                                     "rotationOptMethod = \"cg\"\n"
                                     "[eonLegacy.socketNwchem]\n"
                                     "unixSocket = \"/tmp/nwchem.sock\"\n") ==
          0);
  REQUIRE(from_toml.main_options().temperature == Catch::Approx(300.0));
  REQUIRE(from_toml.gpr_dimer_options().divisor_t_dimer_gp == 4);
  REQUIRE(from_toml.gpr_dimer_options().rot_opt_method == "cg");
  REQUIRE(from_toml.socket_nwchem_options().unix_socket_path ==
          "/tmp/nwchem.sock");
  REQUIRE(from_toml.load_rgconf_toml("not toml {\n") != 0);
}

TEST_CASE("rgconf overlay keeps the INIReader value",
          "[params][ssot][rgconf]") {
  // Case, ':', and a later exact-case duplicate must not replace the first
  // INIReader value. divisor_t_dimer follows GetInteger (strtol), not llround.
  // An inline ';' comment is not part of a socket path. '#' is not an inline
  // comment. Unknown keys stay with the legacy loader.
  Parameters folded;
  REQUIRE(folded.load_ini_text("[MAIN]\n"
                               "Temperature: 275\n"
                               "[Main]\n"
                               "temperature = 100\n"
                               "[gpr dimer]\n"
                               "divisor_t_dimer = 4.6\n"
                               "[GPR Dimer]\n"
                               "divisor_t_dimer = 9\n"
                               "[SocketNWChemPot]\n"
                               "unix_socket_path = /tmp/eon.sock ; primary\n"
                               "not_a_real_socket_key = 1\n") == 0);
  REQUIRE(folded.main_options().job == JobType::Unknown);
  REQUIRE(folded.main_options().temperature == Catch::Approx(275.0));
  REQUIRE(folded.gpr_dimer_options().divisor_t_dimer_gp == 4);
  REQUIRE(folded.socket_nwchem_options().unix_socket_path == "/tmp/eon.sock");

  Parameters hashed;
  REQUIRE(hashed.load_ini_text("[Main]\n"
                               "temperature = 450 # kelvin\n"
                               "[SocketNWChemPot]\n"
                               "unix_socket_path = /tmp/eon#sock\n") == 0);
  REQUIRE(hashed.main_options().temperature == Catch::Approx(450.0));
  REQUIRE(hashed.socket_nwchem_options().unix_socket_path == "/tmp/eon#sock");

  Parameters tight;
  REQUIRE(tight.load_ini_text("[SocketNWChemPot]\n"
                              "unix_socket_path = /tmp/eon.sock;primary\n") ==
          0);
  REQUIRE(tight.socket_nwchem_options().unix_socket_path ==
          "/tmp/eon.sock;primary");

  // Neither rgconf 0.6.0 nor 0.7.0, which knows comments behind a value, may
  // shorten a path. The last one has both kinds of quotes.
  for (const char *path :
       {"/tmp/a;b#c", "/tmp/it's#1", "/tmp/\"a\"#1", "/tmp/it's\"a\"#1"}) {
    CAPTURE(path);
    Parameters quoted;
    REQUIRE(quoted.load_ini_text(
                std::string("[SocketNWChemPot]\nunix_socket_path = ") + path +
                "\n") == 0);
    REQUIRE(quoted.socket_nwchem_options().unix_socket_path == path);
  }

  Parameters octal;
  REQUIRE(octal.load_ini_text("[GPR Dimer]\n"
                              "divisor_t_dimer = 010\n") == 0);
  REQUIRE(octal.gpr_dimer_options().divisor_t_dimer_gp == 8);

  Parameters fractional;
  REQUIRE(fractional.load_ini_text("[GPR Dimer]\n"
                                   "divisor_t_dimer = 4.6\n") == 0);
  REQUIRE(fractional.gpr_dimer_options().divisor_t_dimer_gp == 4);

  Parameters dup;
  REQUIRE(dup.load_ini_text("[Main]\n"
                            "temperature = 275\n"
                            "temperature = 100\n"
                            "[SocketNWChemPot]\n"
                            "unix_socket_path = /tmp/eon.sock\n") == 0);
  REQUIRE(dup.main_options().temperature == Catch::Approx(275.0));
  REQUIRE(dup.socket_nwchem_options().unix_socket_path == "/tmp/eon.sock");

  Parameters job;
  REQUIRE(job.load_ini_text("[Main]\n"
                            "job = saddle_search\n"
                            "temperature = 275\n") == 0);
  REQUIRE(job.main_options().job == JobType::Saddle_Search);
  REQUIRE(job.main_options().temperature == Catch::Approx(275.0));

  Parameters toml_div;
  REQUIRE(toml_div.load_rgconf_toml("[saddleSearch.gprDimer]\n"
                                    "divisorT = 4.6\n") == 0);
  REQUIRE(toml_div.gpr_dimer_options().divisor_t_dimer_gp == 4);
  REQUIRE(toml_div.main_options().job == JobType::Process_Search);
  REQUIRE(toml_div.main_options().temperature == Catch::Approx(300.0));
}
#endif
} // namespace tests
