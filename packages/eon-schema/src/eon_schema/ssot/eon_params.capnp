# eOn simulation parameters — Cap'n Proto L0 field graph (SSoT).
#
# Authoring rule: add user-facing parameter names/types/defaults HERE first.
# Then run: python tools/params_ssot/codegen.py
# Do not invent peer field lists in Parameters.h / eon/schema.py / config.yaml
# for groups covered by this file without regenerating consumers.
#
# A struct tagged `project` is read and written by the generated INI and
# JSON adapters. Structs without that tag stay in the handwritten adapters.
# Users do not author Cap'n Proto binaries for ordinary runs.
#
# Wire ordinals are API: never renumber existing fields.

@0xbc8e0d2f4a71c9e3;

using Cxx = import "/capnp/c++.capnp";
$Cxx.namespace("eonc::params_ssot");

# ---------------------------------------------------------------------
# [Main]
# Defaults match client Parameters::main_options_t (NSDMI) unless noted.
# Server default job=akmc is a server-only dispatcher default (not client).
# ---------------------------------------------------------------------
struct MainOptions {
  # Client default process_search; server config.yaml uses akmc for dispatcher.
  job @0 :Text = "process_search";
  randomSeed @1 :Int64 = -1;
  temperature @2 :Float64 = 300.0;
  quiet @3 :Bool = false;
  writeLog @4 :Bool = true;
  checkpoint @5 :Bool = false;
  iniFilename @6 :Text = "config.ini";
  conFilename @7 :Text = "pos.con";
  finiteDifference @8 :Float64 = 0.01;
  maxForceCalls @9 :Int64 = 0;
  removeNetForce @10 :Bool = true;
  writeConForces @11 :Bool = false;
  # Client-only parallel force evaluation (not in server yaml)
  parallel @12 :Bool = true;
  # Structure reads do not see Parameters, so a load publishes these
  # process-wide. Empty inputFormat keeps readcon. cell is three lengths
  # or nine lattice numbers. defaultVacuum pads a box when both are absent.
  inputFormat @13 :Text = "";
  cell @14 :Text = "";
  pbc @15 :Bool = true;
  defaultVacuum @16 :Float64 = 10.0;
  # Client-only: no Quill backend thread; needs parallel = false
  singleThreadedClient @17 :Bool = false;
}

# ---------------------------------------------------------------------
# [Potential]
# ---------------------------------------------------------------------
struct PotentialOptions {
  potential @0 :Text = "lj";
  mpiPollPeriod @1 :Float64 = 0.25;
  lammpsLogging @2 :Bool = false;
  lammpsThreads @3 :Int32 = 0;
  emtRasmussen @4 :Bool = false;
  logPotential @5 :Bool = false;
  extPotPath @6 :Text = "./ext_pot";
  potentialsPath @7 :Text = "";
  # Width in Angstrom of the C^2 quintic switch that takes the lj,
  # ljcluster and morse_pt pair terms (and those terms of expr) to zero
  # at their cutoff. 0 keeps the shifted truncation.
  pairSwitchWidth @8 :Float64 = 0.0;
  # Cutoff in Angstrom of the lj, ljcluster and morse_pt pair terms (and
  # those terms of expr). 0 keeps each potential's own cutoff.
  pairCutoff @9 :Float64 = 0.0;
}

# ---------------------------------------------------------------------
# [Structure Comparison]
# ---------------------------------------------------------------------
struct StructureComparisonOptions {
  distanceDifference @0 :Float64 = 0.1;
  neighborCutoff @1 :Float64 = 3.3;
  checkRotation @2 :Bool = false;
  indistinguishableAtoms @3 :Bool = true;
  energyDifference @4 :Float64 = 0.01;
  removeTranslation @5 :Bool = true;
  # Server/python also expose (client match helpers may read server config):
  useCovalent @6 :Bool = false;
  covalentScale @7 :Float64 = 1.3;
  bruteNeighbors @8 :Bool = false;
}

# ---------------------------------------------------------------------
# [Process Search]
# ---------------------------------------------------------------------
struct ProcessSearchOptions {
  minimizeFirst @0 :Bool = true;
  minimizationOffset @1 :Float64 = 0.2;
  knownSaddles @2 :Bool = true;
}

# ---------------------------------------------------------------------
# [Optimizer] (+ nested method knobs)
# ---------------------------------------------------------------------
struct OptimizerLbfgsOptions {
  memory @0 :Int64 = 20;
  inverseCurvature @1 :Float64 = 0.01;
  maxInverseCurvature @2 :Float64 = 0.0;
  autoScale @3 :Bool = true;
  angleReset @4 :Bool = true;
  distanceReset @5 :Bool = true;
  curvature @6 :Text = "reset";
  projectRigid @7 :Bool = false;
  secant @8 :Text = "standard";
  precon @9 :Text = "none";
  h0 @10 :Text = "sy_yy";
  accept @11 :Text = "none";
  extraUpdates @12 :Int64 = 0;
  cautiousEps @13 :Float64 = 0.000001;
  cautiousAlpha @14 :Float64 = 0.01;
  preconA @15 :Float64 = 3.0;
  preconMu @16 :Float64 = 1.0;
  preconRcut @17 :Float64 = 0.0;
  step @18 :Text = "lbfgs";
}

struct OptimizerCgOptions {
  noOvershooting @0 :Bool = false;
  knockOutMaxMove @1 :Bool = false;
  lineSearch @2 :Bool = false;
  lineConverged @3 :Float64 = 0.1;
  lineSearchMaxIter @4 :Int64 = 10;
  maxIterBeforeReset @5 :Int64 = 0;
}

struct OptimizerQuickminOptions {
  steepestDescent @0 :Bool = false;
}

struct OptimizerSdOptions {
  alpha @0 :Float64 = 0.1;
  twoPoint @1 :Bool = false;
}

struct OptimizerXtsciOptions {
  # Engine-local solver. Tokens match rgmin_method_t:
  # lbfgs, bfgs, sr1, sr2, newton, rfo, steepest, adam, pso,
  # polak_ribiere, fletcher_reeves, hestenes_stiefel, dai_yuan,
  # conjugate_descent, hager_zhang, liu_storey, fr_pr,
  # fire, bb, dogleg, fire2, quickmin
  method @0 :Text = "lbfgs";
  # How an L-BFGS session uses a host Hessian. Tokens match
  # xts_qn_step_t: lbfgs (two-loop, P is H0), newton, rfo.
  qnStep @1 :Text = "lbfgs";
  # Host pair / model Hessian. none, pair, pair_abs, pair_full,
  # exp, c1, lindh, lindh_full, fischer, schlegel, swart.
  # Built in eOn; xtsci only applies it. rgmin_exp is the
  # Packwood Exp metric that rgmin assembles and solves.
  precon @2 :Text = "none";
  # How the session takes a proposed step. xts_accept_t: none, energy,
  # nonmonotone. none is one oracle at the new point.
  accept @3 :Text = "none";
  # HiGHS feasible-set QP on the host Hessian or two-loop direction.
  highs @4 :Bool = false;
  # Embedded manifold. Tokens match xts_manifold_t:
  # euclidean, rigid_quotient, mw_rigid, sphere, so3, stiefel, se3.
  # Isolated molecules: rigid_quotient (Sella Cartesian T+R) or
  # mw_rigid (Page-McIver / Sella IRC Eckart). so3 is length 9;
  # se3 is length 12.
  manifold @5 :Text = "euclidean";
}

struct OptimizerOptions {
  optMethod @0 :Text = "cg";
  convergenceMetric @1 :Text = "norm";
  maxIterations @2 :UInt64 = 1000;
  maxMove @3 :Float64 = 0.2;
  convergedForce @4 :Float64 = 0.01;
  timeStep @5 :Float64 = 1.0;       # input units (fs); runtime may scale by timeUnit
  maxTimeStep @6 :Float64 = 2.5;
  lbfgs @7 :OptimizerLbfgsOptions;
  cg @8 :OptimizerCgOptions;
  quickmin @9 :OptimizerQuickminOptions;
  sd @10 :OptimizerSdOptions;
  xtsci @11 :OptimizerXtsciOptions;
  # Who runs lbfgs, fire, cg, sd and qm: eon, or rgmin (needs a build that
  # links rgmin). rgmin only takes objectives whose gradient is the
  # derivative of their energy; band and min-mode steps stay in eOn.
  optBackend @12 :Text = "eon";
}

# ---------------------------------------------------------------------
# [RgpotPot]
# Names are the C++ members. ini-order is the on-disk chain; the first
# key present wins. overlay-order is the chain on [cpmd], which does not
# read the nwchem_* spellings. The XTBPot and cpmd overlays run after the
# [RgpotPot] read, and only when backend matches.
# ---------------------------------------------------------------------

# section: RgpotPot
# accessor: rgpot_options
# json: RgpotPot
# project: ini,json
# ini-when: potential=RGPOT
# overlay: section=XTBPot when=backend:xtb,xtbpot,gfn,gfnxtb map=xtb_paramset:paramset,xtb_accuracy:accuracy,xtb_electronic_temperature:electronic_temperature,xtb_max_iterations:max_iterations,xtb_uhf:uhf,xtb_charge:charge
# overlay: section=cpmd when=backend:cpmd,cpmdc,cpmdpot fields=functional,cutoff_ry,charge,multiplicity,title,memory_mb,input_block
struct RgpotPotOptions {
  backend @0 :Text = "nwchemc";
  # ini-order: basis, nwchem_basis
  basis @1 :Text = "sto-3g";
  # ini-order: theory, nwchem_theory
  theory @2 :Text = "scf";
  # ini-order: scf_type, nwchem_scf_type
  scf_type @3 :Text = "rhf";
  # ini-order: functional, cpmd_functional
  functional @4 :Text = "BLYP";
  # ini-order: cutOffRy, cutoff_ry, cpmd_cut_off_ry
  cutoff_ry @5 :Float64 = 70.0;
  # ini-order: charge, nwchem_charge
  # overlay-order: charge
  charge @6 :Int32 = 0;
  # ini-order: multiplicity, nwchem_multiplicity
  # overlay-order: multiplicity
  multiplicity @7 :Int32 = 1;
  engine_path @8 :Text = "";
  engine_library @9 :Text = "";
  engine_root @10 :Text = "";
  title @11 :Text = "";
  memory_mb @12 :Int32 = 0;
  scratch_dir @13 :Text = "";
  input_block @14 :Text = "";
  permanent_dir @15 :Text = "";
  params_path @16 :Text = "";
  ranks_per_image @17 :Int32 = 0;
  model_path @18 :Text = "";
  device @19 :Text = "cpu";
  length_unit @20 :Text = "angstrom";
  extensions_directory @21 :Text = "";
  check_consistency @22 :Bool = false;
  uncertainty_threshold @23 :Float64 = -1.0;
  torch_determinism_strict @24 :Bool = false;
  # ini-order: paramset, xtb_paramset
  xtb_paramset @25 :Text = "GFN2xTB";
  # ini-order: accuracy, xtb_accuracy
  xtb_accuracy @26 :Float64 = 1.0;
  # ini-order: electronic_temperature, xtb_electronic_temperature
  xtb_electronic_temperature @27 :Float64 = 300.0;
  # ini-order: max_iterations, xtb_max_iterations
  # cxx-cast: static_cast<int>
  xtb_max_iterations @28 :Int32 = 250;
  # ini-fallback-member: charge
  xtb_charge @29 :Float64 = 0.0;
  # ini-order: uhf, xtb_uhf
  # cxx-cast: static_cast<int>
  xtb_uhf @30 :Int32 = 0;
  # UMA (backend=uma): model task head of the AOTI package.
  task_name @31 :Text = "omol";
  # Native EAMTable (backend=eam). An empty path is not a table.
  table_path @32 :Text = "";
  table_format @33 :Text = "setfl";
  neighbor_skin @34 :Float64 = 1.0;
}

# ---------------------------------------------------------------------
# [Dynamics] path-integral keys. Defaults match eon/config.yaml.
# ---------------------------------------------------------------------

# section: Dynamics
struct DynamicsOptions {
  pathBeads @0 :Int32 = 8;
  pathSprings @1 :Text = "trotter";
  pathPileTau @2 :Float64 = 100.0;
  pathSeed @3 :Int32 = 1;
}

# ---------------------------------------------------------------------
# [Instanton] springs. eco is refused by the rate; the default is trotter.
# ---------------------------------------------------------------------

# section: Instanton
struct InstantonOptions {
  springs @0 :Text = "trotter";
}

# ---------------------------------------------------------------------
# [Lineb]
# Fixed-energy LI-NEB through rginstanton (Ásgeirsson et al., JCP 148, 102334).
# Names match lineb_options_t. beads = 0 is path only; harmonic QTST needs
# at least two replicas (rginstanton requires beads >= 2). hbar and boltzmann
# are eOn's eV / amu / Angstrom / K tunneling constants.
# ---------------------------------------------------------------------

# section: Lineb
# accessor: lineb_options
# json: Lineb
# project: ini,json
struct LinebOptions {
  initial_path @0 :Text = "";
  energy @1 :Float64 = 0.0;
  opt_tol @2 :Float64 = 1.0e-3;
  perp_tol @3 :Float64 = 1.0e-3;
  spring @4 :Float64 = 0.1;
  endpoint_scale @5 :Float64 = 0.2;
  time_step @6 :Float64 = 0.1;
  max_move @7 :Float64 = 0.2;
  turning_width @8 :Float64 = 1.0e-3;
  hbar @9 :Float64 = 0.06465415129579072;
  boltzmann @10 :Float64 = 8.617333262145177e-5;
  quadrature_pairs @11 :Int64 = 4;
  max_steps @12 :Int64 = 1000;
  beads @13 :Int64 = 0;
  molecular @14 :Bool = false;
  endpoint_kappa @15 :Float64 = 0.0;
  linear_seed @16 :Bool = false;
  endpoint_convergence @17 :Bool = false;
  projected_verlet @18 :Bool = false;
  result_cache @19 :Text = "";
  interpolated_force_clock @20 :Bool = false;
  interpolated_hessian @21 :Bool = false;
  image_hessian_step @22 :Float64 = 0.0;
  adjacent_alignment @23 :Bool = true;
  search_model @24 :Text = "direct";
}

# ---------------------------------------------------------------------
# [GPRPot]
# potential = gpr, the Gaussian-process model of rgpot (GPRPot), which
# opens libgpridge at run time. Names and defaults are those of its
# GPRConfig. Exactly one of model_path and training_path is set.
# ---------------------------------------------------------------------

# section: GPRPot
# accessor: gpr_pot_options
# json: GPRPot
# project: ini,json
# ini-when: potential=GPR
struct GprPotOptions {
  model_path @0 :Text = "";
  training_path @1 :Text = "";
  library_path @2 :Text = "";
  # gaussian or student_t
  process @3 :Text = "gaussian";
  # maximum_a_posteriori or marginal_likelihood
  fit_objective @4 :Text = "maximum_a_posteriori";
  # constant, zbl or morse
  prior_mean @5 :Text = "constant";
  likelihood_noise_variance @6 :Float64 = 1.0e-4;
  # cxx-cast: static_cast<int>
  max_iterations @7 :Int32 = 400;
  function_tolerance @8 :Float64 = 1.0e-3;
  solution_tolerance @9 :Float64 = 1.0e-3;
  student_t_shape @10 :Float64 = 1.0e-20;
  student_t_scale @11 :Float64 = 1.0e-20;
  frozen_activation_radius @12 :Float64 = 0.0;
  # cxx-cast: static_cast<int>
  rff_features @13 :Int32 = 0;
  rff_force_tolerance_fraction @14 :Float64 = 0.0;
  use_rigid_null_deflation @15 :Bool = false;
  # library_default, hs_svd or cholesky
  posterior_solver @16 :Text = "library_default";
  jitter_variance @17 :Float64 = 1.0e-4;
  answer_outside_support @18 :Bool = false;
  predict_variance @19 :Bool = true;
}

# ---------------------------------------------------------------------
# [amsel]
# Server-side keys of the amsel gate, confidence scores, and search
# planning (eon/config.py reads them; the client does not). The
# lowercase section name is the one config.ini uses. Allowed values of
# the Text keys are listed in eon/config.yaml and
# eon_schema.config.AmselConfig.
# ---------------------------------------------------------------------

# section: amsel
struct AmselOptions {
  discoverDecide @0 :Bool = false;
  # Energy window of discover_decide in eV: first value, decrement, floor.
  eMinInit @1 :Float64 = 0.5;
  eMinStep @2 :Float64 = 0.05;
  eMinFloor @3 :Float64 = 0.05;
  cvThreshold @4 :Float64 = 10.0;
  onError @5 :Text = "fallback_single";
  stateConfidence @6 :Text = "heuristic";
  # eV
  reverseBarrierTolerance @7 :Float64 = 0.02;
  relevantRateShare @8 :Float64 = 0.01;
  categoryAlpha @9 :Float64 = 0.5;
  discoverWaitForConfidence @10 :Bool = false;
  displacement @11 :Text = "eon";
  activeAtoms @12 :Text = "decaf_clustering";
  directionSeed @13 :Int64 = 0;
}

# ---------------------------------------------------------------------
# Root message: schema-backed parameters document
# ---------------------------------------------------------------------
struct EonParameters {
  main @0 :MainOptions;
  potential @1 :PotentialOptions;
  structureComparison @2 :StructureComparisonOptions;
  processSearch @3 :ProcessSearchOptions;
  optimizer @4 :OptimizerOptions;
  # Schema format version for forward-compat loaders
  schemaVersion @5 :UInt32 = 1;
  rgpot @6 :RgpotPotOptions;
  dynamics @7 :DynamicsOptions;
  instanton @8 :InstantonOptions;
  lineb @9 :LinebOptions;
  gprPot @10 :GprPotOptions;
  amsel @11 :AmselOptions;
}
