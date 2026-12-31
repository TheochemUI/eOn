// AUTO-GENERATED from schema/eon_params.capnp — do not edit.
// Regenerate: python tools/params_ssot/codegen.py
// Included inside namespace eonc::config, after toLowerCase.
inline void project_ssot_ini(const INIReader &ini, Parameters &params) {
  if (params.potential_options().potential == PotType::RGPOT) {
    auto &o = ParametersLoadAccess::rgpot_options(params);
    const char *sec = "RgpotPot";
    o.backend = ini.Get(sec, "backend", o.backend);
    o.basis = ini.Get(sec, "basis", ini.Get(sec, "nwchem_basis", o.basis));
    o.theory = ini.Get(sec, "theory", ini.Get(sec, "nwchem_theory", o.theory));
    o.scf_type = ini.Get(sec, "scf_type", ini.Get(sec, "nwchem_scf_type", o.scf_type));
    o.functional = ini.Get(sec, "functional", ini.Get(sec, "cpmd_functional", o.functional));
    o.cutoff_ry = ini.GetReal(sec, "cutOffRy", ini.GetReal(sec, "cutoff_ry", ini.GetReal(sec, "cpmd_cut_off_ry", o.cutoff_ry)));
    o.charge = ini.GetInteger(sec, "charge", ini.GetInteger(sec, "nwchem_charge", o.charge));
    o.multiplicity = ini.GetInteger(sec, "multiplicity", ini.GetInteger(sec, "nwchem_multiplicity", o.multiplicity));
    o.engine_path = ini.Get(sec, "engine_path", o.engine_path);
    o.engine_library = ini.Get(sec, "engine_library", o.engine_library);
    o.engine_root = ini.Get(sec, "engine_root", o.engine_root);
    o.title = ini.Get(sec, "title", o.title);
    o.memory_mb = ini.GetInteger(sec, "memory_mb", o.memory_mb);
    o.scratch_dir = ini.Get(sec, "scratch_dir", o.scratch_dir);
    o.input_block = ini.Get(sec, "input_block", o.input_block);
    o.permanent_dir = ini.Get(sec, "permanent_dir", o.permanent_dir);
    o.params_path = ini.Get(sec, "params_path", o.params_path);
    o.ranks_per_image = ini.GetInteger(sec, "ranks_per_image", o.ranks_per_image);
    o.model_path = ini.Get(sec, "model_path", o.model_path);
    o.device = ini.Get(sec, "device", o.device);
    o.length_unit = ini.Get(sec, "length_unit", o.length_unit);
    o.extensions_directory = ini.Get(sec, "extensions_directory", o.extensions_directory);
    o.check_consistency = ini.GetBoolean(sec, "check_consistency", o.check_consistency);
    o.uncertainty_threshold = ini.GetReal(sec, "uncertainty_threshold", o.uncertainty_threshold);
    o.torch_determinism_strict = ini.GetBoolean(sec, "torch_determinism_strict", o.torch_determinism_strict);
    o.xtb_paramset = ini.Get(sec, "paramset", ini.Get(sec, "xtb_paramset", o.xtb_paramset));
    o.xtb_accuracy = ini.GetReal(sec, "accuracy", ini.GetReal(sec, "xtb_accuracy", o.xtb_accuracy));
    o.xtb_electronic_temperature = ini.GetReal(sec, "electronic_temperature", ini.GetReal(sec, "xtb_electronic_temperature", o.xtb_electronic_temperature));
    o.xtb_max_iterations = static_cast<int>(ini.GetInteger(sec, "max_iterations", ini.GetInteger(sec, "xtb_max_iterations", o.xtb_max_iterations)));
    o.xtb_uhf = static_cast<int>(ini.GetInteger(sec, "uhf", ini.GetInteger(sec, "xtb_uhf", o.xtb_uhf)));
    o.task_name = ini.Get(sec, "task_name", o.task_name);
    o.table_path = ini.Get(sec, "table_path", o.table_path);
    o.table_format = ini.Get(sec, "table_format", o.table_format);
    o.neighbor_skin = ini.GetReal(sec, "neighbor_skin", o.neighbor_skin);
    o.xtb_charge = ini.GetReal(sec, "xtb_charge", static_cast<double>(o.charge));
    const std::string be = toLowerCase(o.backend);
    if (be == "xtb" || be == "xtbpot" || be == "gfn" || be == "gfnxtb") {
      o.xtb_paramset = ini.Get("XTBPot", "paramset", o.xtb_paramset);
      o.xtb_accuracy = ini.GetReal("XTBPot", "accuracy", o.xtb_accuracy);
      o.xtb_electronic_temperature = ini.GetReal("XTBPot", "electronic_temperature", o.xtb_electronic_temperature);
      o.xtb_max_iterations = static_cast<int>(ini.GetInteger("XTBPot", "max_iterations", o.xtb_max_iterations));
      o.xtb_uhf = static_cast<int>(ini.GetInteger("XTBPot", "uhf", o.xtb_uhf));
      o.xtb_charge = ini.GetReal("XTBPot", "charge", o.xtb_charge);
    }
    if (be == "cpmd" || be == "cpmdc" || be == "cpmdpot") {
      o.functional = ini.Get("cpmd", "functional", ini.Get("cpmd", "cpmd_functional", o.functional));
      o.cutoff_ry = ini.GetReal("cpmd", "cutOffRy", ini.GetReal("cpmd", "cutoff_ry", ini.GetReal("cpmd", "cpmd_cut_off_ry", o.cutoff_ry)));
      o.charge = ini.GetInteger("cpmd", "charge", o.charge);
      o.multiplicity = ini.GetInteger("cpmd", "multiplicity", o.multiplicity);
      o.title = ini.Get("cpmd", "title", o.title);
      o.memory_mb = ini.GetInteger("cpmd", "memory_mb", o.memory_mb);
      o.input_block = ini.Get("cpmd", "input_block", o.input_block);
    }
  }
  auto &o = ParametersLoadAccess::lineb_options(params);
  const char *sec = "Lineb";
  o.initial_path = ini.Get(sec, "initial_path", o.initial_path);
  o.energy = ini.GetReal(sec, "energy", o.energy);
  o.opt_tol = ini.GetReal(sec, "opt_tol", o.opt_tol);
  o.perp_tol = ini.GetReal(sec, "perp_tol", o.perp_tol);
  o.spring = ini.GetReal(sec, "spring", o.spring);
  o.endpoint_scale = ini.GetReal(sec, "endpoint_scale", o.endpoint_scale);
  o.time_step = ini.GetReal(sec, "time_step", o.time_step);
  o.max_move = ini.GetReal(sec, "max_move", o.max_move);
  o.turning_width = ini.GetReal(sec, "turning_width", o.turning_width);
  o.hbar = ini.GetReal(sec, "hbar", o.hbar);
  o.boltzmann = ini.GetReal(sec, "boltzmann", o.boltzmann);
  o.quadrature_pairs = ini.GetInteger(sec, "quadrature_pairs", o.quadrature_pairs);
  o.max_steps = ini.GetInteger(sec, "max_steps", o.max_steps);
  o.beads = ini.GetInteger(sec, "beads", o.beads);
  o.molecular = ini.GetBoolean(sec, "molecular", o.molecular);
  o.endpoint_kappa = ini.GetReal(sec, "endpoint_kappa", o.endpoint_kappa);
  o.linear_seed = ini.GetBoolean(sec, "linear_seed", o.linear_seed);
  o.endpoint_convergence = ini.GetBoolean(sec, "endpoint_convergence", o.endpoint_convergence);
  o.projected_verlet = ini.GetBoolean(sec, "projected_verlet", o.projected_verlet);
  o.result_cache = ini.Get(sec, "result_cache", o.result_cache);
  o.interpolated_force_clock = ini.GetBoolean(sec, "interpolated_force_clock", o.interpolated_force_clock);
  o.interpolated_hessian = ini.GetBoolean(sec, "interpolated_hessian", o.interpolated_hessian);
  o.image_hessian_step = ini.GetReal(sec, "image_hessian_step", o.image_hessian_step);
  o.adjacent_alignment = ini.GetBoolean(sec, "adjacent_alignment", o.adjacent_alignment);
  o.search_model = ini.Get(sec, "search_model", o.search_model);
  if (params.potential_options().potential == PotType::GPR) {
    auto &o = ParametersLoadAccess::gpr_pot_options(params);
    const char *sec = "GPRPot";
    o.model_path = ini.Get(sec, "model_path", o.model_path);
    o.training_path = ini.Get(sec, "training_path", o.training_path);
    o.library_path = ini.Get(sec, "library_path", o.library_path);
    o.process = ini.Get(sec, "process", o.process);
    o.fit_objective = ini.Get(sec, "fit_objective", o.fit_objective);
    o.prior_mean = ini.Get(sec, "prior_mean", o.prior_mean);
    o.likelihood_noise_variance = ini.GetReal(sec, "likelihood_noise_variance", o.likelihood_noise_variance);
    o.max_iterations = static_cast<int>(ini.GetInteger(sec, "max_iterations", o.max_iterations));
    o.function_tolerance = ini.GetReal(sec, "function_tolerance", o.function_tolerance);
    o.solution_tolerance = ini.GetReal(sec, "solution_tolerance", o.solution_tolerance);
    o.student_t_shape = ini.GetReal(sec, "student_t_shape", o.student_t_shape);
    o.student_t_scale = ini.GetReal(sec, "student_t_scale", o.student_t_scale);
    o.frozen_activation_radius = ini.GetReal(sec, "frozen_activation_radius", o.frozen_activation_radius);
    o.rff_features = static_cast<int>(ini.GetInteger(sec, "rff_features", o.rff_features));
    o.rff_force_tolerance_fraction = ini.GetReal(sec, "rff_force_tolerance_fraction", o.rff_force_tolerance_fraction);
    o.use_rigid_null_deflation = ini.GetBoolean(sec, "use_rigid_null_deflation", o.use_rigid_null_deflation);
    o.posterior_solver = ini.Get(sec, "posterior_solver", o.posterior_solver);
    o.jitter_variance = ini.GetReal(sec, "jitter_variance", o.jitter_variance);
    o.answer_outside_support = ini.GetBoolean(sec, "answer_outside_support", o.answer_outside_support);
    o.predict_variance = ini.GetBoolean(sec, "predict_variance", o.predict_variance);
  }
}
