// AUTO-GENERATED from schema/eon_params.capnp — do not edit.
// Regenerate: python tools/params_ssot/codegen.py
// Included inside namespace eonc::config, after JSON_OPT.
inline void project_ssot_json_write(json &j, const Parameters &p) {
  {
    const auto &o = ParametersLoadAccess::rgpot_options(p);
    j["RgpotPot"] = {
        {"backend", o.backend},
        {"basis", o.basis},
        {"theory", o.theory},
        {"scf_type", o.scf_type},
        {"functional", o.functional},
        {"cutoff_ry", o.cutoff_ry},
        {"charge", o.charge},
        {"multiplicity", o.multiplicity},
        {"engine_path", o.engine_path},
        {"engine_library", o.engine_library},
        {"engine_root", o.engine_root},
        {"title", o.title},
        {"memory_mb", o.memory_mb},
        {"scratch_dir", o.scratch_dir},
        {"input_block", o.input_block},
        {"permanent_dir", o.permanent_dir},
        {"params_path", o.params_path},
        {"ranks_per_image", o.ranks_per_image},
        {"model_path", o.model_path},
        {"device", o.device},
        {"length_unit", o.length_unit},
        {"extensions_directory", o.extensions_directory},
        {"check_consistency", o.check_consistency},
        {"uncertainty_threshold", o.uncertainty_threshold},
        {"torch_determinism_strict", o.torch_determinism_strict},
        {"xtb_paramset", o.xtb_paramset},
        {"xtb_accuracy", o.xtb_accuracy},
        {"xtb_electronic_temperature", o.xtb_electronic_temperature},
        {"xtb_max_iterations", o.xtb_max_iterations},
        {"xtb_charge", o.xtb_charge},
        {"xtb_uhf", o.xtb_uhf},
        {"task_name", o.task_name},
        {"table_path", o.table_path},
        {"table_format", o.table_format},
        {"neighbor_skin", o.neighbor_skin}
    };
  }
  {
    const auto &o = ParametersLoadAccess::lineb_options(p);
    j["Lineb"] = {
        {"initial_path", o.initial_path},
        {"energy", o.energy},
        {"opt_tol", o.opt_tol},
        {"perp_tol", o.perp_tol},
        {"spring", o.spring},
        {"endpoint_scale", o.endpoint_scale},
        {"time_step", o.time_step},
        {"max_move", o.max_move},
        {"turning_width", o.turning_width},
        {"hbar", o.hbar},
        {"boltzmann", o.boltzmann},
        {"quadrature_pairs", o.quadrature_pairs},
        {"max_steps", o.max_steps},
        {"beads", o.beads},
        {"molecular", o.molecular},
        {"endpoint_kappa", o.endpoint_kappa},
        {"linear_seed", o.linear_seed},
        {"endpoint_convergence", o.endpoint_convergence},
        {"projected_verlet", o.projected_verlet},
        {"result_cache", o.result_cache},
        {"interpolated_force_clock", o.interpolated_force_clock},
        {"interpolated_hessian", o.interpolated_hessian},
        {"image_hessian_step", o.image_hessian_step},
        {"adjacent_alignment", o.adjacent_alignment},
        {"search_model", o.search_model}
    };
  }
  {
    const auto &o = ParametersLoadAccess::gpr_pot_options(p);
    j["GPRPot"] = {
        {"model_path", o.model_path},
        {"training_path", o.training_path},
        {"library_path", o.library_path},
        {"process", o.process},
        {"fit_objective", o.fit_objective},
        {"prior_mean", o.prior_mean},
        {"likelihood_noise_variance", o.likelihood_noise_variance},
        {"max_iterations", o.max_iterations},
        {"function_tolerance", o.function_tolerance},
        {"solution_tolerance", o.solution_tolerance},
        {"student_t_shape", o.student_t_shape},
        {"student_t_scale", o.student_t_scale},
        {"frozen_activation_radius", o.frozen_activation_radius},
        {"rff_features", o.rff_features},
        {"rff_force_tolerance_fraction", o.rff_force_tolerance_fraction},
        {"use_rigid_null_deflation", o.use_rigid_null_deflation},
        {"posterior_solver", o.posterior_solver},
        {"jitter_variance", o.jitter_variance},
        {"answer_outside_support", o.answer_outside_support},
        {"predict_variance", o.predict_variance}
    };
  }
}

inline void project_ssot_json_read(const json &j, Parameters &p) {
  if (j.contains("RgpotPot")) {
    auto &s = j.at("RgpotPot");
    auto &o = ParametersLoadAccess::rgpot_options(p);
    if (s.contains("backend")) o.backend = s.at("backend").get<decltype(o.backend)>();
    if (s.contains("basis")) o.basis = s.at("basis").get<decltype(o.basis)>();
    else if (s.contains("nwchem_basis")) o.basis = s.at("nwchem_basis").get<decltype(o.basis)>();
    if (s.contains("theory")) o.theory = s.at("theory").get<decltype(o.theory)>();
    else if (s.contains("nwchem_theory")) o.theory = s.at("nwchem_theory").get<decltype(o.theory)>();
    if (s.contains("scf_type")) o.scf_type = s.at("scf_type").get<decltype(o.scf_type)>();
    else if (s.contains("nwchem_scf_type")) o.scf_type = s.at("nwchem_scf_type").get<decltype(o.scf_type)>();
    if (s.contains("functional")) o.functional = s.at("functional").get<decltype(o.functional)>();
    else if (s.contains("cpmd_functional")) o.functional = s.at("cpmd_functional").get<decltype(o.functional)>();
    if (s.contains("cutOffRy")) o.cutoff_ry = s.at("cutOffRy").get<decltype(o.cutoff_ry)>();
    else if (s.contains("cutoff_ry")) o.cutoff_ry = s.at("cutoff_ry").get<decltype(o.cutoff_ry)>();
    else if (s.contains("cpmd_cut_off_ry")) o.cutoff_ry = s.at("cpmd_cut_off_ry").get<decltype(o.cutoff_ry)>();
    if (s.contains("charge")) o.charge = s.at("charge").get<decltype(o.charge)>();
    else if (s.contains("nwchem_charge")) o.charge = s.at("nwchem_charge").get<decltype(o.charge)>();
    if (s.contains("multiplicity")) o.multiplicity = s.at("multiplicity").get<decltype(o.multiplicity)>();
    else if (s.contains("nwchem_multiplicity")) o.multiplicity = s.at("nwchem_multiplicity").get<decltype(o.multiplicity)>();
    if (s.contains("engine_path")) o.engine_path = s.at("engine_path").get<decltype(o.engine_path)>();
    if (s.contains("engine_library")) o.engine_library = s.at("engine_library").get<decltype(o.engine_library)>();
    if (s.contains("engine_root")) o.engine_root = s.at("engine_root").get<decltype(o.engine_root)>();
    if (s.contains("title")) o.title = s.at("title").get<decltype(o.title)>();
    if (s.contains("memory_mb")) o.memory_mb = s.at("memory_mb").get<decltype(o.memory_mb)>();
    if (s.contains("scratch_dir")) o.scratch_dir = s.at("scratch_dir").get<decltype(o.scratch_dir)>();
    if (s.contains("input_block")) o.input_block = s.at("input_block").get<decltype(o.input_block)>();
    if (s.contains("permanent_dir")) o.permanent_dir = s.at("permanent_dir").get<decltype(o.permanent_dir)>();
    if (s.contains("params_path")) o.params_path = s.at("params_path").get<decltype(o.params_path)>();
    if (s.contains("ranks_per_image")) o.ranks_per_image = s.at("ranks_per_image").get<decltype(o.ranks_per_image)>();
    if (s.contains("model_path")) o.model_path = s.at("model_path").get<decltype(o.model_path)>();
    if (s.contains("device")) o.device = s.at("device").get<decltype(o.device)>();
    if (s.contains("length_unit")) o.length_unit = s.at("length_unit").get<decltype(o.length_unit)>();
    if (s.contains("extensions_directory")) o.extensions_directory = s.at("extensions_directory").get<decltype(o.extensions_directory)>();
    if (s.contains("check_consistency")) o.check_consistency = s.at("check_consistency").get<decltype(o.check_consistency)>();
    if (s.contains("uncertainty_threshold")) o.uncertainty_threshold = s.at("uncertainty_threshold").get<decltype(o.uncertainty_threshold)>();
    if (s.contains("torch_determinism_strict")) o.torch_determinism_strict = s.at("torch_determinism_strict").get<decltype(o.torch_determinism_strict)>();
    if (s.contains("paramset")) o.xtb_paramset = s.at("paramset").get<decltype(o.xtb_paramset)>();
    else if (s.contains("xtb_paramset")) o.xtb_paramset = s.at("xtb_paramset").get<decltype(o.xtb_paramset)>();
    if (s.contains("accuracy")) o.xtb_accuracy = s.at("accuracy").get<decltype(o.xtb_accuracy)>();
    else if (s.contains("xtb_accuracy")) o.xtb_accuracy = s.at("xtb_accuracy").get<decltype(o.xtb_accuracy)>();
    if (s.contains("electronic_temperature")) o.xtb_electronic_temperature = s.at("electronic_temperature").get<decltype(o.xtb_electronic_temperature)>();
    else if (s.contains("xtb_electronic_temperature")) o.xtb_electronic_temperature = s.at("xtb_electronic_temperature").get<decltype(o.xtb_electronic_temperature)>();
    if (s.contains("max_iterations")) o.xtb_max_iterations = s.at("max_iterations").get<decltype(o.xtb_max_iterations)>();
    else if (s.contains("xtb_max_iterations")) o.xtb_max_iterations = s.at("xtb_max_iterations").get<decltype(o.xtb_max_iterations)>();
    if (s.contains("uhf")) o.xtb_uhf = s.at("uhf").get<decltype(o.xtb_uhf)>();
    else if (s.contains("xtb_uhf")) o.xtb_uhf = s.at("xtb_uhf").get<decltype(o.xtb_uhf)>();
    if (s.contains("task_name")) o.task_name = s.at("task_name").get<decltype(o.task_name)>();
    if (s.contains("table_path")) o.table_path = s.at("table_path").get<decltype(o.table_path)>();
    if (s.contains("table_format")) o.table_format = s.at("table_format").get<decltype(o.table_format)>();
    if (s.contains("neighbor_skin")) o.neighbor_skin = s.at("neighbor_skin").get<decltype(o.neighbor_skin)>();
    if (s.contains("xtb_charge")) o.xtb_charge = s.at("xtb_charge").get<decltype(o.xtb_charge)>();
    else o.xtb_charge = static_cast<double>(o.charge);
  }
  if (j.contains("Lineb")) {
    auto &s = j.at("Lineb");
    auto &o = ParametersLoadAccess::lineb_options(p);
    if (s.contains("initial_path")) o.initial_path = s.at("initial_path").get<decltype(o.initial_path)>();
    if (s.contains("energy")) o.energy = s.at("energy").get<decltype(o.energy)>();
    if (s.contains("opt_tol")) o.opt_tol = s.at("opt_tol").get<decltype(o.opt_tol)>();
    if (s.contains("perp_tol")) o.perp_tol = s.at("perp_tol").get<decltype(o.perp_tol)>();
    if (s.contains("spring")) o.spring = s.at("spring").get<decltype(o.spring)>();
    if (s.contains("endpoint_scale")) o.endpoint_scale = s.at("endpoint_scale").get<decltype(o.endpoint_scale)>();
    if (s.contains("time_step")) o.time_step = s.at("time_step").get<decltype(o.time_step)>();
    if (s.contains("max_move")) o.max_move = s.at("max_move").get<decltype(o.max_move)>();
    if (s.contains("turning_width")) o.turning_width = s.at("turning_width").get<decltype(o.turning_width)>();
    if (s.contains("hbar")) o.hbar = s.at("hbar").get<decltype(o.hbar)>();
    if (s.contains("boltzmann")) o.boltzmann = s.at("boltzmann").get<decltype(o.boltzmann)>();
    if (s.contains("quadrature_pairs")) o.quadrature_pairs = s.at("quadrature_pairs").get<decltype(o.quadrature_pairs)>();
    if (s.contains("max_steps")) o.max_steps = s.at("max_steps").get<decltype(o.max_steps)>();
    if (s.contains("beads")) o.beads = s.at("beads").get<decltype(o.beads)>();
    if (s.contains("molecular")) o.molecular = s.at("molecular").get<decltype(o.molecular)>();
    if (s.contains("endpoint_kappa")) o.endpoint_kappa = s.at("endpoint_kappa").get<decltype(o.endpoint_kappa)>();
    if (s.contains("linear_seed")) o.linear_seed = s.at("linear_seed").get<decltype(o.linear_seed)>();
    if (s.contains("endpoint_convergence")) o.endpoint_convergence = s.at("endpoint_convergence").get<decltype(o.endpoint_convergence)>();
    if (s.contains("projected_verlet")) o.projected_verlet = s.at("projected_verlet").get<decltype(o.projected_verlet)>();
    if (s.contains("result_cache")) o.result_cache = s.at("result_cache").get<decltype(o.result_cache)>();
    if (s.contains("interpolated_force_clock")) o.interpolated_force_clock = s.at("interpolated_force_clock").get<decltype(o.interpolated_force_clock)>();
    if (s.contains("interpolated_hessian")) o.interpolated_hessian = s.at("interpolated_hessian").get<decltype(o.interpolated_hessian)>();
    if (s.contains("image_hessian_step")) o.image_hessian_step = s.at("image_hessian_step").get<decltype(o.image_hessian_step)>();
    if (s.contains("adjacent_alignment")) o.adjacent_alignment = s.at("adjacent_alignment").get<decltype(o.adjacent_alignment)>();
    if (s.contains("search_model")) o.search_model = s.at("search_model").get<decltype(o.search_model)>();
  }
  if (j.contains("GPRPot")) {
    auto &s = j.at("GPRPot");
    auto &o = ParametersLoadAccess::gpr_pot_options(p);
    if (s.contains("model_path")) o.model_path = s.at("model_path").get<decltype(o.model_path)>();
    if (s.contains("training_path")) o.training_path = s.at("training_path").get<decltype(o.training_path)>();
    if (s.contains("library_path")) o.library_path = s.at("library_path").get<decltype(o.library_path)>();
    if (s.contains("process")) o.process = s.at("process").get<decltype(o.process)>();
    if (s.contains("fit_objective")) o.fit_objective = s.at("fit_objective").get<decltype(o.fit_objective)>();
    if (s.contains("prior_mean")) o.prior_mean = s.at("prior_mean").get<decltype(o.prior_mean)>();
    if (s.contains("likelihood_noise_variance")) o.likelihood_noise_variance = s.at("likelihood_noise_variance").get<decltype(o.likelihood_noise_variance)>();
    if (s.contains("max_iterations")) o.max_iterations = s.at("max_iterations").get<decltype(o.max_iterations)>();
    if (s.contains("function_tolerance")) o.function_tolerance = s.at("function_tolerance").get<decltype(o.function_tolerance)>();
    if (s.contains("solution_tolerance")) o.solution_tolerance = s.at("solution_tolerance").get<decltype(o.solution_tolerance)>();
    if (s.contains("student_t_shape")) o.student_t_shape = s.at("student_t_shape").get<decltype(o.student_t_shape)>();
    if (s.contains("student_t_scale")) o.student_t_scale = s.at("student_t_scale").get<decltype(o.student_t_scale)>();
    if (s.contains("frozen_activation_radius")) o.frozen_activation_radius = s.at("frozen_activation_radius").get<decltype(o.frozen_activation_radius)>();
    if (s.contains("rff_features")) o.rff_features = s.at("rff_features").get<decltype(o.rff_features)>();
    if (s.contains("rff_force_tolerance_fraction")) o.rff_force_tolerance_fraction = s.at("rff_force_tolerance_fraction").get<decltype(o.rff_force_tolerance_fraction)>();
    if (s.contains("use_rigid_null_deflation")) o.use_rigid_null_deflation = s.at("use_rigid_null_deflation").get<decltype(o.use_rigid_null_deflation)>();
    if (s.contains("posterior_solver")) o.posterior_solver = s.at("posterior_solver").get<decltype(o.posterior_solver)>();
    if (s.contains("jitter_variance")) o.jitter_variance = s.at("jitter_variance").get<decltype(o.jitter_variance)>();
    if (s.contains("answer_outside_support")) o.answer_outside_support = s.at("answer_outside_support").get<decltype(o.answer_outside_support)>();
    if (s.contains("predict_variance")) o.predict_variance = s.at("predict_variance").get<decltype(o.predict_variance)>();
  }
}
