// AUTO-GENERATED from schema/eon_params.capnp — do not edit.
// Regenerate: python tools/params_ssot/codegen.py
// Included at the end of apply_ssot_defaults. GD is in scope.
  {
    auto &o = ParametersLoadAccess::rgpot_options(p);
    o.backend = std::string(GD::RGPOTPOT_BACKEND);
    o.basis = std::string(GD::RGPOTPOT_BASIS);
    o.theory = std::string(GD::RGPOTPOT_THEORY);
    o.scf_type = std::string(GD::RGPOTPOT_SCF_TYPE);
    o.functional = std::string(GD::RGPOTPOT_FUNCTIONAL);
    o.cutoff_ry = GD::RGPOTPOT_CUTOFF_RY;
    o.charge = GD::RGPOTPOT_CHARGE;
    o.multiplicity = GD::RGPOTPOT_MULTIPLICITY;
    o.engine_path = std::string(GD::RGPOTPOT_ENGINE_PATH);
    o.engine_library = std::string(GD::RGPOTPOT_ENGINE_LIBRARY);
    o.engine_root = std::string(GD::RGPOTPOT_ENGINE_ROOT);
    o.title = std::string(GD::RGPOTPOT_TITLE);
    o.memory_mb = GD::RGPOTPOT_MEMORY_MB;
    o.scratch_dir = std::string(GD::RGPOTPOT_SCRATCH_DIR);
    o.input_block = std::string(GD::RGPOTPOT_INPUT_BLOCK);
    o.permanent_dir = std::string(GD::RGPOTPOT_PERMANENT_DIR);
    o.params_path = std::string(GD::RGPOTPOT_PARAMS_PATH);
    o.ranks_per_image = GD::RGPOTPOT_RANKS_PER_IMAGE;
    o.model_path = std::string(GD::RGPOTPOT_MODEL_PATH);
    o.device = std::string(GD::RGPOTPOT_DEVICE);
    o.length_unit = std::string(GD::RGPOTPOT_LENGTH_UNIT);
    o.extensions_directory = std::string(GD::RGPOTPOT_EXTENSIONS_DIRECTORY);
    o.check_consistency = GD::RGPOTPOT_CHECK_CONSISTENCY;
    o.uncertainty_threshold = GD::RGPOTPOT_UNCERTAINTY_THRESHOLD;
    o.torch_determinism_strict = GD::RGPOTPOT_TORCH_DETERMINISM_STRICT;
    o.xtb_paramset = std::string(GD::RGPOTPOT_XTB_PARAMSET);
    o.xtb_accuracy = GD::RGPOTPOT_XTB_ACCURACY;
    o.xtb_electronic_temperature = GD::RGPOTPOT_XTB_ELECTRONIC_TEMPERATURE;
    o.xtb_max_iterations = GD::RGPOTPOT_XTB_MAX_ITERATIONS;
    o.xtb_charge = GD::RGPOTPOT_XTB_CHARGE;
    o.xtb_uhf = GD::RGPOTPOT_XTB_UHF;
    o.task_name = std::string(GD::RGPOTPOT_TASK_NAME);
    o.table_path = std::string(GD::RGPOTPOT_TABLE_PATH);
    o.table_format = std::string(GD::RGPOTPOT_TABLE_FORMAT);
    o.neighbor_skin = GD::RGPOTPOT_NEIGHBOR_SKIN;
  }
  {
    auto &o = ParametersLoadAccess::lineb_options(p);
    o.initial_path = std::string(GD::LINEB_INITIAL_PATH);
    o.energy = GD::LINEB_ENERGY;
    o.opt_tol = GD::LINEB_OPT_TOL;
    o.perp_tol = GD::LINEB_PERP_TOL;
    o.spring = GD::LINEB_SPRING;
    o.endpoint_scale = GD::LINEB_ENDPOINT_SCALE;
    o.time_step = GD::LINEB_TIME_STEP;
    o.max_move = GD::LINEB_MAX_MOVE;
    o.turning_width = GD::LINEB_TURNING_WIDTH;
    o.hbar = GD::LINEB_HBAR;
    o.boltzmann = GD::LINEB_BOLTZMANN;
    o.quadrature_pairs = GD::LINEB_QUADRATURE_PAIRS;
    o.max_steps = GD::LINEB_MAX_STEPS;
    o.beads = GD::LINEB_BEADS;
    o.molecular = GD::LINEB_MOLECULAR;
    o.endpoint_kappa = GD::LINEB_ENDPOINT_KAPPA;
    o.linear_seed = GD::LINEB_LINEAR_SEED;
    o.endpoint_convergence = GD::LINEB_ENDPOINT_CONVERGENCE;
    o.projected_verlet = GD::LINEB_PROJECTED_VERLET;
    o.result_cache = std::string(GD::LINEB_RESULT_CACHE);
    o.interpolated_force_clock = GD::LINEB_INTERPOLATED_FORCE_CLOCK;
    o.interpolated_hessian = GD::LINEB_INTERPOLATED_HESSIAN;
    o.image_hessian_step = GD::LINEB_IMAGE_HESSIAN_STEP;
    o.adjacent_alignment = GD::LINEB_ADJACENT_ALIGNMENT;
    o.search_model = std::string(GD::LINEB_SEARCH_MODEL);
  }
  {
    auto &o = ParametersLoadAccess::gpr_pot_options(p);
    o.model_path = std::string(GD::GPRPOT_MODEL_PATH);
    o.training_path = std::string(GD::GPRPOT_TRAINING_PATH);
    o.library_path = std::string(GD::GPRPOT_LIBRARY_PATH);
    o.process = std::string(GD::GPRPOT_PROCESS);
    o.fit_objective = std::string(GD::GPRPOT_FIT_OBJECTIVE);
    o.prior_mean = std::string(GD::GPRPOT_PRIOR_MEAN);
    o.likelihood_noise_variance = GD::GPRPOT_LIKELIHOOD_NOISE_VARIANCE;
    o.max_iterations = GD::GPRPOT_MAX_ITERATIONS;
    o.function_tolerance = GD::GPRPOT_FUNCTION_TOLERANCE;
    o.solution_tolerance = GD::GPRPOT_SOLUTION_TOLERANCE;
    o.student_t_shape = GD::GPRPOT_STUDENT_T_SHAPE;
    o.student_t_scale = GD::GPRPOT_STUDENT_T_SCALE;
    o.frozen_activation_radius = GD::GPRPOT_FROZEN_ACTIVATION_RADIUS;
    o.rff_features = GD::GPRPOT_RFF_FEATURES;
    o.rff_force_tolerance_fraction = GD::GPRPOT_RFF_FORCE_TOLERANCE_FRACTION;
    o.use_rigid_null_deflation = GD::GPRPOT_USE_RIGID_NULL_DEFLATION;
    o.posterior_solver = std::string(GD::GPRPOT_POSTERIOR_SOLVER);
    o.jitter_variance = GD::GPRPOT_JITTER_VARIANCE;
    o.answer_outside_support = GD::GPRPOT_ANSWER_OUTSIDE_SUPPORT;
    o.predict_variance = GD::GPRPOT_PREDICT_VARIANCE;
  }
