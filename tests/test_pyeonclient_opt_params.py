"""pyeonclient can set optimizer / refine / NEB methods (TheochemUI/eOn#406)."""

from __future__ import annotations

import pytest

pyec = pytest.importorskip("pyeonclient")


def test_opt_method_and_refine_roundtrip():
    params = pyec.Parameters()
    assert params.opt_method == pyec.OptType.CG
    params.opt_method = pyec.OptType.FIRE
    assert params.opt_method == pyec.OptType.FIRE
    params.refine_opt_method = pyec.OptType.LBFGS
    params.refine_threshold = 0.5
    assert params.refine_opt_method == pyec.OptType.LBFGS
    assert params.refine_threshold == pytest.approx(0.5)
    params.neb_opt_method = pyec.OptType.FIRE
    assert params.neb_opt_method == pyec.OptType.FIRE
    params.refine_opt_method = pyec.OptType.None_
    assert params.refine_opt_method == pyec.OptType.None_
    assert params.dimer_opt_method == pyec.OptType.CG
    params.dimer_opt_method = pyec.OptType.LBFGS
    assert params.dimer_opt_method == pyec.OptType.LBFGS


def test_dftd_pot_types_and_params():
    assert pyec.PotType.DFTD3 != pyec.PotType.LJ
    assert pyec.PotType.DFTD4 != pyec.PotType.DFTD3
    params = pyec.Parameters()
    params.potential = pyec.PotType.DFTD3
    params.dftd_functional = "pbe"
    params.dftd_atm = True
    params.d3_damping = "bj"
    assert params.potential == pyec.PotType.DFTD3
    assert params.dftd_functional == "pbe"
    assert params.d3_damping == "bj"


def test_expr_pot_lj_plus_morse():
    if not pyec.built_with_rgpot():
        pytest.skip("EXPR is compiled only with rgpot")
    params = pyec.Parameters()
    params.potential = pyec.PotType.EXPR
    params.expr_expression = "0.5*lj + morse"
    params.expr_terms = "lj,morse"
    pot = pyec.make_potential(params.potential, params)
    assert pot is not None


def test_mopac_pot_type_and_params():
    params = pyec.Parameters()
    params.potential = pyec.PotType.MOPAC
    params.mopac_model = 4
    params.mopac_charge = 0
    assert params.potential == pyec.PotType.MOPAC
    assert params.mopac_model == 4


def test_gpr_params_are_the_keys_of_the_ini_section():
    every = {
        "model_path": "gp-state.npz",
        "training_path": "rows.npz",
        "library_path": "libgpridge.so",
        "process": "student_t",
        "fit_objective": "marginal_likelihood",
        "prior_mean": "morse",
        "likelihood_noise_variance": 1.0e-6,
        "max_iterations": 50,
        "function_tolerance": 2.0e-3,
        "solution_tolerance": 3.0e-3,
        "student_t_shape": 4.0,
        "student_t_scale": 5.0,
        "frozen_activation_radius": 6.0,
        "rff_features": -1,
        "rff_force_tolerance_fraction": 0.07,
        "use_rigid_null_deflation": True,
        "posterior_solver": "hs_svd",
        "jitter_variance": 8.0e-5,
        "answer_outside_support": True,
        "predict_variance": False,
    }
    assert every.keys() == {
        name.removeprefix("gpr_")
        for name in dir(pyec.Parameters)
        if name.startswith("gpr_")
    }

    from_ini = pyec.Parameters()
    from_ini.load_ini_text(
        "[Potential]\npotential = gpr\n[GPRPot]\n"
        + "".join(f"{key} = {value}\n" for key, value in every.items())
    )
    assert from_ini.potential == pyec.PotType.GPR
    assigned = pyec.Parameters()
    for key, value in every.items():
        assert getattr(assigned, f"gpr_{key}") != value, key
        setattr(assigned, f"gpr_{key}", value)
        assert getattr(assigned, f"gpr_{key}") == value, key
        assert getattr(from_ini, f"gpr_{key}") == value, key


def test_opt_max_iterations_rejects_negative():
    params = pyec.Parameters()
    with pytest.raises(ValueError, match="non-negative"):
        params.opt_max_iterations = -1
