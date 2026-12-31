"""potential = gpr fits a model through libgpridge and evaluates it.

The surface is a harmonic spring between each pair of three atoms, so every
reference value is a closed form. The model tests need a client compiled
against an rgpot with GPRPot, and GPRIDGE_LIBRARY naming the libgpridge to
open.
"""

from __future__ import annotations

import itertools
import os

import numpy as np
import pytest

pyec = pytest.importorskip("pyeonclient")

NUMBERS = np.array([8, 1, 1], dtype=np.int64)
MASSES = np.array([15.999, 1.008, 1.008])
MINIMUM = np.array([[0.0, 0.0, 0.0], [0.95, 0.10, 0.0], [-0.30, 0.92, 0.10]])
PAIRS = list(itertools.combinations(range(len(NUMBERS)), 2))
STIFFNESS = 5.0  # eV/Angstrom^2
CELL = np.eye(3) * 20.0
CONVERGED = 1.0e-3  # eV/Angstrom, largest force on one atom after a relaxation
IMAGES = 3  # moving images of a band
NOISE_VARIANCE = 1.0e-6  # eV^2 and (eV/Angstrom)^2

_RNG = np.random.default_rng(7)
TRAINING, HELD_OUT = (
    MINIMUM + _RNG.uniform(-0.06, 0.06, size=(count, *MINIMUM.shape))
    for count in (16, 8)
)


def _lengths(positions: np.ndarray) -> np.ndarray:
    return np.array([np.linalg.norm(positions[i] - positions[j]) for i, j in PAIRS])


def _springs(positions: np.ndarray) -> tuple[float, np.ndarray]:
    """Energy (eV) and forces (eV/Angstrom) of the springs."""
    stretches = _lengths(positions) - _lengths(MINIMUM)
    forces = np.zeros_like(positions)
    for (i, j), stretch in zip(PAIRS, stretches):
        bond = positions[i] - positions[j]
        pull = STIFFNESS * stretch * bond / np.linalg.norm(bond)
        forces[i] -= pull
        forces[j] += pull
    return 0.5 * STIFFNESS * float(stretches @ stretches), forces


def _softest_mode() -> float:
    """Smallest vibrational eigenvalue of the springs at their minimum."""
    stretch = np.zeros((len(PAIRS), MINIMUM.size))
    for row, (i, j) in enumerate(PAIRS):
        bond = MINIMUM[i] - MINIMUM[j]
        stretch[row, 3 * i : 3 * i + 3] = bond / np.linalg.norm(bond)
        stretch[row, 3 * j : 3 * j + 3] = -bond / np.linalg.norm(bond)
    # Six rigid motions come first, at zero.
    return float(np.linalg.eigvalsh(STIFFNESS * stretch.T @ stretch)[6])


@pytest.fixture(scope="module")
def archive(tmp_path_factory):
    energies, forces = zip(*(_springs(row) for row in TRAINING))
    path = tmp_path_factory.mktemp("gpr") / "rows.npz"
    np.savez(
        path,
        R=TRAINING.reshape(len(TRAINING), -1),
        E=np.array(energies),
        G=-np.array(forces).reshape(len(TRAINING), -1),
        atomic_numbers=NUMBERS,
    )
    return path


def _params(archive, extra: str = ""):
    params = pyec.Parameters()
    params.load_ini_text(
        f"""[Potential]
potential = gpr

[GPRPot]
training_path = {archive}
likelihood_noise_variance = {NOISE_VARIANCE}
{extra}
"""
    )
    params.opt_converged_force = CONVERGED
    params.neb_images = IMAGES
    params.quiet = True
    params.write_log = False
    return params


def _model(params):
    if not os.environ.get("GPRIDGE_LIBRARY"):
        pytest.skip("GPRIDGE_LIBRARY names no libgpridge")
    try:
        return pyec.make_potential(params)
    except RuntimeError as error:
        if "needs an rgpot with GPRPot" in str(error):
            pytest.skip(str(error))
        raise


@pytest.fixture(
    scope="module", params=["maximum_a_posteriori", "marginal_likelihood"]
)
def fitted(archive, request):
    params = _params(archive, f"fit_objective = {request.param}")
    return params, _model(params)


def _matter(fitted, positions: np.ndarray):
    params, pot = fitted
    matter = pyec.Matter(pot, params)
    matter.resize(len(NUMBERS))
    matter.cell = CELL
    matter.positions = positions
    matter.masses = MASSES
    matter.atomic_numbers = NUMBERS
    matter.fixed = np.zeros(len(NUMBERS), dtype=np.int64)
    return matter


def _explained(predicted: np.ndarray, reference: np.ndarray) -> float:
    """Fraction of the variance of the reference that a prediction explains."""
    return 1.0 - float(
        np.sum((predicted - reference) ** 2)
        / np.sum((reference - reference.mean(axis=0)) ** 2)
    )


def test_held_out_geometries_follow_the_springs(fitted):
    _, pot = fitted
    energies, forces = zip(*(pot.get_ef(row, NUMBERS, CELL) for row in HELD_OUT))
    expected_energies, expected_forces = zip(*(_springs(row) for row in HELD_OUT))
    assert _explained(np.array(energies), np.array(expected_energies)) > 0.99
    assert _explained(np.array(forces), np.array(expected_forces)) > 0.99


def test_forces_are_the_gradient_of_the_energy(fitted):
    _, pot = fitted
    start = HELD_OUT[0]
    forces = pot.get_ef(start, NUMBERS, CELL)[1]

    def slopes(step: float) -> np.ndarray:
        out = np.zeros_like(start)
        for index in np.ndindex(start.shape):
            shift = np.zeros_like(start)
            shift[index] = step
            out[index] = (
                pot.get_ef(start + shift, NUMBERS, CELL)[0]
                - pot.get_ef(start - shift, NUMBERS, CELL)[0]
            ) / (2.0 * step)
        return out

    # The error of a central difference grows with the square of the step, so
    # doubling the step moves the slope by three times the error left in it.
    fine, coarse = slopes(2.0e-3), slopes(4.0e-3)
    error = np.abs(coarse - fine).max()
    assert error < 1.0e-3 * np.abs(forces).max()
    np.testing.assert_allclose(-fine, forces, rtol=0.0, atol=error)


def test_a_relaxation_ends_at_the_minimum_of_the_springs(fitted):
    _, pot = fitted
    relaxed, converged = _matter(fitted, HELD_OUT[1]).relax(quiet=True)
    assert converged
    # To first order the model's minimum lies its force at the true minimum
    # over the softest curvature away, and the relaxation stops short by the
    # force it leaves over the same curvature. The factor two allows for the
    # model's curvature.
    misfit = np.linalg.norm(pot.get_ef(MINIMUM, NUMBERS, CELL)[1])
    left = CONVERGED * np.sqrt(len(NUMBERS))
    bound = 2.0 * (misfit + left) / _softest_mode()
    assert bound < 0.1 * np.abs(_lengths(HELD_OUT[1]) - _lengths(MINIMUM)).max()
    # A pair distance changes by at most sqrt(2) times the displacement.
    np.testing.assert_allclose(
        _lengths(relaxed.positions),
        _lengths(MINIMUM),
        rtol=0.0,
        atol=np.sqrt(2.0) * bound,
    )


def test_one_model_evaluates_every_image_of_a_band(fitted):
    params, pot = fitted
    assert not pot.needs_per_image_instance()
    assert not pot.is_thread_safe()
    assert pot.requires_isolated_molecule_layout()

    ends = (_matter(fitted, positions) for positions in HELD_OUT[:2])
    band = pyec.NudgedElasticBand(pyec.neb_linear_path(*ends, IMAGES), params, pot)
    band.update_forces()
    for index in range(band.n_path):
        image = band.image(index)
        energy, forces = pot.get_ef(image.positions, NUMBERS, CELL)
        assert abs(band.image_energy(index) - energy) < 1.0e-9
        np.testing.assert_allclose(image.forces, forces, rtol=0.0, atol=1.0e-9)


def test_the_energy_variance_grows_away_from_the_rows(fitted):
    variances = []
    for scale in (1.0, 2.0, 3.0):
        matter = _matter(fitted, MINIMUM + scale * (HELD_OUT[0] - MINIMUM))
        assert np.isfinite(matter.potential_energy)
        variances.append(matter.energy_variance)
    assert 0.0 < variances[0] < variances[1] < variances[2]


def test_a_geometry_far_from_every_row_is_refused(archive):
    stretched = 1.6 * MINIMUM
    with pytest.raises(RuntimeError, match="answer_outside_support"):
        _model(_params(archive)).get_ef(stretched, NUMBERS, CELL)

    extrapolating = _model(_params(archive, "answer_outside_support = true"))
    energy, forces = extrapolating.get_ef(stretched, NUMBERS, CELL)
    assert np.isfinite(energy)
    assert np.all(np.isfinite(forces))


def test_the_atoms_are_those_of_the_training_rows(fitted):
    _, pot = fitted
    with pytest.raises(RuntimeError, match="atom"):
        pot.get_ef(MINIMUM, NUMBERS[::-1].copy(), CELL)
