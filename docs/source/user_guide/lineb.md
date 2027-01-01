---
myst:
  html_meta:
    "description": "Reference for the fixed-energy line-integral nudged elastic band (LI-NEB) job in eOn: theory, [Lineb] configuration schema, and output formats."
    "keywords": "eOn LI-NEB, lineb, instanton, tunneling path, rginstanton, abbreviated action, harmonic quantum TST"
---

# Line-integral NEB (LI-NEB)

`job = lineb` finds the optimal tunneling path at a fixed energy {math}`E`
with the line-integral nudged elastic band of Ásgeirsson, Arnaldsson and
Jónsson, [J. Chem. Phys. 148, 102334 (2018)](https://doi.org/10.1063/1.5007180),
and can evaluate a harmonic quantum transition state theory (HQTST) rate on
the resulting periodic orbit. The solver is the standalone
[rginstanton](https://rginstanton.rgoswami.me/guide) C library.

```{tip}
To install a client and run a calculation, follow the
{doc}`LI-NEB tutorial <../tutorials/lineb>`. This page describes the method,
the `[Lineb]` keys and the output formats.
```

## Theory

Write {math}`x` for the mass-weighted coordinates of the mobile atoms
({math}`x_a = \sqrt{m_a}\,r_a`) and {math}`s` for arc length along a path
in that space. Below the barrier, the semiclassical tunneling probability at
energy {math}`E` is governed by the abbreviated action

$$
W(E) = \int_{x'}^{x''} \sqrt{2\,[V(x)-E]}\,\mathrm{d}s ,
$$

where the turning points {math}`x'` and {math}`x''` lie on the surface
{math}`V = E` on either side of the barrier. The optimal tunneling path
makes {math}`W` stationary. It is the fixed-energy analogue of the minimum
energy path, which minimizes the line integral of {math}`V` instead.

LI-NEB discretizes the path into {math}`N` images, as a nudged elastic band
does. Each interior image moves along the component of {math}`-\nabla W`
perpendicular to the band, while springs along the tangent keep the images
evenly spaced. The two endpoint images are restrained to the turning surface,
either by a gradient-normalized restraint (`endpoint_scale`) or by the fixed
force coefficient of Eqs. (19) and (21) of the paper (`endpoint_kappa`).
The integral between neighbouring images uses Gauss–Legendre quadrature with
`quadrature_pairs` points per segment.

The stationary path is traversed by a classical periodic orbit on the
inverted surface {math}`-V`, the instanton. Its imaginary-time period
is {math}`\tau(E) = -2\,\mathrm{d}W/\mathrm{d}E`, and it fixes the
temperature at which this orbit dominates the thermal rate,
{math}`T = \hbar/(k_B \tau)`. eOn reports the half period, the period and
the temperature for every run, so a single fixed-energy calculation gives one
point on the rate curve and a ladder of energies gives the curve.

For a rate (`beads > 0`), the orbit is propagated in imaginary time and
sampled at {math}`P` equally spaced times. The HQTST rate uses the action
of the full orbit and the fluctuation determinant of the discretized ring
polymer about it, with the path mode and, for a free molecule, rigid
translations and rotations projected out. The image count {math}`N` and
the bead count {math}`P` are independent: the band is optimized with a few
images, and the beads are placed along the converged path afterwards.
Ring-polymer instanton optimizers solve instead for a saddle point of
the {math}`P`-bead ring-polymer action at fixed temperature, so every
optimizer step evaluates all {math}`P` beads. The
[rginstanton theory and comparison page](https://rginstanton.rgoswami.me/theory)
derives the fixed-energy formulation, compares it with the fixed-temperature
ring-polymer instanton, and reports measured rates and gradient costs against
i-PI and DL-FIND for ammonia borane.

## Build and units

Run `eonclient --features` on the installed client. A build with
phase-resolved counts and rate orbit output reports

```text
  rginstanton fixed-energy LI-NEB: enabled
  LI-NEB phase-resolved counts: enabled
  LI-NEB rate orbit output: enabled
  LI-NEB measured turning point: enabled
  LI-NEB image Hessians and rate counts: enabled
```

The search uses the standalone rginstanton C library. To check the solver against an analytic action in reduced units, follow the [rginstanton Eckart barrier tutorial](https://rginstanton.rgoswami.me/guide#build-the-rust-example). Configure eOn with
`-Dwith_rginstanton=true`. The independent `with_rgsaddle` option
enables saddle-search methods. Meson checks that the selected C++ toolchain
can link both `rginstanton_abi_version` and `rginstanton_lineb_solve_counted_rate`.
A failed link is recorded in `meson-logs/meson-log.txt`; use headers and
a library built for the same compiler sysroot as the client.

Energies are in eV, lengths in Å and masses in amu. Defaults for
`hbar` and `boltzmann` match eOn's tunneling constants so the reported
temperature is in kelvin.

## Configuration

```{code-block} ini
[Main]
job = lineb

[Lineb]
initial_path = neb.con
energy = -0.55436031
beads = 8
```

```{eval-rst}
.. autopydantic_model:: eon.schema.LinebConfig
```

The force tolerances `opt_tol` and `perp_tol` and the displacement cap
`max_move` may be zero. A zero cap leaves the step uncapped. The spring,
endpoint scale, time step, `hbar` and `boltzmann` must be positive.
The turning width is a fraction strictly between zero and one.
The numeric controls and the target energy must be finite.
`beads` is zero or from 2 to 65536, and `quadrature_pairs` is from 1 to 4096.

Frozen atoms are dropped from the path degrees of freedom when
`molecular = false`. A per-axis freeze (only some of x, y, z fixed) is
refused. Keep atom order, masses, cell, fixed masks and frozen substrate
positions consistent across the seed. Under periodic boundaries the job joins
adjacent images by their minimum-image displacements. Use a nonperiodic system
with all atoms free for molecular alignment.

With `molecular = true` the job takes rotation and translation out of the band
by a mass-weighted fit of each image to the one before it. Two neighbouring
images must differ by less than half a turn. `adjacent_alignment = false` fits
every image to the first one instead. When the molecule turns far along the
path, that band converges to a path with too large an action, for any number of
images, and the rate is too low, or it finds no path. This was the default up to
eOn 3.9.0. Set the key to `false` only to repeat such a result. Keep
`molecular = false` for atoms on a fixed surface, where a rotation of the band
is not free.

The rate of a free molecule needs `molecular = true`. With `false` its
translations and rotations count as vibrations of almost no frequency, and
`log_rate_over_reactant` has no meaning. A linear molecule has two rotations,
also when its atoms are a little off the line. Up to eOn 3.10.0 a third rotation
could take the place of a bend, and its rate was too low, for H + H₂ by a factor of 2
with 8 beads and of up to 30 with 64.

Set `endpoint_kappa` to a positive value for the fixed turning-surface force
coefficient in Eqs. (19) and (21) of the paper. The coefficient multiplies
the energy error in eV to give a force in mass-weighted action units. Its
default of zero selects the gradient-normalized `endpoint_scale` restraint.

For the initialization and convergence test used in the paper’s Cu(110)
calculation, supply a path that crosses the target energy on both sides
of the saddle and set both
`linear_seed = true` and `endpoint_convergence = true`. The first option
joins the two energy crossings with a straight line. The second tests the
nudged force at each endpoint and the perpendicular action gradient at
each interior image. The two options can also be selected independently.

The paper also uses velocity-projected velocity Verlet for optimizing the
band. Set `projected_verlet = true` to request that optimizer. The default optimizer is FIRE 2.0.

To select the imaginary-time propagation described in section II.C, set
`interpolated_force_clock = true` in `[Lineb]`. This uses a cubic interpolation
of the signed tangential image forces to determine the half-period,
temperature and bead positions. The default obtains them by quadrature.
The `lineb.replica_clock` field in the CON frame metadata records the selection.
The `lineb.turning` object gives the zero-based launch image, the
mass-weighted path length and return arc coordinate (√amu Å), the largest
Cartesian component of the displacement from the opposite image (Å), and
the return energy relative to the target and to the opposite image (eV).
These measurements show how closely the propagated orbit reaches the
optimized turning point.

For the image-Hessian approximation in section II.D of the 2018 paper,
set `interpolated_hessian = true` in `[Lineb]`. The solver computes
Cartesian Hessians by central differences at the optimized path images
and interpolates them to the rate beads. The default computes the
curvature at the beads. The choice is independent of the orbit clock.
Set `image_hessian_step` to a positive displacement in Å to control
the finite differences at the images. Zero selects the solver default,
about 6e-6 times the length of the path.

```{warning}
Rates from forces with noise can be wrong with no sign of it. By default the solver
takes its Hessians with a step of about 6e-6 times the length of the path, which
is too short for such forces. With rginstanton 0.10.0 a noise of 1e-5 eV/Å in the
forces can already move {math}`\ln k` by several units, and the job prints no
warning when the orbit still has one negative mode.

For forces from an electronic-structure code, or from any other potential with
noise, set `interpolated_hessian = true` and `image_hessian_step = 0.005`. In a
test on one bent molecule with noise of 1e-5 to 1e-3 eV/Å, this kept 120 of 120
rates within 0.5 of the exact {math}`\ln k`. With the default step and 1e-5 eV/Å
the rates were off by up to 4. Other molecules can need another step, so compare
two steps.
```

The job records the chosen method in `lineb.hessian`. With the counted
rate interface, `lineb.rate_calls.curvature` and `lineb.rate_calls.bead`
separate curvature evaluations from bead energy/gradient evaluations.
These are subdivisions of `surface_calls.rate`. Include that rate total
once when comparing the cost of a reactive flux.

The remaining keys (`spring`, `endpoint_scale`, `time_step`, `max_move`,
`turning_width`, `quadrature_pairs`, `max_steps`) match rginstanton's
`LinebConfig` defaults unless you change them.

During optimization, rginstanton smooths the square-root momentum near each
turning point. The smoothing width in eV is `turning_width` times the height
of the highest starting image above the target energy. The default fraction
is 0.001. To check sensitivity, repeat the run from the same seed at the same
energy with a smaller positive fraction and compare the optimized band and
temperature. For a rate run, also compare the rate and the bead force
residual. The `endpoint_convergence` switch controls the stopping criterion
independently of this smoothing.

An installation that reports `LI-NEB GP-assisted search` in
`eonclient --features` accepts `search_model = gpridge` in the existing
`[Lineb]` section. This requires rginstanton built with Cargo features
`capi,gpridge` and the rgconf C library. rgconf resolves the shared
search parameters for both the standalone solver and eOn. For example,
`[band] max_inner_iter = 6` caps the number of proposed path iterations.
`[surrogateGp] maxIterations` controls hyperparameter fitting. Keep the
potential selection and its inputs unchanged for a direct comparison.
The CON header records search training and audit evaluations alongside
fit and prediction counts in `lineb.search_counts`. Training and audit
calls also contribute to the solver phase totals.

### Runs that the solver refuses

The error text names the cause. These need a change of the input:

| Cause | What to do |
|---|---|
| `molecular = true`, but the energy changes when the whole molecule moves or turns | Set `molecular = false`. The surface or an outer field holds the molecule. |
| The work of the forces along the path differs from the change of the energy by more than 20 % | Check the units and the sign of the forces. |
| `image_hessian_step` is below 1e-11 of the largest coordinate | Take a longer step. |
| `opt_tol` is far below the noise of the forces | Take a larger tolerance, or converge the electronic structure further. |
| The noise of the energy is larger than its rise beside a turning point | Converge the electronic structure further, or take fewer images. |
| It is open whether a molecule is linear | Take a longer `image_hessian_step` for forces with noise, or put the atoms of a linear molecule on one line. |

## Outputs

| File | Contents |
|---|---|
| `lineb.con` | Optimized band, per-image energy and job-wide force-call counts in the second-line JSON of each frame |
| `lineb-orbit.con` | Equal-time rate replicas, mobile-atom potential gradients, and finite-bead stationarity for a rate run with an orbit-capable backend |
| `results.dat` | Action, both half periods and temperatures, optional `log_rate_over_reactant`, call counts |

Read the counters from any frame with readcon. Every frame of the optimized
band repeats the same job totals and has its own `neb_bead` and image energy.

```python
import readcon

frame = readcon.read_con("lineb.con")[0]
ledger = frame.metadata["evaluation_counts"]
counts = ledger["surface_calls"]
backend = ledger["potential_calls"]
print(counts)
```

The six disjoint counts sum to `total`.
Each surface call requests an energy and gradient for one atomic configuration.
A batch contributes one request per configuration.

| Key | Evaluations counted |
|---|---|
| `seed` | Inspecting the supplied band and locating the initial energy crossings |
| `optimization` | Relaxing the band, including trial steps |
| `path_preparation` | Preparing the converged path and refining its turning points |
| `quadrature` | Integrating the action and building the imaginary-time table |
| `dynamics` | Integrating the independent constrained trajectory |
| `rate` | Evaluating the rate prefactor, zero for a path-only job |

The sibling `potential_calls` object records changes to eOn's potential counter
during `setup`, `solve` and `output`, plus their `total`. Caching can make
these counts differ from the solver's requests. An MEP computed by a separate
job has its own cost.

To measure work inside rgpot, set `result_cache` in `[Lineb]` to a
RocksDB directory and use an rgpot potential with cache support
(`-Drgpot:with_cache=true` for the bundled dependency). A new directory
starts cold. Reusing the directory lets rgpot serve matching geometries.
The readcon metadata field `evaluation_counts.rgpot_results` gives
`computed` and `served` for the job and for each of `setup`, `solve`,
and `output` under `phases`. Without an attached cache this field is null.
For cost comparisons, record whether the database was cold or reused.
A continuation can start from a converged band with an empty cache, so
record the source of the starting band separately.

For an electronic-structure backend, count executable launches and completed
calculations from the backend logs. For example, an ORCA energy-gradient run
can report both the number of launches and the number that reached SCF
convergence. A numerical Hessian can require several displaced electronic
gradients. Count those gradients in the electronic total and report the
number of Hessians separately. A rate computed from stored Hessians and
gradients can reuse both without launching the electronic backend.

When reporting a cost per temperature, quote the search and rate phases,
the cache results, and the electronic total with its unit. Keep independent
validation and any reactant or starting-path preparation identifiable.
Adding the solver requests to the electronic total counts the same work
at two interfaces.

For a rate calculation, `log_rate_over_reactant` gives the native log flux.
A coordinate-mass calculation without rigid-body projection uses the reactant
partition function at the same temperature and energy zero to obtain the rate.
For a free molecule, the fluctuation determinant projects out translations,
rotations and the path mode. A path-only readcon record stores a null rate.
A solver failure appears in the job log with the rginstanton status. When the
solver exhausts `max_steps`, the diagnostic reports both final force norms and
their tolerances.

The readcon field `lineb.spectrum` reports the number of retained ring
modes and the number with negative eigenvalues for a rate calculation. A path-only job records a null spectrum. A first-order instanton has one negative
mode. With any other number the job prints a warning, and `log_rate_over_reactant`
is not a tunneling rate. There are three common causes:

- The forces have noise. Set `interpolated_hessian = true` and
  `image_hessian_step = 0.005`. Weaker noise can change the rate and leave one
  negative mode, and then there is no warning.
- A free molecule runs with `molecular = false`. Set it to `true`.
- The half period grows with the energy at this `energy`, as it can near the top
  of a barrier. Compare `half_period` at a lower energy, and take an energy where
  it falls as the energy rises.

Check the force residual around the ring as well as the mode count
and rate when increasing the number of replicas.

For a rate job, `lineb-orbit.con` holds one frame per replica of the full
ring in continuous Cartesian coordinates, including the fixed atoms. The
fields `temperature_K` and `tau_over_beta` give the temperature and the
bead's imaginary time as a fraction of the full period. The second-line JSON
records the energy gradients of the mobile atoms at those coordinates, in
the order of their CON atom IDs, together with the stationarity summary
`lineb.stationarity`.

For replica $j$ and mobile coordinate $a$, the discrete residual is
$R_{ja}=\partial_a V(x_j)+m_a(P/\tau)^2(2x_{ja}-x_{j-1,a}-x_{j+1,a})$.
Indices wrap around the ring, $P$ is the number of beads, and $\tau$ is
twice the reported half period. `max_abs_eV_per_angstrom` and
`rms_eV_per_angstrom` summarize all mobile Cartesian components.
`max_bead` and `max_axis` are zero-based. `max_atom_id` identifies
the CON atom. Compare these values as the path images and bead count
increase. A continuum residual requires differentiating the path in
continuous imaginary time.

The fixed-energy optimizer tests forces on the band images. The residual
above tests the reconstructed equal-time ring used for the rate. A band
can satisfy both optimizer tolerances while its ring exceeds the desired
Cartesian force tolerance. For a convergence study, hold the target energy
and potential fixed, refine the image count and bead count separately, and
record the resulting temperature, residual and normalized rate for each run.

The {doc}`tutorial <../tutorials/lineb>` normalizes a molecular rate with
`rgpycrumbs` and checks both residuals from the saved gradients.
