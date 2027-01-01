---
myst:
  html_meta:
    "description": "Guide to the Nudged Elastic Band (NEB) method in eOn for finding saddle points and minimum energy paths between known reactants and products."
    "keywords": "eOn NEB, Nudged Elastic Band, minimum energy path, saddle point, climbing image"
---

# Nudged elastic band

The nudged elastic band (NEB) is a method for finding saddle points and minimum
energy paths between known reactants and products. The method works by
optimizing a number of intermediate images along the reaction path. Each image
finds the lowest energy possible while maintaining equal spacing to neighboring
images. This constrained optimization is done by adding spring forces along the
band between images and by projecting out the component of the force due to the
potential perpendicular to the band.

Details may be found in {cite:t}`neb-jonssonNudgedElasticBand1998`,
{cite:t}`neb-sheppardPathsWhichNudged2011`, and
{cite:t}`neb-asgeirssonExploringPotentialEnergy2018`.

To run a nudged elastic band calculation, set **job** to
*nudged_elastic_band* in the **[Main]** section. Details of the optimizer can be
set as per the <project:optimizer.md> document.

Please cite the eOn Zenodo record {cite:p}`neb-goswamiTheochemUIEOn2026` and
{cite:t}`neb-goswamiEnhancedClimbingImage2026`.

```{tip}
**Python API.** Prefer {doc}`pyeonclient` for in-process NEB: build a
`list[Matter]` from ASE images, then `NudgedElasticBand(path, params, pot).compute()`,
matching the shape of ASE's `NEB` + `LBFGS` without a workdir.

For a full walkthrough (ASE NEB vs eOn energy-weighted springs + OCI dimer), see
the [atomistic-cookbook PET-MAD example](https://atomistic-cookbook.org/examples/eon-pet-neb/eon-pet-neb.html).

For a **built-in** Morse Pt NEB with current `rgpycrumbs eon plt-neb` 1D/2D
figures (full history, 1:1 reaction-valley panel, structure strip), see
{doc}`/tutorials/systems/morse_pt_neb`.
```

## Variants

- Classic nudged elastic band of {cite:t}`neb-millsQuantumThermalEffects1994` and {cite:t}`neb-schenterReversibleWorkBased1994`.
- Improved tangent method of {cite:t}`neb-henkelmanImprovedTangentEstimate2000`.
- Climbing image NEB of {cite:t}`neb-henkelmanClimbingImageNudged2000`.
- Doubly nudged method of {cite:t}`neb-trygubenkoDoublyNudgedElastic2004`.
- Solid-state band of {cite:t}`neb-sheppardGeneralizedSolidstateNudged2012`,
  enabled with `solid_state = true`. Interior images relax the cell with
  the atoms. The cell stays lower triangular. A cell already in that form
  keeps the sign of each edge. The tangent uses one Jacobian for atomic
  displacements and cell strain
  ([doi:10.1063/1.3684549](https://doi.org/10.1063/1.3684549)).
- Band whose tangents and springs live in SOAP space, enabled with
  `[SOAP NEB] soap_neb_mode = descriptor_riemannian`.

```{versionadded} 2.0
- The energy weighted varying springs method of {cite:t}`neb-asgeirssonNudgedElasticBand2021`.
```

A conjugate-gradient band takes its first step length from one
finite-difference probe. Later lengths use the previous displacement,
so an iteration after that probe is one evaluation of the images.
Minimizers and a dimer translation keep a probe on every step.
If the band force more than doubles, the next conjugate-gradient step
is shorter, down to a fifth of `max_move`. Twelve iterations without
a lower force drop the search direction and shorten the step again.
A later drop in the force lengthens the step back toward `max_move`.
LBFGS is left on the configured length.

## Dimer seeds from every band peak

After the band is written, eOn walks every spline maximum. Each interior
maximum more than `mmf_peak_tolerance` above
the reactant is written as `peakNN_pos.con` plus `peakNN_mode.dat` (the
interpolated tangent). That is the native gen-dimer seed: run a
`saddle_search` from each pair. `setup_mmf_peaks` defaults to true; set it
false to skip the files.

```ini
[Nudged Elastic Band]
setup_mmf_peaks = true
mmf_peak_tolerance = 0.05
```

Isomer endpoints with scrambled atom order can be aligned before
interpolation with `match_endpoints = true` (default off). The `ira`
method rigid-rotates and permutes the reactant onto the product via
IRACompare. Hungarian assignment is not in-tree; `match_method =
hungarian` currently uses IRA.
`match_endpoints` and `match_method` are client keys.
Neither key is in `eon/config.yaml`, and the server exits on the unknown option.

```{note}
`eOn`, like many other codes after {cite:t}`neb-sheppardOptimizationMethodsFinding2008` uses one optimizer instance for moving the whole band of images.
```

```{versionadded} 2.8
Via the surrogate potential interface, a native C++ implementation of the Gaussian Process accelerated NEB first described in {cite:t}`neb-koistinenNudgedElasticBand2017` and {cite:t}`neb-koistinenNudgedElasticBand2019`.
```

```{versionadded} 2.12
- Onsager-Machlup action-based NEB for minimum action paths.
- OCINEB (Off-Path Climbing Image NEB) {cite:t}`neb-goswamiEnhancedClimbingImage2026`: hybrid CI-NEB + Min-Mode Following with hessian eigenmode alignment for automated saddle point refinement.
- Parallel image force evaluation (`[Main] parallel` on the client). In 2.12 it required TBB and `-Dwith_parallel_neb=true`; see the note under Parallel evaluation.
- IDPP (Image Dependent Pair Potential) path initialization.
- Modular strategy pattern for tangent, projection, and spring force components.
```

### Spring law

The default parallel spring force on image $i$ is Hooke's law,

$$
F_i^{s\parallel} = k\left(|R_{i+1} - R_i| - |R_i - R_{i-1}|\right)\hat\tau_i ,
$$

as {cite:t}`neb-henkelmanImprovedTangentEstimate2000` write it with the
improved tangent and {cite:t}`neb-henkelmanClimbingImageNudged2000` use it
for the climbing image. {cite:t}`neb-jonssonNudgedElasticBand1998` project
the spring difference $(R_{i+1} - R_i) - (R_i - R_{i-1})$ onto the tangent,
which is linear in the distances as well.
It vanishes when the two neighbour distances are equal, and its stiffness
there is `k` whatever the image spacing.

`geometric_spring = true` selects

$$
F_i^{s\parallel} = k\left(|R_{i+1} - R_i|^2 - |R_i - R_{i-1}|^2\right)\hat\tau_i ,
$$

the form of the SVN client (tag `svn-Jul_01_2024`, where both distances are
`squaredNorm()`), and the default until 6a89efd32 moved to Hooke's law (gh-210).
It is Hooke's law times $|R_{i+1} - R_i| + |R_i - R_{i-1}|$, so it has the
same fixed point, equal neighbour distances, with a stiffness of
$2k|R_{i+1} - R_i|$ there: it softens as the band gets denser.
`client/validation/neb_spring_fixed_point.py` derives both fixed points,
shows that on a curved path equal chords are equal arc lengths, and shows
the effect described below.

With every atom free the client removes the net translation from each
projected force. When the tangent itself carries a translation, as it does
when the endpoints differ by the motion of one atom, a band converges with
its perpendicular force and spring cancelling up to a common translation,
so the converged spacing is unequal and depends on the spring law. On the
LJ13 pair with atom 0 displaced 0.5 A (the SVN parity case, 3 images),
Hooke's law converges with chords from 0.093 to 0.289 A and image energies
0.000049, 0.259018 and 2.851935 eV in 236 force calls; the squared law with
SVN's first-step finite-difference L-BFGS scaling converges to SVN's band,
0.000135, 0.056816 and 1.800656 eV, in 209.

For a climbing-image band the spacing carries no answer: the climbing
image does, the barrier and the saddle geometry, and both laws give the
same climbing image. Unequal spacing at convergence is acceptable there;
spacing matters for a plain NEB.

On a well-posed path the two laws agree. For the LJ13 reactant and product
in `client/unit_tests/data/systems/neb_lj13`, with the climbing image on
and 3, 7, 15 and 31 images, the climbing image lies within 5e-6 eV and
7e-4 A (RMSD) of the eonclient dimer saddle (-38.963676 eV) under both
laws, and the largest distance of an image from the steepest-descent path
off that saddle falls from 0.032 to 0.010 A. Hooke's law keeps the
spacing closer to even: the longest over the shortest chord is 1.12,
1.18, 1.30 and 1.48, against 1.12, 1.25, 2.53 and 1.77 for the squared law.

### Onsager-Machlup NEB

The Onsager-Machlup variant replaces the standard spring force with an
action-based spring that adapts per-image based on the local force magnitude.
Enable with `onsager_machlup = true` in the NEB section. eOn's projection
assembles this spring in every build; an rgsaddle session does not take it.

### OCINEB (hybrid dimer refinement)

OCINEB {cite:t}`neb-goswamiEnhancedClimbingImage2026` activates a Min-Mode
Following (dimer) search on the climbing image after it stabilizes, using
hessian eigenmode alignment to refine the saddle point to higher accuracy
without additional NEB iterations. Enable with `ci_mmf = true`.

The Frontiers article
([doi:10.3389/fchem.2026.1807063](https://doi.org/10.3389/fchem.2026.1807063))
restores the climbing image only on positive curvature (Algorithm 1:
curvature $> 0$). On alignment failure it keeps the most-negative-curvature
point and raises the trigger with the linear penalty, even when the force
on the image the dimer moved has fallen. That is
`ci_mmf_restore_unhelpful = false`, the default.

`ci_mmf_restore_unhelpful = true` also restores after an alignment reject
or a force increase **on the image the dimer moved**. After a downhill
walk `maxEnergyImage` can hop; the band CI force is then a neighbor and
is not the restore score. That is an opt-in deviation from the published
protocol. Do not turn it on by default.

`climbing_image_converged_only` (default true) compares the climbing image
to `converged_force`. That is not a band-wide certificate: a SIDPP path
that lands two images on the same point can put the climber on a
stationary artifact while the rest of the band is still at 2 eV/Å.
`climbing_image_band_slack` (default 10) refuses that report. The job is
not converged while any image exceeds slack times the tolerance. SIDPP
itself throws if adjacent images collapse below \(10^{-6}\) Å.
That key is not in `eon/config.yaml`.
The client reads it.
A file the server loads that sets the key exits on the unknown option.

```{code-block} ini
[Nudged Elastic Band]
climbing_image_method = true
climbing_image_converged_only = true
```

Which image climbs depends on what steps the band; the table in
<project:optimizer.md> says which that is.

eOn's own projection sets the climb flag only when climbing is active and the
highest interior image is strictly above the higher endpoint.
A fixed-cell band compares potential energy.
A solid-state band compares enthalpy.
A monotonic band keeps the spring on every interior image.
While climbing is on, that image stays put while its energy is above both neighbours, and it moves to the highest interior image when the local-maximum test fails.

An rgsaddle session climbs with the highest interior image and picks it again
at every evaluation. On a fixed-cell band that image climbs below a higher
endpoint as well; a saddle lies between it and an endpoint that is a
minimum. The session keeps the spring on it when an endpoint at or above it is
not a minimum: when the force on that endpoint, along the vector to its
neighbour image, is larger than `converged_force`. A solid-state session wants
the enthalpy above both endpoints, as eOn's projection does. rgsaddle older
than 0.6.0 lacks that rule, so with such a library eOn's own optimizer steps a
solid-state band that has a climbing image.

With `climbing_image_method` on, either force test activates climbing.
One test requires the band force to be under the initial force times `ci_after_rel`.
The other requires it to be under `ci_after`.
Both forces are in the units of `[Optimizer] convergence_metric`. For `norm`
an rgsaddle session compares the root mean square of the image norms, where
eOn's projection compares the largest one. A session of rgsaddle older than
0.3.0 compares the largest force component under every metric.
`ci_after` is a server option.
`ci_after_rel` is not in `eon/config.yaml`, so the server rejects a file that sets it.

(neb-prfo-refine)=
### Refining the climbing image

This section covers the refinement of a climbing image.
A converged band can hand that image to a partitioned rational function optimization (P-RFO) refinement.
The keys are the `[Saddle Search]` keys `prfo_refine`, `prfo_refine_force` and `prfo_refine_max_iterations`, and the refinement needs a client built with `-Dwith_rgsaddle=true`.
The saddle search page describes the method, its rules and its measured cost.
Two bands were measured with rgsaddle 0.3.2 and its proposed P-RFO eigensolve series.
On both, converging the band itself to the refinement target was far cheaper than refining its climbing image.
It took 3.2 s against 1207 s for 175 free atoms, and 0.90 s against more than 3600 s for 401.

```{code-block} ini
[Nudged Elastic Band]
climbing_image_method = true

[Saddle Search]
prfo_refine = true
prfo_refine_force = 1e-5
```

The refinement starts from a copy of the climbing image, with the band tangent as its mode.
One more force call measures the curvature along the tangent.
If the band has no climbing image, or that curvature is not negative, the job warns and skips the refinement.
The band, `neb.con` and `sp.con` stay as the band left them.
The refined saddle goes to `sp_refined.con`, and `results.dat` gains these keys.

| Key | Meaning |
| --- | --- |
| `force_calls_prfo_refine` | Force calls of the curvature probe and the refinement, also counted in `total_force_calls` |
| `prfo_refine_converged` | 1 when the max-atom force reached `prfo_refine_force` |
| `prfo_refine_max_force` | Max-atom force of `sp_refined.con`, in eV/Å |
| `prfo_refine_energy` | Energy of `sp_refined.con` above the reactant, in eV |

### Zoom-NEB

Zoom-NEB packs the images onto a window around the climbing image once
that image index has stayed fixed for `zoom_ci_stability` iterations and
the band force is below `zoom_after`. A `zoom_after` of 0 uses ten times
`converged_force`. The window endpoints become the fixed ends of the
band, and the images are placed at equal arc length inside it.

`zoom_mode = auto` keeps the contiguous images whose energy is above
`zoom_alpha` of the barrier, measured from the lower endpoint. If that
test leaves only the climbing image, the window falls back to
`zoom_offset` images on each side. `zoom_mode = manual` uses the offset
directly. `zoom_interpolation` is `cubic` (default) or `linear`.

Zoom does not turn off climbing-image NEB or OCINEB. The dimer step is
skipped on the redistribution iteration so it runs on the packed band.
`zoom_max_iterations` limits the steps after the pack; 0 keeps
`max_iterations`.

```ini
[Nudged Elastic Band]
zoom_neb = true
zoom_mode = auto
zoom_alpha = 0.5
zoom_offset = 1
zoom_after = 0.0
zoom_interpolation = cubic
zoom_ci_stability = 5
ci_mmf = true
```

### Solid-state band

`solid_state = true` gives each interior image its own cell. The reactant
and product cells stay fixed. A cell that is already lower triangular is
left as written, including the sign of each edge. Any other cell is put
into that form by a proper rotation before the band moves: the first
lattice vector lies on x and the second lies in the xy plane. That removes
the three rotations of the cell. The initial path for `initializer = linear`
is a fractional interpolation of those oriented endpoints.
`initializer = file` keeps the supplied frames after the same orientation.

The spring and the perpendicular force are evaluated in the joint metric of
{cite:t}`neb-sheppardGeneralizedSolidstateNudged2012`. `solid_state_weight`
multiplies the cell block of the Jacobian. The default, 1, gives a cell
strain the same weight as an atomic displacement.
`solid_state_pressure` is a hydrostatic pressure in eV/Angstrom^3 added to
that metric. Positive pressure favors a smaller cell. Zero leaves the
potential-energy surface.

`temperature` is in kelvin. Above zero, each image carries
`quantum_free_energy`, the potential energy plus
`kT ln(2 sinh(beta hbar omega / 2))` summed over its vibrations, and
`zpe_corrected_barrier`, the highest of those free energies minus the
reactant. The end images are minima and keep every vibration, the one
along the band included; between them the tangent is the reaction
coordinate and leaves the sum, so the barrier compares the generalized
transition state's modes with all of the reactant's. With no atom fixed,
the three translations, and each rotation the reactant's Hessian leaves
null (a free cluster, in a periodic cell or not), are rigid motions and
are projected out of every image's Hessian, not summed as near-zero
frequencies. Zero temperature is the limit `V + ZPE` and does not turn the
profile on.

The cell force is the stress tensor. A potential that implements the Cauchy
stress, with the sign `sigma = (1/V) dE/dε` for the right strain
`h <- h (I+ε)` at fixed fractional coordinates, is used directly: the band
reads the stress the potential returned with each image's force call, so an
iteration costs one call per moved image. A potential that does not report
the Cauchy stress is refused. The band does not estimate that tensor.

The cell may be narrower than twice the cutoff of `lj` and `morse_pt`. Those
potentials sum every image within the cutoff, so a two-atom cell gives the same
energy per atom along the band as a large cell, as long as the larger cell keeps
to the same path. See the reference case below for one that does not.

#### A reference case, and why its cell has two atoms

`client/unit_tests/SolidStateBainTest.cpp` runs the band on a transformation
whose saddle is known without a band. The case is the Bain path from bcc to
fcc of LJ (u0 1 eV, psi 1 Å), switched to zero over [2.0, 2.2]
Å. Both atoms of the body-centred tetragonal cell diag(a, a, c) sit on
inversion centres, so the atomic force vanishes at any cell. A relaxed scan of
the energy over c/a (`validation/bain_lj_reference.py` in rgsaddle, spacing
2.5e-4) puts the saddle at c/a 1.09331985, 0.0590356373 eV/atom above bcc.
The band reaches c/a 1.09331984 and the same barrier to ten digits, in 187
iterations and 1311 force calls.

That saddle is unstable to the k = (1/2, 0, 1/2) phonon, which shuffles
alternate planes (eigenvalue -51.5 eV/Angstrom^2). The two-atom cell has no
wave vector but k = 0, so its saddle is the scan's. A supercell does carry
the shuffle. A 5 x 5 x 4 supercell (200 atoms, `pair_cutoff = 2.2`,
`pair_switch_width = 0.2`) has k = (2/5, 0, 1/2) with eigenvalue -38.4. Its
band first settles on the tetragonal saddle. Rounding then seeds the shuffle,
the cells shear, and the band moves to a lower path near 0.026 eV/atom. That
path is a correct NEB answer for the supercell, but the scan does not
describe it. A solid-state test should use a cell whose only soft mode is the
strain it studies.

A ring on this band is one centroid and one cell. The force and the stress
the band follows are the averages of that image's beads. The band spring
stays on the centroids, and the ring springs stay inside the image. The
Jacobian remains the fixed factor from the two endpoint volumes. The dimer
on the physical potential finds the classical saddle. A dimer on the
ring-polymer potential is the instanton, so it is not a step of this band.
The transmission coefficient is not a band iteration.

With `-Dwith_rgsaddle=true`, `opt_method` lbfgs, fire and xtsci step the
band on rgsaddle's solid-state band (rgsaddle ABI minor 17 or newer). The
image cells move with the atoms, rgsaddle reads each image's Cauchy stress
from the same force call, and eOn rebuilds its own joint projection for
the convergence test after every step. An older rgsaddle refuses a
solid-state band instead of stepping it with the cells fixed. With a climbing
image the session needs rgsaddle 0.6.0; with an older one eOn's own optimizer
steps the band.

`ci_mmf`, `zoom_neb`, `onsager_machlup`, `neb_doubly_nudged`, and
`neb_elastic_band` are refused. The climbing image itself is the joint-space
reflection of the force. Peak files have the cell between those of the two
neighbouring images, and still carry the atomic block of the tangent.

`neb.dat`, the extrema in `results.dat` and the frame metadata use the same
metric: the reaction coordinate and the parallel force count the cell as well
as the atoms. With `solid_state_pressure` their energies are enthalpies,
measured from the reactant. The tunnelling estimates of a band are left out,
because a change of the cell has no mass here.

```ini
[Nudged Elastic Band]
solid_state = true
solid_state_weight = 1.0
solid_state_pressure = 0.0
```

### Band in SOAP space

A Cartesian band measures the distance between two images by the
difference of their coordinates.
`[SOAP NEB] soap_neb_mode = descriptor_riemannian` measures it by the
difference of their SOAP vectors
({cite:t}`neb-bartokRepresentingChemicalEnvironments2013`), taken for all
atoms one after another. That distance weighs how the surroundings of each
atom change, and turning an image as a whole adds nothing to it. The images
still move in Cartesian coordinates. The saddle point belongs to the
potential and does not depend on this choice. The spacing of the images
does, and so does the route the band takes to its final path.

```{code-block} ini
[Nudged Elastic Band]
images = 10
climbing_image_method = true
opt_method = lbfgs

[SOAP NEB]
soap_neb_mode = descriptor_riemannian
cutoff_radius = 6.0
```

The band runs in an rgsaddle session, so it needs a client built with
`-Dwith_rgsaddle=true` against rgsaddle 2.0.0 or newer, compiled with its
cargo feature `descriptor-core`. `eonclient --features` then lists
`rgsaddle descriptor-space (SOAP) band`. Every other build refuses the key.

With $p_i$ the SOAP vector of image $i$, $J_i$ its derivative by the
coordinates and $G_i = J_i^T J_i + \lambda_i I$, the tangent is

$$
\hat t_i \propto G_i^{-1} J_i^T\, \tau_i ,
$$

where $\tau_i$ is the improved tangent of
{cite:t}`neb-henkelmanImprovedTangentEstimate2000` between $p_{i-1}$, $p_i$
and $p_{i+1}$. An image that does not climb feels

$$
F_i = F_i^\perp +
\frac{|J_i \hat t_i|}{|J_i \hat t_i|^2 + \lambda_i}
\left(k_{i+1} |p_{i+1} - p_i| - k_i |p_i - p_{i-1}|\right)\hat t_i ,
$$

with $F_i^\perp$ the part of the potential force perpendicular to
$\hat t_i$ and $k_i$ the spring constant between images $i-1$ and $i$. The
climbing image has the parallel part of the potential force reversed and no
spring. `spring`, `ew_ksp_min` and `ew_ksp_max` therefore act on SOAP
distances. `tikhonov_lambda` gives $\lambda_i$ as a fraction of the mean
eigenvalue of $J_i^T J_i$; 0 takes the shrinkage estimate of
{cite:t}`neb-chenShrinkageAlgorithmsMMSE2010`. Where the SOAP path turns
back on itself, or $\lambda_i$ outweighs $J_i$ along the tangent, rgsaddle
blends $\hat t_i$ with the improved tangent of the coordinates.

**Cutoff.** The springs do not see a pair that is further apart than
`cutoff_radius`. Take a cutoff longer than every pair distance that changes
along the path. In the cycloaddition below the fragments of the reactant are
up to 4.6 Å apart. With the default of 4.0 Å its first image drifted away
until the band stopped at the iteration limit, and with 5.0 and 6.0 Å it
converged.

**Convergence.** The session reports its largest force component. eOn
multiplies it by the largest value that `[Optimizer] convergence_metric` can
then have: $\sqrt{3N}$ for `norm` with $N$ free atoms, $\sqrt 3$ for
`max_atom`, and 1 for `max_component`. The band has converged when that bound
is below `converged_force`. `ci_after` and `ci_after_rel` are compared with
the same bound. The bound is never below the metric itself, so a band stops
later here than a Cartesian one with the same `converged_force`.

**Other keys.** Every image has to converge:
`climbing_image_converged_only` does not apply. Energy-weighted springs act
from the first step, without `ew_trigger`. `[SOAP NEB] max_move` caps the
step in place of `[Optimizer] max_move`. `opt_method` is `lbfgs`, `fire` or
`xtsci`. The job refuses `elastic_band`, `doubly_nudged`, `onsager_machlup`,
`geometric_spring`, `old_tangent`, `band_precon`, `band_stepper`, `ci_mmf`,
`zoom_neb` and `solid_state`, and an atom that is fixed along one or two Cartesian coordinates.

GFN2-xTB gives the same saddle on both bands:

| Reaction | Band | Iterations | Force calls | Barrier (eV) |
| --- | --- | --- | --- | --- |
| HCN to HNC, 8 images | Cartesian | 87 | 696 | 3.17537 |
| | SOAP, 4.0 Å | 30 | 240 | 3.17537 |
| | SOAP, 6.0 Å | 31 | 248 | 3.17537 |
| Claisen rearrangement of allyl vinyl ether, 8 images | Cartesian | 349 | 2792 | 0.85779 |
| | SOAP, 6.0 Å | 203 | 1624 | 0.85779 |
| Cycloaddition of N₂O to ethylene, 10 images | Cartesian | 121 | 1212 | 0.45610 |
| | SOAP, 5.0 Å | 325 | 3252 | 0.45612 |
| | SOAP, 6.0 Å | 256 | 2562 | 0.45612 |

Both bands had energy-weighted springs from 0.972 to 9.72, L-BFGS,
`converged_force = 0.0514221` in the `norm` metric for every image,
`ci_after = 0.5` and `ci_after_rel = 0.8`. `max_move` was 0.1 Å for the
Cartesian band and 0.05 Å for the SOAP band. Every climbing image has one
direction of negative curvature. `client/unit_tests/CINEBXTBTest.cpp`
compares the two bands on the first and the last reaction.

### Parallel evaluation

```{versionchanged} 3.5.0
The image pool is plain `std::thread`, so GCC and Clang builds need no TBB.
`-Dwith_parallel_neb` is deprecated and has no effect.
```

`[Main] parallel` is a client key and defaults to true.
`eon/config.yaml` has no `parallel` key in `[Main]`.
Setting that key makes the server exit before the client runs.
With `parallel = true`, a band that reaches the projection step projects
each image's tangent, spring, and projected force on one pool. Dirty-image
force calls use that pool too. The pool starts once and stays for the
process. On Linux the pool sizes itself to the affinity mask, so a Slurm
or taskset limit sets the thread count. Other systems take the size from
`std::thread::hardware_concurrency()`. The caller is one of those workers,
so a 20-image band on 8 allowed cores keeps 8 threads busy. The pool
reports an error in one image after the other images finish. The pool
needs no extra library.
nvc++ builds with `-Dstdpar=cpu` / `-Dstdpar=gpu` use
`std::execution::par` for those force calls instead; see {doc}`stdpar`. Python-based potentials fall back to serial
evaluation unless they report thread-safe shared instances or per-image
copies. Morse and other host potentials stay on the CPU.

## Configuration

The NEB section can be specified in `config.ini`:

```{code-block} ini
[Nudged Elastic Band]
images = 7
converged_force = 0.01
climbing_image_method = true
```

In a client built with `-Dwith_rgsaddle=true`, `opt_method = lbfgs`,
`fire` or `xtsci` steps a band with a uniform spring and the improved
tangent in an rgsaddle session; `cg`, `sd` and `qm` keep eOn's band
optimizer. The table in <project:optimizer.md> lists which input runs
where.
`[Optimizer] opt_backend = rgmin` does not move the band step; it moves
the endpoint relaxations.

Or programmatically via [rgpycrumbs](https://rgpycrumbs.rgoswami.me):

```python
from rgpycrumbs.eon.helpers import write_eon_config

config = {
    "Main": {"job": "nudged_elastic_band"},
    "Nudged Elastic Band": {
        "images": 7,
        "converged_force": 0.01,
        "climbing_image_method": True,
    },
}
write_eon_config(config, Path("config.ini"))
```

See {doc}`/tutorials/dict_config` for the full programmatic workflow.

```{code-block} ini
[Nudged Elastic Band]
```




```{eval-rst}
.. autopydantic_model:: eon.schema.NudgedElasticBandConfig
```

```{code-block} ini
[SOAP NEB]
```

```{eval-rst}
.. autopydantic_model:: eon.schema.SoapNebConfig
```

## Outputs

NEB writes the usual `results.dat`, `neb.dat`, and the final band `neb.con`.

With `write_movies = true` in `[Debug]`, eOn also writes per-iteration
`neb_path_*.con` movie files and `neb_maximage.con`. These `.con` outputs now
embed structured frame metadata via `readcon-core`, including fields such as
`energy`, `frame_index`, `neb_bead`, optional `neb_band`,
`reaction_coordinate`, `relative_energy`, and `parallel_force`.

The existing `neb.dat` and `neb_*.dat` outputs are still written and remain the
primary compatibility path for current plotting tools.

## Refinement

```{versionadded} 2.0
```

Far from the minimum energy path, second order optimizers like those using the
LBFGS may not be optimal. In these situations, to traverse uninteresting
sections of the potential energy surface rapidly, it is best to use an
accelerating optimizer like QuickMin to begin with and transition to LBFGS
later. The `[Refine]` section does that switch.

```{eval-rst}
.. autopydantic_model:: eon.schema.RefineConfig
   :no-index:
```

## References

```{bibliography}
---
style: alpha
filter: docname in docnames
labelprefix: NEB_
keyprefix: neb-
---
```
