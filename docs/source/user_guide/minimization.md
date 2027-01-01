---
myst:
  html_meta:
    "description": "Instructions for running a local energy minimization calculation in eOn to find the nearest stable structure."
    "keywords": "eOn minimization, geometry optimization, energy minimization, optimizer"
---

# Minimization

Local minimization relaxes a structure to the nearest potential energy minimum
using one of several optimization algorithms.

To run a minimization, set **job** to *minimization* in the **[Main]** section:

```{code-block} ini
[Main]
job = minimization

[Optimizer]
opt_method = lbfgs
converged_force = 0.01
max_iterations = 1000
```

Or programmatically via [rgpycrumbs](https://rgpycrumbs.rgoswami.me):

```python
from rgpycrumbs.eon.helpers import write_eon_config

config = {
    "Main": {"job": "minimization"},
    "Optimizer": {"opt_method": "lbfgs", "converged_force": 0.01},
}
write_eon_config(config, Path("config.ini"))
```

The optimizer settings control convergence. See <project:optimizer.md> for the
full list of available optimizers and their parameters.

```{tip}
Enable `[Debug] write_movies = true` (and optionally `write_deprecated_outs =
true`) so `rgpycrumbs eon plt-min` can build energy profiles, 2D landscapes, and
convergence panels. For two endpoints, use **separate** landscape plots (one
`--job-dir` / `--label` each). See {doc}`/tutorials/systems/lj_minimization` and
{doc}`/tutorials/systems/index`.
```

## Optimizer selection

| Optimizer | Best for | Key parameter |
|---|---|---|
| **LBFGS** | Most minimizations, fast convergence near minima | `lbfgs_memory` (default 20); optional `lbfgs_secant` / `lbfgs_precon` / `lbfgs_curvature` |
| **FIRE** | Systems far from equilibrium, tolerant of bad initial guesses | `time_step` |
| **CG** (default) | Large systems where LBFGS memory is a concern | `cg_line_search` |
| **QuickMin** (token `qm`) | Simple dynamics-based relaxation | `time_step` |
| **SD** | Debugging, guaranteed descent direction | `sd_alpha` |

The default `opt_method` is `cg`.
The QuickMin token is `qm`.
`quickmin` is not a token.

## Convergence

The minimization converges when `converged_force` is met. The number is
always in eV/A; `convergence_metric` chooses **which** force scalar is
compared. The default is eOn's historical `norm`, not OPTIM's RMS.

- **norm** (default): Euclidean `||F||_2` of the free-atom force vector
  (`sqrt(sum_i F_i^2)`). This is **not** an RMS: it grows with system
  size. Chill / OPTIM `||F|| < 1e-2` is a different scalar.
- **rms**: `||F||_2 / sqrt(3 N_free)`, matching OPTIM MYLBFGS
  (`SQRT(SUM(VNEW**2)/(3*NATOMS))`). Opt-in for an OPTIM-comparable
  stop; it is not the eOn default.
- **max_atom**: maximum `||F||` on any single free atom
- **max_component**: maximum Cartesian component of any free-atom force

L-BFGS memory updates are controlled by `lbfgs_curvature` (default
`reset`, the ASE wipe). `skip` drops a pair when `s·y < 0.2 sᵀB0s`.
`damped` is Powell's 1978 replacement `ŷ = θ y + (1-θ) B0 s` with
`θ = 0.8 sᵀB0s / (sᵀB0s − sᵀy)` when `sᵀy < 0.2 sᵀB0s` (Nocedal
and Wright, *Numerical Optimization*, §18.3). `cautious` is the
Li–Fukushima (2001) rule: keep the pair only if
`s·y ≥ ε ||s||² ||g||^α`.

Further L-BFGS knobs, all optional and off by default:

- `lbfgs_secant = zhangxu` replaces `y` by the Zhang–Deng–Chen /
  Zhang–Xu modified secant, which folds the two function values into
  the pair (JOTA 1999 / 2001). No extra potential call. On
  Lennard-Jones and Morse pair potentials this pair inflates the
  force-call count; leave it at `standard` there.
- `lbfgs_precon` selects the two-loop `H0` metric.
  `none` is `H0 I`.
  `exp` / `c1` is the Packwood–Kermode–Csanyi pair Laplacian
  (J. Chem. Phys. 2016, doi:10.1063/1.4947024). ASE falls back
  below about 100 atoms; `exp` on LJ38 costs force calls.
  `lindh` is the Lindh stretch model Hessian
  (Chem. Phys. Lett. 1995, doi:10.1016/0009-2614(95)00646-L):
  `k = μ exp(α (r_nn² - r²))` along each pair, `α = lbfgs_precon_A`.
  `pair` is the Mones–Ortner–Csanyi positive-definite pair Hessian
  (Sci. Rep. 2018, doi:10.1038/s41598-018-32105-x) of the running
  potential: analytic `V''` and `V'/r` of LJ (`4ε[(σ/r)¹²-(σ/r)⁶]`,
  `ε=σ=1`) or Morse_Pt (`D=0.7102`, `α=1.6047`, `r0=2.897`), with
  negative pieces dropped. That is the right metric when the
  energy is itself a pair potential (Morse bulk). `pair_abs` uses
  `|V''|` and `|V'/r|` so attractive LJ neighbours still contribute;
  on LJ38 it does not beat an unpreconditioned two-loop.
  `lindh_full` adds Lindh bend and torsion blocks (`B^T k B`).
  `fischer` is the Fischer-Almlof 1992 model Hessian
  (doi:10.1021/j100203a036). `schlegel` is the Schlegel 1984
  estimated Hessian (doi:10.1007/BF00554788). `swart` is the
  Swart-Bickelhaupt strong/weak screen of Lindh
  (doi:10.1002/qua.21049). All four are host Cartesian matrices;
  `[Xtsci] precon` takes the same tokens. Frozen atoms have no rows in
  these matrices, but they count as neighbours of the free atoms.
- `lbfgs_step = newton` or `rfo` takes the step from that matrix instead of
  the two-loop recursion, without `rgmin`. Use it with
  `lbfgs_precon = pair_full` and LJ or Morse_Pt. Along a direction in which
  the energy curves down the step uses the size of the curvature, so it still
  goes downhill.

[rgmin](https://github.com/OmniPotentRPC/rgmin) (formerly xtsci-optimize) has
Newton and RFO minimizers of its own. Build eOn against rgmin (`-Dwith_rgmin=enabled`, see
<project:optimizer.md>) and select them from the INI:

```{code-block} ini
[Optimizer]
opt_method = xtsci
converged_force = 0.01

[Xtsci]
method = newton

[LBFGS]
lbfgs_precon = pair
```

`[Xtsci] highs = true` asks HiGHS for the step (Newton QP on the
host pair matrix, or two-loop plus boxes). Build rgmin
with `--features capi,highs`.

`method = rfo` is Banerjee RFO. The pair Hessian is still built in eOn
(`lbfgs_precon`) and handed to Rust through `rgmin_minimize_hess`. The
engine also runs the other rgmin methods (`lbfgs`, `bfgs`,
`sr1`, `sr2`, `steepest`, `adam`, `pso`, `quickmin`, and the NLCG
conjugacies).

To keep `opt_method = lbfgs`, `fire`, `cg`, `sd` or `qm` and only move
the step into rgmin, set `[Optimizer] opt_backend = rgmin`; the method
map is in <project:optimizer.md>.
- `lbfgs_h0 = sy_yy` (Nocedal–Wright 7.20), `ss_sy` (Barzilai–Borwein
  2), or `adaptive` (the smaller of the two when both are positive).
- `lbfgs_accept = none` (default) takes the two-loop step, matching
  ASE and historical eOn. `energy` refuses a rise (OPTIM-style
  shrink; each trial is a potential call). `nonmonotone` is the
  Grippo–Lampariello–Lucidi window of the last five energies
  (SIAM J. Numer. Anal. 1986).
- `lbfgs_extra_updates = p` reuses the newest pair `p` extra times
  in the two-loop recursion (Al-Baali, 2000/2014).

### Shifts and turns of all atoms

`lbfgs_project_rigid = true` takes the shifts and turns of the whole structure
out of the force and the step. The option is for a free molecule or cluster,
where they don't change the energy. eOn removes only such motions:

| Structure | What is removed |
|---|---|
| Free molecule, no frozen atoms | the shifts and the turns |
| Crystal without frozen atoms | the shifts |
| One frozen atom | the turns about it |
| Two frozen atoms | the turn about the line through them |
| Three or more frozen atoms, not on one line | nothing |

An atom that is frozen along one axis holds the motions along that axis.

A periodic cell doesn't say whether it holds a molecule or a crystal, so the
forces decide. Shifts or turns are removed until the force along them is larger
than all the force that is left. From then on they stay in for the rest of the
run, and eOn prints a line that says so. This happens to the turns of a crystal
or a slab, and to the shifts in an outer field. The run reaches the same minimum
as without the option. In all these cases the option gains nothing, so leave it
off.

In an NEB all images count as one body. Nothing is removed there when an atom is
frozen or the cell changes along the path. An LI-NEB aligns its path at each
step, so the option does nothing there. With the rgmin backend nothing is removed
when an atom is frozen.

## Refinement

For paths far from the minimum, a two-stage optimization can be faster: start
with QuickMin or FIRE and switch to LBFGS after the forces
drop below a threshold.
The client reads `[Refine]` only when that section is present.
`[Refine]` is absent from `eon/config.yaml`, so a file the server loads exits before the client runs.

```{code-block} ini
[Optimizer]
opt_method = fire

[Refine]
opt_method = lbfgs
threshold = 0.5
```

This runs FIRE until the max force drops below 0.5 eV/A, then switches to LBFGS
for final convergence.

## Output

The minimization writes:
- `min.con`: the minimized structure
- `results.dat`: energy, force calls, convergence status

With `write_movies = true` (in `[Debug]`), `minimization.con` is written as a
concatenated structure movie (one frame per iteration). Each frame stores
structured JSON metadata in the second CON header line via `readcon-core`, including `energy`,
`frame_index`, `step_size`, and `convergence`.

Set `write_deprecated_outs = true` in `[Debug]` to also emit the legacy
`minimization.dat` sidecar during the compatibility window.

## Configuration

The minimization job reads `[Optimizer]`.
Its `opt_method` defaults to `cg`.
An optional `[Refine]` block is client-only: the client reads it when the section is present, and the server exits on the unknown section before the client runs.

```{eval-rst}
.. autopydantic_model:: eon.schema.OptimizerConfig
   :no-index:
```

```{eval-rst}
.. autopydantic_model:: eon.schema.RefineConfig
```
