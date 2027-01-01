---
myst:
  html_meta:
    "description": "Guide to the general simulation parameters in eOn's main configuration section, covering job types, temperature, and other shared settings."
    "keywords": "eOn main config, general parameters, job type, temperature, settings"
---

# General simulation parameters

The following contains general options which specify the calculation to be done
and general parameters which are shared between job types.

## Jobs

The jobs are grouped below. Details follow in later sections.

### aKMC

Adaptive Kinetic Monte Carlo (aKMC)
: uses saddle searches to find possible reactive events and KMC to determine the state-to-state kinetics.

Within such a job, we may also use

Recycling
: to use reactive events (processes) between states to speed up aKMC.

or construct a

Kinetic database
: of reactive events so they can be reused between AKMC runs.

Or even reach for

Coarse Graining
: to identify and escape groups of states connected by low barriers.

### Dynamics

Beyond this, we may also run

Molecular dyanmics
: which are standard.

We can make this a little more interesting with

Hyperdynamics
: which uses a bias potential to accelerate transitions between states.

## Collective sampling

Parallel Replica Dynamics
: which uses a set of trajectories to accelerate the rate of escape from states.

Basin hopping
: which lowers the barrier between states to accelerate Monte Carlo sampling.

## PES traversal

We can find minima on the potential energy surface using a

Minimization
: which optimizes the geometry of a structure.

We can go close to a minimum energy path with the

Nudged elastic band
: which locates minimum energy pathways using the eponymous method, essentially a chain-of-states search strategy

with this, we can then run a

Saddle search job
: to find a nearby saddle point.

Instanton
: which estimates a tunneling rate from a path between two minima.

and they may do so by using

Dimer
: method to find the lowest curvature mode.

or the

Lanczos
: method to find the lowest curvature mode.

```{versionadded} 2.8
with acceleration provided by Gaussian Process Regression or neural networks.
```

## Miscellaneous

Other sections:

Main
: which has options not specific to a single job type.

Communicator
: which detail methods by which the code can be run in parallel.

Potential
: which configures interatomic potentials, both bundled with `eOn` and interfaced

Optimizer
: which has options related to the generic step interface for optimization of atomic structures

Prefactor
: which has options to control the calculation of harmonic transition state (hTST) prefactors

Structure Comparison
: which configures the computation of similarity measures and equivalence cutoffs

Paths
: which enumerate directories in which calculations will be run

Debug
: which lists extra output options

## Threads

By default `eonclient` runs a logging thread next to the compute thread, and
`parallel = true` lets the dimer, NEB, and process search endpoint
minimizations start worker threads. A client that must stay on a single thread,
for example under a scheduler that counts threads, sets both options:

```{code-block} ini
[Main]
parallel = false
single_threaded_client = true
```

`parallel = false` also keeps the neighbour search of the built-in potentials on
the compute thread. The environment variable `RGPOT_LINKCELL_THREADS` sets
another number of threads for that search, and eOn leaves a value you set
unchanged.

The compute thread then drains the log queue itself, about every 100
milliseconds and again whenever the client flushes or exits, so the records and
their order match a default run. `single_threaded_client = true` with
`parallel = true` stops the client with an error. The option is read once, from
the first parameter file the client loads (`config_0.ini` when a standalone
MPI client has one), and applies to the whole process. Command line jobs such as `--help` do
not read a parameter file and keep the logging thread.

A client that is linked with OpenBLAS, as a build with xtb often is, starts one
OpenBLAS thread per core while it loads. With `parallel = false` it ends these
threads once it has read the parameter file. Set `OPENBLAS_NUM_THREADS=1` to
keep them from starting at all. eOn leaves OpenBLAS alone when this variable is
set.

## Coordinate files (`.con`) and fixed-atom masks

Input and trajectory geometries use the `.con` format. eOn reads versions 1 to
4 of it and writes version 4. In classic (version 1) `.con` files, column 4 is a
boolean fixed flag (`0` = free, `1` = fixed in all directions). From version 2
on, a JSON object in the second header line names the version with `con_spec_version`, and
column 4 is a 3-bit xyz bitmask:

| Column 4 | Fixed coordinates | Meaning |
| --- | --- | --- |
| `0` | none | free atom |
| `1` | `x` | x-only fixed (`y` and `z` remain free) |
| `2` | `y` | y-only fixed |
| `3` | `x, y` | x and y fixed |
| `4` | `z` | z-only fixed |
| `5` | `x, z` | x and z fixed |
| `6` | `y, z` | y and z fixed |
| `7` | `x, y, z` | fully fixed atom |

Use `0` for unfixed atoms and `7` for fully fixed atoms from version 2 on. From
version 3 on, line 2 also names the units of length and energy:

```text
Generated by eOn
{"con_spec_version": 4, "units": {"length": "angstrom", "energy": "eV"}}
10.0 10.0 10.0
90.0 90.0 90.0


1
2
28.0855
Si
Coordinates of Component 1
  0.00000000000000000   0.00000000000000000   0.00000000000000000 0   0
  2.35000000000000009   2.35000000000000009   2.35000000000000009 7   1
```

Line 9 gives one mass, in u, for each block of atoms. For isotopes, write one
block for each mass and repeat the symbol. HDO has the types O, H and H:

```text
3
1 1 1
15.995 1.008 2.014
```

If a file of version 2 or newer has single-axis masks (`1`, `2`, or `4`) on more
than three atoms, `eonclient` logs a warning so legacy `1`-for-fixed files do
not relax without warning along `y` and `z`.

The line above the rows of each element is `Coordinates of Component N`, with
`N` counting from 1. eOn refuses a file with another text there, whatever its
version, for example `Coordinates` alone. The message shows the line it
expects:

```text
ValidationError: CON validation failed: expected coordinate label "Coordinates of Component 1", found "Coordinates"
```

Write that line in place of the old one. Nothing else in the file has to
change.

A `.convel` file of version 4 names the time unit of its velocities in
`units.time`. eOn converts `fs`, `ps`, `ns` and `s` to its own unit,
`(u*Å^2/eV)^0.5` or 10.1805 fs, and refuses any other. Up to version 3 the
velocities are in eOn's unit, whatever the file says.

## Configuration

`input_format`, `cell`, `pbc`, and `default_vacuum` select a foreign
structure file and its fallback cell. See {doc}`structure_input`.

```{code-block} ini
[Main]
```

```{eval-rst}
.. autopydantic_model:: eon.schema.MainConfig
```
