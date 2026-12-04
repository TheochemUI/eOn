---
myst:
  html_meta:
    "description": "Fixed-energy LI-NEB in eOn 3.7.0: build with rginstanton, run a Morse barrier and interpret path and rate counts."
---

# eOn 3.7.0

## Fixed-energy tunneling paths and rates

Configure the client with `-Dwith_rginstanton=true` to run `job = lineb`
using the rginstanton C library. The independent `-Dwith_rgsaddle=true`
option enables saddle-search methods. Existing LI-NEB input files keep
their `[Lineb]` section and run through the same eOn potential as other jobs.

A path-only calculation writes its optimized images to `lineb.con`. A rate
calculation also writes the complete imaginary-time ring and its measured
gradients to `lineb-orbit.con`. Read either file with readcon. The frame
metadata records separate counts for the path search, rate evaluation and
output. Runs with an rgpot result cache also report the numbers of newly
computed and cached results.

For an existing build, install the rginstanton C library and reconfigure
Meson with `-Dwith_rginstanton=true`. Run `eonclient --features` on the
installed executable and look for `rginstanton fixed-energy LI-NEB: enabled`.
A client can link both libraries when a workflow also needs rgsaddle for
the saddle search.

The {doc}`LI-NEB tutorial <../../tutorials/lineb>` includes a runnable Morse
barrier and measured counts for its path-only and eight-bead calculations.
For the molecular energy ladder it shows how to seed each band from the
preceding energy and select the adjacent-image fits used by Ásgeirsson
et al. Use the temperature from each computed period to compare rates,
and check the Cartesian force residual on the reconstructed ring.

The [tagged LI-NEB user guide](https://eondocs.org/versions/v3.7.0/user_guide/lineb.html)
and [tagged configuration schema](https://eondocs.org/versions/v3.7.0/schema/lineb.json)
are published with the v3.7.0 tag. Use those copies when reproducing a
calculation with this release.
