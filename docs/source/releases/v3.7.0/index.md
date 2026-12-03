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

The {doc}`Morse barrier tutorial <../../user_guide/lineb>` builds the client,
optimizes a path, evaluates an eight-replica rate and reads its counters.
