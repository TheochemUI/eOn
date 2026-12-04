# eOn 3.7.1

## Installing and checking LI-NEB

The source distribution includes the rginstanton 0.1.0 solver and the
rgpot and readcon-core patches used by eOn. This matters for builds
from a downloaded archive, where Meson uses the bundled sources directly.

Run the [Morse barrier tutorial](../../user_guide/lineb.md) to check an
installation. The path calculation gives an action of approximately 36.6004
at 4.945 K. With eight beads, the rate calculation writes the orbit and
its gradients to `lineb-orbit.con`. The example uses 534 surface calls for
the path and 35 more for the rate. Three output evaluations bring the job
total to 572. The tutorial shows how to read these counts and the ring
force residual with readcon.

The standalone Python distribution is named `pyeonclient` and has its own
version number. The tutorial includes the equivalent calculation through
`pyeonclient.steps.run_job_in_directory`.

The Python directory runner flushes the job’s buffered frames and closes
its readcon database on return, including when a calculation raises an
exception. Temporary job directories can then be removed on Windows.
