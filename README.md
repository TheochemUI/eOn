# eOn

eOn follows the slow events of a system of atoms: adaptive kinetic Monte Carlo,
nudged elastic bands, saddle-point searches, basin hopping and accelerated
dynamics. A Python server (`python -m eon.server`) hands out the jobs, and the
C++ client `eonclient` runs them with one of many potentials.

- Documentation: <https://eondocs.org>
- Installation: `micromamba install -c conda-forge eon`, or the Linux wheel
  `pip install eon-akmc`
- Building from source, tests, contributing and the papers to cite:
  [Readme.org](Readme.org)
- Changes: [CHANGELOG.md](CHANGELOG.md)
- Citation: [CITATION.cff](CITATION.cff)
- License: BSD 3-Clause, see [LICENSE](LICENSE)
