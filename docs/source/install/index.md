---
myst:
  html_meta:
    "description": "Installation guide for the eOn software package, using pixi/conda or source builds."
    "keywords": "install eOn, build eOn, conda, meson, compilation"
---

# Installation

```{toctree}
:hidden:

eessi
lammps
```

eOn is divided up into two separate programs: a server and a client. The client
does most of the computation (e.g. saddle searches, minimizations, and molecular
dynamics) while the server creates the input for the client and processes that
output.

## Getting started

The shortest start is the `conda` package:

```{code-block} bash
# best with pixi
pixi init
pixi add eon
# or with conda/micromamba
micromamba install -c conda-forge eon
```

Those commands install the release available on conda-forge. For a source build, use the instructions below. `pixi.toml` records version 3.9.0 for this checkout. The conda-forge package does not contain the CPMD engine. It is built without `-Drgpot:with_mpi=enabled`, so it does not ship calculator groups or in-process CPMD.

`conda-forge` ships `eon` only: there are no `conda-forge` feedstocks for `readcon-db`, `amsel`, or `gpridge` (`gpr_optim`). Importing `eon` and reading or writing `.con` files from the `conda-forge` package does not require the Python `readcon_db` package; plain `.con` files remain on disk when `readcon_db` is absent. To enable the Python `readcon-db` corpus in a `conda-forge` environment, install it from PyPI (or install `eon-akmc` from PyPI, which pulls it in automatically):

```{code-block} bash
pip install 'readcon-db>=0.4.0,<0.5'
```

`amsel` (`[amsel]` coarse-graining, direction-cover search starts, and `[KDB]` process recycling) is an optional external package not distributed on `conda-forge` or PyPI. `gpridge` (`gpr_optim`, for `min_mode_method = gprdimer`) is built from source via `-Dwith_gprd=auto` as described under Building from source below.

For a fixed-energy LI-NEB calculation on Linux x86-64 or ARM64, follow the
{ref}`eOn 3.7.1 Pixi installation instructions <lineb-pixi-install>`.

The conda package is a maximalist build with the following potentials and
features enabled:

- [Metatomic](project:../user_guide/metatomic_pot.md) (machine-learned potentials via libtorch)
- [xTB](https://xtb-docs.readthedocs.io/) (semi-empirical tight-binding)
- [rgpot integration](project:../user_guide/rgpot_integration.md) (direct dlopen vs serve vs potserv client)
- [RgpotPot / RGPOT](project:../user_guide/rgpot_pot.md) (in-process NWChemPot/CPMDPot on a source build; the conda-forge package does not enable calculator groups)
- [Serve mode](project:../user_guide/serve_mode.md) (`-Dwith_serve`: eOn as an rgpot-compatible remote procedure call server)

The server is accessed through `python -m eon.server`, and the `eonclient`
binary is automatically made available in the activated environment.

```{versionchanged} 2.0
While reading older documentation, calls to `eon` must now be `python -m
eon.server`.
```

# Obtaining sources

```{versionadded} 2.0
`eOn` is now developed and distributed primarily via GitHub.
```

Once git is present[^1], clone `develop`. A clone with no branch name follows the repository default.

```{code-block} bash
git clone -b develop https://github.com/TheochemUI/eOn.git
cd eOn
```

```{note}
* Authentication is easier with the [command line tool](https://cli.github.com/).
* [Pixi](https://pixi.sh/) is now recommended
```

## Building from source

Pixi installs the dependencies recorded in `pixi.lock`. `pixi shell` opens the default environment. `dev-lite` is the lighter shell: the `lint` and `develop` features from `pixi.toml`.

```{code-block} bash
pixi shell
# or
pixi shell -e dev-lite
```

Other environments can be found by inspecting the `pixi.toml` file.

This is the installation path that fails least often:

```{code-block} bash
# conda-compilers may try to install to
# $CONDA_PREFIX/lib/x86_64-linux-gnu
# without --libdir
meson setup bbdir --prefix=$CONDA_PREFIX --libdir=lib --buildtype=release \
  --force-fallback-for=nlohmann_json,hwy
meson compile -C bbdir
meson test -C bbdir --suite eon
meson install -C bbdir
```

With an MPI library installed, add `-Drgpot:with_mpi=enabled` to the setup line to turn on calculator groups. The default and `dev-lite` environments have no MPI library, so setup with this option stops there with `Dependency "mpi" not found`. The `dev` environment has Open MPI on Linux and macOS. eOn's own `-Dwith_mpi` is the AKMC client, not those groups. In-process CPMD also needs `libcpmdc` on the loader path. The client tests skip that engine when the library is absent.

`min_mode_method = gprdimer` links the GP dimer from a checkout of
[gpridge](https://github.com/TheochemUI/gpridge), named `gpr_optim`
before, in `subprojects/gpr_optim`. Put it there before `meson setup`:

```{code-block} bash
git clone https://github.com/TheochemUI/gpridge.git subprojects/gpr_optim
git -C subprojects/gpr_optim checkout 8202d2f973560b7732e67ddb15d65df9f2cbc879
```

eOn compiles against the C++ headers of this revision, version 0.3.0.
gpridge 1.5.4 does not configure inside eOn. `-Dwith_gprd=auto` is the
default: on Linux it links a checkout that configures, and leaves the GP
dimer off otherwise. `-Dwith_gprd=enabled` stops configuration instead.
A build directory from eOn 3.4.0 stored `with_gprd` and `with_mpi` as
`true` or `false` and rejects `meson setup --reconfigure`
(`Option "with_gprd" value auto is not boolean`).
Run `python scripts/migrate_with_gprd_option.py <builddir>` once. For both
options, `true` becomes `enabled` and `false` becomes `disabled`. The script
also stores the rgpot options that eOn needs and that rgpot gained since, so
run it for a build directory from 3.5.0 or 3.6.0 too. Set up a new build
directory in place of one from before 3.4.0.

In a build without the GP dimer, asking for `gprdimer` stops the job, and
the message names `-Dwith_gprd=enabled` and this checkout.

The GP library's default `-march=x86-64-v3` is left off. Passed through, it
compiles the rest of eOn for AVX2, and other jobs then round differently than
in a build without the GP dimer. `-Dgpr_optim:simd_baseline=x86-64-v3` brings
that baseline back.

The setup line already passes `--force-fallback-for=nlohmann_json,hwy`. The rolling distro section below says why a host `nlohmann_json` breaks the conda compiler, and why the Highway name is `hwy` rather than `libhwy`. The test line should finish with a fail count of 0.

Update the subprojects after each `git pull`, then configure again:

```{code-block} bash
meson subprojects update --reset
meson setup --reconfigure bbdir
```

Meson skips the fetch for a wrap subproject such as `rgpot` once it sits on disk. A stale checkout then fails with missing headers, for example `rgpot/EMT/EMTPot.hpp`. The `--reset` flag throws away local edits under `subprojects/`.

Some additional performance can be gained with `ccache` and `mold`, which can be
passed with `--native-file`:

- With `ccache` installed, add `--native-file nativeFiles/ccache_gnu.ini`
- With `mold` installed, add `--native-file nativeFiles/mold.ini`

### Troubleshooting on rolling distros

On rolling-release distributions with newer system packages, the conda-forge
compiler sysroot conflicts with system headers. `meson setup` stops during the
compiler checks with errors such as `__iseqsigf128 was not declared` or
`__fpclassify has not been declared`, raised from inside `<cmath>`. Nothing in
the output names the package responsible, so the failure reads as a broken
toolchain.

By default meson prefers an installed `nlohmann_json` module (pkg-config or
CMake, from EasyBuild and distro packages) and falls back to the wrap,
the same pattern as readcon. The system CMake config for `nlohmann_json`
exports `-I/usr/include`, which mixes glibc headers into the conda sysroot.
Force the wrap to keep that include path out of the build:

```{code-block} bash
meson setup bbdir --prefix=$CONDA_PREFIX --libdir=lib \
  --force-fallback-for=nlohmann_json,hwy
```

`hwy` is the dependency name `highway.wrap` provides. `--force-fallback-for=libhwy`
does not select that wrap: pkg-config can find `libhwy` and the cmake
subproject is never configured. `client/meson.build` looks up `hwy`.

### Troubleshooting: a global cargo linker setting

readcon-core is built by cargo, which reads `~/.cargo/config.toml` in addition
to the environment. A `rustflags` entry there applies to every crate eOn builds.
That includes a conda or pixi environment. The compiler there is conda-forge's.

One failure is a linker override. A system GCC that can resolve `mold` by name accepts `-C link-arg=-fuse-ld=mold`. conda-forge's GCC 13 rejects `-fuse-ld=/usr/bin/mold`:

```text
error: linking with `x86_64-conda-linux-gnu-cc` failed: exit status: 1
  = note: x86_64-conda-linux-gnu-cc: error: unrecognized command-line option
          '-fuse-ld=/usr/bin/mold'
error: could not compile `zmij` (build script)
FAILED: subprojects/readcon-core/libreadcon_core.a
```

`RUSTFLAGS` overrides `build.rustflags` from the config file, so clearing it for
the build leaves the global setting alone:

```{code-block} bash
RUSTFLAGS= meson compile -C bbdir
```

The same applies to `scripts/pyeonclient_build_wheel.sh`, which builds
readcon-core through cargo as part of the wheel.

### Optional packages

On x86-64 Linux with glibc 2.28 or newer, the CPython 3.12 wheel for
`eon-akmc==3.7.1` includes the fixed-energy instanton client. Follow the
{doc}`LI-NEB tutorial <../tutorials/lineb>` to install it and run the
Morse example.

For a native build of the fixed-energy job, install the rginstanton C library and
configure eOn with `-Dwith_rginstanton=true`. The
{doc}`LI-NEB tutorial <../tutorials/lineb>` gives the dependency build
commands and a Morse example. The PyPI `eon-akmc` build already passes that
option. It needs Rust 1.91.1 or newer, compiles the pinned
`subprojects/rginstanton.wrap` source and
installs `librginstanton` next to `libeonclib`, which is the library the
installed `eonclient` loads for `job = lineb`. A `pip install` of that
build finds the library in `site-packages/.eon_akmc.mesonpy.libs`. A build that finds
`rginstanton` with pkg-config keeps that library when `wrap_mode` is not
`forcefallback`. For saddle-search methods, select
`-Dwith_rgsaddle=true`. Both options may be enabled in the same client.

`-Dwith_rgsafemath=auto`, the default, takes vector norms and angles from
[rgsafemath](https://github.com/OmniPotentRPC/rgsafemath) 0.10.1 or newer when
pkg-config finds it or `subprojects/rgsafemath` holds a checkout. `enabled`
also fetches and builds the pinned `subprojects/rgsafemath.wrap`, as every
build with `-Dwrap_mode=forcefallback` does, the wheels among them. With MSVC
that build links `rgsafemath.dll` and installs it next to `eonclient`.
`disabled` keeps eOn's own formulas. `eonclient --features` lists
`rgsafemath norms and angles` when the library is linked.

`-Dwith_rgconf=auto`, the default, links
[rgconf](https://github.com/OmniPotentRPC/rgconf) when pkg-config finds it, and
`enabled` builds the pinned `subprojects/rgconf.wrap` otherwise. Such a client
resolves `config.ini` through the key catalog of rgconf after its own reader.
The server does the same when the Python package is installed
(`pip install 'rgconf>=0.6.0'`). Keys the catalog does not list keep the value
of eOn's reader. A file the catalog refuses is loaded as it is without rgconf,
with a warning that gives the reason.

The full listing of options is found in the `meson_options.txt` file. These can
all be turned on and off at the command line. As an example see the [LAMMPS
integration instructions](project:../user_guide/lammps_pot.md).

`native_arch` (`-march=native`) and `fast_math` (`-ffast-math`) are off by default. With `fast_math` left off, C++ is compiled with floating-point contraction disabled, so results stay bit-identical across CPUs, and turning `fast_math` on leaves contraction to the compiler and gives up that guarantee.

For an optional wrapped dependency, download the subproject sources before configuring:

```{code-block} bash
meson subprojects download artn-plugin ira
```

# European environment for scientific software installations (EESSI)

A `develop` checkout on this 2026.06 release uses EESSI-extend and the `eOn-devel` bundle. That bundle depends on `foss/2026.1` and builds Cap'n Proto 1.4.0. The run-path list and the calculator groups are on the [build page](eessi.md).

# Licenses

`eOn` is released under the [BSD 3-Clause
License](https://opensource.org/license/BSD-3-Clause).

## Vendored

Some libraries[^2] are distributed along with `eOn`, namely:

- `mcamc` which contains `libqd` :: BSD-3-Clause license

```{versionadded} 2.0
- `magic_enum` :: MIT License
- `catch2` :: Boost Software License, Version 1.0
- `ApprovalTests.cpp` :: Apache 2.0 License
```

```{deprecated} 2.0
- Eigen 2.x :: Mozilla Public License
```

[^1]: Installation instructions [here](https://git-scm.com/book/en/v2/Getting-Started-Installing-Git)
[^2]: All with compatible licenses
