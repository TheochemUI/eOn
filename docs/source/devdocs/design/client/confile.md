# CON file I/O via readcon-core

Starting from v2.12, eOn uses the [readcon-core](https://github.com/lode-org/readcon-core)
Rust library for `.con` and `.convel` file I/O in the C++ client, while
Python uses the companion `readcon` package.

## C++ Client

### Reading

```cpp
auto frame = readcon::read_first_frame(filename);
matter.con2matter(frame);
```

`read_first_frame` uses memory-mapped I/O for efficient parsing. The returned
`ConFrame` is then used to populate the `Matter` object via the
`con2matter(const readcon::ConFrame&)` overload.

### Writing

```cpp
readcon::ConFrameBuilder builder(lengths, angles, prebox_header, postbox_header);
for (long i = 0; i < nAtoms; i++) {
    builder.add_atom(symbol, x, y, z, is_fixed, atom_id, mass);
}
auto frame = builder.build();
readcon::ConFrameWriter writer(filename);
writer.extend({frame});
```

The client constructs `ConFrameWriter` without a precision argument, so
positions, velocities and every other value are written as binary64
round-trip text: each finite double reads back exactly.
Passing `precision` selects a fixed number of digits after the decimal
instead.

Movie-like outputs can also carry structured frame metadata:

```cpp
eonc::io::ConFrameMetadata metadata;
metadata.frame_index = 7;
metadata.energy = matter.getPotentialEnergy();
metadata.scalars.push_back({"step_size", step_size});
metadata.scalars.push_back({"convergence", convergence});
matter.matter2con("minimization.con", /*append=*/true, &metadata);
```

The metadata maps onto `readcon-core` fields such as `energy`,
`frame_index`, `neb_bead`, `neb_band`, arbitrary scalar metadata, string
metadata, and an escape hatch for raw JSON.

### Multi-frame (append)

For multi-frame output, `append=true` extends the file in place:

```cpp
if (!path[i]->matter2con(filename, /*append=*/i > 0, &metadata)) {
    throw std::runtime_error("Failed to append frame");
}
```

The new frame is written by `ConFrameWriter` opened with `OpenMode::Append`,
so an N-frame trajectory costs N frame writes rather than N(N+1)/2.
`flush()` returns only after the new frames are a complete multi-frame `.con`
that a reader or a `tail` can parse. A non-empty file that does not end in a
newline receives one before the next frame. Gzip and zstd are refused by that
mode.

If the target file exists but cannot be parsed, the append fails rather than
truncating the history. That check runs when eOn did not write the file, or
when its size or modification time moved since eOn wrote it; frames this
process wrote and nobody touched since are extended without a re-parse.
`eonc::io::resetConAppendState()` drops that bookkeeping for a file replaced
with same-sized content inside one filesystem timestamp tick.

Gzip and zstd targets keep the read-all-and-rewrite path, because the writer
does not open them for appending.

NEB path writers use a small helper wrapper so that per-image metadata stays
consistent across `neb.con`, `neb_path_*.con`, and related outputs:

```cpp
eonc::neb::writePathCon(path, tangent, eigenmode_solvers, numImages,
                        estimateEigenvalues, "neb.con");
```

That helper currently stores per-frame fields such as `neb_bead`, optional
`neb_band`, `reaction_coordinate`, `relative_energy`, and `parallel_force`.

## Python server

The `eon/fileio.py` module uses the `readcon` PyPI package:

```python
import readcon

frames = readcon.read_con(filename)      # read all frames
frame = readcon.read_first_frame(filename)  # single frame
readcon.write_con(filename, [frame])     # write
```

`savecon` writes those frames to a temporary file in the same directory and
`os.replace` moves it over the destination. The temporary name keeps the
suffix, so a `.gz` or `.zst` target stays compressed. A writer that raises
leaves the previous file. An uncompressed append still extends the file in
place with `write_con(append=True)`.

`DurableTable` in the same module appends one text line to a table or a
log. The line is a single write, followed by a flush and an fsync. A
final data line with no newline, or with the wrong number of fields, is
dropped on read and a warning is logged. The next append cuts that tail
off before it writes. A write that raises is truncated back to the
length the file had once the torn tail was gone. `header_lines` keeps a
short header, `min_fields` is the field count, and `exact` requires that
count rather than a minimum.

At the time of writing, the Python orchestration layer is still primarily a
consumer of `.con` data; the richer frame metadata is currently produced in
the C++ client for trajectory outputs and downstream visualization tooling.

## Fixed-atom column bitmask (`con_spec_version >= 2`)

Classic (spec-1) `.con` files store a binary flag in column 4: `0` for free and
`1` for all three coordinates fixed. Under `con_spec_version >= 2` (signaled by
a JSON object on line 2), column 4 is a 3-bit xyz bitmask:

| Value | Binary | Fixed axes | Meaning |
| --- | --- | --- | --- |
| `0` | `000` | none | free atom |
| `1` | `001` | `x` | x-only fixed (y and z remain free) |
| `2` | `010` | `y` | y-only fixed |
| `3` | `011` | `x, y` | x and y fixed |
| `4` | `100` | `z` | z-only fixed |
| `5` | `101` | `x, z` | x and z fixed |
| `6` | `110` | `y, z` | y and z fixed |
| `7` | `111` | `x, y, z` | fully fixed atom |

Example frame of version 4 with one free atom (`0`) and one fully fixed atom
(`7`). From version 3 on the metadata has to name the units of length and
energy:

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

When `con2matter` reads a spec >= 2 frame containing single-axis masks (`1`,
`2`, or `4`) on more than three atoms, it logs a warning naming the count and
this bitmask rule so legacy `1`-for-fixed inputs are caught before relaxing
unintended degrees of freedom.

## Isotopes

Line 9 holds one mass per type. `Matter` and `Structure` hold one mass per atom
and hand it to the builder, which gives each mass of a symbol a type of its own.
H and D in one structure are two types that both have the symbol `H`, and
masses within 1e-8 u of each other are one type. The atom ids in column 5 put
the atoms back in their order. The builder refuses an atom without a mass
beside one of the same symbol that has a mass.

## CON version, labels and velocity units

Client and server write CON version 4 and read versions 1 to 4. eOn 3.9 and
older read up to version 3.

The line above the rows of component `N` is `Coordinates of Component N`, with
`N` counting from 1. The reader refuses another text there in a file of any
version, and its message gives the label it expects.

`Matter` and `Structure` hold velocities in Å per `(u*Å^2/eV)^0.5`, which is
10.1805 fs. Up to version 3 a file has its velocities in that unit whatever
`units.time` says. In version 4 `units.time` counts: `velocity_scale` in
`client/ConFileIO.cpp` and `_velocity_scale` in `eon/structure.py` convert `fs`,
`ps`, `ns` and `s`, and refuse any other unit. The reader itself refuses a
version 4 frame that has velocities and no `units.time`. The writers state
eOn's unit.

## Build requirements

- **Rust** >= 1.88 (provided by pixi via conda-forge)
- **cbindgen** >= 0.29 (installed via `cargo install cbindgen`)
- **Meson** >= 1.8.1
- **CMake**, except on Windows: the gzip support of `readcon-core` builds
  zlib-ng with it

The `readcon-core` library is fetched as a Meson subproject via
`subprojects/readcon-core.wrap` and linked statically. The wrap pins the
unreleased 0.27.4 commit `c177465a9869f9c552637925d84e58088812c9e1`,
and `client/meson.build` asks for `>=0.27.3` on both resolution paths.
`eon/fileio.py` needs the companion `readcon` package. `pyproject.toml`,
`pyproject-pyeonclient.toml` and `pixi.toml` take that same commit from git,
and `environment.yml` asks for `>=0.27.3,<0.28`.

The bounds keep the two sides on one CON version, because a CON file goes both
ways: the client reads the `pos.con` of the server, and the server reads the
results of the client. The wrap and readcon 0.27 write version 4. A
newer readcon can write a version that the wrap refuses. Move the bound in
`pyproject.toml`, `pyproject-pyeonclient.toml`, `pixi.toml` and
`environment.yml` together with the wrap. `tests/test_readcon_adoption.py`
checks all of them, and compares what the installed readcon writes with
`readcon_spec_version` in `include/eon/JobResult.h`.

`readcon-db` follows the same rule: `subprojects/readcon-db.wrap` and the
Python package open one corpus, so both are 0.4. The package itself asks for
`readcon>=0.27.3,<0.28`.

## Updating the subproject

Meson uses an existing `subprojects/readcon-core/` directory unchanged and does
not re-fetch it when the wrap revision changes. After pulling a commit that
moves the wrap, reset the checkout:

```bash
meson subprojects update --reset readcon-core
```

Skipping the reset leaves the build configuring against whatever tag sits on
disk. The version constraint on the `subproject()` call catches that at
configure time and names `readcon-core`, so a version complaint about the
subproject points at a stale checkout rather than at anything in
`client/ConFileIO.cpp`.
