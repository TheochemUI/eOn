# Changelog

## [Unreleased]

### Added

- ``LinebConfig`` and ``job = lineb`` for the fixed-energy LI-NEB section.
- ``SoapNebConfig`` for ``[SOAP NEB]``, the band that takes its tangents and
  springs in SOAP space.
- ``OptimizerConfig.opt_backend`` (``eon`` or ``rgmin``) picks who runs the
  ``lbfgs``, ``fire``, ``cg``, ``sd`` and ``qm`` optimizers.
- ``XtsciConfig.method`` accepts ``quickmin``.
- ``eon_schema.config.resolve_ini_with_rgconf`` and ``hydrate_ini_with_rgconf``
  read a ``config.ini`` through the key catalog of rgconf 0.6.0 or newer. The
  extra ``eon-schema[rgconf]`` installs it.
- The extra ``eon-schema[pydantic]`` that older install instructions name.

### Changed

- ``LinebConfig`` refuses ``beads`` above 65536 and ``quadrature_pairs`` above
  4096, the limits of rginstanton.
- ``LinebConfig.adjacent_alignment`` is true by default. It acts only with
  ``molecular``, and true without ``molecular`` is no longer refused.
- ``SaddleSearchConfig.confine_positive_min_force`` is
  ``confine_positive_min_move``, the key the client reads.
- ``HessianConfig.fd_scheme`` defaults to ``None``, which is not written to
  ``config.ini``. The client then uses ``central`` in the instanton job and
  ``one_sided`` in every other job. The description no longer says that
  ``central`` reaches the Lanczos and Davidson products.

### Fixed

- ``results_dat_to_dict`` takes the last word of a line as the key. A status
  text of several words, ``Barrier too high termination_reason_text``, was
  stored as ``{"too": "Barrier"}`` and ``status_text`` stayed empty.
- A build identity that reads as a number, ``12345678`` or ``1234e567``, and
  the other text records stay text. ``nan`` and ``inf`` become floats.
- ``job_result_dumps`` writes every field of the schema when pycapnp is
  installed. The packed form left out ``optimizer``, ``compatibility``, the
  geometries and the versions in an engine stamp, and it dropped a value that
  its field could not hold, a NumPy integer for example. NumPy values are now
  converted, and a value that does not fit raises ``ValueError`` with the name
  of its field. A name that the schema does not have is still left out.
- ``force_calls`` keeps all nine counts. ``dephase``, ``dynamics``, ``refine``
  and ``sampling`` were lost on the wire and not read from ``results.dat``.
- ``extras`` may be a mapping, and ``landfold_artifacts`` takes the seven
  version names of an engine stamp in snake case.

## [0.2.4] — 2026-10-04

### Added

- ``eon_schema.jobs.job_result_legacy_dict`` and ``job_result_to_results_dat``
  map a ``JobResult`` onto the legacy ``results.dat`` keys. ``eon.job_result``
  imports them, so eOn develop needs this release.
- ``JobResult`` records optimizer provenance: the optimizer and its settings,
  the rgpot version and engine identity, and an engine-compatibility stamp.
- The parameter catalog projects the ``[RgpotPot]`` adapter keys, so
  ``write_ini`` accepts them.
- ``min_mode_method`` accepts ``xtsci``, the rgsaddle lowest-mode rotation.

## [0.2.3] — 2026-10-01

### Added

- ``eon_schema.config.jsonschema`` writes one JSON Schema per config.ini
  section (``MODEL_INI_SECTION``) plus ``index.json``. Option names follow
  the INI aliases (``improved``, not ``dimer_improved``).

- ``eon_schema.jobs.trajectory_manifest`` emits an ``eon.trajectory.v1``
  manifest with exact geometry and frame digests and an ``eon.rgpot.v1``
  potential identity. ``landfold_consume`` verifies the digests and returns
  embedding coordinates and FES energies. ``results.dat`` text is rejected.
- ``eon_schema.jobs``: Cap'n Proto ``JobRequest`` / ``JobResult`` / ``Geometry``
  schema path helper (vendored from monorepo ``schema/eon_job_result.capnp``)
  and ``results.dat`` parse/serialize adapters for the kill-file-IPC control plane.

## [0.2.2] — 2026-07-17

### Changed

- Patch release to prove PyPI Trusted Publishing (OIDC) on
  `TheochemUI/eOn` via `eon-schema-publish.yml` / environment
  `pypi-eon-schema`. No API surface change vs 0.2.1.

## [0.2.1] — 2026-07-17

### Added

- `NebSpec` covers CI / energy-weighted springs / OCI-MMF / optimizer knobs and
  `PathInit.file` + `path_list` for class-first cookbook NEB without hand-set
  `Parameters.neb_*` fields.

## [0.2.0] — 2026-07-17

### Added

- INI helpers in ``eon_schema.config.ini``: ``write_ini``, ``read_ini``,
  ``defaults_from_catalog``, ``hydrate_ini``, ``unknown_ini_keys``,
  ``model_to_ini_section`` / ``models_to_ini`` / ``write_models_ini``
  (shared config write path for rgpycrumbs without eon-akmc).

### Changed

- **L1 job-config models live here** (`eon_schema.config`), not only in eon-akmc.
  `eon.schema` and `pyeonclient.models` are re-exports.
- `pydantic>=2` is a **hard** dependency (L1 + L2). Extra `[pydantic]` is a no-op
  kept for older install strings.

### Added

- Full former `eon/schema.py` surface under `eon_schema.config.models`
  (`MainConfig`, `Metatomic`, root `Config`, …).

## [0.1.0] — 2026-07-17

### Added

- Initial PyPI package `eon-schema`.
- Vendored Cap’n Proto L0 copy (`eon_params.capnp` + catalog JSON) from monorepo
  `schema/` (authoring SSoT). Fat `eon-v*` tarball for conda-forge remains the
  full monorepo archive; this package is a PyPI split only.
- Enums: `MinModeMethod`, `Accelerant`, `PathInit`.
- Optional pydantic L2 API: `DimerSpec`, `NebSpec` (extra `[pydantic]`).
- Soft optional dep loading via rgpycrumbs `ensure_import` when available.
- Publishing notes: fat monorepo tarball (conda-forge) + split PyPI packages.
