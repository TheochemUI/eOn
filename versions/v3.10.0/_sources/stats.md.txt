# Usage & Adoption Statistics

Public, aggregate adoption and distribution metrics for `eOn`, refreshed automatically each week from public registry and scholarly APIs. Machine-readable snapshot (including longitudinal history): [stats.json](https://eondocs.org/_static/stats.json).

:::{note}
**Privacy guarantee**: `eonclient` and `pyeonclient` contain **zero** runtime telemetry and never phone home. All figures below come exclusively from public package registries, GitHub Releases, open bibliographic indexes, and cookieless Antics documentation aggregates.
:::

| Metric | Value | Scope |
| --- | --- | --- |
| **Total Downloads** | **123,179** | PyPI + conda-forge + GitHub + Zenodo |
| **GitHub Community** | **19 stars \| 4 forks** | 36 releases (v3.9.0) |
| **Scholarly Citations** | **152** | 8 tracked DOI(s) |
| **Distribution Channels** | **3 channels** | PyPI + conda-forge + GitHub + Zenodo |

```{figure} fig/adoption_summary.svg
:alt: Bar chart of eOn cumulative downloads by distribution channel
:align: center
:width: 100%

Cumulative tracked downloads as of 2026-12-28 UTC (updated weekly via GitHub Actions).
```

## Package Registries & Releases

| Channel | Package / Artifact | Latest | Total Downloads | Recent / Notes |
|---|---|---|---:|---|
| [PyPI](https://pypi.org/project/pyeonclient/) | `pyeonclient` | `0.5.1` | 2,701 | 489 (30d), 12 releases |
| [conda-forge](https://anaconda.org/conda-forge/eon) | `eon` | `3.7.1` | 116,471 | 19 versions (linux-64, linux-aarch64, osx-64, osx-arm64) |
| [GitHub Releases](https://github.com/TheochemUI/eOn/releases) | `Release assets & installers` | `v3.9.0` | 3,701 | 36 tagged releases |

## Scholarly Impact & Reproducibility Archives

| Source | Identifier | Citations / Downloads | Views / Notes |
|---|---|---|---|
| eOn (Zenodo) | [doi:10.5281/zenodo.18529495](https://doi.org/10.5281/zenodo.18529495) | 0 (Crossref) / 1 (OpenAlex) | paper |
| eOn (2014) | [doi:10.1088/0965-0393/22/5/055002](https://doi.org/10.1088/0965-0393/22/5/055002) | 81 (Crossref) / 102 (OpenAlex) | paper |
| eOn 2.x/3.x | [doi:10.48550/arXiv.2510.21368](https://doi.org/10.48550/arXiv.2510.21368) | 0 (Crossref) / 5 (OpenAlex) | paper |
| GPR-Dimer | [doi:10.1021/acs.jctc.5c00866](https://doi.org/10.1021/acs.jctc.5c00866) | 8 (Crossref) / 15 (OpenAlex) | paper |
| GPR Adaptive Pruning | [doi:10.1002/cphc.202500730](https://doi.org/10.1002/cphc.202500730) | 2 (Crossref) / 11 (OpenAlex) | paper |
| OCI-NEB | [doi:10.3389/fchem.2026.1807063](https://doi.org/10.3389/fchem.2026.1807063) | 3 (Crossref) / 7 (OpenAlex) | paper |
| NEB Workflows | [doi:10.1016/j.mex.2026.103899](https://doi.org/10.1016/j.mex.2026.103899) | 0 (Crossref) / 3 (OpenAlex) | paper |
| Dimer Rotation Removal | [doi:10.1063/5.0283639](https://doi.org/10.1063/5.0283639) | 4 (Crossref) / 8 (OpenAlex) | paper |
| Zenodo Concept Archive | [doi:10.5281/zenodo.18529495](https://doi.org/10.5281/zenodo.18529495) | 306 unique downloads | 1,384 unique views (all eOn releases) |

## Documentation Traffic

Documentation pages on `eondocs.org` use cookieless, privacy-respecting [Antics](https://antics.turtletech.us/) analytics. View the live read-only public dashboard: [Antics public dashboard](https://antics.turtletech.us).

## Updating These Statistics

This page and `docs/source/_static/stats.json` are regenerated automatically each week by `.github/workflows/update_stats.yml` using `TurtleTech-ehf/meerkat`. Last updated: **2026-12-28T19:58:35Z**.
