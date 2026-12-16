# ADH catalytic zinc geometry archive audit: code and data

Archive package for the manuscript:

> Aktaş, F. *Catalytic zinc geometry in alcohol dehydrogenase tracks the fourth ligand.* Submitted to *Protein Science* (manuscript v14; archive version 1.3).

Author: Fatih Aktaş (Department of Environmental Engineering, Düzce University, Türkiye; fatihaktas@duzce.edu.tr; ORCID 0000-0002-2031-298X).

## Purpose

This package holds the scripts, 12 November 2026 mmCIF coordinate snapshot (117 X-ray PDB entries with SHA-256 checksums), intermediate JSON/CSV results, Polder omit-map outputs, PDB-REDO comparison tables, and figure scripts that reproduce Tables 1–4, Figures 1–3, and Supporting Information Tables S1–S44 / Figures S1–S3 of the manuscript.

## Submission figures

**Submission figures = `code/figure_scripts/make_fig1_v4.py`, `make_fig2_v4.py`, `make_fig3_v4.py` (`*_v4.py`).**

Running these three scripts produces `Figure1.{tiff,pdf}`, `Figure2.{tiff,pdf}`, and `Figure3.{tiff,pdf}` (600 dpi RGB LZW TIFF and vector PDF) directly from `data/core_archive/ADH_Zinc_Audit_v1.1.zip` and `data/analysis_json/` using relative paths. Earlier `v2` and `v3` scripts (`make_fig1.py`, `make_fig2_zinc_v2.py`, `make_fig3_paired_v2.py`, `make_fig4_angles_v2.py`, `panels.py`, `mk2.py`, `mkpaired.py`, `ang.py`, `make_fig1_v3.py`–`make_fig3_v3.py`) and the legacy `v2` TIFFs in `figures/` are retained for provenance only and are superseded by `*_v4.py`.

## Folder layout

```
ZENODO_PAKET/
  README.md                 this file
  LICENSE.txt               MIT license for code
  LICENSE_DATA.txt          CC BY 4.0 license notice for data and documentation
  CITATION.cff              machine-readable citation metadata (CFF 1.2.0)
  ZENODO_METADATA.md        draft Zenodo deposit metadata
  code/
    requirements.txt        Python >=3.11 dependencies (pip-installable)
    floor_class_I.py        isomorphous-crystal reproducibility floor (Section 2.2, 4.4)
    analysis/               a1 to a15 analysis scripts, map_planes_v2.py
    polder/                 Polder omit-map run (cctbx)
    common_refine/          Servalcat common-protocol re-refinement
    figure_scripts/         submission figure scripts (*_v4.py) and legacy v2/v3 scripts
    pdbredo/                A2 PDB-REDO comparison notebook
    si_build/               builder for SI tables S20 to S30
  data/
    core_archive/           ADH_Zinc_Audit_v1.1.zip (117 mmCIF snapshot, SHA-256 manifest, core pipeline, CSV tables)
    analysis_json/          JSON outputs of the a1 to a15 scripts
    polder/                 Polder logs and map coefficients (.mtz)
    common_refine/          Servalcat logs and re-refined models (.mmcif)
    pdbredo/                A2 PDB-REDO outputs (79 paired entries)
    independent_validation/ G21 independent re-measurement of selected sites
    reproducibility_floor/  isomorphous-pair geometry differences (pair_geometry_donors.csv, B2_MDR_Zn_xray_entries.csv)
  figures/                  legacy v2 figure files, FigS2.png, FigS3_A2_fig_scatter.png
```

## Quick reproduction (tested on clean Python 3.11)

1. Create a clean Python 3.11+ environment and install core dependencies:
   ```bash
   conda create -n adh_zn python=3.11 -y
   conda activate adh_zn
   pip install -r code/requirements.txt
   ```
2. **Core archive tables (Tables 1–4, CSVs):**
   Unpack `data/core_archive/ADH_Zinc_Audit_v1.1.zip`, symlink or copy `ADH_Zinc_Audit/data/` to `ADH_Zinc_Audit/archive/data/`, verify SHA-256 checksums against `ADH_Zinc_Audit/archive/coordinate_manifest.csv` (117/117 mmCIF files), and run:
   ```bash
   python ADH_Zinc_Audit/archive/archive.py
   python ADH_Zinc_Audit/archive/summarize.py
   python ADH_Zinc_Audit/archive/extended_statistics.py
   ```
   This regenerates all 14 archive CSV tables (`archive_coverage.csv`, `archive_zinc_sites.csv`, `paired_archive_geometry.csv`, `paired_archive_summary.csv`, `matched_h51q.csv`, `h51q_angle_decomposition.csv`, `nadh_match_screen.csv`, etc.).
3. **Reproducibility floor (Section 2.2 / 4.4):**
   ```bash
   python code/floor_class_I.py data/reproducibility_floor/pair_geometry_donors.csv data/reproducibility_floor/B2_MDR_Zn_xray_entries.csv
   ```
4. **Submission figures (Figures 1–3, v4):**
   ```bash
   python code/figure_scripts/make_fig1_v4.py
   python code/figure_scripts/make_fig2_v4.py
   python code/figure_scripts/make_fig3_v4.py
   ```
   Outputs `Figure1.{tiff,pdf}`, `Figure2.{tiff,pdf}`, and `Figure3.{tiff,pdf}` are written to the parent directory of `ZENODO_PAKET/`.
5. **Secondary revision analyses (`code/analysis/`, `code/polder/`, `code/common_refine/`, `code/pdbredo/`, `code/si_build/`):**
   - `a1_donors.py` through `a5_misc.py` run directly in a working directory containing `archive_zinc_sites.csv`, `archive.py`, `analyze.py`, and `data/`.
   - `a6_xtal.py`–`a15_common_refine.py`, `map_planes_v2.py`, `build_si_ps.py`, `A2_pdbredo.ipynb`, `polder/runall.sh`, and legacy `v2` figure scripts retain original workstation paths (e.g. `/home/claude/rev/` or `/mnt/user-data/`) for provenance; adjust those paths before re-running. All resulting JSONs, logs, and MTZ/mmCIF files are already archived in `data/`.
   - Polder omit maps (`code/polder/`) require `cctbx-base==2025.11` (conda-forge) and deposited structure factors; common-protocol re-refinement (`code/common_refine/`) requires `servalcat==0.4.142`.

## Files summary

### code/figure_scripts

| File | Status | Role |
|---|---|---|
| `make_fig1_v4.py` | **Submission** | Figure 1 (A: coverage, B: fourth-donor census, C: Zn–donor distances) |
| `make_fig2_v4.py` | **Submission** | Figure 2 (A: paired RMSD by species, B: by fourth catalytic donor class) |
| `make_fig3_v4.py` | **Submission** | Figure 3 (A: H51Q coordination spheres, B: angular RMSD ± MC DPI, C: six angles ± MC DPI) |
| `make_fig1_v3.py`–`make_fig3_v3.py` | Legacy (superseded) | Earlier v3 layout of Figures 1–3 |
| `make_fig1.py`, `make_fig2_zinc_v2.py`, `make_fig3_paired_v2.py`, `make_fig4_angles_v2.py`, `panels.py`, `mk2.py`, `mkpaired.py`, `ang.py` | Legacy (superseded) | Earlier four-figure v2 layout (`figures/Fig1_v2.tiff`–`Fig4_v2.tiff`) |

### code/analysis

| File | What it does | Main output |
|---|---|---|
| `a1_donors.py` | Counts donor atoms and fourth-donor class at each catalytic zinc | Table S20 counts |
| `a2_paired.py` | Paired comparison of entries of the same protein | `paired_nores.json` |
| `a3_geom.py` | τ4, τ4′, angular RMSD, and CCD names of the fourth donor | `si_new.json`, `tau.json`, `ccnames.json` |
| `a4_class.py` | Assigns each entry to a fourth-donor class (Table II donor rows) | `class.json`, `class_table.json`, `entry_class.json` |
| `a5_misc.py` | Glu68 distances and nicotinamide geometry checks | `misc1.json` |
| `a6_xtal.py` | DPI and 20,000-draw Monte Carlo uncertainties (Table IV, Fig. 3) | `xtal.json` |
| `a7.py` | Niggli cell comparison and Zn f′/f″ | Table S9b |
| `a8_pocket.py` | Substrate pocket occupancy | `pocket.json` |
| `a9_packing.py` | Crystal packing near the zinc site | `packing.json` |
| `a10_redo.py` | Geometry on PDB-REDO models of H51Q pair | `redo_geom.json` |
| `a11_within.py` | Within-construct and source-weighted summaries | `within.json` |
| `a12_tests.py` | Clustered statistical tests and mixed models | `tests.json` |
| `a13_structconn.py` | `struct_conn` record check | `structconn.json` |
| `a14_round3.py` | Third revision round checks | `round3.json` |
| `a15_common_refine.py` | Summary of Servalcat common-protocol re-refinement | `common_refine.json` |
| `map_planes_v2.py` | Electron-density plane sections | `figures/FigS2.png` |

## Requirements

See `code/requirements.txt`:

- Python 3.11+ (tested on Python 3.11.18)
- `gemmi==0.7.5`, `numpy>=2.0.0`, `scipy>=1.14.0`, `pandas>=2.2.0`, `statsmodels>=0.14.0`, `matplotlib>=3.9.0`, `pillow>=10.0.0`
- Optional (conda-forge): `cctbx-base==2025.11` (Polder maps), `servalcat==0.4.142` (common-protocol re-refinement)

## License

- **Code:** MIT License (`LICENSE.txt`).
- **Data, tables, figures, and documentation:** Creative Commons Attribution 4.0 International (`LICENSE_DATA.txt`, CC BY 4.0).
- **PDB coordinates:** mmCIF files inside `data/core_archive/ADH_Zinc_Audit_v1.1.zip` (12 November 2026 snapshot) remain subject to the wwPDB Terms of Use.

## Citation

See `CITATION.cff`. Please cite both the companion *Protein Science* article and this Zenodo deposit (https://doi.org/10.5281/zenodo.25305955).

## Version history

- 1.1 (14 December 2026): first public version (manuscript v6).
- 1.2 (15 December 2026): `data/supplementary_v11/` added (duplicate-entry screen, f′ re-refinement of the H51Q pair; Tables S39–S41).
- 1.3 (December 2026): `data/supplementary_v14/` added (round-4 scripts and outputs for Tables S32–S38; full mixed model, Zn–donor distances by class and refinement-program check for Tables S42–S44; site-precision table of Table S34; duplicate-screen results of Table S39 under English names). Files of other, unpublished studies were removed from `data/supplementary_v11/duplicate_entry_screen/`. Matches manuscript v14 and Supporting Information v8. DOI: https://doi.org/10.5281/zenodo.25305955
