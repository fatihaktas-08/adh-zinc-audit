# Catalytic zinc distortion in class I alcohol dehydrogenase structures is associated with the fourth ligand: an archive audit with crystal-matched reduced-coenzyme complexes — analysis archive

This archive (`ZENODO_PAKET/`) holds the code, 12 November 2026 coordinate snapshot, intermediate outputs, validation data, and submission figure scripts for the manuscript:

> Aktaş, F. *Catalytic zinc distortion in class I alcohol dehydrogenase structures is associated with the fourth ligand: an archive audit with crystal-matched reduced-coenzyme complexes.* Submitted to *Protein Science* (manuscript v6).

No new experimental structures are reported. All coordinates analysed here are public Protein Data Bank entries; this archive fixes the 12 November 2026 snapshot (117 X-ray mmCIF files with SHA-256 checksums), the code applied to it, and every output quoted in the manuscript.

## Contents (`ZENODO_PAKET/`)

| Path | Contents |
|---|---|
| `README.md`, `ZENODO_METADATA.md`, `CITATION.cff` | Reproduction instructions, deposit metadata, CFF 1.2.0 citation |
| `LICENSE.txt`, `LICENSE_DATA.txt` | MIT licence (code) and CC BY 4.0 notice (data and documentation) |
| `code/requirements.txt` | Python >=3.11 dependencies (verified on clean Python 3.11.18) |
| `code/floor_class_I.py` | Isomorphous-crystal reproducibility floor (Section 2.2, 4.4) |
| `code/figure_scripts/` | **Submission figures = `make_fig1_v4.py`, `make_fig2_v4.py`, `make_fig3_v4.py`** (plus legacy v2/v3 scripts retained for provenance) |
| `code/analysis/` | Revision analysis scripts `a1_donors.py`–`a15_common_refine.py`, `map_planes_v2.py` |
| `code/polder/`, `code/common_refine/`, `code/pdbredo/`, `code/si_build/` | Polder omit-map scripts, Servalcat re-refinement script, PDB-REDO notebook, SI table builder |
| `data/core_archive/ADH_Zinc_Audit_v1.1.zip` | 117 mmCIF coordinate snapshot (`data/`), SHA-256 manifest, core pipeline (`archive/`, `revision/`), and CSV tables |
| `data/analysis_json/` | JSON outputs of `a1`–`a15` (including `class_table.json`, `entry_class.json`, `xtal.json`) |
| `data/polder/`, `data/common_refine/`, `data/pdbredo/` | Polder logs and `.mtz` files, Servalcat logs and `.mmcif` models, 79-entry PDB-REDO outputs |
| `data/independent_validation/`, `data/reproducibility_floor/` | G21 independent verification tables and isomorphous-pair floor inputs |
| `figures/` | Legacy v2 TIFFs, `FigS2.png`, `FigS3_A2_fig_scatter.png` |

## Reproducing the analysis

1. Install Python 3.11+ and run `pip install -r ZENODO_PAKET/code/requirements.txt`.
2. Unpack `ZENODO_PAKET/data/core_archive/ADH_Zinc_Audit_v1.1.zip`, link `ADH_Zinc_Audit/data/` into `ADH_Zinc_Audit/archive/data/`, verify the 117 SHA-256 checksums against `ADH_Zinc_Audit/archive/coordinate_manifest.csv`, and run `archive/archive.py`, `archive/summarize.py`, and `archive/extended_statistics.py` to regenerate all 14 archive CSV tables (Tables I–IV).
3. Run `python ZENODO_PAKET/code/floor_class_I.py ZENODO_PAKET/data/reproducibility_floor/pair_geometry_donors.csv ZENODO_PAKET/data/reproducibility_floor/B2_MDR_Zn_xray_entries.csv` to reproduce the reproducibility floor.
4. Run `make_fig1_v4.py`, `make_fig2_v4.py`, and `make_fig3_v4.py` (`submission figures = *_v4.py`) to regenerate `Figure1`–`Figure3` (600 dpi RGB LZW TIFF and vector PDF).

See `ZENODO_PAKET/README.md` for full details on secondary revision scripts and optional `cctbx`/`servalcat` runs.

## Access date

The coordinate snapshot was taken on 12 November 2026 (UniProt P00327 annotation date 4 November 2026). Protein Data Bank entries are revised over time; the snapshot fixes the version analysed.

## Licence

Code: MIT (`ZENODO_PAKET/LICENSE.txt`). Data and documentation: CC BY 4.0 (`ZENODO_PAKET/LICENSE_DATA.txt`). Protein Data Bank coordinates archived inside `ADH_Zinc_Audit_v1.1.zip` remain subject to the wwPDB Terms of Use.

## Citation

Please cite the *Protein Science* article and this deposit (see `ZENODO_PAKET/CITATION.cff`):

> Aktaş, F. (2026). Analysis archive for "Catalytic zinc distortion in class I alcohol dehydrogenase structures is associated with the fourth ligand: an archive audit with crystal-matched reduced-coenzyme complexes". Zenodo. https://doi.org/10.5281/zenodo.25213859

## Contact

Fatih Aktaş, Düzce University, fatihaktas@duzce.edu.tr, ORCID 0000-0002-2031-298X
