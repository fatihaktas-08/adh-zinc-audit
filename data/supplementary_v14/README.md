# data/supplementary_v14 (archive version 1.3)

Outputs and scripts added for manuscript v14 (Protein Science submission) and Supporting Information v8.

| Folder / file | Supporting Information item | Contents |
|---|---|---|
| `round5_tables_S42_S44/` | Tables S42, S43, S44 | `tur5_extra_analyses.py` (full crossed mixed model, Zn–donor distances by fourth-donor class, refinement program of each entry) and its outputs (`tur5_results.json`, `mixedlm_full_params.csv`, `zn_donor_distance_by_class.csv`, `zn_donor_distance_entries.csv`, `refinement_program_by_class.csv`) |
| `round4_tables_S32_S38/` | Tables S32–S38 | Coenzyme-by-class analysis, mixed models, DPI noise reference, B-factor precision, angle decomposition, crystal-form and bookkeeping checks, PDB-REDO databank R-free/B-model table, f′ test; scripts `tur4_*.py`, run order in `run_all_tur4.sh` |
| `site_precision_80_entries_x2_sites.csv` | Table S34 | Zn and donor B factors and occupancies of both sites in the 80 paired entries |
| `duplicate_screen_table_S39/` | Tables S39–S40 | Classification of the 198 matched class I ADH entry pairs (separate crystal / same-data re-refinement / unresolved) and the reproducibility scale by pair set |

## Reproducing Tables S42–S44

```
pip install -r code/requirements.txt          # gemmi 0.7.5, pandas, numpy, scipy, statsmodels
unzip data/core_archive/ADH_Zinc_Audit_v1.1.zip
python data/supplementary_v14/round5_tables_S42_S44/tur5_extra_analyses.py ADH_Zinc_Audit out/
```

Results were produced with Python 3.11, statsmodels 0.15.0 and gemmi 0.7.5; bootstrap seed 20261112, 20,000 draws.

## Notes

- The round-4 scripts take the core-archive folder and an output folder as their first two arguments; the default paths written in the scripts refer to the author's machine and should be overridden.
- The duplicate-screen classification rules (R1–R2 same-data rules, U1–U4 unresolved rules) are listed in the notes to Tables S39 and S40 of the Supporting Information.
- Version 1.3 removes from `data/supplementary_v11/duplicate_entry_screen/` the files of other, unpublished studies that version 1.2 contained by mistake; the class I ADH results are kept here under English names.
