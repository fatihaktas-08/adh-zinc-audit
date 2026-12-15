# Zenodo metadata draft (not submitted)

- Reserved DOI: 10.5281/zenodo.25213859 (https://doi.org/10.5281/zenodo.25213859)

- Upload type: Software / Dataset (one record, code and data)
- Title: Catalytic zinc geometry in alcohol dehydrogenase tracks the fourth ligand — code and data archive
- Author: Fatih Aktaş (Düzce University; ORCID 0000-0002-2031-298X)
- Version: 1.2 (Protein Science manuscript v13; submission figures v4)
- Licence: MIT (code, `LICENSE.txt`); CC BY 4.0 (data and documentation, `LICENSE_DATA.txt`), as stated in the manuscript Data availability section
- Keywords: alcohol dehydrogenase; zinc coordination; tetrahedral distortion; metalloprotein structure validation; Protein Data Bank; NADH; crystal-form matching; Polder omit map; PDB-REDO; reproducibility
- Related identifier: is supplement to the *Protein Science* article (DOI added after acceptance)

## Description (about 200 words)

This record contains the code, coordinate snapshot and data behind an audit of catalytic zinc geometry in 117 X-ray structures of equine and human class I alcohol dehydrogenase (ADH) from the Protein Data Bank (12 November 2026 snapshot with SHA-256 manifest). Python scripts based on Gemmi 0.7.5 extract each catalytic and structural zinc site, measure Zn–donor distances, τ4/τ4′ and tetrahedral angular RMSD, and classify the fourth catalytic donor. Further scripts compare paired sites within models, estimate the scatter between isomorphous crystals (`code/floor_class_I.py`), estimate coordinate uncertainty by DPI Monte Carlo sampling, check crystal packing and repeat the paired audit on 79 PDB-REDO models. Polder omit-map outputs (cctbx 2025.11) and Servalcat re-refinements of the crystal-matched H51Q pair (8G41/8G39) are included, among them full re-refinements with zinc f′/f″ terms and refined catalytic zinc occupancy. A metadata screen of the 198 matched crystal pairs for duplicate data entries is also provided. Submission figures are made by `code/figure_scripts/make_fig1_v4.py`–`make_fig3_v4.py`.

Files: `1_code_figures_docs.zip` (code, figures, README, requirements, licences, CITATION.cff), `2_data_main.zip` (site measurements, validation, Polder and PDB-REDO outputs) and `3_data_supplementary_v11.zip` (duplicate-entry screen, H51Q f′ re-refinement, Tables S39–S41). All three unpack into one folder, `adh-zinc-audit/`. Tested on Python 3.11.
