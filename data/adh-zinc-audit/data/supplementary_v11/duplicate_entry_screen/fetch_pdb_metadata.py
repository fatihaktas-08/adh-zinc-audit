#!/usr/bin/env python3
"""Fetch PDB metadata from RCSB GraphQL API for all PDB IDs in 22-ADH-Zink/23-MDR and 24-Zn-Taban."""
from __future__ import annotations

import json
import time
from pathlib import Path

import pandas as pd
import requests

DRIVE = Path("/Users/aktas/Library/CloudStorage/GoogleDrive-aktasnet@gmail.com/Drive'ım")
P22 = DRIVE / "23-MDR-Zn-Audit/03_Veri_ve_Kod/Q11_Q12_Ciktilar/pair_geometry_donors.csv"
P24 = DRIVE / "24-Zn-Taban/03_Veri_ve_Kod/tam/pair_geometry.csv"
OUT_DIR = DRIVE / "24-Zn-Taban/03_Veri_ve_Kod/esdeger_denetimi"
CACHE_PATH = OUT_DIR / "pdb_metadata_cache.json"

QUERY = """
query($ids: [String!]!) {
  entries(entry_ids: $ids) {
    rcsb_id
    struct { title }
    rcsb_accession_info {
      deposit_date
      initial_release_date
    }
    audit_author { name }
    rcsb_primary_citation {
      pdbx_database_id_DOI
      pdbx_database_id_PubMed
      title
      year
    }
    pdbx_deposit_group {
      group_id
      group_type
      group_title
    }
    pdbx_database_related {
      db_name
      db_id
      content_type
      details
    }
    cell {
      length_a
      length_b
      length_c
      angle_alpha
      angle_beta
      angle_gamma
    }
    symmetry {
      space_group_name_H_M
    }
    reflns {
      d_resolution_high
      d_resolution_low
      number_obs
      number_all
      percent_possible_obs
      pdbx_Rmerge_I_obs
      pdbx_redundancy
      pdbx_netI_over_sigmaI
    }
    refine {
      ls_d_res_high
      ls_d_res_low
      ls_number_reflns_obs
      ls_R_factor_R_work
      ls_R_factor_R_free
    }
    diffrn {
      ambient_temp
    }
    diffrn_source {
      pdbx_synchrotron_site
      pdbx_synchrotron_beamline
      pdbx_wavelength_list
    }
    diffrn_detector {
      pdbx_collection_date
      detector
    }
    rcsb_entry_info {
      resolution_combined
      nonpolymer_bound_components
    }
    nonpolymer_entities {
      nonpolymer_comp {
        chem_comp { id }
      }
    }
  }
}
"""


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    df22 = pd.read_csv(P22, usecols=["pdb_a", "pdb_b"])
    df24 = pd.read_csv(P24, usecols=["pdb_a", "pdb_b"])
    all_pdbs = sorted(
        set(df22["pdb_a"].str.upper())
        | set(df22["pdb_b"].str.upper())
        | set(df24["pdb_a"].str.upper())
        | set(df24["pdb_b"].str.upper())
    )
    print(f"Total unique PDB IDs to fetch: {len(all_pdbs)}")

    cache: dict[str, dict] = {}
    if CACHE_PATH.exists():
        cache = json.loads(CACHE_PATH.read_text(encoding="utf-8"))
        print(f"Loaded existing cache with {len(cache)} entries.")

    missing = [p for p in all_pdbs if p not in cache]
    print(f"Missing PDB IDs: {len(missing)}")

    session = requests.Session()
    session.headers.update({"User-Agent": "IDE-36-duplicate-audit/1.0"})

    batch_size = 200
    for i in range(0, len(missing), batch_size):
        batch = missing[i : i + batch_size]
        for attempt in range(4):
            try:
                r = session.post(
                    "https://data.rcsb.org/graphql",
                    json={"query": QUERY, "variables": {"ids": batch}},
                    timeout=60,
                )
                r.raise_for_status()
                payload = r.json()
                if payload.get("errors"):
                    print(f"Warning batch {i}: {payload['errors'][:2]}")
                entries = payload.get("data", {}).get("entries") or []
                for e in entries:
                    if e and e.get("rcsb_id"):
                        cache[e["rcsb_id"].upper()] = e
                break
            except Exception as exc:
                print(f"Batch {i} attempt {attempt+1} failed: {exc}")
                time.sleep(2 * (attempt + 1))
        print(f"Progress: {min(i + batch_size, len(missing))}/{len(missing)} (total cached: {len(cache)})")
        time.sleep(0.15)

    CACHE_PATH.write_text(json.dumps(cache), encoding="utf-8")
    still_missing = [p for p in all_pdbs if p not in cache]
    print(f"Done. Cached: {len(cache)}/{len(all_pdbs)}. Still missing: {len(still_missing)} -> {still_missing[:20]}")


if __name__ == "__main__":
    main()
