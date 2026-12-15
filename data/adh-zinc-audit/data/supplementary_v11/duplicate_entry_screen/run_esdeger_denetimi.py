#!/usr/bin/env python3
"""IDE-36 | 22-ADH-Zink ve 24-Zn-Taban: izomorf ciftlerde esdeger (duplicate) girdi denetimi.

Wlodawer ve ark. (2025, Acta Cryst D 81:170, doi:10.1107/S2059798325001883) olcutlerine
dayali olarak her izomorf cifti PDBx/mmCIF ustverileri (yayin/DOI, deposit grubu,
_pdbx_database_related, _reflns/_refine yansima istatistikleri, hucre parametreleri,
yazarlar, tarihler, ligand bilesimi) uzerinden siniflandirir:
  - bagimsiz_kristal
  - ayni_veri_yeniden_arittirilmis
  - belirsiz

Ardindan esdeger (ve duyarlilikta belirsiz / ayni-yayin) ciftler cikarildiginda
22-ADH-Zink (198 sinif I ADH cifti; ek olarak 23-MDR tum 227 cift) ve
24-Zn-Taban (901 grup, 11.899 grup-cifti, 33.017 bolge cifti) taban degerlerinin
degisimini hesaplar.

Kullanim:
    /opt/homebrew/Caskroom/miniforge/base/envs/bilim/bin/python3 run_esdeger_denetimi.py
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_24 = SCRIPT_DIR.parents[1]
DRIVE = PROJECT_24.parent

P22 = DRIVE / "23-MDR-Zn-Audit/03_Veri_ve_Kod/Q11_Q12_Ciktilar/pair_geometry_donors.csv"
P24 = DRIVE / "24-Zn-Taban/03_Veri_ve_Kod/tam/pair_geometry.csv"
CACHE_PATH = SCRIPT_DIR / "pdb_metadata_cache.json"

SOLVENT_IONS = {
    "HOH", "WAT", "DOD", "ZN", "MG", "CA", "NA", "K", "CL", "SO4", "PO4",
    "ACT", "EDO", "GOL", "PEG", "DMS", "MPD", "FMT", "TRS", "EPE", "MES",
    "CIT", "NO3", "IOD", "BR", "F", "ACE", "NH2", "PGE", "PG4", "1PE",
    "IMD", "UNX", "UNL",
}

REREFINE_RE = re.compile(
    r"\b(re-?refin\w*|redetermin\w*|reprocess\w*|pdb_redo|same\s+data|same\s+diffraction)\b",
    re.I,
)


def weighted_quantile(values: np.ndarray, weights: np.ndarray, q: float) -> float:
    mask = np.isfinite(values) & np.isfinite(weights) & (weights > 0)
    v = values[mask]
    w = weights[mask]
    if len(v) == 0:
        return np.nan
    order = np.argsort(v)
    v = v[order]
    w = w[order]
    cum_w = np.cumsum(w)
    cum_w = (cum_w - 0.5 * w) / cum_w[-1]
    return float(np.interp(q, cum_w, v))


def extract_meta(entry: dict) -> dict:
    cit = entry.get("rcsb_primary_citation") or {}
    acc = entry.get("rcsb_accession_info") or {}
    cell = entry.get("cell") or {}
    reflns = (entry.get("reflns") or [{}])[0] or {}
    refine = (entry.get("refine") or [{}])[0] or {}
    diffrn = (entry.get("diffrn") or [{}])[0] or {}
    src = (entry.get("diffrn_source") or [{}])[0] or {}
    det = (entry.get("diffrn_detector") or [{}])[0] or {}

    dgs = {
        g.get("group_id")
        for g in (entry.get("pdbx_deposit_group") or [])
        if g and g.get("group_id")
    }
    rels = [
        (
            (r.get("db_id") or "").upper(),
            (r.get("content_type") or "").strip().lower(),
            (r.get("details") or "").strip(),
        )
        for r in (entry.get("pdbx_database_related") or [])
        if r and (r.get("db_name") or "").upper() == "PDB"
    ]
    authors = {
        a.get("name", "").strip().lower()
        for a in (entry.get("audit_author") or [])
        if a and a.get("name")
    }
    ligs_all = set()
    for ne in entry.get("nonpolymer_entities") or []:
        cid = ((ne or {}).get("nonpolymer_comp") or {}).get("chem_comp", {}).get("id")
        if cid:
            ligs_all.add(cid.upper())
    ligs_core = ligs_all - SOLVENT_IONS

    site = (src.get("pdbx_synchrotron_site") or "").strip().upper()
    bl = (src.get("pdbx_synchrotron_beamline") or "").strip().upper()

    return {
        "title": (entry.get("struct") or {}).get("title") or "",
        "doi": (cit.get("pdbx_database_id_DOI") or "").strip().lower(),
        "pmid": cit.get("pdbx_database_id_PubMed"),
        "cit_year": cit.get("year"),
        "dep_date": (acc.get("deposit_date") or "")[:10],
        "rel_date": (acc.get("initial_release_date") or "")[:10],
        "dgs": dgs,
        "rels": rels,
        "authors": authors,
        "a": cell.get("length_a"),
        "b": cell.get("length_b"),
        "c": cell.get("length_c"),
        "al": cell.get("angle_alpha"),
        "be": cell.get("angle_beta"),
        "ga": cell.get("angle_gamma"),
        "d_high": reflns.get("d_resolution_high"),
        "d_low": reflns.get("d_resolution_low"),
        "n_obs": reflns.get("number_obs"),
        "n_all": reflns.get("number_all"),
        "comp": reflns.get("percent_possible_obs"),
        "rmerge": reflns.get("pdbx_Rmerge_I_obs"),
        "ref_nobs": refine.get("ls_number_reflns_obs"),
        "ref_dhigh": refine.get("ls_d_res_high"),
        "rwork": refine.get("ls_R_factor_R_work"),
        "rfree": refine.get("ls_R_factor_R_free"),
        "temp": diffrn.get("ambient_temp"),
        "beamline": f"{site}:{bl}" if (site or bl) else "",
        "coll_date": (det.get("pdbx_collection_date") or "")[:10],
        "ligs_all": ligs_all,
        "ligs_core": ligs_core,
    }


def evaluate_pair(pa: str, pb: str, mld: float, mad: float, meta: dict[str, dict]) -> dict:
    ma, mb = meta[pa], meta[pb]

    rel_hits = [r for r in ma["rels"] if r[0] == pb] + [r for r in mb["rels"] if r[0] == pa]
    direct_rel = len(rel_hits) > 0
    rel_types = sorted({r[1] for r in rel_hits if r[1]})
    rel_rerefine = any(
        r[1] in {"re-refinement", "split", "ensemble"} or bool(REREFINE_RE.search(r[2]))
        for r in rel_hits
    )
    title_rerefine = bool(REREFINE_RE.search(ma["title"])) or bool(REREFINE_RE.search(mb["title"]))
    is_pandda = ("pandda" in ma["title"].lower()) or ("pandda" in mb["title"].lower())

    same_dg = bool(ma["dgs"] & mb["dgs"])
    same_doi = bool(ma["doi"] and ma["doi"] == mb["doi"])
    same_pmid = bool(ma["pmid"] and ma["pmid"] == mb["pmid"])
    same_pub = same_doi or same_pmid
    same_dep = bool(ma["dep_date"] and ma["dep_date"] == mb["dep_date"])
    same_coll = bool(ma["coll_date"] and ma["coll_date"] == mb["coll_date"])
    jacc_auth = len(ma["authors"] & mb["authors"]) / max(1, len(ma["authors"] | mb["authors"]))
    same_auth = jacc_auth >= 0.5
    same_ligs = ma["ligs_core"] == mb["ligs_core"]

    exact_cell = (
        ma["a"] is not None
        and mb["a"] is not None
        and abs(ma["a"] - mb["a"]) < 1e-6
        and abs(ma["b"] - mb["b"]) < 1e-6
        and abs(ma["c"] - mb["c"]) < 1e-6
        and abs(ma["al"] - mb["al"]) < 1e-6
        and abs(ma["be"] - mb["be"]) < 1e-6
        and abs(ma["ga"] - mb["ga"]) < 1e-6
    )

    na = ma["n_obs"] if ma["n_obs"] is not None else ma["ref_nobs"]
    nb = mb["n_obs"] if mb["n_obs"] is not None else mb["ref_nobs"]
    missing_reflns = (na is None) or (nb is None)

    exact_nobs = False
    for va in (ma["n_obs"], ma["ref_nobs"]):
        for vb in (mb["n_obs"], mb["ref_nobs"]):
            if va is not None and vb is not None and va >= 500 and va == vb:
                exact_nobs = True

    rel_nobs_diff = abs(na - nb) / max(na, nb) if (na and nb and max(na, nb) > 0) else np.nan

    ref_nobs_divergent = False
    if ma["ref_nobs"] and mb["ref_nobs"]:
        if abs(ma["ref_nobs"] - mb["ref_nobs"]) / max(ma["ref_nobs"], mb["ref_nobs"]) > 0.05:
            ref_nobs_divergent = True

    da_h = ma["d_high"] if ma["d_high"] is not None else ma["ref_dhigh"]
    db_h = mb["d_high"] if mb["d_high"] is not None else mb["ref_dhigh"]
    dhigh_diff = abs(da_h - db_h) if (da_h is not None and db_h is not None) else np.nan
    dhigh_close_02 = np.isnan(dhigh_diff) or dhigh_diff <= 0.02
    dhigh_close_01 = (not np.isnan(dhigh_diff)) and dhigh_diff <= 0.01
    dhigh_close_15 = np.isnan(dhigh_diff) or dhigh_diff <= 0.15

    exact_rmerge = (
        ma["rmerge"] is not None
        and mb["rmerge"] is not None
        and abs(ma["rmerge"] - mb["rmerge"]) < 1e-6
    )
    exact_comp = (
        ma["comp"] is not None
        and mb["comp"] is not None
        and abs(ma["comp"] - mb["comp"]) < 1e-6
    )
    close_rmerge = (
        ma["rmerge"] is not None
        and mb["rmerge"] is not None
        and abs(ma["rmerge"] - mb["rmerge"]) <= 0.001
    )
    close_comp = (
        ma["comp"] is not None
        and mb["comp"] is not None
        and abs(ma["comp"] - mb["comp"]) <= 0.1
    )
    both_stats_missing = (ma["rmerge"] is None or mb["rmerge"] is None) and (
        ma["comp"] is None or mb["comp"] is None
    )

    # Hierarchical classification
    if rel_rerefine:
        sinif, kural = "ayni_veri_yeniden_arittirilmis", "R1_pdbx_related_rerefinement"
    elif title_rerefine and (exact_cell or ((not np.isnan(rel_nobs_diff)) and rel_nobs_diff <= 0.02)):
        sinif, kural = "ayni_veri_yeniden_arittirilmis", "R1b_title_rerefinement_and_cell_or_reflns"
    elif exact_nobs and dhigh_close_02 and (exact_cell or exact_rmerge or exact_comp):
        if (not same_ligs) and ref_nobs_divergent:
            sinif, kural = "belirsiz", "U4a_exact_nobs_header_conflict_diff_lig"
        else:
            sinif, kural = "ayni_veri_yeniden_arittirilmis", "R2a_exact_nobs_and_cell_or_stats"
    elif (
        (not np.isnan(rel_nobs_diff))
        and rel_nobs_diff <= 0.005
        and dhigh_close_01
        and (
            (close_rmerge and close_comp)
            or (exact_cell and same_ligs and (close_rmerge or close_comp or both_stats_missing))
        )
    ):
        sinif, kural = "ayni_veri_yeniden_arittirilmis", "R2b_near_exact_reflns_and_stats_or_cell"
    elif exact_rmerge and exact_comp and dhigh_close_01 and (exact_cell or mld <= 0.001) and same_ligs:
        sinif, kural = "ayni_veri_yeniden_arittirilmis", "R2c_exact_rmerge_comp_same_lig_cell"
    elif missing_reflns and (
        exact_cell or (mld <= 0.0005 and mad <= 0.05 and (same_pub or same_auth))
    ):
        sinif, kural = "belirsiz", "U1_missing_reflns_exact_or_tight_cell"
    elif (
        same_coll
        and same_ligs
        and (same_pub or same_auth or same_dg)
        and mld <= 0.005
        and dhigh_close_15
        and not is_pandda
    ):
        sinif, kural = "belirsiz", "U2_same_coll_date_same_lig_possible_same_crystal"
    elif exact_cell and same_ligs and (same_pub or same_dg or same_auth):
        sinif, kural = "belirsiz", "U3_exact_cell_same_lig_same_provenance"
    elif (
        (not np.isnan(rel_nobs_diff))
        and rel_nobs_diff <= 0.005
        and dhigh_close_01
        and same_ligs
        and (same_pub or same_auth)
    ):
        sinif, kural = "belirsiz", "U4b_near_exact_reflns_same_lig_same_provenance"
    else:
        sinif, kural = "bagimsiz_kristal", "I_independent_crystal"

    return {
        "pdb_a": pa,
        "pdb_b": pb,
        "sinif": sinif,
        "kural": kural,
        "same_doi": same_doi,
        "same_pmid": same_pmid,
        "same_pub": same_pub,
        "same_deposit_group": same_dg,
        "direct_pdbx_related": direct_rel,
        "pdbx_related_types": ";".join(rel_types),
        "exact_cell": exact_cell,
        "max_length_dev": round(float(mld), 6),
        "max_angle_dev": round(float(mad), 4),
        "n_obs_a": na,
        "n_obs_b": nb,
        "exact_nobs": exact_nobs,
        "rel_nobs_diff": round(float(rel_nobs_diff), 6) if np.isfinite(rel_nobs_diff) else np.nan,
        "d_high_a": da_h,
        "d_high_b": db_h,
        "rmerge_a": ma["rmerge"],
        "rmerge_b": mb["rmerge"],
        "comp_a": ma["comp"],
        "comp_b": mb["comp"],
        "author_jaccard": round(float(jacc_auth), 4),
        "same_dep_date": same_dep,
        "same_coll_date": same_coll,
        "dep_date_a": ma["dep_date"],
        "dep_date_b": mb["dep_date"],
        "coll_date_a": ma["coll_date"],
        "coll_date_b": mb["coll_date"],
        "temp_a": ma["temp"],
        "temp_b": mb["temp"],
        "same_core_ligands": same_ligs,
        "is_pandda": is_pandda,
        "title_a": ma["title"][:120],
        "title_b": mb["title"][:120],
    }


def summarize_geometry(df: pd.DataFrame, dataset: str, filter_label: str) -> dict:
    d = df.dropna(subset=["abs_dmin"])
    a = df.dropna(subset=["abs_ang"])
    t = df.dropna(subset=["abs_tau4"])

    out = {
        "veri_seti": dataset,
        "filtre": filter_label,
        "n_grup": int(d["group_id"].nunique()),
        "n_grup_4koord": int(a["group_id"].nunique()),
        "n_cift_grup": int(d.groupby(["group_id", "pdb_a", "pdb_b"]).ngroups),
        "n_cift_benzersiz": int(d.groupby(["pdb_a", "pdb_b"]).ngroups),
        "n_bolge_cifti": int(len(d)),
        "n_bolge_cifti_4koord": int(len(a)),
    }

    if len(d) > 0:
        v = d["abs_dmin"].to_numpy(dtype=float)
        w = 1.0 / d.groupby("group_id")["abs_dmin"].transform("size").to_numpy(dtype=float)
        out["dmin_bolge_medyan_A"] = round(float(np.median(v)), 4)
        out["dmin_bolge_p95_A"] = round(float(np.quantile(v, 0.95)), 4)
        out["dmin_grup_medyan_A"] = round(float(d.groupby("group_id")["abs_dmin"].median().median()), 4)
        out["dmin_grup_p95_A"] = round(weighted_quantile(v, w, 0.95), 4)
    else:
        for k in ["dmin_bolge_medyan_A", "dmin_bolge_p95_A", "dmin_grup_medyan_A", "dmin_grup_p95_A"]:
            out[k] = np.nan

    if len(a) > 0:
        va = a["abs_ang"].to_numpy(dtype=float)
        wa = 1.0 / a.groupby("group_id")["abs_ang"].transform("size").to_numpy(dtype=float)
        out["ang_bolge_medyan_deg"] = round(float(np.median(va)), 4)
        out["ang_bolge_p95_deg"] = round(float(np.quantile(va, 0.95)), 4)
        out["ang_grup_medyan_deg"] = round(float(a.groupby("group_id")["abs_ang"].median().median()), 4)
        out["ang_grup_p95_deg"] = round(weighted_quantile(va, wa, 0.95), 4)
    else:
        for k in ["ang_bolge_medyan_deg", "ang_bolge_p95_deg", "ang_grup_medyan_deg", "ang_grup_p95_deg"]:
            out[k] = np.nan

    if len(t) > 0:
        vt = t["abs_tau4"].to_numpy(dtype=float)
        out["tau4_bolge_medyan"] = round(float(np.median(vt)), 4)
        out["tau4_grup_medyan"] = round(float(t.groupby("group_id")["abs_tau4"].median().median()), 4)
    else:
        out["tau4_bolge_medyan"] = np.nan
        out["tau4_grup_medyan"] = np.nan

    return out


def main() -> None:
    raw_cache = json.loads(CACHE_PATH.read_text(encoding="utf-8"))
    meta = {k.upper(): extract_meta(v) for k, v in raw_cache.items()}

    df22_all = pd.read_csv(P22)
    df22_all["pdb_a"] = df22_all["pdb_a"].str.upper()
    df22_all["pdb_b"] = df22_all["pdb_b"].str.upper()
    df22_all["abs_dmin"] = df22_all["diff_min_distance"].abs()
    df22_all["abs_ang"] = df22_all["diff_angular_rmsd"].abs()
    df22_all["abs_tau4"] = df22_all["diff_tau4"].abs()
    df22_adh1 = df22_all[df22_all["uniprot"].isin(["P00327", "P00325"])].copy()

    df24 = pd.read_csv(P24)
    df24["pdb_a"] = df24["pdb_a"].str.upper()
    df24["pdb_b"] = df24["pdb_b"].str.upper()
    df24["abs_dmin"] = df24["diff_min_distance"].abs()
    df24["abs_ang"] = df24["diff_angular_rmsd"].abs()
    df24["abs_tau4"] = df24["diff_tau4"].abs()

    # Classify all unique pairs across both datasets once
    all_pairs = (
        pd.concat(
            [
                df22_all[["pdb_a", "pdb_b", "max_length_dev", "max_angle_dev"]],
                df24[["pdb_a", "pdb_b", "max_length_dev", "max_angle_dev"]],
            ],
            ignore_index=True,
        )
        .drop_duplicates(subset=["pdb_a", "pdb_b"])
        .reset_index(drop=True)
    )

    records = [
        evaluate_pair(pa, pb, mld, mad, meta)
        for pa, pb, mld, mad in all_pairs.itertuples(index=False)
    ]
    cls_df = pd.DataFrame(records)

    # Merge onto 22-ADH-Zink (198 pairs), 23-MDR (227 pairs), and 24-Zn-Taban (11,899 group-pairs)
    p22_adh_tbl = (
        df22_adh1[["group_id", "uniprot", "entry", "pdb_a", "pdb_b"]]
        .drop_duplicates(subset=["group_id", "pdb_a", "pdb_b"])
        .merge(cls_df, on=["pdb_a", "pdb_b"], how="left")
    )
    p22_all_tbl = (
        df22_all[["group_id", "uniprot", "entry", "pdb_a", "pdb_b"]]
        .drop_duplicates(subset=["group_id", "pdb_a", "pdb_b"])
        .merge(cls_df, on=["pdb_a", "pdb_b"], how="left")
    )
    p24_tbl = (
        df24[["group_id", "uniprot", "entry", "pdb_a", "pdb_b"]]
        .drop_duplicates(subset=["group_id", "pdb_a", "pdb_b"])
        .merge(cls_df, on=["pdb_a", "pdb_b"], how="left")
    )

    p22_adh_tbl.to_csv(SCRIPT_DIR / "cift_siniflandirma_22_adh.csv", index=False)
    p22_all_tbl.to_csv(SCRIPT_DIR / "cift_siniflandirma_23_mdr_tam.csv", index=False)
    p24_tbl.to_csv(SCRIPT_DIR / "cift_siniflandirma_24_zn_taban.csv", index=False)

    p24_flagged = p24_tbl[p24_tbl["sinif"] != "bagimsiz_kristal"].drop_duplicates(
        subset=["pdb_a", "pdb_b"]
    )
    p24_flagged.to_csv(SCRIPT_DIR / "esdeger_ve_belirsiz_24_ozet.csv", index=False)

    # Merge classification onto site-pair dataframes
    m22_adh = df22_adh1.merge(
        cls_df[["pdb_a", "pdb_b", "sinif", "kural", "same_pub", "same_deposit_group"]],
        on=["pdb_a", "pdb_b"],
        how="left",
    )
    m22_all = df22_all.merge(
        cls_df[["pdb_a", "pdb_b", "sinif", "kural", "same_pub", "same_deposit_group"]],
        on=["pdb_a", "pdb_b"],
        how="left",
    )
    m24 = df24.merge(
        cls_df[["pdb_a", "pdb_b", "sinif", "kural", "same_pub", "same_deposit_group"]],
        on=["pdb_a", "pdb_b"],
        how="left",
    )

    summary_rows = []
    for ds_name, mdf in [
        ("22-ADH-Zink (Sinif I ADH)", m22_adh),
        ("23-MDR (Tum)", m22_all),
        ("24-Zn-Taban (Tam)", m24),
    ]:
        summary_rows.append(summarize_geometry(mdf, ds_name, "Tum_ciftler"))
        summary_rows.append(
            summarize_geometry(
                mdf[mdf["sinif"] != "ayni_veri_yeniden_arittirilmis"],
                ds_name,
                "Haric_ayni_veri",
            )
        )
        summary_rows.append(
            summarize_geometry(
                mdf[mdf["sinif"] == "bagimsiz_kristal"],
                ds_name,
                "Yalniz_bagimsiz_kristal",
            )
        )
        summary_rows.append(
            summarize_geometry(
                mdf[
                    (mdf["sinif"] == "bagimsiz_kristal")
                    & (~mdf["same_pub"])
                    & (~mdf["same_deposit_group"])
                ],
                ds_name,
                "Duyarlilik_farkli_yayin_ve_grup",
            )
        )

    summary_df = pd.DataFrame(summary_rows)
    summary_df.to_csv(SCRIPT_DIR / "taban_karsilastirma_ozet.csv", index=False)

    # Print clean summary to stdout
    print("=== SINIFLANDIRMA DAGILIMI ===")
    for label, tbl in [
        ("22-ADH-Zink (198 cift)", p22_adh_tbl),
        ("23-MDR Tum (227 cift)", p22_all_tbl),
        ("24-Zn-Taban (grup-cifti: 11.899)", p24_tbl),
        ("24-Zn-Taban (benzersiz PDB cifti: 10.436)", p24_tbl.drop_duplicates(subset=["pdb_a", "pdb_b"])),
    ]:
        print(f"\n{label}:")
        vc = tbl["sinif"].value_counts()
        for k, v in vc.items():
            print(f"  {k}: {v} ({100*v/len(tbl):.2f}%)")
        print("  Kurallar:", tbl["kural"].value_counts().to_dict())

    print("\n=== TABAN DEGERLERI KARSILASTIRMASI ===")
    pd.set_option("display.max_columns", 30)
    pd.set_option("display.width", 220)
    print(summary_df.to_string(index=False))


if __name__ == "__main__":
    main()
