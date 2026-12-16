#!/usr/bin/env python3
"""
Tur 4 Archive Analyses - Sections A & B (Items 1-8)
Seed: 20261112 (for all bootstraps, B = 20,000)
"""
import os, sys, csv, json, math, collections
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import mannwhitneyu, kruskal

CORE = sys.argv[1] if len(sys.argv) > 1 else "/Users/aktas/.gemini/antigravity/brain/9d4d4177-17ff-4669-b83d-05d14b55ff67/scratch/audit_core/ADH_Zinc_Audit"
OUTDIR = sys.argv[2] if len(sys.argv) > 2 else "/Users/aktas/.gemini/antigravity/brain/9d4d4177-17ff-4669-b83d-05d14b55ff67/scratch/tur4_out"
os.makedirs(OUTDIR, exist_ok=True)

SEED = 20261112
B_BOOT = 20000

# Load S25 (80 paired entries) and archive_zinc_sites.csv
s25 = json.load(open(os.path.join(CORE, "analysis_2026_12/S25.json")))
arch_rows = list(csv.DictReader(open(os.path.join(CORE, "archive/archive_zinc_sites.csv"))))
paired_nores = json.load(open(os.path.join(CORE, "out/paired_nores.json")))

# Build metadata per pdb_id from archive_zinc_sites.csv
meta = {}
for r in arch_rows:
    p = r["pdb_id"]
    if p not in meta:
        meta[p] = {
            "uniprot": r["uniprot"],
            "construct_full": r["construct"],
            "resolution": float(r["resolution"]),
            "spacegroup": r["spacegroup"].strip(),
            "cell": [float(x) for x in r["cell"].split("|")],
            "cofactor_ccd": set(),
            "cofactor": set(),
            "doi": r["doi"].strip(),
            "pmid": r["pmid"].strip(),
            "citation": r["citation"].strip(),
        }
    if r["cofactor_ccd"].strip():
        meta[p]["cofactor_ccd"].add(r["cofactor_ccd"].strip())
    if r["cofactor"].strip():
        meta[p]["cofactor"].add(r["cofactor"].strip())

def classify_coenzyme(ccd_set):
    if not ccd_set:
        return "apo", "apo"
    ccd_str = "|".join(sorted(ccd_set))
    if ccd_set <= {"NAD", "NAJ"}:
        return ccd_str, "NAD/NAJ"
    elif ccd_set == {"NAI"}:
        return ccd_str, "NAI"
    else:
        return ccd_str, "ADP-ribose/other"

# Build master 80-entry dataframe using exact unrounded diffs from paired_nores.json
# and also keep S25 rounded diff for verification
records = []
for row in s25:
    pdb, uniprot, con8, src_raw, src_status, cls, res_s, d_s25 = row
    m = meta[pdb]
    ccd_str, coenz_grp = classify_coenzyme(m["cofactor_ccd"])
    d_exact = float(paired_nores[pdb]["diff"])
    cat_exact = float(paired_nores[pdb]["cat"])
    str_exact = float(paired_nores[pdb]["str"])
    src_norm = src_raw.lower() if src_raw not in ("", "Unresolved") else "unresolved"
    records.append({
        "pdb_id": pdb,
        "uniprot": uniprot,
        "construct": con8,
        "construct_full": m["construct_full"],
        "source_raw": src_raw,
        "source_one": src_norm,
        "source_sep": src_norm if src_norm != "unresolved" else f"unres_{pdb}",
        "source_status": src_status,
        "donor_class": cls,
        "resolution": float(res_s),
        "diff_s25": float(d_s25),
        "diff": d_exact,
        "cat_rms": cat_exact,
        "str_rms": str_exact,
        "cofactor_ccd": ccd_str,
        "coenzyme_group": coenz_grp,
        "spacegroup": m["spacegroup"],
        "cell_a": m["cell"][0], "cell_b": m["cell"][1], "cell_c": m["cell"][2],
        "cell_alpha": m["cell"][3], "cell_beta": m["cell"][4], "cell_gamma": m["cell"][5],
    })

df = pd.DataFrame(records)
assert len(df) == 80
df.to_csv(os.path.join(OUTDIR, "table_S25_with_coenzyme.csv"), index=False)

out = {}

# =====================================================================
# ITEM 1: Coenzyme summary on 80 entries
# =====================================================================
print("=== ITEM 1: Coenzyme CCD codes (80 entries) ===")
print(df.groupby(["coenzyme_group", "cofactor_ccd"]).size())
apo_entries = df[df["coenzyme_group"] == "apo"][["pdb_id", "donor_class", "resolution", "diff"]].to_dict("records")
apr_entries = df[df["coenzyme_group"] == "ADP-ribose/other"][["pdb_id", "donor_class", "cofactor_ccd", "resolution", "diff"]].to_dict("records")
print("Apo entries:", apo_entries)
print("ADP-ribose/other entries:", apr_entries)
out["item1"] = {
    "counts_by_group": df["coenzyme_group"].value_counts().to_dict(),
    "counts_by_ccd": df["cofactor_ccd"].value_counts().to_dict(),
    "apo_entries": apo_entries,
    "apr_entries": apr_entries,
}

# =====================================================================
# ITEM 2: Class x Coenzyme cross-tab (entries and constructs) + NADH subset
# =====================================================================
print("\n=== ITEM 2: Class x Coenzyme cross-tab ===")
classes = ["Alcohol", "Amide", "Water", "Other"]
coenzs = ["NAD/NAJ", "NAI", "ADP-ribose/other", "apo"]
crosstab_rows = []
for cl in classes:
    for cg in coenzs:
        sub = df[(df["donor_class"] == cl) & (df["coenzyme_group"] == cg)]
        n_ent = len(sub)
        n_con = sub["construct"].nunique()
        med_d = float(sub["diff"].median()) if n_ent > 0 else None
        con_med = float(sub.groupby("construct")["diff"].median().median()) if n_ent > 0 else None
        crosstab_rows.append({
            "donor_class": cl, "coenzyme_group": cg,
            "n_entries": n_ent, "n_constructs": n_con,
            "entry_median_diff": round(med_d, 2) if med_d is not None else None,
            "construct_median_diff": round(con_med, 2) if con_med is not None else None,
            "pdbs": ",".join(sorted(sub["pdb_id"].tolist()))
        })
ct_df = pd.DataFrame(crosstab_rows)
ct_df.to_csv(os.path.join(OUTDIR, "item2_class_x_coenzyme.csv"), index=False)
print(ct_df[ct_df["n_entries"] > 0][["donor_class", "coenzyme_group", "n_entries", "n_constructs", "entry_median_diff", "construct_median_diff"]])

# NADH (NAI) subset comparison: Alcohol vs Amide vs Water
nai = df[df["coenzyme_group"] == "NAI"]
print("\nNADH (NAI) subset (n=%d entries, %d constructs):" % (len(nai), nai["construct"].nunique()))
nai_stats = {}
for cl in ["Alcohol", "Amide", "Water"]:
    sub = nai[nai["donor_class"] == cl]
    vals = sorted(sub["diff"].tolist())
    con_meds = sub.groupby("construct")["diff"].median().tolist()
    nai_stats[cl] = {
        "n_entries": len(sub),
        "n_constructs": sub["construct"].nunique(),
        "entry_median": round(float(np.median(vals)), 2),
        "entry_min": round(float(min(vals)), 2),
        "entry_max": round(float(max(vals)), 2),
        "construct_median": round(float(np.median(con_meds)), 2),
        "pdbs": sorted(sub["pdb_id"].tolist()),
        "diffs": [round(float(x), 2) for x in vals]
    }
    print(f"  NAI-{cl}: n={len(sub)} ({sub['construct'].nunique()} constructs), entry median={nai_stats[cl]['entry_median']:.2f} (range {nai_stats[cl]['entry_min']:.2f}-{nai_stats[cl]['entry_max']:.2f}), construct median={nai_stats[cl]['construct_median']:.2f}")
mw_nai_am_al = mannwhitneyu(nai[nai["donor_class"]=="Amide"]["diff"], nai[nai["donor_class"]=="Alcohol"]["diff"])
print(f"  NAI Amide vs Alcohol MW U={mw_nai_am_al.statistic:.1f}, p={mw_nai_am_al.pvalue:.4g}")
nai_stats["mw_amide_vs_alcohol"] = {"U": float(mw_nai_am_al.statistic), "p": float(mw_nai_am_al.pvalue)}
out["item2"] = {"crosstab": crosstab_rows, "nai_subset": nai_stats}

# =====================================================================
# ITEM 3: Verify 6XT2, 7JQA, 7K35 (NADH-alcohol) vs remaining 42 alcohol
# =====================================================================
print("\n=== ITEM 3: NADH-alcohol vs remaining 42 alcohol ===")
alc = df[df["donor_class"] == "Alcohol"]
alc_nai = alc[alc["coenzyme_group"] == "NAI"].sort_values("pdb_id")
alc_rem = alc[alc["coenzyme_group"] != "NAI"]
print("NADH-alcohol entries:")
for _, r in alc_nai.iterrows():
    print(f"  {r['pdb_id']}: diff={r['diff']:.4f} (rounded {r['diff']:.2f}), s25={r['diff_s25']:.2f}, res={r['resolution']}, ccd={r['cofactor_ccd']}")
print(f"Remaining alcohol: n={len(alc_rem)}, constructs={alc_rem['construct'].nunique()}, median={alc_rem['diff'].median():.4f} (rounded {alc_rem['diff'].median():.2f}), s25_median={alc_rem['diff_s25'].median():.4f}")
print(f"All 45 alcohol: median={alc['diff'].median():.4f} (rounded {alc['diff'].median():.2f}), construct median={alc.groupby('construct')['diff'].median().median():.4f}")
out["item3"] = {
    "nadh_alcohol": alc_nai[["pdb_id", "diff", "diff_s25", "resolution", "cofactor_ccd"]].to_dict("records"),
    "remaining_n": len(alc_rem),
    "remaining_constructs": int(alc_rem["construct"].nunique()),
    "remaining_entry_median_exact": round(float(alc_rem["diff"].median()), 4),
    "remaining_entry_median_2dp": round(float(alc_rem["diff"].median()), 2),
    "remaining_construct_median": round(float(alc_rem.groupby("construct")["diff"].median().median()), 4),
}

# =====================================================================
# ITEM 4: Class differences (Amide-Alcohol, Water-Alcohol, Amide-Water)
#   (a) Construct-clustered bootstrap (B=20,000, seed=20261112)
#   (b) Two-level bootstrap (source study + construct, B=20,000, seed=20261112)
#       tested under both source_one and source_sep
# =====================================================================
print("\n=== ITEM 4: Between-class differences (B=20,000, seed=20261112) ===")
pairs_to_test = [("Amide", "Alcohol"), ("Water", "Alcohol"), ("Amide", "Water")]

# Observed differences (entry-level and construct-level)
obs_entry = {}
obs_con = {}
for c1, c2 in pairs_to_test:
    d1 = df[df["donor_class"] == c1]["diff"].values
    d2 = df[df["donor_class"] == c2]["diff"].values
    obs_entry[f"{c1}-{c2}"] = float(np.median(d1) - np.median(d2))
    cm1 = df[df["donor_class"] == c1].groupby("construct")["diff"].median().values
    cm2 = df[df["donor_class"] == c2].groupby("construct")["diff"].median().values
    obs_con[f"{c1}-{c2}"] = float(np.median(cm1) - np.median(cm2))

# (a) Construct-clustered bootstrap
cons = sorted(df["construct"].unique())
by_con = {c: df[df["construct"] == c][["donor_class", "diff"]].values.tolist() for c in cons}
# Precompute per-construct per-class arrays for speed
con_cls_vals = {}
for c in cons:
    sub = df[df["construct"] == c]
    con_cls_vals[c] = {cl: sub[sub["donor_class"] == cl]["diff"].values for cl in ["Alcohol", "Amide", "Water"]}

rng = np.random.default_rng(SEED)
boot_con_entry = {f"{c1}-{c2}": [] for c1, c2 in pairs_to_test}
boot_con_cmed = {f"{c1}-{c2}": [] for c1, c2 in pairs_to_test}
n_cons = len(cons)
for _ in range(B_BOOT):
    picks = rng.integers(0, n_cons, size=n_cons)
    # Collect entry values and per-construct medians
    ev = {"Alcohol": [], "Amide": [], "Water": []}
    cm = {"Alcohol": [], "Amide": [], "Water": []}
    for idx in picks:
        c = cons[idx]
        for cl in ("Alcohol", "Amide", "Water"):
            arr = con_cls_vals[c][cl]
            if len(arr) > 0:
                ev[cl].extend(arr.tolist())
                cm[cl].append(float(np.median(arr)))
    for c1, c2 in pairs_to_test:
        k = f"{c1}-{c2}"
        if ev[c1] and ev[c2]:
            boot_con_entry[k].append(float(np.median(ev[c1]) - np.median(ev[c2])))
        if cm[c1] and cm[c2]:
            boot_con_cmed[k].append(float(np.median(cm[c1]) - np.median(cm[c2])))

# (b) Two-level bootstrap (source study -> construct within source study)
def two_level_boot(src_col, seed):
    rng2 = np.random.default_rng(seed)
    srcs = sorted(df[src_col].unique())
    src_to_cons = {}
    src_con_vals = {}
    for s in srcs:
        sub_s = df[df[src_col] == s]
        scons = sorted(sub_s["construct"].unique())
        src_to_cons[s] = scons
        for c in scons:
            sub_sc = sub_s[sub_s["construct"] == c]
            src_con_vals[(s, c)] = {cl: sub_sc[sub_sc["donor_class"] == cl]["diff"].values for cl in ["Alcohol", "Amide", "Water"]}
    be = {f"{c1}-{c2}": [] for c1, c2 in pairs_to_test}
    bc = {f"{c1}-{c2}": [] for c1, c2 in pairs_to_test}
    n_s = len(srcs)
    for _ in range(B_BOOT):
        s_picks = rng2.integers(0, n_s, size=n_s)
        ev = {"Alcohol": [], "Amide": [], "Water": []}
        cm = {"Alcohol": [], "Amide": [], "Water": []}
        for si in s_picks:
            s = srcs[si]
            scons = src_to_cons[s]
            c_picks = rng2.integers(0, len(scons), size=len(scons))
            for ci in c_picks:
                c = scons[ci]
                for cl in ("Alcohol", "Amide", "Water"):
                    arr = src_con_vals[(s, c)][cl]
                    if len(arr) > 0:
                        ev[cl].extend(arr.tolist())
                        cm[cl].append(float(np.median(arr)))
        for c1, c2 in pairs_to_test:
            k = f"{c1}-{c2}"
            if ev[c1] and ev[c2]:
                be[k].append(float(np.median(ev[c1]) - np.median(ev[c2])))
            if cm[c1] and cm[c2]:
                bc[k].append(float(np.median(cm[c1]) - np.median(cm[c2])))
    return be, bc

boot_2lvl_one_e, boot_2lvl_one_c = two_level_boot("source_one", SEED)
boot_2lvl_sep_e, boot_2lvl_sep_c = two_level_boot("source_sep", SEED)

def summarize_ci(obs, arr):
    lo, hi = np.percentile(arr, [2.5, 97.5])
    return {
        "obs": round(obs, 2),
        "ci_lo": round(float(lo), 2),
        "ci_hi": round(float(hi), 2),
        "excludes_zero": bool(lo > 0 or hi < 0),
        "n_valid_draws": len(arr),
    }

item4_res = {}
for c1, c2 in pairs_to_test:
    k = f"{c1}-{c2}"
    item4_res[k] = {
        "construct_boot_entry": summarize_ci(obs_entry[k], boot_con_entry[k]),
        "construct_boot_construct_med": summarize_ci(obs_con[k], boot_con_cmed[k]),
        "two_level_one_entry": summarize_ci(obs_entry[k], boot_2lvl_one_e[k]),
        "two_level_one_construct_med": summarize_ci(obs_con[k], boot_2lvl_one_c[k]),
        "two_level_sep_entry": summarize_ci(obs_entry[k], boot_2lvl_sep_e[k]),
        "two_level_sep_construct_med": summarize_ci(obs_con[k], boot_2lvl_sep_c[k]),
    }
    print(f"  {k}:")
    for mname, mres in item4_res[k].items():
        print(f"    {mname:30s}: {mres['obs']:+.2f} [{mres['ci_lo']:+.2f}, {mres['ci_hi']:+.2f}] excl0={mres['excludes_zero']}")
out["item4"] = item4_res

# =====================================================================
# ITEM 5: MixedLM: diff ~ class + resolution + coenzyme + (1|construct) [+ (1|source)]
# =====================================================================
print("\n=== ITEM 5: MixedLM (diff ~ class + resolution + coenzyme) ===")
df_m = df.copy()
df_m["donor_class"] = pd.Categorical(df_m["donor_class"], categories=["Alcohol", "Amide", "Water", "Other"])
df_m["coenzyme_group"] = pd.Categorical(df_m["coenzyme_group"], categories=["NAD/NAJ", "NAI", "ADP-ribose/other", "apo"])
df_m["g"] = 1

item5_res = {}
models_spec = [
    ("con_only_with_coenz", "diff ~ C(donor_class) + resolution + C(coenzyme_group)", "construct", None),
    ("crossed_one_with_coenz", "diff ~ C(donor_class) + resolution + C(coenzyme_group)", "g", {"con": "0+C(construct)", "src": "0+C(source_one)"}),
    ("crossed_sep_with_coenz", "diff ~ C(donor_class) + resolution + C(coenzyme_group)", "g", {"con": "0+C(construct)", "src": "0+C(source_sep)"}),
    ("con_only_no_coenz", "diff ~ C(donor_class) + resolution", "construct", None),
]
for name, formula, grp, vc in models_spec:
    try:
        if vc is None:
            m = smf.mixedlm(formula, df_m, groups=df_m[grp]).fit(reml=True)
        else:
            m = smf.mixedlm(formula, df_m, groups=df_m[grp], vc_formula=vc).fit(reml=True)
        ci = m.conf_int()
        params = {}
        for k in m.params.index:
            if k in ("Group Var", "con Var", "src Var"):
                continue
            params[k] = {
                "coef": round(float(m.params[k]), 3),
                "se": round(float(m.bse[k]), 3),
                "ci_lo": round(float(ci.loc[k, 0]), 3),
                "ci_hi": round(float(ci.loc[k, 1]), 3),
                "p": float(m.pvalues[k]),
            }
        item5_res[name] = {
            "converged": bool(m.converged),
            "n": len(df_m),
            "scale_resid_var": round(float(m.scale), 4),
            "params": params,
        }
        print(f"  Model {name}: converged={m.converged}")
        for k, v in params.items():
            print(f"    {k:38s}: {v['coef']:+.3f} (SE {v['se']:.3f}, 95% CI [{v['ci_lo']:+.3f}, {v['ci_hi']:+.3f}], p={v['p']:.3g})")
    except Exception as e:
        item5_res[name] = {"error": str(e)}
        print(f"  Model {name}: ERROR {e}")
out["item5"] = item5_res

# =====================================================================
# ITEM 6: <= 1.50 A band: Alcohol (37) vs Amide (13)
# =====================================================================
print("\n=== ITEM 6: <= 1.50 A band (Alcohol vs Amide) ===")
sub15 = df[df["resolution"] <= 1.50]
al15 = sub15[sub15["donor_class"] == "Alcohol"]
am15 = sub15[sub15["donor_class"] == "Amide"]
print(f"  <=1.50 A: Alcohol n={len(al15)} ({al15['construct'].nunique()} con), med={al15['diff'].median():.2f}, con_med={al15.groupby('construct')['diff'].median().median():.2f}")
print(f"  <=1.50 A: Amide   n={len(am15)} ({am15['construct'].nunique()} con), med={am15['diff'].median():.2f}, con_med={am15.groupby('construct')['diff'].median().median():.2f}")
obs15_e = float(am15["diff"].median() - al15["diff"].median())
obs15_c = float(am15.groupby("construct")["diff"].median().median() - al15.groupby("construct")["diff"].median().median())

# Construct-clustered bootstrap within <=1.50 A
cons15 = sorted(sub15["construct"].unique())
con15_vals = {}
for c in cons15:
    sc = sub15[sub15["construct"] == c]
    con15_vals[c] = {cl: sc[sc["donor_class"] == cl]["diff"].values for cl in ["Alcohol", "Amide"]}
rng15 = np.random.default_rng(SEED)
b15_e, b15_c = [], []
for _ in range(B_BOOT):
    picks = rng15.integers(0, len(cons15), size=len(cons15))
    ev = {"Alcohol": [], "Amide": []}
    cm = {"Alcohol": [], "Amide": []}
    for idx in picks:
        c = cons15[idx]
        for cl in ("Alcohol", "Amide"):
            arr = con15_vals[c][cl]
            if len(arr) > 0:
                ev[cl].extend(arr.tolist())
                cm[cl].append(float(np.median(arr)))
    if ev["Alcohol"] and ev["Amide"]:
        b15_e.append(float(np.median(ev["Amide"]) - np.median(ev["Alcohol"])))
    if cm["Alcohol"] and cm["Amide"]:
        b15_c.append(float(np.median(cm["Amide"]) - np.median(cm["Alcohol"])))
mw15 = mannwhitneyu(am15["diff"], al15["diff"])
item6_res = {
    "n_alcohol": len(al15), "n_alcohol_constructs": int(al15["construct"].nunique()),
    "alcohol_entry_med": round(float(al15["diff"].median()), 2),
    "alcohol_con_med": round(float(al15.groupby("construct")["diff"].median().median()), 2),
    "n_amide": len(am15), "n_amide_constructs": int(am15["construct"].nunique()),
    "amide_entry_med": round(float(am15["diff"].median()), 2),
    "amide_con_med": round(float(am15.groupby("construct")["diff"].median().median()), 2),
    "entry_diff_boot": summarize_ci(obs15_e, b15_e),
    "construct_diff_boot": summarize_ci(obs15_c, b15_c),
    "mw_p": float(mw15.pvalue),
}
print(f"  Amide - Alcohol (entry):     {item6_res['entry_diff_boot']}")
print(f"  Amide - Alcohol (construct): {item6_res['construct_diff_boot']}")
out["item6"] = item6_res

# =====================================================================
# ITEM 7: Independent crystal forms and source studies among 80 entries
#   Cluster crystal forms by same spacegroup & max rel cell length <= 0.5% & max angle <= 0.5 deg
#   (also check 2% / 2 deg for sensitivity)
# =====================================================================
print("\n=== ITEM 7: Independent crystal forms & source studies (80 entries) ===")
def cluster_crystal_forms(df_in, tol_len=0.005, tol_ang=0.5):
    n = len(df_in)
    parent = list(range(n))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    def union(x, y):
        rx, ry = find(x), find(y)
        if rx != ry: parent[rx] = ry
    rows_l = df_in.to_dict("records")
    for i in range(n):
        for j in range(i+1, n):
            ri, rj = rows_l[i], rows_l[j]
            if ri["spacegroup"] != rj["spacegroup"]:
                continue
            li = [ri["cell_a"], ri["cell_b"], ri["cell_c"]]
            lj = [rj["cell_a"], rj["cell_b"], rj["cell_c"]]
            ai = [ri["cell_alpha"], ri["cell_beta"], ri["cell_gamma"]]
            aj = [rj["cell_alpha"], rj["cell_beta"], rj["cell_gamma"]]
            rel = max(abs(a - b) / ((a + b) / 2.0) for a, b in zip(li, lj))
            ang = max(abs(a - b) for a, b in zip(ai, aj))
            if rel <= tol_len and ang <= tol_ang:
                union(i, j)
    groups = collections.defaultdict(list)
    for i in range(n):
        groups[find(i)].append(i)
    return list(groups.values())

item7_res = {}
for label, tl, ta in [("0.5pct_0.5deg", 0.005, 0.5), ("2pct_2deg", 0.02, 2.0)]:
    grps = cluster_crystal_forms(df, tl, ta)
    # Per-form median
    form_meds = [float(df.iloc[g]["diff"].median()) for g in grps]
    # Best-resolution single entry per form (tie-break by pdb_id)
    best_reps = []
    for g in grps:
        sub = df.iloc[g].sort_values(["resolution", "pdb_id"])
        best_reps.append(float(sub.iloc[0]["diff"]))
    # Random single entry per form (10,000 draws, seed=20261112)
    rng7 = np.random.default_rng(SEED)
    rand_meds = []
    rand_pos = []
    for _ in range(10000):
        vals = [float(df.iloc[g[rng7.integers(0, len(g))]]["diff"]) for g in grps]
        rand_meds.append(float(np.median(vals)))
        rand_pos.append(sum(v > 0 for v in vals))
    item7_res[label] = {
        "n_crystal_forms": len(grps),
        "form_median_of_medians": round(float(np.median(form_meds)), 2),
        "form_positive_count": int(sum(v > 0 for v in form_meds)),
        "best_res_rep_median": round(float(np.median(best_reps)), 2),
        "best_res_rep_positive": int(sum(v > 0 for v in best_reps)),
        "random_rep_median_mean": round(float(np.mean(rand_meds)), 2),
        "random_rep_median_p2_5": round(float(np.percentile(rand_meds, 2.5)), 2),
        "random_rep_median_p97_5": round(float(np.percentile(rand_meds, 97.5)), 2),
        "random_rep_min_positive": int(min(rand_pos)),
    }
    print(f"  Crystal forms ({label}): n={len(grps)}, form-median={item7_res[label]['form_median_of_medians']:.2f} ({item7_res[label]['form_positive_count']}/{len(grps)} pos), best-res rep={item7_res[label]['best_res_rep_median']:.2f} ({item7_res[label]['best_res_rep_positive']}/{len(grps)} pos), random rep median={item7_res[label]['random_rep_median_mean']:.2f} (95% range {item7_res[label]['random_rep_median_p2_5']:.2f}-{item7_res[label]['random_rep_median_p97_5']:.2f})")

# Save crystal form assignment (0.5% / 0.5 deg)
grps_05 = cluster_crystal_forms(df, 0.005, 0.5)
cf_rows = []
for idx, g in enumerate(sorted(grps_05, key=lambda x: -len(x)), 1):
    sub = df.iloc[g]
    cf_rows.append({
        "form_id": f"CF{idx:02d}",
        "spacegroup": sub.iloc[0]["spacegroup"],
        "n_entries": len(sub),
        "n_constructs": int(sub["construct"].nunique()),
        "res_min": float(sub["resolution"].min()),
        "res_max": float(sub["resolution"].max()),
        "median_diff": round(float(sub["diff"].median()), 2),
        "classes": ",".join(sorted(sub["donor_class"].unique())),
        "pdbs": ",".join(sorted(sub["pdb_id"].tolist())),
    })
pd.DataFrame(cf_rows).to_csv(os.path.join(OUTDIR, "item7_crystal_forms_80entries.csv"), index=False)

n_src_resolved = df[df["source_one"] != "unresolved"]["source_one"].nunique()
n_src_one = df["source_one"].nunique()
n_src_sep = df["source_sep"].nunique()
item7_res["source_studies"] = {
    "resolved_sources": int(n_src_resolved),
    "unresolved_entries": int((df["source_one"] == "unresolved").sum()),
    "total_if_unresolved_one": int(n_src_one),
    "total_if_unresolved_sep": int(n_src_sep),
}
print(f"  Source studies: {n_src_resolved} resolved + 8 unresolved entries -> {n_src_one} (if 1 group) or {n_src_sep} (if separate)")
out["item7"] = item7_res

# =====================================================================
# ITEM 8: 8 unresolved CXF entries: (a) each separate, (b) all one, (c) excluded
#   Explain "8 amide sources" in Table S29
# =====================================================================
print("\n=== ITEM 8: Unresolved 8 CXF entries & Table S29 '8 amide sources' ===")
am_df = df[df["donor_class"] == "Amide"].copy()
print("All 18 Amide entries:")
for _, r in am_df.sort_values(["source_one", "pdb_id"]).iterrows():
    print(f"  {r['pdb_id']} | src_raw={r['source_raw']:35s} | diff={r['diff']:.2f} | res={r['resolution']}")

item8_res = {}
for mode, col in [("separate", "source_sep"), ("single_source", "source_one")]:
    g = am_df.groupby(col)["diff"].median()
    item8_res[mode] = {
        "n_amide_sources": int(len(g)),
        "source_weighted_amide_median": round(float(g.median()), 2),
        "source_medians": {k: round(float(v), 2) for k, v in g.items()},
    }
    print(f"  Amide ({mode}): n_sources={len(g)}, source-weighted median={g.median():.2f}")

am_res_only = am_df[am_df["source_one"] != "unresolved"]
g_excl = am_res_only.groupby("source_one")["diff"].median()
item8_res["excluded"] = {
    "n_amide_sources": int(len(g_excl)),
    "n_amide_entries": int(len(am_res_only)),
    "source_weighted_amide_median": round(float(g_excl.median()), 2),
    "source_medians": {k: round(float(v), 2) for k, v in g_excl.items()},
}
print(f"  Amide (resolved only, excl 8): n_sources={len(g_excl)}, n_entries={len(am_res_only)}, source-weighted median={g_excl.median():.2f}")
out["item8"] = item8_res

with open(os.path.join(OUTDIR, "tur4_ab_results.json"), "w") as f:
    json.dump(out, f, indent=2)
print("\nSaved tur4_ab_results.json successfully.")
