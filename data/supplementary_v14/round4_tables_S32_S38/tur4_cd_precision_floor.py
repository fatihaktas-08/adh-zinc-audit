#!/usr/bin/env python3
"""
Tur 4 Archive Analyses - Sections C & D (Items 9-16)
Seed: 20261112 (B = 20,000 for bootstraps, N = 10,000 for noise-null Monte Carlo)
"""
import os, sys, csv, json, math, itertools, collections
import numpy as np
import pandas as pd
import gemmi
import statsmodels.api as sm
from scipy.stats import spearmanr, pearsonr

CORE = sys.argv[1] if len(sys.argv) > 1 else "/Users/aktas/.gemini/antigravity/brain/9d4d4177-17ff-4669-b83d-05d14b55ff67/scratch/audit_core/ADH_Zinc_Audit"
FLOOR_DIR = sys.argv[2] if len(sys.argv) > 2 else "/Users/aktas/.gemini/antigravity/brain/9d4d4177-17ff-4669-b83d-05d14b55ff67/scratch/extra_data/floor"
OUTDIR = sys.argv[3] if len(sys.argv) > 3 else "/Users/aktas/.gemini/antigravity/brain/9d4d4177-17ff-4669-b83d-05d14b55ff67/scratch/tur4_out"
os.makedirs(OUTDIR, exist_ok=True)

SEED = 20261112
TH = math.degrees(math.acos(-1.0 / 3.0))  # 109.47122063449069 deg

# Donor class dictionary from a4_class.py
CL = {"HOH": "Water"}
for c in "PFB ETF B7F DFB BRB VTG EOH 24B".split(): CL[c] = "Alcohol"
for c in "CXF BNF NMH FPI IBO NWH CCB HPL FXY".split(): CL[c] = "Amide"
for c in "SSB DMS".split(): CL[c] = "Sulfoxide"
for c in "PYZ PZO".split(): CL[c] = "Pyrazole N"
for c in "DKA COD CND".split(): CL[c] = "Other"
CL4 = {k: (v if v in ("Alcohol", "Amide", "Water") else "Other") for k, v in CL.items()}

s25 = json.load(open(os.path.join(CORE, "analysis_2026_12/S25.json")))
s25_ids = [r[0] for r in s25]
s25_cls = {r[0]: r[5] for r in s25}
s25_con = {r[0]: r[2] for r in s25}
s25_res = {r[0]: float(r[6]) for r in s25}
paired_nores = json.load(open(os.path.join(CORE, "out/paired_nores.json")))
arch_rows = list(csv.DictReader(open(os.path.join(CORE, "archive/archive_zinc_sites.csv"))))
tau_rows = json.load(open(os.path.join(CORE, "out/tau.json")))

out = {}

# Helper to find exact atom in gemmi structure matching archive_zinc_sites.csv donor string
def parse_donors(dstr):
    res = []
    for tok in dstr.split("|"):
        if not tok: continue
        rn, seq, aname, dist = tok.split(":")
        res.append((rn, int(seq), aname, float(dist)))
    return res

def get_site_coords_and_b(struct, chain_id, zn_seq, conf, donors_list):
    ch = struct[0][chain_id]
    # Find Zn atom
    zn_atom = None
    for r in ch:
        if r.seqid.num == zn_seq:
            for a in r:
                if a.element.name == "Zn" and (not conf or not a.has_altloc() or a.altloc == conf):
                    zn_atom = a
                    break
        if zn_atom is not None:
            break
    if zn_atom is None:
        # fallback: any Zn in that residue
        for r in ch:
            if r.seqid.num == zn_seq:
                for a in r:
                    if a.element.name == "Zn":
                        zn_atom = a
                        break
    # Match each donor by (resname, seqid, atom_name, closest distance to reported dist)
    matched = []
    for rn, seq, aname, target_d in donors_list:
        cands = []
        for r in ch:
            if r.name == rn and r.seqid.num == seq:
                for a in r:
                    if a.name == aname and (not conf or not a.has_altloc() or a.altloc == conf):
                        d = zn_atom.pos.dist(a.pos)
                        cands.append((abs(d - target_d), a, d))
        if not cands:
            # relax altloc
            for r in ch:
                if r.name == rn and r.seqid.num == seq:
                    for a in r:
                        if a.name == aname:
                            d = zn_atom.pos.dist(a.pos)
                            cands.append((abs(d - target_d), a, d))
        cands.sort(key=lambda x: x[0])
        matched.append((rn, seq, aname, cands[0][1], cands[0][2]))
    return zn_atom, matched

# Cache gemmi structures for the 80 paired entries (+ any needed for 222 stable cat rows)
struct_cache = {}
cif_block_cache = {}
def load_cif(pdb_id):
    if pdb_id not in struct_cache:
        path = os.path.join(CORE, "data", f"{pdb_id}.cif")
        doc = gemmi.cif.read_file(path)
        blk = doc.sole_block()
        st = gemmi.make_structure_from_block(blk)
        st.merge_chain_parts()
        struct_cache[pdb_id] = st
        cif_block_cache[pdb_id] = blk
    return struct_cache[pdb_id], cif_block_cache[pdb_id]

# =====================================================================
# ITEM 9: 80 entries x 2 sites: Zn B, mean donor B, Zn occ, donor occ, res
#   + subset |Zn B(cat) - Zn B(str)| < 10 A^2
# =====================================================================
print("=== ITEM 9: 80 entries x 2 sites B-factor & occupancy table ===")
# Filter archive_zinc_sites.csv to the exact paired rows (matching a2_paired.py criteria)
paired_site_rows = [
    r for r in arch_rows
    if r["pdb_id"] in s25_cls
    and r["tetrahedral_rms_deg"]
    and r["coordination_strict"] == r["coordination_relaxed"] == "4"
    and float(r["zinc_occupancy"]) >= 0.5
    and float(r["resolution"]) <= 2.0
    and not r["symmetry_candidates"]
    and not r["interchain_candidates"]
]
# Group by (pdb_id, chain) that have BOTH catalytic and structural
by_pc = collections.defaultdict(lambda: collections.defaultdict(list))
for r in paired_site_rows:
    by_pc[(r["pdb_id"], r["chain"])][r["site"]].append(r)

valid_pcs = {pc for pc, d in by_pc.items() if "catalytic" in d and "structural" in d}

site_records = []
for (pdb, ch) in sorted(valid_pcs):
    st, _ = load_cif(pdb)
    for site_type in ("catalytic", "structural"):
        for r in by_pc[(pdb, ch)][site_type]:
            donors = parse_donors(r["donors"])
            zn_a, matched = get_site_coords_and_b(st, ch, int(r["zinc_residue"]), r["conformer"], donors)
            donor_bs = [a.b_iso for _, _, _, a, _ in matched]
            donor_occs = [a.occ for _, _, _, a, _ in matched]
            site_records.append({
                "pdb_id": pdb,
                "chain": ch,
                "site": site_type,
                "conformer": r["conformer"],
                "donor_class": s25_cls[pdb],
                "construct": s25_con[pdb],
                "resolution": float(r["resolution"]),
                "zn_b": float(zn_a.b_iso),
                "donor_b_mean": float(np.mean(donor_bs)),
                "donor_b_median": float(np.median(donor_bs)),
                "zn_occ": float(zn_a.occ),
                "donor_occ_mean": float(np.mean(donor_occs)),
                "donor_occ_min": float(np.min(donor_occs)),
                "rms": float(r["tetrahedral_rms_deg"]),
            })

sdf = pd.DataFrame(site_records)
# Aggregate to 80 entries x 2 sites (entry median over chains, matching paired() hierarchy: chain median -> entry median)
ch_agg = sdf.groupby(["pdb_id", "chain", "site", "donor_class", "construct", "resolution"], as_index=False).agg(
    zn_b=("zn_b", "median"),
    donor_b_mean=("donor_b_mean", "median"),
    zn_occ=("zn_occ", "median"),
    donor_occ_mean=("donor_occ_mean", "median"),
    donor_occ_min=("donor_occ_min", "min"),
    rms=("rms", "median"),
)
ent_site = ch_agg.groupby(["pdb_id", "site", "donor_class", "construct", "resolution"], as_index=False).agg(
    n_chains=("chain", "nunique"),
    zn_b=("zn_b", "median"),
    donor_b_mean=("donor_b_mean", "median"),
    zn_occ=("zn_occ", "median"),
    donor_occ_mean=("donor_occ_mean", "median"),
    donor_occ_min=("donor_occ_min", "min"),
    rms=("rms", "median"),
)
assert len(ent_site) == 160
ent_site.to_csv(os.path.join(OUTDIR, "item9_80x2_b_occ_table.csv"), index=False)

# Pivot to compute |Zn B(cat) - Zn B(str)| per entry
piv = ent_site.pivot(index=["pdb_id", "donor_class", "construct", "resolution"], columns="site", values=["zn_b", "donor_b_mean", "zn_occ", "donor_occ_mean", "donor_occ_min"])
piv.columns = [f"{a}_{b}" for a, b in piv.columns]
piv = piv.reset_index()
piv["diff"] = [float(paired_nores[p]["diff"]) for p in piv["pdb_id"]]
piv["abs_dZnB"] = (piv["zn_b_catalytic"] - piv["zn_b_structural"]).abs()
piv["dZnB"] = piv["zn_b_catalytic"] - piv["zn_b_structural"]
piv.to_csv(os.path.join(OUTDIR, "item9_entry_b_comparison.csv"), index=False)

sub_b10 = piv[piv["abs_dZnB"] < 10.0]
sub_b_excl = piv[piv["abs_dZnB"] >= 10.0]
print(f"  All 80 entries: median cat Zn B = {piv['zn_b_catalytic'].median():.2f}, str Zn B = {piv['zn_b_structural'].median():.2f}, median (cat-str) = {piv['dZnB'].median():+.2f} A^2")
print(f"  All 80 entries: median cat donor B = {piv['donor_b_mean_catalytic'].median():.2f}, str donor B = {piv['donor_b_mean_structural'].median():.2f}")
print(f"  |Zn B(cat) - Zn B(str)| < 10 A^2: n={len(sub_b10)}/80 entries ({sub_b10['construct'].nunique()} constructs); excluded n={len(sub_b_excl)}: {sorted(sub_b_excl['pdb_id'].tolist())}")
b10_cls = {}
for cl in ["Alcohol", "Amide", "Water", "Other"]:
    s = sub_b10[sub_b10["donor_class"] == cl]
    cm = s.groupby("construct")["diff"].median()
    b10_cls[cl] = {
        "n_entries": int(len(s)),
        "n_constructs": int(s["construct"].nunique()),
        "entry_median_diff": round(float(s["diff"].median()), 2) if len(s) else None,
        "construct_median_diff": round(float(cm.median()), 2) if len(cm) else None,
    }
    print(f"    |dZnB|<10 {cl:8s}: n={len(s):2d} ({s['construct'].nunique():2d} con), entry med={b10_cls[cl]['entry_median_diff']}, con med={b10_cls[cl]['construct_median_diff']}")
b10_all_med = round(float(sub_b10["diff"].median()), 2)
b10_all_cmed = round(float(sub_b10.groupby("construct")["diff"].median().median()), 2)
print(f"    |dZnB|<10 ALL     : n={len(sub_b10)} ({sub_b10['construct'].nunique()} con), entry med={b10_all_med}, con med={b10_all_cmed}, pos={int((sub_b10['diff']>0).sum())}/{len(sub_b10)}")

out["item9"] = {
    "n_entries": 80,
    "cat_zn_b_median": round(float(piv["zn_b_catalytic"].median()), 2),
    "str_zn_b_median": round(float(piv["zn_b_structural"].median()), 2),
    "cat_donor_b_median": round(float(piv["donor_b_mean_catalytic"].median()), 2),
    "str_donor_b_median": round(float(piv["donor_b_mean_structural"].median()), 2),
    "cat_zn_occ_min": round(float(piv["zn_occ_catalytic"].min()), 2),
    "str_zn_occ_min": round(float(piv["zn_occ_structural"].min()), 2),
    "n_entries_zn_occ_lt1": int(((piv["zn_occ_catalytic"] < 1.0) | (piv["zn_occ_structural"] < 1.0)).sum()),
    "b_matched_lt10_n": int(len(sub_b10)),
    "b_matched_lt10_constructs": int(sub_b10["construct"].nunique()),
    "b_matched_lt10_excluded": sorted(sub_b_excl["pdb_id"].tolist()),
    "b_matched_lt10_all_entry_med": b10_all_med,
    "b_matched_lt10_all_con_med": b10_all_cmed,
    "b_matched_lt10_by_class": b10_cls,
}

# =====================================================================
# ITEM 10: Noise-null simulation (ideal S2NO & S4 tetrahedra + DPI Gaussian noise)
# =====================================================================
print("\n=== ITEM 10: Noise-null simulation (ideal tetrahedron + entry DPI) ===")
# Empirical median bond lengths from the 80 paired entries
cat_lens = collections.defaultdict(list)
str_lens = []
for (pdb, ch) in sorted(valid_pcs):
    for r in by_pc[(pdb, ch)]["catalytic"]:
        for rn, seq, aname, dist in parse_donors(r["donors"]):
            if rn == "CYS": cat_lens["S"].append(dist)
            elif rn == "HIS": cat_lens["N"].append(dist)
            else: cat_lens["O4"].append(dist)
    for r in by_pc[(pdb, ch)]["structural"]:
        for rn, seq, aname, dist in parse_donors(r["donors"]):
            str_lens.append(dist)

L_cat_S = float(np.median(cat_lens["S"]))
L_cat_N = float(np.median(cat_lens["N"]))
L_cat_O = float(np.median(cat_lens["O4"]))
L_str_S = float(np.median(str_lens))
print(f"  Empirical median bond lengths: cat S={L_cat_S:.3f}, N={L_cat_N:.3f}, O/4th={L_cat_O:.3f} A; str S={L_str_S:.3f} A")

# Compute Cruickshank DPI for each of the 80 entries from .cif headers
def compute_entry_dpi(pdb_id):
    st, blk = load_cif(pdb_id)
    def fval(tag):
        v = blk.find_value(tag)
        if v is None or v in (".", "?"):
            return None
        try:
            return float(v)
        except Exception:
            return None
    d = fval("_refine.ls_d_res_high") or s25_res[pdb_id]
    rf = fval("_refine.ls_R_factor_R_free")
    rw = fval("_refine.ls_R_factor_R_work")
    nobs = fval("_refine.ls_number_reflns_obs") or fval("_refine.ls_number_reflns_all")
    comp = fval("_refine.ls_percent_reflns_obs")
    na = fval("_refine_hist.number_atoms_total")
    if na is None:
        # count non-H atoms in model 0
        na = sum(1 for ch in st[0] for r in ch for a in r if a.element.name != "H")
    esu_rf = fval("_refine.pdbx_overall_ESU_R_Free")
    dpi = None
    method = None
    if rf and nobs and comp and na and nobs > 0 and comp > 0:
        C = comp / 100.0 if comp > 1.0 else comp
        dpi = math.sqrt(na / nobs) * (C ** (-1.0 / 3.0)) * d * rf
        method = "Cruickshank_Rfree"
    elif esu_rf and esu_rf > 0:
        dpi = esu_rf
        method = "CIF_ESU_Rfree"
    elif rw and nobs and comp and na and nobs > 0 and comp > 0:
        C = comp / 100.0 if comp > 1.0 else comp
        dpi = math.sqrt(na / nobs) * (C ** (-1.0 / 3.0)) * d * rw
        method = "Cruickshank_Rwork"
    else:
        # Blow / Cruickshank fallback ~ 0.1 * d^2 * Rfree (or 0.22 * d^2 if Rfree missing)
        dpi = 0.22 * (d ** 2) * (rf / 0.20 if rf else 1.0)
        method = "fallback_res_sq"
    # Also compute mean B of model for B-scaled option
    bs = [a.b_iso for ch in st[0] for r in ch for a in r if a.element.name != "H"]
    bavg = float(np.mean(bs)) if bs else 20.0
    return dpi, method, bavg

dpi_rows = []
for p in s25_ids:
    dpi, meth, bavg = compute_entry_dpi(p)
    dpi_rows.append({"pdb_id": p, "resolution": s25_res[p], "dpi": dpi, "dpi_method": meth, "bavg": bavg})
dpi_df = pd.DataFrame(dpi_rows)
dpi_df = dpi_df.merge(piv[["pdb_id", "donor_class", "zn_b_catalytic", "zn_b_structural", "donor_b_mean_catalytic", "donor_b_mean_structural", "diff"]], on="pdb_id")
dpi_df.to_csv(os.path.join(OUTDIR, "item10_entry_dpi.csv"), index=False)
print(f"  DPI methods: {dpi_df['dpi_method'].value_counts().to_dict()}")
print(f"  DPI median={dpi_df['dpi'].median():.4f} A (range {dpi_df['dpi'].min():.4f}-{dpi_df['dpi'].max():.4f} A)")

# Ideal tetrahedron unit vectors
U_TD = np.array([
    [ 1.0,  1.0,  1.0],
    [ 1.0, -1.0, -1.0],
    [-1.0,  1.0, -1.0],
    [-1.0, -1.0,  1.0],
]) / math.sqrt(3.0)

P_CAT = U_TD * np.array([[L_cat_S], [L_cat_S], [L_cat_N], [L_cat_O]])
P_STR = U_TD * L_str_S

PAIRS6 = list(itertools.combinations(range(4), 2))
def batch_ang_rmsd(Z, L):
    # Z: (N, 3), L: (N, 4, 3)
    V = L - Z[:, None, :]  # (N, 4, 3)
    V = V / np.linalg.norm(V, axis=-1, keepdims=True)
    sq = np.zeros(Z.shape[0])
    for i, j in PAIRS6:
        cos_a = np.clip(np.sum(V[:, i, :] * V[:, j, :], axis=-1), -1.0, 1.0)
        ang = np.degrees(np.arccos(cos_a))
        sq += (ang - TH) ** 2
    return np.sqrt(sq / 6.0)

rng10 = np.random.default_rng(SEED)
N_MC = 10000
# Two variants: (A) uniform sigma = entry DPI on all 5 atoms (as stated: "girdi DPI buyuklugunde Gauss gurultu")
# (B) B-scaled sigma = entry DPI * sqrt(B_atom / B_avg) using each entry's actual site Zn B and donor B
cat_mc_med_u, str_mc_med_u, diff_mc_med_u = [], [], []
cat_mc_med_b, str_mc_med_b, diff_mc_med_b = [], [], []
all_diff_draws_u = np.zeros((len(dpi_df), N_MC))
all_diff_draws_b = np.zeros((len(dpi_df), N_MC))

for idx, row in dpi_df.iterrows():
    sig = row["dpi"] / math.sqrt(3.0)  # Wait: DPI is 3D positional ESU (or 1D sigma? In a6_xtal.py, sig=DPI per axis! Let's compute BOTH 1D=DPI and 3D=DPI/sqrt(3)!)
    # Standard a6_xtal.py convention: per-axis sigma = DPI
    s1 = row["dpi"]
    Z_c = rng10.normal(0.0, s1, (N_MC, 3))
    L_c = P_CAT[None, :, :] + rng10.normal(0.0, s1, (N_MC, 4, 3))
    Z_s = rng10.normal(0.0, s1, (N_MC, 3))
    L_s = P_STR[None, :, :] + rng10.normal(0.0, s1, (N_MC, 4, 3))
    rc = batch_ang_rmsd(Z_c, L_c)
    rs = batch_ang_rmsd(Z_s, L_s)
    df_u = rc - rs
    cat_mc_med_u.append(float(np.median(rc)))
    str_mc_med_u.append(float(np.median(rs)))
    diff_mc_med_u.append(float(np.median(df_u)))
    all_diff_draws_u[idx] = df_u

    # B-scaled per-axis sigma = DPI * sqrt(B_site / B_avg)
    bavg = row["bavg"]
    s_zc = s1 * math.sqrt(max(row["zn_b_catalytic"], 1.0) / bavg)
    s_dc = s1 * math.sqrt(max(row["donor_b_mean_catalytic"], 1.0) / bavg)
    s_zs = s1 * math.sqrt(max(row["zn_b_structural"], 1.0) / bavg)
    s_ds = s1 * math.sqrt(max(row["donor_b_mean_structural"], 1.0) / bavg)
    Z_cb = rng10.normal(0.0, s_zc, (N_MC, 3))
    L_cb = P_CAT[None, :, :] + rng10.normal(0.0, s_dc, (N_MC, 4, 3))
    Z_sb = rng10.normal(0.0, s_zs, (N_MC, 3))
    L_sb = P_STR[None, :, :] + rng10.normal(0.0, s_ds, (N_MC, 4, 3))
    rcb = batch_ang_rmsd(Z_cb, L_cb)
    rsb = batch_ang_rmsd(Z_sb, L_sb)
    df_b = rcb - rsb
    cat_mc_med_b.append(float(np.median(rcb)))
    str_mc_med_b.append(float(np.median(rsb)))
    diff_mc_med_b.append(float(np.median(df_b)))
    all_diff_draws_b[idx] = df_b

# Cohort-level median difference distribution across the 10,000 simulated 80-entry cohorts
cohort_med_u = np.median(all_diff_draws_u, axis=0)
cohort_med_b = np.median(all_diff_draws_b, axis=0)
# Also per-entry distribution of simulated diffs (pooled 80 x 10,000)
print(f"  Uniform DPI (sigma_1D = DPI): expected cat RMSD med={np.median(cat_mc_med_u):.2f}, str RMSD med={np.median(str_mc_med_u):.2f}")
print(f"    Cohort-median (cat-str) null: mean={np.mean(cohort_med_u):+.3f} deg, 95% interval=[{np.percentile(cohort_med_u,2.5):+.3f}, {np.percentile(cohort_med_u,97.5):+.3f}] deg (fraction of 2.95 deg: {100*np.mean(cohort_med_u)/2.95:.1f}%)")
print(f"  B-scaled DPI (sigma_1D = DPI*sqrt(B/Bavg)): expected cat RMSD med={np.median(cat_mc_med_b):.2f}, str RMSD med={np.median(str_mc_med_b):.2f}")
print(f"    Cohort-median (cat-str) null: mean={np.mean(cohort_med_b):+.3f} deg, 95% interval=[{np.percentile(cohort_med_b,2.5):+.3f}, {np.percentile(cohort_med_b,97.5):+.3f}] deg (fraction of 2.95 deg: {100*np.mean(cohort_med_b)/2.95:.1f}%)")

out["item10"] = {
    "bond_lengths_A": {"cat_S": round(L_cat_S, 3), "cat_N": round(L_cat_N, 3), "cat_4th": round(L_cat_O, 3), "str_S": round(L_str_S, 3)},
    "dpi_median_A": round(float(dpi_df["dpi"].median()), 4),
    "dpi_range_A": [round(float(dpi_df["dpi"].min()), 4), round(float(dpi_df["dpi"].max()), 4)],
    "uniform_dpi": {
        "cat_rmsd_median_deg": round(float(np.median(cat_mc_med_u)), 2),
        "str_rmsd_median_deg": round(float(np.median(str_mc_med_u)), 2),
        "cohort_diff_median_mean_deg": round(float(np.mean(cohort_med_u)), 3),
        "cohort_diff_95pct_interval_deg": [round(float(np.percentile(cohort_med_u, 2.5)), 3), round(float(np.percentile(cohort_med_u, 97.5)), 3)],
        "pct_of_2_95_deg": round(float(100.0 * np.mean(cohort_med_u) / 2.95), 2),
        "entry_diff_p5_p95_deg": [round(float(np.percentile(all_diff_draws_u, 5)), 2), round(float(np.percentile(all_diff_draws_u, 95)), 2)],
    },
    "b_scaled_dpi": {
        "cat_rmsd_median_deg": round(float(np.median(cat_mc_med_b)), 2),
        "str_rmsd_median_deg": round(float(np.median(str_mc_med_b)), 2),
        "cohort_diff_median_mean_deg": round(float(np.mean(cohort_med_b)), 3),
        "cohort_diff_95pct_interval_deg": [round(float(np.percentile(cohort_med_b, 2.5)), 3), round(float(np.percentile(cohort_med_b, 97.5)), 3)],
        "pct_of_2_95_deg": round(float(100.0 * np.mean(cohort_med_b) / 2.95), 2),
        "entry_diff_p5_p95_deg": [round(float(np.percentile(all_diff_draws_b, 5)), 2), round(float(np.percentile(all_diff_draws_b, 95)), 2)],
    },
}

# =====================================================================
# ITEM 11 & ITEM 12: 6-angle decomposition + SHAPE CShM(T_d) on 222 stable catalytic rows
# =====================================================================
print("\n=== ITEMS 11 & 12: 6-angle decomposition & CShM(T_d) (222 stable catalytic rows) ===")
# Exact SHAPE CShM(T_d) implementation:
# Minimize sum_i ||q_i - s R p_pi(i)||^2 / sum_i ||q_i - q_bar||^2 * 100
# over proper rotations R in SO(3), scale s > 0, and all 24 permutations (12 even suffice by T_d symmetry, we check all 24).
# Note: in SHAPE 2.1 (Llunell et al.), for ML4 (4 vertices around central atom M):
# Standard SHAPE for 4-vertex polyhedron (without central atom) centers Q at centroid q_bar;
# OR for ML4 with central atom at origin (M fixed at origin, 4 ligands at q_i), Q is centered at M (no translation).
# Let's compute BOTH: (1) SHAPE T-4 (centered at centroid of 4 ligands, cosymlib default for T-4) and
# (2) unit-vector T-4 (bond-length-independent pure angular CShM).
PERMS_4 = list(itertools.permutations(range(4)))
def cshm_td(coords4, normalize_unit=False):
    Q = coords4.copy()
    if normalize_unit:
        Q = Q / np.linalg.norm(Q, axis=1, keepdims=True)
    # Center Q at its centroid (standard SHAPE 2.1 for 4-vertex polyhedron T-4)
    Qc = Q - Q.mean(axis=0, keepdims=True)
    denom = float(np.sum(Qc ** 2))
    if denom < 1e-12:
        return 0.0
    P0 = U_TD - U_TD.mean(axis=0, keepdims=True)  # already centered at 0, sum||p||^2 = 4
    p_norm2 = float(np.sum(P0 ** 2))
    best_s = 1e9
    for perm in PERMS_4:
        P = P0[list(perm)]
        # Optimal proper rotation R maximizing tr(R^T Qc^T P) via Kabsch SVD
        H = P.T @ Qc
        U, S, Vt = np.linalg.svd(H)
        d_sign = np.linalg.det(Vt.T @ U.T)
        if d_sign < 0:
            S[-1] = -S[-1]
        # sum ||Qc - s R P||^2 = denom + s^2 p_norm2 - 2 s sum(S)
        # optimal s = sum(S) / p_norm2
        tr_opt = float(np.sum(S))
        if tr_opt > 0:
            val = (1.0 - (tr_opt ** 2) / (denom * p_norm2)) * 100.0
        else:
            val = 100.0
        if val < best_s:
            best_s = val
    return max(0.0, best_s)

# Find the 222 stable catalytic rows (same filter as a4_class.py: site=='catalytic' and strict==relaxed=='4')
stable_cat = [
    r for r in arch_rows
    if r["site"] == "catalytic" and r["coordination_strict"] == r["coordination_relaxed"] == "4"
]
print(f"  Total stable catalytic rows in archive_zinc_sites.csv: {len(stable_cat)}")

angle_records = []
for r in stable_cat:
    pdb = r["pdb_id"]
    ch = r["chain"]
    conf = r["conformer"]
    st, _ = load_cif(pdb)
    donors = parse_donors(r["donors"])
    zn_a, matched = get_site_coords_and_b(st, ch, int(r["zinc_residue"]), conf, donors)
    # Identify Cys46 (lower seq CYS), Cys174 (higher seq CYS), His67 (HIS), and L4 (non-CYS/HIS)
    cys = sorted([m for m in matched if m[0] == "CYS"], key=lambda x: x[1])
    his = [m for m in matched if m[0] == "HIS"]
    oth = [m for m in matched if m[0] not in ("CYS", "HIS")]
    if len(cys) != 2 or len(his) != 1 or len(oth) != 1:
        continue
    c1, c2 = cys[0], cys[1]
    h1 = his[0]
    l4 = oth[0]
    zp = np.array([zn_a.pos.x, zn_a.pos.y, zn_a.pos.z])
    pts = {
        "S1": np.array([c1[3].pos.x, c1[3].pos.y, c1[3].pos.z]),
        "S2": np.array([c2[3].pos.x, c2[3].pos.y, c2[3].pos.z]),
        "N":  np.array([h1[3].pos.x, h1[3].pos.y, h1[3].pos.z]),
        "L4": np.array([l4[3].pos.x, l4[3].pos.y, l4[3].pos.z]),
    }
    def ang(k1, k2):
        v1 = pts[k1] - zp; v2 = pts[k2] - zp
        return math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2)))))))
    a_SS   = ang("S1", "S2")
    a_S1N  = ang("S1", "N")
    a_S2N  = ang("S2", "N")
    a_S1L4 = ang("S1", "L4")
    a_S2L4 = ang("S2", "L4")
    a_NL4  = ang("N",  "L4")
    six = [a_SS, a_S1N, a_S2N, a_S1L4, a_S2L4, a_NL4]
    rms_calc = math.sqrt(sum((a - TH) ** 2 for a in six) / 6.0)
    coords4 = np.vstack([pts["S1"] - zp, pts["S2"] - zp, pts["N"] - zp, pts["L4"] - zp])
    cshm_3d = cshm_td(coords4, normalize_unit=False)
    cshm_uv = cshm_td(coords4, normalize_unit=True)
    l4_cls6 = CL.get(l4[0], "Other")
    l4_cls4 = CL4.get(l4[0], "Other")
    angle_records.append({
        "pdb_id": pdb, "chain": ch, "conformer": conf,
        "resolution": float(r["resolution"]),
        "in_paired80": pdb in s25_cls,
        "l4_res": l4[0], "l4_atom": l4[2],
        "class6": l4_cls6, "class4": l4_cls4,
        "rms_csv": float(r["tetrahedral_rms_deg"]),
        "rms_calc": rms_calc,
        "cshm_td_3d": cshm_3d,
        "cshm_td_unit": cshm_uv,
        "ang_S_Zn_S": a_SS,
        "ang_S1_Zn_N": a_S1N,
        "ang_S2_Zn_N": a_S2N,
        "ang_S1_Zn_L4": a_S1L4,
        "ang_S2_Zn_L4": a_S2L4,
        "ang_N_Zn_L4": a_NL4,
        "dev_S_Zn_S": abs(a_SS - TH),
        "rmsd_core3": math.sqrt(((a_SS-TH)**2 + (a_S1N-TH)**2 + (a_S2N-TH)**2)/3.0),
        "rmsd_L4_3":  math.sqrt(((a_S1L4-TH)**2 + (a_S2L4-TH)**2 + (a_NL4-TH)**2)/3.0),
    })

adf = pd.DataFrame(angle_records)
adf.to_csv(os.path.join(OUTDIR, "item11_12_222_angles_cshm.csv"), index=False)
print(f"  Processed {len(adf)} stable catalytic observations.")

# Item 11: 6-angle decomposition by class (Alcohol vs Amide vs Water vs Other)
ang_cols = ["ang_S_Zn_S", "ang_S1_Zn_N", "ang_S2_Zn_N", "ang_S1_Zn_L4", "ang_S2_Zn_L4", "ang_N_Zn_L4", "rmsd_core3", "rmsd_L4_3", "rms_calc"]
ang_summary = {}
print("  6-angle medians by class4 (all 222 stable catalytic observations):")
for cl in ["Alcohol", "Amide", "Water", "Other"]:
    sub = adf[adf["class4"] == cl]
    ang_summary[cl] = {"n_obs": int(len(sub)), "n_entries": int(sub["pdb_id"].nunique())}
    for col in ang_cols:
        ang_summary[cl][col] = round(float(sub[col].median()), 2)
    print(f"    {cl:8s} (n={len(sub):3d}): S-Zn-S={ang_summary[cl]['ang_S_Zn_S']:.2f}, S1-N={ang_summary[cl]['ang_S1_Zn_N']:.2f}, S2-N={ang_summary[cl]['ang_S2_Zn_N']:.2f} | S1-L4={ang_summary[cl]['ang_S1_Zn_L4']:.2f}, S2-L4={ang_summary[cl]['ang_S2_Zn_L4']:.2f}, N-L4={ang_summary[cl]['ang_N_Zn_L4']:.2f} | core3_RMSD={ang_summary[cl]['rmsd_core3']:.2f}, L4_3_RMSD={ang_summary[cl]['rmsd_L4_3']:.2f}")

# Resolve 7.13 / 12.19 (text) vs 7.14 / 11.98 (Table S21)
print("\n  Resolving 7.13/12.19 vs 7.14/11.98:")
for cl in ["Alcohol", "Amide", "Water", "Other"]:
    obs_all = adf[adf["class4"] == cl]["rms_csv"].median()
    obs_80 = adf[(adf["class4"] == cl) & (adf["in_paired80"])]["rms_csv"].median()
    ent_80 = np.median([paired_nores[p]["cat"] for p in s25_ids if s25_cls[p] == cl])
    con_80 = pd.DataFrame([{"con": s25_con[p], "cat": paired_nores[p]["cat"]} for p in s25_ids if s25_cls[p] == cl]).groupby("con")["cat"].median().median()
    print(f"    {cl:8s}: all_222_obs={obs_all:.4f} ({obs_all:.2f}) | paired80_obs={obs_80:.4f} ({obs_80:.2f}) | paired80_entry_med={ent_80:.4f} ({ent_80:.2f}) | paired80_con_med={con_80:.4f} ({con_80:.2f})")

out["item11"] = {
    "n_obs": int(len(adf)),
    "by_class4": ang_summary,
    "reconciliation_713_1219_vs_714_1198": {
        cl: {
            "all_222_obs_median": round(float(adf[adf["class4"] == cl]["rms_csv"].median()), 3),
            "paired80_obs_median": round(float(adf[(adf["class4"] == cl) & (adf["in_paired80"])]["rms_csv"].median()), 3),
            "paired80_entry_median": round(float(np.median([paired_nores[p]["cat"] for p in s25_ids if s25_cls[p] == cl])), 3),
        }
        for cl in ["Alcohol", "Amide", "Water", "Other"]
    }
}

# Item 12: CShM(T_d) vs angular RMSD correlation (222 obs) & class ordering
sp_3d = spearmanr(adf["rms_calc"], adf["cshm_td_3d"])
pe_3d = pearsonr(adf["rms_calc"], adf["cshm_td_3d"])
sp_uv = spearmanr(adf["rms_calc"], adf["cshm_td_unit"])
pe_uv = pearsonr(adf["rms_calc"], adf["cshm_td_unit"])
print(f"\n  Item 12 CShM(T_d) vs Angular RMSD (n={len(adf)}):")
print(f"    3D SHAPE CShM(T-4):  Spearman rho={sp_3d.statistic:.4f} (p={sp_3d.pvalue:.3g}), Pearson r={pe_3d.statistic:.4f}")
print(f"    Unit-vec CShM(T-4):  Spearman rho={sp_uv.statistic:.4f} (p={sp_uv.pvalue:.3g}), Pearson r={pe_uv.statistic:.4f}")
cshm_cls = {}
for cl in ["Alcohol", "Other", "Water", "Amide"]:
    sub = adf[adf["class4"] == cl]
    cshm_cls[cl] = {
        "n_obs": int(len(sub)),
        "rms_median": round(float(sub["rms_calc"].median()), 2),
        "cshm_3d_median": round(float(sub["cshm_td_3d"].median()), 3),
        "cshm_unit_median": round(float(sub["cshm_td_unit"].median()), 3),
    }
    print(f"    {cl:8s}: RMSD={cshm_cls[cl]['rms_median']:.2f} deg, CShM_3D={cshm_cls[cl]['cshm_3d_median']:.3f}, CShM_unit={cshm_cls[cl]['cshm_unit_median']:.3f}")
out["item12"] = {
    "n_obs": int(len(adf)),
    "cshm_3d_spearman_rho": round(float(sp_3d.statistic), 4),
    "cshm_3d_spearman_p": float(sp_3d.pvalue),
    "cshm_3d_pearson_r": round(float(pe_3d.statistic), 4),
    "cshm_unit_spearman_rho": round(float(sp_uv.statistic), 4),
    "cshm_unit_pearson_r": round(float(pe_uv.statistic), 4),
    "by_class4": cshm_cls,
}

# =====================================================================
# SECTION D: FLOOR ANALYSES (Items 13-16)
# =====================================================================
print("\n=== ITEMS 13-15: Floor analyses (pair_geometry_donors.csv) ===")
CLASS_I = ["P00325", "P00326", "P00327", "P00328", "P07327"]
pairs_df = pd.read_csv(os.path.join(FLOOR_DIR, "pair_geometry_donors.csv"))
entries_df = pd.read_csv(os.path.join(FLOOR_DIR, "B2_MDR_Zn_xray_entries.csv"))
res_map = dict(zip(entries_df["pdb_id"].str.upper(), entries_df["resolution_angstrom"]))

fl = pairs_df[(pairs_df["is_match"] == True) & (pairs_df["uniprot"].isin(CLASS_I))].copy()
fl["pdb_a"] = fl["pdb_a"].str.upper()
fl["pdb_b"] = fl["pdb_b"].str.upper()
fl["abs_dmin"] = fl["diff_min_distance"].abs()
fl["abs_ang"] = fl["diff_angular_rmsd"].abs()
fl["abs_tau4"] = fl["diff_tau4"].abs()
fl["worse_res"] = [max(res_map[a], res_map[b]) for a, b in zip(fl["pdb_a"], fl["pdb_b"])]
fl["better_res"] = [min(res_map[a], res_map[b]) for a, b in zip(fl["pdb_a"], fl["pdb_b"])]
print(f"  Total Class I matched site pairs: {len(fl)}, entry pairs: {len(fl[['pdb_a','pdb_b']].drop_duplicates())}, crystal forms: {fl['group_id'].nunique()}")

# Item 13: 18 crystal-form table
g18_rows = []
for gid, sub in fl.groupby("group_id"):
    pdbs = sorted(set(sub["pdb_a"]).union(set(sub["pdb_b"])))
    ress = [res_map[p] for p in pdbs]
    n_ep = len(sub[["pdb_a", "pdb_b"]].drop_duplicates())
    g18_rows.append({
        "group_id": gid,
        "spacegroup": sub["sg"].iloc[0],
        "uniprot": sub["uniprot"].iloc[0],
        "construct": sub["construct"].iloc[0],
        "n_entries": len(pdbs),
        "n_entry_pairs": n_ep,
        "n_site_pairs": len(sub),
        "res_min": round(min(ress), 2),
        "res_max": round(max(ress), 2),
        "median_abs_dmin": round(float(sub["abs_dmin"].median()), 4),
        "median_abs_ang": round(float(sub["abs_ang"].median()), 2),
        "pdbs": ",".join(pdbs),
    })
g18_df = pd.DataFrame(g18_rows).sort_values("group_id")
g18_df.to_csv(os.path.join(OUTDIR, "item13_18_crystal_forms.csv"), index=False)
print(f"  Item 13: Saved {len(g18_df)} crystal-form rows.")

# Item 14: Map fourth-donor CCD code to each site in fl (using archive_zinc_sites.csv)
# Build lookup: (pdb_id, chain, zinc_residue) -> (site_type, fourth_donor_ccd)
site_l4 = {}
for r in arch_rows:
    key = (r["pdb_id"].upper(), r["chain"], int(r["zinc_residue"]))
    if r["site"] == "structural":
        site_l4[key] = ("structural", "S4")
    else:
        ds = parse_donors(r["donors"])
        nonprot = [d[0] for d in ds if d[0] not in ("CYS", "HIS")]
        site_l4[key] = ("catalytic", "|".join(sorted(set(nonprot))) if nonprot else "NONE")

def parse_site_id(sid):
    # e.g. 'A/ZN375' -> ('A', 375)
    ch, rest = sid.split("/")
    num = int(rest.replace("ZN", ""))
    return ch, num

site_type_a, l4_a, site_type_b, l4_b = [], [], [], []
for _, r in fl.iterrows():
    ca, na = parse_site_id(r["site_id"])
    cb, nb = parse_site_id(r["site_b"])
    ta, da = site_l4.get((r["pdb_a"], ca, na), ("unknown", "unknown"))
    tb, db = site_l4.get((r["pdb_b"], cb, nb), ("unknown", "unknown"))
    site_type_a.append(ta); l4_a.append(da)
    site_type_b.append(tb); l4_b.append(db)

fl["site_type_a"] = site_type_a
fl["l4_a"] = l4_a
fl["site_type_b"] = site_type_b
fl["l4_b"] = l4_b
fl["same_l4_ccd"] = (fl["l4_a"] == fl["l4_b"]) & (fl["l4_a"] != "unknown") & (fl["l4_a"] != "NONE")

# Cluster bootstrap helper (crystal-form clustered, B=20,000, seed=20261112)
def floor_cluster_boot(df_sub, seed=SEED, B=20000):
    rng_f = np.random.default_rng(seed)
    grps = sorted(df_sub["group_id"].unique())
    by_g_dmin = [df_sub[df_sub["group_id"] == g]["abs_dmin"].dropna().values for g in grps]
    by_g_ang  = [df_sub[df_sub["group_id"] == g]["abs_ang"].dropna().values  for g in grps]
    ng = len(grps)
    bd, ba = [], []
    for i in range(B):
        picks = rng_f.integers(0, ng, size=ng)
        vd = np.concatenate([by_g_dmin[p] for p in picks if len(by_g_dmin[p]) > 0])
        va = np.concatenate([by_g_ang[p]  for p in picks if len(by_g_ang[p]) > 0])
        if len(vd) > 0: bd.append(float(np.median(vd)))
        if len(va) > 0: ba.append(float(np.median(va)))
    ang_valid = df_sub["abs_ang"].dropna()
    return {
        "n_site_pairs": int(len(df_sub)),
        "n_site_pairs_ang_valid": int(len(ang_valid)),
        "n_entry_pairs": int(len(df_sub[["pdb_a", "pdb_b"]].drop_duplicates())),
        "n_crystal_forms": int(ng),
        "median_abs_dmin_A": round(float(df_sub["abs_dmin"].dropna().median()), 4),
        "ci_abs_dmin_A": [round(float(np.percentile(bd, 2.5)), 4), round(float(np.percentile(bd, 97.5)), 4)],
        "median_abs_ang_deg": round(float(ang_valid.median()), 2),
        "ci_abs_ang_deg": [round(float(np.percentile(ba, 2.5)), 2), round(float(np.percentile(ba, 97.5)), 2)],
    }

fl_le20 = fl[fl["worse_res"] <= 2.0]
fl_same_all = fl[fl["same_l4_ccd"]]
fl_same_cat = fl[(fl["same_l4_ccd"]) & (fl["site_type_a"] == "catalytic")]
fl_same_str = fl[(fl["same_l4_ccd"]) & (fl["site_type_a"] == "structural")]
fl_same_cat_le20 = fl_same_cat[fl_same_cat["worse_res"] <= 2.0]
fl_same_all_le20 = fl_same_all[fl_same_all["worse_res"] <= 2.0]

# Also entry-pair level (matching floor_class_I.py's 170 <=2.0 A entry pairs!)
ep = fl.groupby(["group_id", "pdb_a", "pdb_b"], as_index=False).agg(
    md=("abs_dmin", "median"),
    ma=("abs_ang", "median"),
    worse_res=("worse_res", "first"),
)
print(f"  Entry pairs total={len(ep)}, <=2.0 A={int((ep['worse_res']<=2.0).sum())}, >2.0 A={int((ep['worse_res']>2.0).sum())}")
print(f"  Site pairs unknown site mapping: {int((fl['l4_a']=='unknown').sum() + (fl['l4_b']=='unknown').sum())}")

item14_res = {
    "all_site_pairs": floor_cluster_boot(fl),
    "le20_site_pairs": floor_cluster_boot(fl_le20),
    "same_l4_all_sites": floor_cluster_boot(fl_same_all),
    "same_l4_all_sites_le20": floor_cluster_boot(fl_same_all_le20),
    "same_l4_catalytic_only": floor_cluster_boot(fl_same_cat),
    "same_l4_catalytic_only_le20": floor_cluster_boot(fl_same_cat_le20),
    "structural_only": floor_cluster_boot(fl_same_str),
}
# Entry-pair level bootstrap for <=2.0 A (170 entry pairs)
def ep_cluster_boot(ep_sub, seed=SEED, B=20000):
    rng_f = np.random.default_rng(seed)
    grps = sorted(ep_sub["group_id"].unique())
    by_g_d = [ep_sub[ep_sub["group_id"] == g]["md"].values for g in grps]
    by_g_a = [ep_sub[ep_sub["group_id"] == g]["ma"].values for g in grps]
    ng = len(grps)
    bd, ba = np.empty(B), np.empty(B)
    for i in range(B):
        picks = rng_f.integers(0, ng, size=ng)
        bd[i] = np.median(np.concatenate([by_g_d[p] for p in picks]))
        ba[i] = np.median(np.concatenate([by_g_a[p] for p in picks]))
    return {
        "n_entry_pairs": int(len(ep_sub)),
        "n_crystal_forms": int(ng),
        "median_abs_dmin_A": round(float(ep_sub["md"].median()), 4),
        "ci_abs_dmin_A": [round(float(np.percentile(bd, 2.5)), 4), round(float(np.percentile(bd, 97.5)), 4)],
        "median_abs_ang_deg": round(float(ep_sub["ma"].median()), 2),
        "ci_abs_ang_deg": [round(float(np.percentile(ba, 2.5)), 2), round(float(np.percentile(ba, 97.5)), 2)],
    }
item14_res["entry_pairs_all_198"] = ep_cluster_boot(ep)
item14_res["entry_pairs_le20_170"] = ep_cluster_boot(ep[ep["worse_res"] <= 2.0])

for k, v in item14_res.items():
    print(f"  Floor [{k:28s}]: {v}")
out["item13"] = g18_rows
out["item14"] = item14_res

# Item 15: Regression of pair difference ~ worse_res with crystal-form clustered SE
print("\n=== ITEM 15: Regression pair_diff ~ worse_res (crystal-form clustered SE) ===")
item15_res = {}
for level_name, df_reg, col_d, col_a in [
    ("entry_pair_198", ep, "md", "ma"),
    ("site_pair_all", fl, "abs_dmin", "abs_ang"),
]:
    for resp_name, ycol in [("abs_dmin_A", col_d), ("abs_ang_deg", col_a)]:
        sub_r = df_reg.dropna(subset=[ycol, "worse_res"])
        X = sm.add_constant(sub_r["worse_res"].values)
        groups = sub_r["group_id"].values
        y = sub_r[ycol].values
        fit = sm.OLS(y, X).fit(cov_type="cluster", cov_kwds={"groups": groups})
        ci = fit.conf_int()
        key = f"{level_name}_{resp_name}"
        item15_res[key] = {
            "n": int(len(sub_r)),
            "n_clusters": int(sub_r["group_id"].nunique()),
            "intercept": round(float(fit.params[0]), 4),
            "slope_per_A": round(float(fit.params[1]), 4),
            "clustered_SE": round(float(fit.bse[1]), 4),
            "ci_95": [round(float(ci[1, 0]), 4), round(float(ci[1, 1]), 4)],
            "p_value": float(fit.pvalues[1]),
            "r_squared": round(float(fit.rsquared), 4),
        }
        print(f"  {key:28s}: n={len(sub_r)}, slope={item15_res[key]['slope_per_A']:+.4f} (SE {item15_res[key]['clustered_SE']:.4f}, 95% CI {item15_res[key]['ci_95']}, p={item15_res[key]['p_value']:.4g})")
out["item15"] = item15_res

# =====================================================================
# ITEM 16: Unit-cell difference distribution (16 and 14 passing pairs)
#   Where does 8G41-8G39 (0.78%, 0.21 deg) sit? Formula verification.
# =====================================================================
print("\n=== ITEM 16: Unit-cell difference distribution (NADH pairs) ===")
nadh210 = pd.read_csv(os.path.join(CORE, "revision/all_210_nadh_pairs.csv"))
p16 = nadh210[nadh210["pass_2pct_1deg"] == True].copy()
p14 = nadh210[nadh210["pass_0.5pct_0.5deg"] == True].copy()
p16_1pct = nadh210[nadh210["pass_1pct_1deg"] == True].copy()
print(f"  pass_5pct_3deg={int(nadh210['pass_5pct_3deg'].sum())}, pass_2pct_1deg={len(p16)}, pass_1pct_1deg={len(p16_1pct)}, pass_0.5pct_0.5deg={len(p14)}")
p16_sorted = p16.sort_values("max_edge_difference_percent")
print("  16 passing pairs (2%/1deg, same construct & spacegroup):")
for rank, (_, r) in enumerate(p16_sorted.iterrows(), 1):
    mark = " <--- 8G41-8G39" if {r["pdb_a"], r["pdb_b"]} == {"8G41", "8G39"} else ""
    print(f"    #{rank:2d} {r['pdb_a']}-{r['pdb_b']}: edge={r['max_edge_difference_percent']:.3f}%, angle={r['max_angle_difference_deg']:.3f} deg, pass0.5={r['pass_0.5pct_0.5deg']}{mark}")

row_8g = p16[(p16["pdb_a"].isin(["8G39","8G41"])) & (p16["pdb_b"].isin(["8G39","8G41"]))].iloc[0]
edge_8g = float(row_8g["max_edge_difference_percent"])
ang_8g = float(row_8g["max_angle_difference_deg"])
rank_edge_16 = int((p16["max_edge_difference_percent"] <= edge_8g + 1e-9).sum())
rank_ang_16 = int((p16["max_angle_difference_deg"] <= ang_8g + 1e-9).sum())
out["item16"] = {
    "formula": "max_{i in {a,b,c}} (|x_i - y_i| / ((x_i + y_i) / 2)) * 100% (denominator = arithmetic mean of the two cell edges)",
    "n_pass_5pct_3deg": int(nadh210["pass_5pct_3deg"].sum()),
    "n_pass_2pct_1deg": int(len(p16)),
    "n_pass_1pct_1deg": int(len(p16_1pct)),
    "n_pass_0.5pct_0.5deg": int(len(p14)),
    "p16_edge_pct": {
        "min": round(float(p16["max_edge_difference_percent"].min()), 3),
        "median": round(float(p16["max_edge_difference_percent"].median()), 3),
        "p75": round(float(p16["max_edge_difference_percent"].quantile(0.75)), 3),
        "max": round(float(p16["max_edge_difference_percent"].max()), 3),
    },
    "p16_angle_deg": {
        "min": round(float(p16["max_angle_difference_deg"].min()), 3),
        "median": round(float(p16["max_angle_difference_deg"].median()), 3),
        "max": round(float(p16["max_angle_difference_deg"].max()), 3),
    },
    "p14_edge_pct": {
        "min": round(float(p14["max_edge_difference_percent"].min()), 3),
        "median": round(float(p14["max_edge_difference_percent"].median()), 3),
        "max": round(float(p14["max_edge_difference_percent"].max()), 3),
    },
    "p14_angle_deg": {
        "min": round(float(p14["max_angle_difference_deg"].min()), 3),
        "median": round(float(p14["max_angle_difference_deg"].median()), 3),
        "max": round(float(p14["max_angle_difference_deg"].max()), 3),
    },
    "pair_8G41_8G39": {
        "edge_pct": round(edge_8g, 3),
        "angle_deg": round(ang_8g, 3),
        "rank_in_16_by_edge": f"{rank_edge_16}/16 (largest)",
        "rank_in_16_by_angle": f"{rank_ang_16}/16",
        "in_14_strict_0.5pct": bool(row_8g["pass_0.5pct_0.5deg"]),
    }
}
p16_sorted.to_csv(os.path.join(OUTDIR, "item16_nadh_16_pairs_cell_dist.csv"), index=False)

with open(os.path.join(OUTDIR, "tur4_cd_results.json"), "w") as f:
    json.dump(out, f, indent=2)
print("\nSaved tur4_cd_results.json successfully.")
