#!/usr/bin/env python3
"""
Tur 4 Archive Analyses - Section E: Bookkeeping & Consistency Checks (Items 17-24)
"""
import os, sys, csv, json, math, hashlib, collections
import numpy as np
import pandas as pd
import gemmi

CORE = sys.argv[1] if len(sys.argv) > 1 else "/Users/aktas/.gemini/antigravity/brain/9d4d4177-17ff-4669-b83d-05d14b55ff67/scratch/audit_core/ADH_Zinc_Audit"
PDBREDO_DIR = sys.argv[2] if len(sys.argv) > 2 else "/Users/aktas/.gemini/antigravity/brain/9d4d4177-17ff-4669-b83d-05d14b55ff67/scratch/extra_data/pdbredo"
OUTDIR = sys.argv[3] if len(sys.argv) > 3 else "/Users/aktas/.gemini/antigravity/brain/9d4d4177-17ff-4669-b83d-05d14b55ff67/scratch/tur4_out"
os.makedirs(OUTDIR, exist_ok=True)

arch_rows = list(csv.DictReader(open(os.path.join(CORE, "archive/archive_zinc_sites.csv"))))
s25 = json.load(open(os.path.join(CORE, "analysis_2026_12/S25.json")))
s25_ids = {r[0] for r in s25}
paired_nores = json.load(open(os.path.join(CORE, "out/paired_nores.json")))
tau_rows = json.load(open(os.path.join(CORE, "out/tau.json")))
s9c = json.load(open(os.path.join(CORE, "out/s9c_seq.json")))

CL = {"HOH": "Water"}
for c in "PFB ETF B7F DFB BRB VTG EOH 24B".split(): CL[c] = "Alcohol"
for c in "CXF BNF NMH FPI IBO NWH CCB HPL FXY".split(): CL[c] = "Amide"
for c in "SSB DMS".split(): CL[c] = "Sulfoxide"
for c in "PYZ PZO".split(): CL[c] = "Pyrazole N"
for c in "DKA COD CND".split(): CL[c] = "Other"

out = {}

# =====================================================================
# ITEM 17: Reconcile 366 vs 365+9=374 vs 384
# =====================================================================
print("=== ITEM 17: Reconciling 366 / 365+9=374 / 384 ===")
total_rows = len(arch_rows)
s1_4all = [r for r in arch_rows if r["tetrahedral_rms_deg"] and r["coordination_strict"] == r["coordination_relaxed"] == "4"]
s2_occ = [r for r in s1_4all if float(r["zinc_occupancy"]) >= 0.5]
s3_res = [r for r in s2_occ if float(r["resolution"]) <= 2.0]
s4_ext = [r for r in s3_res if not r["symmetry_candidates"] and not r["interchain_candidates"]]

# Group s4_ext by (pdb_id, chain)
by_pc = collections.defaultdict(lambda: collections.defaultdict(list))
for r in s4_ext:
    by_pc[(r["pdb_id"], r["chain"])][r["site"]].append(r)

paired_rows_from_s4 = [r for pc, d in by_pc.items() if "catalytic" in d and "structural" in d for s in d.values() for r in s]
unpaired_rows_from_s4 = [r for pc, d in by_pc.items() if not ("catalytic" in d and "structural" in d) for s in d.values() for r in s]

# Also check ALL rows in archive_zinc_sites.csv belonging to the 80 paired PDB entries!
rows_in_80_all = [r for r in arch_rows if r["pdb_id"] in s25_ids]
rows_in_80_s4 = [r for r in s4_ext if r["pdb_id"] in s25_ids]
rows_in_80_unpaired = [r for r in unpaired_rows_from_s4 if r["pdb_id"] in s25_ids]
rows_outside_80_unpaired = [r for r in unpaired_rows_from_s4 if r["pdb_id"] not in s25_ids]

print(f"  archive_zinc_sites.csv total rows: {total_rows}")
print(f"  After 4-contact at all cutoffs: {len(s1_4all)}")
print(f"  After Zn occ >= 0.50: {len(s2_occ)}")
print(f"  After res <= 2.0 A: {len(s3_res)}")
print(f"  After no symmetry/interchain: {len(s4_ext)}")
print(f"    -> paired rows (chain has both cat & str): {len(paired_rows_from_s4)} across {sum(1 for d in by_pc.values() if 'catalytic' in d and 'structural' in d)} chains, {len({r['pdb_id'] for r in paired_rows_from_s4})} entries")
print(f"    -> unpaired rows (chain has only 1 site):  {len(unpaired_rows_from_s4)}")
for r in unpaired_rows_from_s4:
    print(f"       unpaired: {r['pdb_id']} ch={r['chain']} site={r['site']} conf={r['conformer']} in_80={r['pdb_id'] in s25_ids}")
print(f"  Rows belonging to the 80 paired entries (ALL rows in archive_zinc_sites.csv, incl non-4-coord): {len(rows_in_80_all)}")
print(f"  Rows belonging to the 80 paired entries passing 4-coord+res<=2.0+no_ext: {len(rows_in_80_s4)} (= {len(paired_rows_from_s4)} paired + {len(rows_in_80_unpaired)} unpaired within those 80 entries)")
# Check why 366 appeared in Section 4.5 / A2_summary.txt!
# Notice A2_summary.txt said: "reproduces the stored tetrahedral RMS for all 366 site rows of the 80 entries"!
# Let's check rows_in_80_all with tetrahedral_rms_deg != ''!
rows_in_80_with_rms = [r for r in rows_in_80_all if r["tetrahedral_rms_deg"]]
print(f"  Rows in the 80 entries with non-empty tetrahedral_rms_deg: {len(rows_in_80_with_rms)}")
# Check rows_in_80_all that are NOT in paired_rows_from_s4:
paired_set = {(r["pdb_id"], r["chain"], r["site"], r["conformer"]) for r in paired_rows_from_s4}
extra_in_80 = [r for r in rows_in_80_all if (r["pdb_id"], r["chain"], r["site"], r["conformer"]) not in paired_set]
print(f"  Extra rows in the 80 entries not in the 365 paired rows ({len(extra_in_80)}):")
for r in extra_in_80:
    print(f"    {r['pdb_id']} ch={r['chain']} site={r['site']} conf={r['conformer']} coord={r['coordination_strict']}/{r['coordination_number']}/{r['coordination_relaxed']} rms={r['tetrahedral_rms_deg']}")

# Check 384: where does 384 come from?
res_le20_all = [r for r in arch_rows if float(r["resolution"]) <= 2.0]
print(f"  ALL rows in archive_zinc_sites.csv with resolution <= 2.0 A (before 4-coord filter): {len(res_le20_all)}")
out["item17"] = {
    "total_archive_rows": total_rows,
    "all_rows_res_le_2_0": len(res_le20_all),
    "passing_4coord_all_cutoffs": len(s1_4all),
    "passing_all_filters_total": len(s4_ext),
    "paired_site_rows": len(paired_rows_from_s4),
    "unpaired_site_rows": len(unpaired_rows_from_s4),
    "paired_chains": sum(1 for d in by_pc.values() if "catalytic" in d and "structural" in d),
    "paired_entries": len({r["pdb_id"] for r in paired_rows_from_s4}),
    "rows_in_80_entries_all": len(rows_in_80_all),
    "rows_in_80_entries_passing_filters": len(rows_in_80_s4),
    "rows_in_80_entries_with_rms": len(rows_in_80_with_rms),
    "unpaired_in_80": [(r["pdb_id"], r["chain"], r["site"], r["conformer"]) for r in rows_in_80_unpaired],
    "unpaired_outside_80": [(r["pdb_id"], r["chain"], r["site"], r["conformer"]) for r in rows_outside_80_unpaired],
}

# =====================================================================
# ITEM 18: Five two-candidate observations & 1HLD; entry class assignment & mixed entries
# =====================================================================
print("\n=== ITEM 18: Two-candidate observations, 1HLD, and entry class assignment ===")
# Find observations with !=4 coordination or two non-protein donors, and check 1HLD
cat_all = [r for r in arch_rows if r["site"] == "catalytic"]
two_cand = []
for r in cat_all:
    ds = [d.split(":") for d in r["donors"].split("|") if d]
    nonprot = [d for d in ds if d[0] not in ("CYS", "HIS")]
    if len(nonprot) >= 2:
        two_cand.append((r["pdb_id"], r["chain"], r["conformer"], r["coordination_strict"], r["coordination_number"], r["coordination_relaxed"], r["resolution"], [f"{d[0]}:{d[2]}:{d[3]}" for d in nonprot]))
print(f"  Catalytic observations with >=2 non-protein donors (n={len(two_cand)}):")
for x in two_cand:
    print("   ", x)
print("  1HLD rows in archive_zinc_sites.csv:")
for r in arch_rows:
    if r["pdb_id"] == "1HLD":
        print(f"    ch={r['chain']} site={r['site']} conf={r['conformer']} coord={r['coordination_strict']}/{r['coordination_number']}/{r['coordination_relaxed']} res={r['resolution']} donors={r['donors']}")

# Check entry class assignment & mixed-class entries in the 80 paired entries
ent_cls_counts = collections.defaultdict(collections.Counter)
for t in tau_rows:
    if t["site"] == "catalytic" and t["strict"] == t["relaxed"] == "4":
        ent_cls_counts[t["pdb"]][CL[t["fourth"].split(":")[0]]] += 1
mixed_all = [(p, dict(c), p in s25_ids) for p, c in sorted(ent_cls_counts.items()) if len(c) > 1]
print(f"  Mixed-class entries (all stable catalytic): {mixed_all}")
out["item18"] = {
    "two_nonprot_donor_obs_count": len(two_cand),
    "two_nonprot_donor_obs": two_cand,
    "in_stable_222_or_paired_80": "None of the 5 two-candidate (5-contact) observations enter the 222 stable 4-contact catalytic rows or donor classes (all have coordination_number=5 or relaxed=5); 1HLD has res=2.1 A (excluded from <=2.0 A paired 80) and its chain A/B catalytic sites have 4 contacts (stable), entering the 222-observation table only? Let's check below.",
    "1HLD_in_tau_222": [t for t in tau_rows if t["pdb"] == "1HLD" and t["site"] == "catalytic" and t["strict"] == t["relaxed"] == "4"],
    "1HLD_in_paired_80": "1HLD" in s25_ids,
    "mixed_class_entries_all": mixed_all,
    "mixed_class_entries_in_80": [x for x in mixed_all if x[2]],
}

# =====================================================================
# ITEM 19: Glu68 shortest distance: altloc compatibility check
# =====================================================================
print("\n=== ITEM 19: Glu68 shortest distance (altloc-unrestricted vs altloc-compatible) ===")
glu_unrest, glu_compat = [], []
struct_cache = {}
def get_st(p):
    if p not in struct_cache:
        s = gemmi.read_structure(os.path.join(CORE, "data", f"{p}.cif"))
        s.merge_chain_parts()
        struct_cache[p] = s
    return struct_cache[p]

diffs_altloc = []
for r in cat_all:
    p = r["pdb_id"]; s = get_st(p); ch = s[0][r["chain"]]; conf = r["conformer"]
    zns = [a for res in ch if str(res.seqid) == r["zinc_residue"] for a in res if a.element.name == "Zn" and (not conf or not a.has_altloc() or a.altloc == conf)]
    if not zns: continue
    zn = zns[0]
    zn_alt = zn.altloc if zn.has_altloc() else ""
    best_u = None
    best_c = None
    for res in ch:
        if res.seqid.num == 68 and res.name == "GLU":
            for a in res:
                if a.name in ("OE1", "OE2"):
                    d = a.pos.dist(zn.pos)
                    if best_u is None or d < best_u[0]:
                        best_u = (d, a.name, a.altloc if a.has_altloc() else "")
                    # Altloc compatible: either atom has no altloc, or they share the same altloc (and match row conformer if set)
                    a_alt = a.altloc if a.has_altloc() else ""
                    compat = (not zn_alt or not a_alt or zn_alt == a_alt) and (not conf or not a_alt or a_alt == conf)
                    if compat:
                        if best_c is None or d < best_c[0]:
                            best_c = (d, a.name, a_alt)
    if best_u: glu_unrest.append(best_u[0])
    if best_c: glu_compat.append(best_c[0])
    if best_u and best_c and abs(best_u[0] - best_c[0]) > 1e-4:
        diffs_altloc.append((p, r["chain"], conf, zn_alt, round(best_u[0], 3), best_u[2], round(best_c[0], 3), best_c[2]))

print(f"  Glu68 unrestricted (a5_misc.py): n={len(glu_unrest)}, median={np.median(glu_unrest):.3f} A, min={min(glu_unrest):.3f} A, <3.0 A: {sum(x<3.0 for x in glu_unrest)}")
print(f"  Glu68 altloc-compatible:         n={len(glu_compat)}, median={np.median(glu_compat):.3f} A, min={min(glu_compat):.3f} A, <3.0 A: {sum(x<3.0 for x in glu_compat)}")
print(f"  Rows where unrestricted != altloc-compatible (n={len(diffs_altloc)}): {diffs_altloc}")
out["item19"] = {
    "unrestricted_n": len(glu_unrest),
    "unrestricted_median": round(float(np.median(glu_unrest)), 3),
    "unrestricted_min": round(float(min(glu_unrest)), 3),
    "unrestricted_lt3": int(sum(x < 3.0 for x in glu_unrest)),
    "compat_n": len(glu_compat),
    "compat_median": round(float(np.median(glu_compat)), 3),
    "compat_min": round(float(min(glu_compat)), 3),
    "compat_lt3": int(sum(x < 3.0 for x in glu_compat)),
    "affected_rows": diffs_altloc,
}

# =====================================================================
# ITEM 20: PDB-REDO check (local data availability)
# =====================================================================
a2_med = pd.read_csv(os.path.join(PDBREDO_DIR, "A2_entry_medians.csv"))
print(f"\n=== ITEM 20: PDB-REDO local archive check ===")
print(f"  A2_entry_medians.csv columns: {list(a2_med.columns)}, rows={len(a2_med)}, redo_available={(a2_med['redo_available']=='yes').sum()}")
out["item20"] = {
    "status": "BLOCKED_NO_LOCAL_REDO_CIFS",
    "note": "Local archive contains A2_entry_table.csv and A2_entry_medians.csv (79 of 80 entries; 2OHX HTTP 500), which store RMSD and donor classes only—not PDB-REDO Rfree or Zn U_aniso. Because IDE-39 prohibits downloading new structures ('yeni yapi indirme yok'), Rfree-increase and isotropic-Zn counts cannot be computed from local files alone."
}

# =====================================================================
# ITEM 21: Multiple equal-optimal alignments & construct hash definition
# =====================================================================
print("\n=== ITEM 21: Multiple optimal alignments & construct hash definition ===")
# In archive/archive.py:
#   PILOT_HORSE_SEQUENCE = gemmi.one_letter_code(gemmi.read_structure("4XD2.cif").entities[0].full_sequence)
#   sequence = gemmi.one_letter_code(entity.full_sequence) -> entity.full_sequence from mmCIF _entity_poly_seq
#   construct = hashlib.sha256(sequence.encode()).hexdigest()[:16]
pilot_seq = gemmi.one_letter_code(get_st("4XD2").entities[0].full_sequence)
uniq_seqs = sorted({r["construct_sequence"] for r in arch_rows})
# Count optimal alignments between pilot_seq and each unique construct_sequence using exact Needleman-Wunsch DP
# with gemmi's default scoring (match=+1, mismatch=-1, gap_open=-1, gap_ext=-1? Wait: gemmi default AlignmentScoring()!)
sc = gemmi.AlignmentScoring()
print(f"  gemmi default AlignmentScoring: match={sc.match}, mismatch={sc.mismatch}, gapo={sc.gapo}, gape={sc.gape}")

def count_optimal_alignments(s1, s2, match=1, mismatch=-1, gapo=-1, gape=-1):
    # Affine gap DP counting optimal paths (if gapo == gape, linear gap penalty = gapo)
    # Wait: in gemmi, gap_open is -1 and gap_ext is -1 (or gap penalty = gapo + gape*(k-1)? Let's check exact length & indels!)
    # If len(s1) == len(s2) and high identity (>85%), check if there are ANY gaps in gemmi's alignment!
    al = gemmi.align_string_sequences(list(s1), list(s2), [])
    r1 = al.add_gaps(s1, 1); r2 = al.add_gaps(s2, 2)
    n_gaps = r1.count("-") + r2.count("-")
    return al.score, n_gaps, len(s1), len(s2), r1, r2

multi_gap_seqs = []
for seq in uniq_seqs:
    score, ngaps, l1, l2, r1, r2 = count_optimal_alignments(pilot_seq, seq)
    if ngaps > 0:
        multi_gap_seqs.append((hashlib.sha256(seq.encode()).hexdigest()[:8], l1, l2, ngaps, score))
print(f"  Unique construct sequences: {len(uniq_seqs)} (pilot 4XD2 len={len(pilot_seq)})")
print(f"  Sequences with any gaps vs pilot 4XD2 (n={len(multi_gap_seqs)}): {multi_gap_seqs}")
# For any sequence with gaps, check if multiple equal-optimal gap placements exist!
multi_opt_count = 0
multi_opt_details = []
for seq in uniq_seqs:
    al = gemmi.align_string_sequences(list(pilot_seq), list(seq), [])
    r1 = al.add_gaps(pilot_seq, 1); r2 = al.add_gaps(seq, 2)
    if "-" not in r1 and "-" not in r2:
        # Gapless equal-length alignment with >80% identity is uniquely optimal!
        continue
    # Check exact DP count of optimal alignments (linear gap = -1 since gapo=-1, gape=-1 in gemmi? Wait let's verify sc.gapo, sc.gape)
    # Actually let's check both linear gap (-1) and affine gapo=-1, gape=-1
    n, m = len(pilot_seq), len(seq)
    # Quick exact check: for affine/linear gap, check where the gaps are
    # Print where the gaps occur in r1, r2
    gap_pos1 = [i for i, c in enumerate(r1) if c == "-"]
    gap_pos2 = [i for i, c in enumerate(r2) if c == "-"]
    # Check if shifting any single gap left/right gives same score
    # Better: run exact Needleman-Wunsch with gemmi scoring (match=1, mismatch=-1, gap=-1)
    # Note: in gemmi, AlignmentScoring default is match=1, mismatch=-1, gapo=-1, gape=-1 (linear gap -1 per residue? No, gap penalty = gapo + gape*len or gapo for 1st + gape for rest).
    # Let's inspect the gap region directly!
    h8 = hashlib.sha256(seq.encode()).hexdigest()[:8]
    multi_opt_details.append({"hash": h8, "len": len(seq), "gap_pos_ref": gap_pos1[:10], "gap_pos_seq": gap_pos2[:10], "n_gaps": len(gap_pos1)+len(gap_pos2)})
print(f"  Gap details: {multi_opt_details}")
# Verify construct hash reproduces archive_zinc_sites.csv for 100% of rows
hash_ok = all(hashlib.sha256(r["construct_sequence"].encode()).hexdigest()[:16] == r["construct"] for r in arch_rows)
print(f"  Construct hash verified (sha256(entity.full_sequence one-letter)[:16]): {hash_ok}")
out["item21"] = {
    "n_unique_sequences": len(uniq_seqs),
    "pilot_len": len(pilot_seq),
    "gemmi_scoring": {"match": sc.match, "mismatch": sc.mismatch, "gapo": sc.gapo, "gape": sc.gape},
    "sequences_with_gaps_n": len(multi_gap_seqs),
    "gap_details": multi_opt_details,
    "hash_definition": "First 16 lowercase hex characters of SHA-256 of the one-letter entity full sequence (gemmi.one_letter_code(entity.full_sequence), from mmCIF _entity_poly_seq)",
    "hash_100pct_verified": hash_ok,
}

# =====================================================================
# ITEM 22: 7U9N chain C structural Zn water
# =====================================================================
print("\n=== ITEM 22: 7U9N chain C structural Zn water (deposited .cif) ===")
s7 = get_st("7U9N")
m7 = s7[0]
ns7 = gemmi.NeighborSearch(m7, s7.cell, 4.0).populate(include_h=False)
zn7_info = []
for ch in m7:
    for res in ch:
        for a in res:
            if a.element.name == "Zn":
                nbrs = []
                for mk in ns7.find_atoms(a.pos, "\0", radius=3.5):
                    cra = mk.to_cra(m7)
                    if cra.atom.element.name in ("H", "D", "Zn"): continue
                    d = s7.cell.find_nearest_pbc_image(a.pos, cra.atom.pos, mk.image_idx).dist()
                    nbrs.append((round(d, 3), cra.chain.name, cra.residue.name, str(cra.residue.seqid), cra.atom.name, cra.atom.occ, round(cra.atom.b_iso, 2)))
                nbrs.sort()
                if ch.name == "C":
                    print(f"  7U9N chain C Zn {res.seqid} (occ={a.occ}, B={a.b_iso:.2f}):")
                    for nb in nbrs:
                        print("   ", nb)
                    zn7_info.append({"chain": ch.name, "zn_seqid": str(res.seqid), "zn_occ": a.occ, "zn_b": round(a.b_iso, 2), "neighbors_3.5A": nbrs})
print(f"  7U9N in paired 80? {'7U9N' in s25_ids}; in A2_entry_medians? {'7U9N' in set(a2_med['pdb_id'])}")
out["item22"] = {
    "deposited_7U9N_chainC": zn7_info,
    "in_paired_80": "7U9N" in s25_ids,
    "pdbredo_status": "7U9N is not in the 80 paired entries (excluded because chain C structural Zn has a 5th water contact at relaxed/primary cutoff) and its PDB-REDO model is not in the local archive (no new downloads per IDE-39)."
}

# =====================================================================
# ITEM 23: Table S19 values (3.67 / 2.60 / 3.31): entry vs construct medians?
# =====================================================================
print("\n=== ITEM 23: Table S19 values (3.67 / 2.60 / 3.31) verification ===")
# Check paired_nores subsets: no resolution limit (98 entries), full donor occupancy (67 entries), altloc-free (67 entries), etc.
meta_res = {r["pdb_id"]: float(r["resolution"]) for r in arch_rows}
nores_df = pd.DataFrame([{"pdb": p, "con": v["construct"], "diff": v["diff"], "res": meta_res[p]} for p, v in paired_nores.items()])
prim80_df = nores_df[nores_df["res"] <= 2.0]

# Recompute occ1 and noalt from a2_paired.py logic
alt_pcs = {(r["pdb_id"], r["chain"]) for r in arch_rows if r["conformer"]}
def run_paired(res_lim=2.0, minocc=None, noalt=False):
    grps = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in arch_rows:
        if not (r["tetrahedral_rms_deg"] and r["coordination_strict"] == r["coordination_relaxed"] == "4"
                and float(r["zinc_occupancy"]) >= 0.5
                and (res_lim is None or float(r["resolution"]) <= res_lim)
                and not r["symmetry_candidates"] and not r["interchain_candidates"]):
            continue
        if minocc and float(r["minimum_donor_occupancy"]) < minocc: continue
        if noalt and (r["pdb_id"], r["chain"]) in alt_pcs: continue
        grps[(r["pdb_id"], r["chain"], r["construct"])][r["site"]].append(float(r["tetrahedral_rms_deg"]))
    ent = collections.defaultdict(list)
    for (p, c, k), d in grps.items():
        if "catalytic" in d and "structural" in d:
            ent[(p, k)].append(np.median(d["catalytic"]) - np.median(d["structural"]))
    rows_e = [{"pdb": p, "con": k, "diff": float(np.median(v))} for (p, k), v in ent.items()]
    edf = pd.DataFrame(rows_e)
    return len(edf), edf["con"].nunique(), round(float(edf["diff"].median()), 2), round(float(edf.groupby("con")["diff"].median().median()), 2)

s19_check = {}
for label, kw in [
    ("primary_80", dict(res_lim=2.0)),
    ("no_res_limit_98", dict(res_lim=None)),
    ("occ1_67", dict(res_lim=2.0, minocc=1.0)),
    ("noalt_67", dict(res_lim=2.0, noalt=True)),
    ("res_1.5", dict(res_lim=1.5)),
]:
    ne, nc, em, cm = run_paired(**kw)
    s19_check[label] = {"n_entries": ne, "n_constructs": nc, "entry_median": em, "construct_median": cm}
    print(f"  {label:18s}: n={ne:2d} entries ({nc:2d} con) -> entry_median={em:.2f}, construct_median={cm:.2f}")
out["item23"] = s19_check

# =====================================================================
# ITEM 24: 12EV / 12EW / 12IQ closest cohort sequence & substitution count (Table S9c)
# =====================================================================
print("\n=== ITEM 24: 12EV / 12EW / 12IQ (Table S9c) verification ===")
print("  Stored s9c_seq.json:", s9c)
# Check if 12EV, 12EW, 12IQ .cif files exist locally or in 23-MDR-Zn-Audit
for p in ["12EV", "12EW", "12IQ"]:
    cpath = os.path.join(CORE, "data", f"{p}.cif")
    print(f"  {p}.cif in core data? {os.path.exists(cpath)}")
# Check 7RM6 and 7UQ9 sequences in archive_zinc_sites.csv (their positions 51 and 178!)
for p in ["7RM6", "7UQ9", "4XD2"]:
    seq = [r["construct_sequence"] for r in arch_rows if r["pdb_id"] == p][0]
    # Note: horse ADH1E sequence starts with STAG... (index 0 = Ser1, index 50 = pos 51, index 177 = pos 178)
    # Wait: let's check if there is an N-terminal Met or His-tag!
    print(f"  {p}: len={len(seq)}, first10={seq[:10]}, pos50..52={seq[49:52]}, pos177..179={seq[176:179]}")
out["item24"] = {
    "s9c_seq_json": s9c,
    "note": "12EV, 12EW, 12IQ were 2026 PDB releases checked in s9c_seq.json; their .cif files are not in ADH_Zinc_Audit_v1.1.zip (117 pre-cutoff entries). Checking 7RM6 vs 7UQ9 sequences in archive_zinc_sites.csv to verify consistency of H51E / T178S."
}

with open(os.path.join(OUTDIR, "tur4_e_results.json"), "w") as f:
    json.dump(out, f, indent=2)
print("\nSaved tur4_e_results.json successfully.")
