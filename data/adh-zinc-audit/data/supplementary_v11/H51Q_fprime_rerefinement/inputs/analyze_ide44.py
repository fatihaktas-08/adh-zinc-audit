import csv, json, math, itertools, os
import numpy as np
import gemmi

BASE = "/arf/scratch/faktas/IDE44_H51Q_fprime"
RUNS = os.path.join(BASE, "runs")
INDIR = os.path.join(BASE, "inputs")
OUTDIR = os.path.join(BASE, "analysis")
os.makedirs(OUTDIR, exist_ok=True)

TH = math.degrees(math.acos(-1.0 / 3.0))
CONDS = ["a_nofprime", "b_fprime", "c_fprime_occ"]
PDBS = ["8G41", "8G39"]
LIG = {"8G41": "HOH", "8G39": "CXF"}

def get_site_metrics(cif_path, ch_name, lig_name):
    st = gemmi.read_structure(cif_path)
    st.merge_chain_parts()
    ch = st[0][ch_name]
    zn = [a for r in ch if r.seqid.num == 401 for a in r if a.element.name == "Zn"][0]
    at = {}
    for r in ch:
        for a in r:
            for pos, name, lab in [(46, "SG", "Cys46"), (67, "NE2", "His67"), (174, "SG", "Cys174")]:
                if r.seqid.num == pos and a.name == name and (not a.has_altloc() or a.altloc == "A"):
                    at[lab] = a
    ox = [a for r in ch if r.name == lig_name for a in r if a.element.name == "O"]
    at["Oxygen"] = min(ox, key=lambda a: a.pos.dist(zn.pos))
    ang = {}
    for a, b in itertools.combinations(sorted(at), 2):
        ang[f"{a} / {b}"] = math.degrees(gemmi.calculate_angle(at[a].pos, zn.pos, at[b].pos))
    rms = math.sqrt(sum((v - TH) ** 2 for v in ang.values()) / 6.0)
    dists = {k: zn.pos.dist(at[k].pos) for k in sorted(at)}
    return dict(ang=ang, rms=rms, dists=dists)

def get_zn_map_and_atoms(cif_path, mtz_path):
    st = gemmi.read_structure(cif_path)
    st.merge_chain_parts()
    mtz = gemmi.read_mtz_file(mtz_path)
    col_labels = [c.label for c in mtz.columns]
    # Servalcat writes DELFWT/PHDELWT (mFo-DFc) and FWT/PHWT (2mFo-DFc)
    fofc_grid = mtz.transform_f_phi_to_map("DELFWT", "PHDELWT", sample_rate=4.0)
    fofc_arr = np.array(fofc_grid, copy=False)
    fofc_rms = float(np.sqrt(np.mean(fofc_arr ** 2)))
    fofc_std = float(np.std(fofc_arr))

    twomfo_grid = mtz.transform_f_phi_to_map("FWT", "PHWT", sample_rate=4.0)
    twomfo_arr = np.array(twomfo_grid, copy=False)
    twomfo_std = float(np.std(twomfo_arr))

    zn_info = {}
    for ch_name in ("A", "B"):
        ch = st[0][ch_name]
        for seqnum, role in ((401, "cat"), (402, "str")):
            zn = [a for r in ch if r.seqid.num == seqnum for a in r if a.element.name == "Zn"][0]
            val_fofc = fofc_grid.interpolate_value(zn.pos)
            val_2fofc = twomfo_grid.interpolate_value(zn.pos)
            zn_info[f"{ch_name}{seqnum}_{role}"] = {
                "occ": round(float(zn.occ), 4),
                "b_iso": round(float(zn.b_iso), 3),
                "aniso_nonzero": bool(zn.aniso.nonzero()),
                "fofc_sigma": round(float(val_fofc / fofc_std), 3),
                "fofc_sigma_rms": round(float(val_fofc / fofc_rms), 3),
                "twomfo_sigma": round(float(val_2fofc / twomfo_std), 3),
            }
    return zn_info, col_labels

def get_rstats(stats_json_path):
    data = json.load(open(stats_json_path))
    # servalcat stats.json is a list of cycle dicts
    c0 = data[0]["data"]["summary"]
    cf = data[-1]["data"]["summary"]
    gf = data[-1].get("geom", {}).get("summary", {})
    return {
        "Rwork_init": round(float(c0["Rwork"]), 5),
        "Rfree_init": round(float(c0["Rfree"]), 5),
        "Rwork_final": round(float(cf["Rwork"]), 5),
        "Rfree_final": round(float(cf["Rfree"]), 5),
        "CCwork_final": round(float(cf.get("CCwork", float("nan"))), 5),
        "CCfree_final": round(float(cf.get("CCfree", float("nan"))), 5),
        "rms_bond": round(float(gf.get("r.m.s.d.", {}).get("Bond distances, non H", float("nan"))), 4) if isinstance(gf.get("r.m.s.d."), dict) else None,
        "rms_angle": round(float(gf.get("r.m.s.d.", {}).get("Bond angles, non H", float("nan"))), 3) if isinstance(gf.get("r.m.s.d."), dict) else None,
        "rmsz_bond": round(float(gf.get("r.m.s.Z", {}).get("Bond distances, non H", float("nan"))), 3) if isinstance(gf.get("r.m.s.Z"), dict) else None,
    }

results = {"deposited": {}, "runs": {}, "delta_8G39_minus_8G41": {}, "shifts_vs_a": {}}

for pdb in PDBS:
    cif = os.path.join(INDIR, f"{pdb}.cif")
    results["deposited"][pdb] = {ch: get_site_metrics(cif, ch, LIG[pdb]) for ch in ("A", "B")}

for cond in CONDS:
    results["runs"][cond] = {}
    for pdb in PDBS:
        prefix = os.path.join(RUNS, f"{pdb}_{cond}")
        cif = prefix + ".mmcif"
        mtz = prefix + ".mtz"
        sjson = prefix + "_stats.json"
        rstats = get_rstats(sjson)
        zn_info, mtz_cols = get_zn_map_and_atoms(cif, mtz)
        sites = {ch: get_site_metrics(cif, ch, LIG[pdb]) for ch in ("A", "B")}
        results["runs"][cond][pdb] = {
            "rstats": rstats,
            "zn": zn_info,
            "site": sites,
            "mtz_cols": mtz_cols,
        }
    # 8G39 - 8G41 differences
    results["delta_8G39_minus_8G41"][cond] = {}
    for ch in ("A", "B"):
        a41 = results["runs"][cond]["8G41"]["site"][ch]["ang"]
        a39 = results["runs"][cond]["8G39"]["site"][ch]["ang"]
        r41 = results["runs"][cond]["8G41"]["site"][ch]["rms"]
        r39 = results["runs"][cond]["8G39"]["site"][ch]["rms"]
        results["delta_8G39_minus_8G41"][cond][ch] = {
            **{k: round(a39[k] - a41[k], 4) for k in a41},
            "angle_RMSD": round(r39 - r41, 4),
        }

# Shifts vs condition (a)
max_abs_angle_shift = 0.0
max_abs_angle_shift_desc = ""
max_abs_delta_shift = 0.0
max_abs_delta_shift_desc = ""

for cond in ("b_fprime", "c_fprime_occ"):
    results["shifts_vs_a"][cond] = {"per_model": {}, "delta_8G39_minus_8G41_shift": {}}
    for pdb in PDBS:
        results["shifts_vs_a"][cond]["per_model"][pdb] = {}
        for ch in ("A", "B"):
            base_ang = results["runs"]["a_nofprime"][pdb]["site"][ch]["ang"]
            curr_ang = results["runs"][cond][pdb]["site"][ch]["ang"]
            base_rms = results["runs"]["a_nofprime"][pdb]["site"][ch]["rms"]
            curr_rms = results["runs"][cond][pdb]["site"][ch]["rms"]
            d = {}
            for k in base_ang:
                diff = curr_ang[k] - base_ang[k]
                d[k] = round(diff, 4)
                if abs(diff) > max_abs_angle_shift:
                    max_abs_angle_shift = abs(diff)
                    max_abs_angle_shift_desc = f"{pdb} chain {ch} {k} ({cond} - a_nofprime): {diff:+.4f} deg"
            d["angle_RMSD"] = round(curr_rms - base_rms, 4)
            results["shifts_vs_a"][cond]["per_model"][pdb][ch] = d
    for ch in ("A", "B"):
        d_base = results["delta_8G39_minus_8G41"]["a_nofprime"][ch]
        d_curr = results["delta_8G39_minus_8G41"][cond][ch]
        dd = {}
        for k in d_base:
            diff = d_curr[k] - d_base[k]
            dd[k] = round(diff, 4)
            if k != "angle_RMSD" and abs(diff) > max_abs_delta_shift:
                max_abs_delta_shift = abs(diff)
                max_abs_delta_shift_desc = f"delta(8G39-8G41) chain {ch} {k} ({cond} - a_nofprime): {diff:+.4f} deg"
        results["shifts_vs_a"][cond]["delta_8G39_minus_8G41_shift"][ch] = dd

results["decision_summary"] = {
    "max_abs_single_angle_shift_deg": round(max_abs_angle_shift, 4),
    "max_abs_single_angle_shift_where": max_abs_angle_shift_desc,
    "max_abs_delta_8G39_8G41_angle_shift_deg": round(max_abs_delta_shift, 4),
    "max_abs_delta_8G39_8G41_angle_shift_where": max_abs_delta_shift_desc,
    "exceeds_1_deg": bool(max_abs_angle_shift > 1.0 or max_abs_delta_shift > 1.0),
}

with open(os.path.join(OUTDIR, "ide44_summary.json"), "w") as f:
    json.dump(results, f, indent=2)

# Write CSVs: 1) summary_rfactors_zn.csv, 2) angles_all.csv, 3) delta_8G39_minus_8G41.csv
with open(os.path.join(OUTDIR, "summary_rfactors_zn.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["pdb", "condition", "Rwork_init", "Rfree_init", "Rwork_final", "Rfree_final",
                "zn_site", "occ", "b_iso", "fofc_sigma", "twomfo_sigma"])
    for cond in CONDS:
        for pdb in PDBS:
            rs = results["runs"][cond][pdb]["rstats"]
            for site_id, z in results["runs"][cond][pdb]["zn"].items():
                w.writerow([pdb, cond, rs["Rwork_init"], rs["Rfree_init"], rs["Rwork_final"], rs["Rfree_final"],
                            site_id, z["occ"], z["b_iso"], z["fofc_sigma"], z["twomfo_sigma"]])

with open(os.path.join(OUTDIR, "angles_all.csv"), "w", newline="") as f:
    ang_keys = sorted(results["runs"]["a_nofprime"]["8G41"]["site"]["A"]["ang"].keys())
    w = csv.writer(f)
    w.writerow(["pdb", "condition", "chain"] + ang_keys + ["angle_RMSD", "Zn_O_dist"])
    for pdb in PDBS:
        for ch in ("A", "B"):
            s = results["deposited"][pdb][ch]
            w.writerow([pdb, "deposited", ch] + [round(s["ang"][k], 4) for k in ang_keys] + [round(s["rms"], 4), round(s["dists"]["Oxygen"], 4)])
    for cond in CONDS:
        for pdb in PDBS:
            for ch in ("A", "B"):
                s = results["runs"][cond][pdb]["site"][ch]
                w.writerow([pdb, cond, ch] + [round(s["ang"][k], 4) for k in ang_keys] + [round(s["rms"], 4), round(s["dists"]["Oxygen"], 4)])

with open(os.path.join(OUTDIR, "delta_8G39_minus_8G41.csv"), "w", newline="") as f:
    ang_keys = sorted(results["runs"]["a_nofprime"]["8G41"]["site"]["A"]["ang"].keys())
    w = csv.writer(f)
    w.writerow(["condition", "chain"] + ang_keys + ["angle_RMSD"])
    for cond in CONDS:
        for ch in ("A", "B"):
            d = results["delta_8G39_minus_8G41"][cond][ch]
            w.writerow([cond, ch] + [d[k] for k in ang_keys] + [d["angle_RMSD"]])

print(json.dumps(results["decision_summary"], indent=2))
print("\n=== R-factors & Zn ===")
for cond in CONDS:
    for pdb in PDBS:
        rs = results["runs"][cond][pdb]["rstats"]
        zn = results["runs"][cond][pdb]["zn"]
        print(f"{pdb} {cond:12s} | Rwork={rs['Rwork_final']:.4f} Rfree={rs['Rfree_final']:.4f} | " +
              " ".join(f"{k}:occ={v['occ']:.3f},B={v['b_iso']:.2f},FoFc={v['fofc_sigma']:+.2f}s" for k, v in zn.items()))

print("\n=== Shifts vs (a) ===")
print(json.dumps(results["shifts_vs_a"], indent=2))
