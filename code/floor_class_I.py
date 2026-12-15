"""Isomorphous-crystal reproducibility floor for class I ADH zinc sites (Section 2.2, 2.4, 4.4).

Input : pair_geometry_donors.csv (site pairs between crystal-matched entries; mdrzn-audit v0.3.0)
        B2_MDR_Zn_xray_entries.csv (pdb_id, uniprot, resolution_angstrom)
Output: printed medians, 95% group-bootstrap interval, resolution split, Pearson r.
Usage : python floor_class_I.py pair_geometry_donors.csv B2_MDR_Zn_xray_entries.csv
"""
import sys
import numpy as np
import pandas as pd

CLASS_I = ["P00325", "P00326", "P00327", "P00328", "P07327"]  # human ADH1B, ADH1C, horse E, horse S, human ADH1A

pairs = pd.read_csv(sys.argv[1])
entries = pd.read_csv(sys.argv[2])
res = dict(zip(entries.pdb_id.str.upper(), entries.resolution_angstrom))

d = pairs[(pairs.is_match == True) & pairs.uniprot.isin(CLASS_I)].copy()
d["abs_dmin"] = d.diff_min_distance.abs()
d["abs_ang"] = d.diff_angular_rmsd.abs()
d["abs_tau4"] = d.diff_tau4.abs()
d["worse_res"] = [max(res[a.upper()], res[b.upper()]) for a, b in zip(d.pdb_a, d.pdb_b)]

print("site pairs", len(d), "entry pairs", len(d[["pdb_a", "pdb_b"]].drop_duplicates()),
      "crystal-form groups", d.group_id.nunique())
print("median |d shortest Zn-donor| %.4f A" % d.abs_dmin.median())
print("median |d angular RMSD| %.3f deg; median |d tau4| %.4f" % (d.abs_ang.median(), d.abs_tau4.median()))

rng = np.random.default_rng(1)
groups = d.group_id.unique()
boot = [pd.concat([d[d.group_id == g] for g in rng.choice(groups, len(groups))]).abs_dmin.median()
        for _ in range(2000)]
print("95%% group-bootstrap interval %.4f-%.4f A" % tuple(np.percentile(boot, [2.5, 97.5])))

ep = d.groupby(["pdb_a", "pdb_b"]).agg(md=("abs_dmin", "median"), ma=("abs_ang", "median"),
                                       worse=("worse_res", "first")).reset_index()
print("Pearson r (poorer resolution vs pair median distance) %.2f" % np.corrcoef(ep.worse, ep.md)[0, 1])
for lab, m in [("both <= 2.0 A", ep.worse <= 2.0), ("one > 2.0 A", ep.worse > 2.0)]:
    s = ep[m]
    print("%s: %d pairs, median %.4f A, %.2f deg" % (lab, len(s), s.md.median(), s.ma.median()))
