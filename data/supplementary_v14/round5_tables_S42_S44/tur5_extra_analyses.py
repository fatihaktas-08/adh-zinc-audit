#!/usr/bin/env python3
"""Round 5 (Tur 5) extra analyses for the class I ADH zinc audit.
Inputs: the core archive ADH_Zinc_Audit (Zenodo data/core_archive/ADH_Zinc_Audit_v1.1.zip, unpacked).
Outputs (this folder): mixedlm_full_params.csv, mixedlm_full.json, zn_donor_distance_by_class.csv,
zn_donor_distance_entries.csv, refinement_program_by_class.csv, refinement_program_contrasts.json.
Seed 20261112, 20,000 bootstrap draws. Usage: python3 tur5_extra_analyses.py <ADH_Zinc_Audit dir> [outdir]"""
import sys, os, json, math, itertools
import numpy as np, pandas as pd, gemmi
import statsmodels.formula.api as smf
from scipy import stats
A = sys.argv[1]; OUT = sys.argv[2] if len(sys.argv) > 2 else '.'
s25 = json.load(open(A + '/analysis_2026_12/S25.json'))
pn = json.load(open(A + '/analysis_2026_12/paired_nores.json'))
arch = pd.read_csv(A + '/archive/archive_zinc_sites.csv')
rows = []
for pdb, uni, con, src, srcst, cls, res, d in s25:
    ccd = set(arch.loc[(arch.pdb_id == pdb) & arch.cofactor_ccd.notna(), 'cofactor_ccd'])
    cg = 'apo' if not ccd else ('NAD/NAJ' if ccd <= {'NAD', 'NAJ'} else ('NAI' if ccd == {'NAI'} else 'ADP-ribose/other'))
    s = src.lower() if src not in ('', 'Unresolved') else 'unresolved'
    rows.append(dict(pdb=pdb, con=con, src=s, cls=cls, res=float(res), diff=float(pn[pdb]['diff']), cg=cg))
df = pd.DataFrame(rows)
df['cls'] = pd.Categorical(df.cls, ['Alcohol', 'Amide', 'Water', 'Other'])
df['cg'] = pd.Categorical(df.cg, ['NAD/NAJ', 'NAI', 'ADP-ribose/other', 'apo']); df['g'] = 1
VC = {'con': '0+C(con)', 'src': '0+C(src)'}
FORM = 'diff ~ C(cls) + res + C(cg)'
# 1. Full crossed mixed model
m = smf.mixedlm(FORM, df, groups='g', vc_formula=VC).fit(reml=True)
ci = m.conf_int()
mm = pd.DataFrame({'coef': m.params, 'se': m.bse, 'lo': ci[0], 'hi': ci[1], 'p': m.pvalues})
mm.round(4).to_csv(f'{OUT}/mixedlm_full_params.csv')
res = m.resid
full = {'n': len(df), 'formula': FORM, 'vc_formula': VC, 'groups': 'single group (g = 1); crossed construct and source variance components',
        'converged': bool(m.converged), 'variance_components_deg2': dict(zip(m.model.exog_vc.names, map(float, m.vcomp))),
        'residual_variance_deg2': float(m.scale), 'shapiro_resid': list(map(float, stats.shapiro(res))),
        'spearman_absresid_fitted': list(map(float, stats.spearmanr(np.abs(res), m.fittedvalues))),
        'condition_number_fixed': float(np.linalg.cond(m.model.exog))}
# 2. Zn-donor distances by class
def parse(dn):
    out = []
    for t in str(dn).split('|'):
        p = t.split(':')
        if len(p) >= 4: out.append((p[0], p[1], p[2], float(p[-1])))
    return out
cat = arch[(arch.site == 'catalytic') & arch.pdb_id.isin(df.pdb)]
q = cat[(cat.coordination_number == 4) & (cat.coordination_strict == 4) & (cat.coordination_relaxed == 4) & (cat.zinc_occupancy >= 0.5)
        & cat.symmetry_candidates.isna() & cat.interchain_candidates.isna()]
recs = []
for _, r in q.iterrows():
    d = parse(r.donors)
    four = [x for x in d if not ((x[0] == 'CYS' and x[1] in ('46', '174')) or (x[0] == 'HIS' and x[1] == '67'))]
    g = lambda rn, num: ([x[3] for x in d if x[0] == rn and x[1] == num] or [np.nan])[0]
    if len(four) != 1: continue
    recs.append(dict(pdb=r.pdb_id, chain=r.chain, d4=four[0][3], s46=g('CYS', '46'), s174=g('CYS', '174'), n67=g('HIS', '67')))
dd = pd.DataFrame(recs).merge(df[['pdb', 'con', 'cls', 'cg', 'res']], on='pdb')
ent = dd.groupby(['pdb', 'con', 'cls', 'cg', 'res'], observed=True)[['d4', 's46', 's174', 'n67']].median().reset_index()
ent.round(4).to_csv(f'{OUT}/zn_donor_distance_entries.csv', index=False)
def summ(g):
    c = g.groupby('con')[['d4', 's46', 's174', 'n67']].median()
    return pd.Series({'entries': len(g), 'constructs': len(c), 'zn_o4_entry_median': g.d4.median(), 'zn_o4_q1': g.d4.quantile(.25),
                      'zn_o4_q3': g.d4.quantile(.75), 'zn_o4_construct_median': c.d4.median(), 'zn_s46': g.s46.median(),
                      'zn_s174': g.s174.median(), 'zn_n67': g.n67.median()})
tab = pd.concat({k: summ(v) for k, v in ent.groupby('cls', observed=True)}, axis=1).T
tab.round(3).to_csv(f'{OUT}/zn_donor_distance_by_class.csv')
rng = np.random.default_rng(20261112)
a = ent[ent.cls == 'Alcohol'].groupby('con').d4.median().values; b = ent[ent.cls == 'Amide'].groupby('con').d4.median().values
bs = [np.median(rng.choice(b, len(b))) - np.median(rng.choice(a, len(a))) for _ in range(20000)]
full['zn_o4_amide_minus_alcohol_construct'] = [float(np.median(b) - np.median(a))] + list(map(float, np.percentile(bs, [2.5, 97.5])))
al = ent[ent.cls == 'Alcohol']
full['zn_o4_alcohol_by_coenzyme'] = {k: [int(len(v)), float(v.d4.median()), float(v.d4.min()), float(v.d4.max())] for k, v in al.groupby('cg', observed=True)}
full['zn_o4_le150'] = {k: [int(len(v)), float(v.d4.median())] for k, v in ent[ent.res <= 1.5].groupby('cls', observed=True)}
# 3. Refinement program
prog = {}
for p in df.pdb:
    b_ = gemmi.cif.read(f'{A}/data/{p}.cif').sole_block(); names = []
    for row in b_.find('_software.', ['name', 'classification']):
        if 'refine' in row[1].lower(): names.append(gemmi.cif.as_string(row[0]).upper())
    if not names:
        v = b_.find_value('_computing.structure_refinement')
        if v: names = [gemmi.cif.as_string(v).upper()]
    s = ' '.join(names); f = 'not stated'
    for k in ['SHELX', 'REFMAC', 'PHENIX', 'BUSTER', 'CNS', 'X-PLOR', 'TNT']:
        if k in s: f = 'X-PLOR/CNS' if k == 'X-PLOR' else k; break
    prog[p] = f
df['prog'] = df.pdb.map(prog)
pd.crosstab(df.prog, df.cls).to_csv(f'{OUT}/refinement_program_by_class.csv')
r = df[df.prog == 'REFMAC']
cm = r.groupby(['cls', 'con'], observed=True)['diff'].median().reset_index()
a = cm[cm.cls == 'Alcohol']['diff'].values; b = cm[cm.cls == 'Amide']['diff'].values
rng = np.random.default_rng(20261112)
bs = [np.median(rng.choice(b, len(b))) - np.median(rng.choice(a, len(a))) for _ in range(20000)]
mr = smf.mixedlm(FORM, r, groups='g', vc_formula=VC).fit(reml=True)
mp = smf.mixedlm(FORM + ' + C(prog)', df, groups='g', vc_formula=VC).fit(reml=True)
full['refmac'] = {'entries_by_class': r.groupby('cls', observed=True).size().to_dict(),
                  'constructs_by_class': cm.groupby('cls', observed=True).size().to_dict(),
                  'construct_medians': cm.groupby('cls', observed=True)['diff'].median().round(3).to_dict(),
                  'amide_minus_alcohol_construct': [float(np.median(b) - np.median(a))] + list(map(float, np.percentile(bs, [2.5, 97.5]))),
                  'mixedlm_amide': [float(mr.params['C(cls)[T.Amide]'])] + list(map(float, mr.conf_int().loc['C(cls)[T.Amide]'])),
                  'mixedlm_water': [float(mr.params['C(cls)[T.Water]'])] + list(map(float, mr.conf_int().loc['C(cls)[T.Water]'])),
                  'converged': bool(mr.converged)}
full['program_fixed_effect_model_amide'] = [float(mp.params['C(cls)[T.Amide]'])] + list(map(float, mp.conf_int().loc['C(cls)[T.Amide]']))
json.dump(full, open(f'{OUT}/tur5_results.json', 'w'), indent=1, default=str)
print(json.dumps(full, indent=1, default=str)); print(tab.round(3)); print(mm.round(3))
