"""Figure 3 (v3, Protein Science) - Catalytic zinc geometry in the matched H51Q pair.
(A) Catalytic coordination spheres of chain A of 8G41 and 8G39.
(B) Catalytic and structural angular RMSD for chains A and B with conservative DPI-based MC error bars.
(C) The six donor-Zn-donor angles with conservative DPI-based MC error bars.
"""
import collections
import csv
import io
import itertools
import json
import math
import zipfile
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from PIL import Image

HERE = Path(__file__).resolve()
ZENODO = HERE.parents[2]
OUT = HERE.parents[3]
ZIP_PATH = ZENODO / 'data' / 'core_archive' / 'ADH_Zinc_Audit_v1.1.zip'
JSON_DIR = ZENODO / 'data' / 'analysis_json'

plt.rcParams.update({
    'font.size': 9,
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'Liberation Sans'],
    'pdf.fonttype': 42,
    'axes.linewidth': 0.8,
    'xtick.major.width': 0.8,
    'ytick.major.width': 0.8,
})

BLUE, ORANGE, GREY = '#0072B2', '#D55E00', '#8a8a8a'
W41, W39 = '#2C8FC9', '#882255'  # 8G41 water, 8G39 formamide (amide)
IDEAL = math.degrees(math.acos(-1 / 3))  # 109.4712


def read_zip_csv(name):
    with zipfile.ZipFile(ZIP_PATH) as zf:
        with zf.open('ADH_Zinc_Audit/archive/' + name) as fh:
            return list(csv.DictReader(io.TextIOWrapper(fh, encoding='utf-8')))


ang_rows = read_zip_csv('h51q_angle_decomposition.csv')
sites = read_zip_csv('archive_zinc_sites.csv')
h51q_rows = read_zip_csv('matched_h51q.csv')
MC = json.loads((JSON_DIR / 'xtal.json').read_text(encoding='utf-8'))['mc']

ang = collections.defaultdict(dict)
vals = collections.defaultdict(dict)
for r in ang_rows:
    ang[(r['pdb_id'], r['chain'])][r['angle']] = float(r['degrees'])
    vals[r['angle']][(r['pdb_id'], r['chain'])] = float(r['degrees'])

dist = {}
for r in sites:
    if r['pdb_id'] in ('8G41', '8G39'):
        d = {}
        for p in r['donors'].split('|'):
            res, num, atom, val = p.split(':')
            key = 'Oxygen' if res in ('HOH', 'CXF') else '%s%s' % (res.capitalize(), num)
            d[key] = (float(val), res, num, atom)
        dist[(r['pdb_id'], r['chain'], r['site'])] = d


def polyhedron(angles, names):
    """Unit vectors in 3D whose pairwise angles match the measured values."""
    n = len(names)
    G = np.ones((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            key = '%s / %s' % (names[i], names[j])
            if key not in angles:
                key = '%s / %s' % (names[j], names[i])
            G[i, j] = G[j, i] = math.cos(math.radians(angles[key]))
    w, v = np.linalg.eigh(G)
    idx = np.argsort(w)[::-1][:3]
    X = v[:, idx] * np.sqrt(np.clip(w[idx], 0, None))
    return X / np.linalg.norm(X, axis=1, keepdims=True)


def ideal_tetra(meas):
    """Ideal tetrahedron directions rotated onto the measured ones (Kabsch)."""
    T = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float)
    T /= np.linalg.norm(T, axis=1, keepdims=True)
    best, bestv = None, -1e9
    for perm in itertools.permutations(range(4)):
        P = T[list(perm)]
        U, S, Vt = np.linalg.svd(P.T @ meas)
        d = np.sign(np.linalg.det(U @ Vt))
        R = U @ np.diag([1, 1, d]) @ Vt
        score = float(np.sum((P @ R) * meas))
        if score > bestv:
            bestv, best = score, P @ R
    return best


fig = plt.figure(figsize=(7.0, 6.2))
gs_top = GridSpec(1, 2, figure=fig, left=0.04, right=0.98, top=0.935, bottom=0.565, wspace=0.08)
gs_bot = GridSpec(1, 2, figure=fig, width_ratios=[1.0, 2.05], left=0.085, right=0.985, top=0.425, bottom=0.085, wspace=0.56)

# ---- Panel A: coordination spheres ----
NAMES = ['Cys46', 'Cys174', 'His67', 'Oxygen']
COL = {'Cys46': '#E69F00', 'Cys174': '#E69F00', 'His67': '#332288', 'Oxygen': '#CC79A7'}
VIEW = {}
for k, (pdb, sub) in enumerate([('8G41', 'NADH + water'), ('8G39', 'NADH + formamide')]):
    ax = fig.add_subplot(gs_top[0, k])
    A = ang[(pdb, 'A')]
    V = polyhedron(A, NAMES)
    T = ideal_tetra(V)
    dd = dist[(pdb, 'A', 'catalytic')]
    R = np.array([dd[n][0] for n in NAMES])
    if k == 0:
        VIEW['ref'] = V
        rng0 = np.random.default_rng(11)
        best, bestscore = None, -1.0
        for _ in range(4000):
            Qc, _r = np.linalg.qr(rng0.normal(size=(3, 3)))
            p = (V @ Qc[:, :2]) * R[:, None]
            sep = min(np.hypot(*(p[i] - p[j])) for i in range(4) for j in range(i + 1, 4))
            sep = min(sep, min(np.hypot(*p[i]) for i in range(4)))
            if sep > bestscore:
                bestscore, best = sep, Qc
        VIEW['Q'] = best
    else:
        U0, S0, Vt0 = np.linalg.svd(V.T @ VIEW['ref'])
        dsign = np.sign(np.linalg.det(U0 @ Vt0))
        V = V @ (U0 @ np.diag([1, 1, dsign]) @ Vt0)
        T = ideal_tetra(V)
    Q = VIEW['Q']
    pts, depth = (V @ Q[:, :2]) * R[:, None], V @ Q[:, 2]
    T2 = T @ Q[:, :2]
    for t, n in zip(T2, NAMES):
        ax.plot([0, t[0] * 2.25], [0, t[1] * 2.25], color=GREY, lw=0.9, ls=(0, (3, 2)), zorder=1)
    for (x, y), n, dep in zip(pts, NAMES, depth):
        ax.plot([0, x], [0, y], color='#444444', lw=1.6, zorder=2)
        ax.scatter(
            [x], [y], s=190 + 90 * dep, color=COL[n], zorder=3,
            edgecolor='white', linewidth=1.0,
        )
        lab = {
            'Cys46': 'Cys46 Sγ',
            'Cys174': 'Cys174 Sγ',
            'His67': 'His67 Nε2',
            'Oxygen': 'HOH O' if pdb == '8G41' else 'CXF O9',
        }[n]
        rr = math.hypot(x, y)
        ux, uy = (x / rr, y / rr) if rr > 1e-6 else (0.0, 1.0)
        lx, ly = x + ux * 1.05, y + uy * 0.95
        ax.annotate(
            '%s\n%.2f Å' % (lab, dd[n][0]), (lx, ly),
            ha='center' if abs(ux) < 0.45 else ('left' if ux > 0 else 'right'),
            va='center', fontsize=7.6, linespacing=1.15,
        )
    ax.scatter([0], [0], s=330, color='#4c4c4c', zorder=4, edgecolor='white', linewidth=1.0)
    ax.annotate('Zn', (0, 0), ha='center', va='center', color='white', fontsize=8.5, fontweight='bold', zorder=5)
    ax.set_xlim(-4.5, 4.5)
    ax.set_ylim(-3.3, 3.3)
    ax.set_aspect('equal')
    ax.axis('off')
    rms_val = float([
        r for r in sites if r['pdb_id'] == pdb and r['chain'] == 'A' and r['site'] == 'catalytic'
    ][0]['tetrahedral_rms_deg'])
    ax.set_title('%s  (%s)\nangular RMSD %.1f°' % (pdb, sub, rms_val), fontsize=8.5, pad=2)

fig.legend(
    handles=[
        Line2D([], [], color=GREY, ls=(0, (3, 2)), lw=0.9, label='Ideal tetrahedron (109.5°)'),
        Line2D([], [], color='#E69F00', marker='o', ls='', ms=7, label='Cys Sγ'),
        Line2D([], [], color='#332288', marker='o', ls='', ms=7, label='His Nε2'),
        Line2D([], [], color='#CC79A7', marker='o', ls='', ms=7, label='Fourth donor'),
    ],
    frameon=False, fontsize=8, ncol=4, loc='upper center',
    bbox_to_anchor=(0.51, 0.555), handlelength=1.6, columnspacing=1.6,
)

# ---- Panel B: catalytic and structural angular RMSD ----
axb = fig.add_subplot(gs_bot[0, 0])
for r in h51q_rows:
    idx = ['8G41', '8G39'].index(r['pdb_id'])
    ch = r['chain']
    for off, key, color, mk, sk in [
        (-0.17, 'catalytic_rms_deg', BLUE, 'o', 'RMSD'),
        (0.17, 'structural_rms_deg', ORANGE, 's', 'SRMSD'),
    ]:
        y = float(r[key])
        x = idx + off + (-0.06 if ch == 'A' else 0.06)
        sd = MC[sk][ch]['sd41' if r['pdb_id'] == '8G41' else 'sd39']
        axb.errorbar(x, y, yerr=sd, fmt='none', ecolor=color, elinewidth=0.8, capsize=2, alpha=0.7, zorder=2)
        axb.scatter(x, y, c=color, marker=mk, s=28, zorder=3)
        axb.annotate(
            ch, (x, y), xytext=(-5 if ch == 'A' else 5, 0),
            textcoords='offset points',
            ha='right' if ch == 'A' else 'left', va='center', fontsize=7.5,
        )
axb.scatter([], [], color=BLUE, marker='o', s=28, label='Catalytic Zn')
axb.scatter([], [], color=ORANGE, marker='s', s=28, label='Structural Zn')
axb.legend(
    frameon=False, fontsize=7.8, loc='lower left',
    bbox_to_anchor=(0.0, 1.01), ncol=1, handlelength=1.2, borderaxespad=0.0,
)
axb.set_xticks([0, 1], ['8G41\nwater', '8G39\nformamide'], fontsize=8)
axb.set_xlim(-0.5, 1.5)
axb.set_ylim(4, 15)
axb.set_ylabel('Tetrahedral angle RMSD (°)', fontsize=8.5)
axb.tick_params(axis='y', labelsize=8)
axb.spines[['top', 'right']].set_visible(False)

# ---- Panel C: six donor-Zn-donor angles ----
axc = fig.add_subplot(gs_bot[0, 1])
LAB = {
    'Cys174 / Cys46': 'Cys174 Sγ–Zn–Cys46 Sγ',
    'Cys174 / His67': 'Cys174 Sγ–Zn–His67 Nε2',
    'Cys46 / His67': 'Cys46 Sγ–Zn–His67 Nε2',
    'Cys174 / Oxygen': 'Cys174 Sγ–Zn–O',
    'Cys46 / Oxygen': 'Cys46 Sγ–Zn–O',
    'His67 / Oxygen': 'His67 Nε2–Zn–O',
}
order = sorted(vals, key=lambda a: -np.mean(list(vals[a].values())))
SER = [
    ('8G41', 'A', W41, 'o'), ('8G41', 'B', W41, 'o'),
    ('8G39', 'A', W39, 's'), ('8G39', 'B', W39, 's'),
]

axc.axvspan(IDEAL - 5, IDEAL + 5, color='#f0f0f0', zorder=0)
axc.axvline(IDEAL, color='#555555', ls='--', lw=1.1, zorder=1)

mean_devs = []
for y, a in enumerate(order):
    v = [vals[a][(p, c)] for p, c, _col, _m in SER]
    axc.plot([min(v), max(v)], [y, y], color='#b9b9b9', lw=1.0, zorder=1)
    for (p, c, col, mk), x in zip(SER, v):
        sd = MC[a][c]['sd41' if p == '8G41' else 'sd39']
        # Chains A (lower) and B (upper) on inverted y-axis: A -> +0.13, B -> -0.13
        y_off = 0.13 if c == 'A' else -0.13
        axc.errorbar(
            x, y + y_off, xerr=sd, fmt='none', ecolor=col,
            elinewidth=0.8, capsize=1.5, alpha=0.7, zorder=2,
        )
        axc.scatter(
            x, y + y_off, s=34, color=col, marker=mk,
            edgecolor='white', linewidth=0.5, zorder=3,
        )
    dev = float(np.mean(v) - IDEAL)
    mean_devs.append((a, round(dev, 2)))
    axc.annotate('%+.1f°' % dev, (141.5, y), ha='right', va='center', fontsize=8)

axc.set_yticks(range(len(order)), [LAB[a] for a in order], fontsize=7.8)
axc.invert_yaxis()
axc.set_ylim(len(order) - 0.45, -0.95)
axc.annotate(
    'mean deviation\nfrom ideal', (141.5, -0.78), ha='right', va='center',
    fontsize=7.5, color='#444444', linespacing=1.15,
)
axc.set_xlim(85, 142)
axc.set_xlabel('Donor–Zn–donor angle (°)', fontsize=8.5)
axc.tick_params(axis='x', labelsize=8)
axc.spines[['top', 'right']].set_visible(False)
axc.legend(
    handles=[
        Line2D([], [], color=W41, marker='o', ls='', ms=6, label='8G41 (NADH + water)'),
        Line2D([], [], color=W39, marker='s', ls='', ms=6, label='8G39 (NADH + formamide)'),
        Line2D([], [], color='#555555', ls='--', lw=1.1, label='Ideal (109.5°)'),
    ],
    frameon=False, fontsize=7.8, loc='lower left', bbox_to_anchor=(0.0, 1.01),
    ncol=2, handlelength=1.4, columnspacing=1.2, borderaxespad=0.0,
)

# ---- Panel letters (uppercase, bold, 12 pt) ----
fig.text(0.015, 0.985, 'A', fontweight='bold', fontsize=11, va='top', ha='left')
fig.text(0.015, 0.515, 'B', fontweight='bold', fontsize=11, va='top', ha='left')
fig.text(0.355, 0.515, 'C', fontweight='bold', fontsize=11, va='top', ha='left')

# ---- Save PDF and RGB 600 dpi LZW TIFF ----
pdf_path = OUT / 'Figure3.pdf'
tiff_path = OUT / 'Figure3.tiff'
fig.savefig(pdf_path)

buf = io.BytesIO()
fig.savefig(buf, format='png', dpi=600, facecolor='white')
buf.seek(0)
Image.open(buf).convert('RGB').save(
    tiff_path, format='TIFF', compression='tiff_lzw', dpi=(600, 600)
)
plt.close(fig)

print('Figure 3 saved:', tiff_path, pdf_path)
print('Panel B (H51Q RMSDs):', [(r['pdb_id'], r['chain'], r['catalytic_rms_deg'], r['structural_rms_deg']) for r in h51q_rows])
print('Panel C (mean deviations):', mean_devs)
