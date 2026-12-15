"""Fig. 2 - zinc coordination: measured polyhedra, donor distances, fourth-donor census."""
import csv, collections, math, numpy as np, matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D

D = '/home/claude/esm2/adh_structures/'
plt.rcParams.update({'font.size': 9, 'font.family': 'DejaVu Sans', 'axes.linewidth': 0.8})
BLUE, ORANGE, GREY = '#205776', '#ad5b2f', '#8a8a8a'
IDEAL = math.degrees(math.acos(-1 / 3))        # 109.4712

# ---------------------------------------------------------------- data
ang = collections.defaultdict(dict)
for r in csv.DictReader(open(D + 'h51q_angle_decomposition.csv', encoding='utf-8')):
    ang[(r['pdb_id'], r['chain'])][r['angle']] = float(r['degrees'])

sites = list(csv.DictReader(open(D + 'archive_zinc_sites.csv', encoding='utf-8')))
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
    import itertools
    for perm in itertools.permutations(range(4)):
        P = T[list(perm)]
        U, S, Vt = np.linalg.svd(P.T @ meas)
        d = np.sign(np.linalg.det(U @ Vt))
        R = U @ np.diag([1, 1, d]) @ Vt
        score = float(np.sum((P @ R) * meas))
        if score > bestv:
            bestv, best = score, P @ R
    return best

VIEW = {}
fig = plt.figure(figsize=(7.1, 5.2))
gs = GridSpec(2, 6, figure=fig, height_ratios=[1.0, 0.95], hspace=0.30, wspace=2.4,
              left=0.155, right=0.985, top=0.93, bottom=0.095)

# ---------------------------------------------------------------- panel a
NAMES = ['Cys46', 'Cys174', 'His67', 'Oxygen']
COL = {'Cys46': '#b8860b', 'Cys174': '#b8860b', 'His67': '#2b6ca3', 'Oxygen': '#b43a3a'}
for k, (pdb, sub) in enumerate([('8G41', 'NADH + water'), ('8G39', 'NADH + formamide')]):
    ax = fig.add_subplot(gs[0, k * 3:k * 3 + 3])
    A = ang[(pdb, 'A')]
    V = polyhedron(A, NAMES)
    T = ideal_tetra(V)
    dd = dist[(pdb, 'A', 'catalytic')]
    R = np.array([dd[n][0] for n in NAMES])
    if k == 0:                       # common frame and common viewing direction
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
    else:                            # superpose this site on the reference donor set
        U0, S0, Vt0 = np.linalg.svd(V.T @ VIEW['ref'])
        dsign = np.sign(np.linalg.det(U0 @ Vt0))
        V = V @ (U0 @ np.diag([1, 1, dsign]) @ Vt0)
        T = ideal_tetra(V)
    Q = VIEW['Q']
    pts, depth = (V @ Q[:, :2]) * R[:, None], V @ Q[:, 2]
    T2 = T @ Q[:, :2]
    for t, n in zip(T2, NAMES):                       # ideal tetrahedron
        ax.plot([0, t[0] * 2.25], [0, t[1] * 2.25], color=GREY, lw=0.9, ls=(0, (3, 2)), zorder=1)
    for (x, y), n, dep in zip(pts, NAMES, depth):
        ax.plot([0, x], [0, y], color='#444444', lw=1.6, zorder=2)
        ax.scatter([x], [y], s=190 + 90 * dep, color=COL[n], zorder=3,
                   edgecolor='white', linewidth=1.0)
        lab = {'Cys46': 'Cys46 Sγ', 'Cys174': 'Cys174 Sγ', 'His67': 'His67 Nε2',
               'Oxygen': 'HOH O' if pdb == '8G41' else 'CXF O9'}[n]
        rr = math.hypot(x, y)
        ux, uy = (x / rr, y / rr) if rr > 1e-6 else (0.0, 1.0)
        lx, ly = x + ux * 1.05, y + uy * 0.95
        ax.annotate('%s\n%.2f Å' % (lab, dd[n][0]), (lx, ly),
                    ha='center' if abs(ux) < 0.45 else ('left' if ux > 0 else 'right'),
                    va='center', fontsize=7.4, linespacing=1.15)
    ax.scatter([0], [0], s=330, color='#4c4c4c', zorder=4, edgecolor='white', linewidth=1.0)
    ax.annotate('Zn', (0, 0), ha='center', va='center', color='white', fontsize=8.5,
                fontweight='bold', zorder=5)
    ax.set_xlim(-4.5, 4.5); ax.set_ylim(-3.3, 3.3)
    ax.set_aspect('equal'); ax.axis('off')
    ax.set_title('%s  (%s)\nangular RMSD %.1f°' % (pdb, sub, float(
        [r for r in sites if r['pdb_id'] == pdb and r['chain'] == 'A'
         and r['site'] == 'catalytic'][0]['tetrahedral_rms_deg'])),
        fontsize=8.5, pad=1)
fig.legend(handles=[Line2D([], [], color=GREY, ls=(0, (3, 2)), lw=0.9,
                           label='Ideal tetrahedron (109.5°)'),
                    Line2D([], [], color='#b8860b', marker='o', ls='', ms=7, label='Cys Sγ'),
                    Line2D([], [], color='#2b6ca3', marker='o', ls='', ms=7, label='His Nε2'),
                    Line2D([], [], color='#b43a3a', marker='o', ls='', ms=7, label='Fourth donor')],
           frameon=False, fontsize=8, ncol=4, loc='upper center',
           bbox_to_anchor=(0.56, 0.565), handlelength=1.6, columnspacing=1.8)

# ---------------------------------------------------------------- panel b
cls, census = collections.defaultdict(list), collections.Counter()
for r in sites:
    ds = [p for p in r['donors'].split('|') if p]
    extra = []
    for p in ds:
        res, num, atom, val = p.split(':'); val = float(val)
        if r['site'] == 'structural' and res != 'CYS':
            continue
        if r['site'] == 'structural':
            cls['Structural Zn\nCys Sγ'].append(val)
        elif res == 'CYS':
            cls['Catalytic Zn\nCys Sγ'].append(val)
        elif res == 'HIS':
            cls['Catalytic Zn\nHis Nε2'].append(val)
        else:
            cls['Fourth donor\nO, N or S'].append(val)
            extra.append('Water' if res == 'HOH' else 'Ligand ' + atom[0])
    if r['site'] == 'catalytic':
        census['None detected' if not extra else
               (extra[0] if len(extra) == 1 else 'Two candidates')] += 1

axb = fig.add_subplot(gs[1, 0:4])
keys = ['Structural Zn\nCys Sγ', 'Catalytic Zn\nCys Sγ', 'Catalytic Zn\nHis Nε2', 'Fourth donor\nO, N or S']
cols = [ORANGE, BLUE, '#2b6ca3', '#b43a3a']
rng = np.random.default_rng(3)
for y, (k, c) in enumerate(zip(keys, cols)):
    v = np.array(cls[k])
    q1, med, q3 = np.percentile(v, [25, 50, 75])
    axb.scatter(v, y + rng.uniform(-0.19, 0.19, v.size), s=5, color=c, alpha=0.30,
                linewidths=0, zorder=2)
    axb.plot([q1, q3], [y, y], color=c, lw=5, solid_capstyle='butt', alpha=0.85, zorder=3)
    axb.plot([med, med], [y - 0.22, y + 0.22], color='black', lw=1.5, zorder=4)
    axb.annotate('%.2f Å  (n = %d)' % (med, v.size), (2.98, y), ha='right', va='center', fontsize=7.6)
axb.set_yticks(range(len(keys)), keys, fontsize=8)
axb.set_ylim(-0.6, len(keys) - 0.4)
axb.set_xlim(1.6, 3.00)
axb.set_xlabel('Zn–donor distance (Å)')
axb.spines[['top', 'right']].set_visible(False)

# ---------------------------------------------------------------- panel c
order = ['Ligand O', 'Water', 'Ligand N', 'Ligand S', 'None detected', 'Two candidates']
order = [o for o in order if census[o]]
axc = fig.add_subplot(gs[1, 4:6])
axc.barh(range(len(order)), [census[o] for o in order], color=BLUE, height=0.6)
for i, o in enumerate(order):
    axc.annotate(str(census[o]), (census[o], i), xytext=(4, 0), textcoords='offset points',
                 va='center', fontsize=7.8)
axc.set_yticks(range(len(order)), order, fontsize=8)
axc.invert_yaxis()
axc.set_xlim(0, max(census.values()) * 1.22)
axc.set_xlabel('Catalytic zinc sites')
axc.spines[['top', 'right']].set_visible(False)

for ax, tag, xy in [(fig.axes[0], 'a', (-0.02, 1.00)), (axb, 'b', (-0.185, 1.10)),
                    (axc, 'c', (-0.46, 1.10))]:
    ax.text(xy[0], xy[1], tag, transform=ax.transAxes, fontweight='bold', fontsize=11,
            va='top', ha='left')

fig.savefig('/home/claude/out/figs/Fig2.tif', dpi=600, pil_kwargs={'compression': 'tiff_lzw'})
fig.savefig('/home/claude/out/figs/fig2_check.png', dpi=140)
print({k: len(v) for k, v in cls.items()}, dict(census))
