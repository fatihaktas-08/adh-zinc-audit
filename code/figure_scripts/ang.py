"""Fig. 4 - the six donor-Zn-donor angles of the catalytic site in the matched H51Q pair."""
import csv, collections, math, numpy as np, matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt

D = '/home/claude/esm2/adh_structures/'
plt.rcParams.update({'font.size': 9, 'font.family': 'DejaVu Sans', 'axes.linewidth': 0.8})
IDEAL = math.degrees(math.acos(-1 / 3))

import json
MC = json.load(open('/home/claude/rev/xtal.json'))['mc']
rows = list(csv.DictReader(open(D + 'h51q_angle_decomposition.csv', encoding='utf-8')))
vals = collections.defaultdict(dict)
for r in rows:
    vals[r['angle']][(r['pdb_id'], r['chain'])] = float(r['degrees'])

LAB = {'Cys174 / Cys46': 'Cys174 Sγ–Zn–Cys46 Sγ',
       'Cys174 / His67': 'Cys174 Sγ–Zn–His67 Nε2',
       'Cys46 / His67': 'Cys46 Sγ–Zn–His67 Nε2',
       'Cys174 / Oxygen': 'Cys174 Sγ–Zn–O',
       'Cys46 / Oxygen': 'Cys46 Sγ–Zn–O',
       'His67 / Oxygen': 'His67 Nε2–Zn–O'}
order = sorted(vals, key=lambda a: -np.mean(list(vals[a].values())))

SER = [('8G41', 'A', '#205776', 'o'), ('8G41', 'B', '#205776', 'o'),
       ('8G39', 'A', '#ad5b2f', 's'), ('8G39', 'B', '#ad5b2f', 's')]

fig, ax = plt.subplots(figsize=(4.65, 3.0), layout='constrained')
ax.axvspan(IDEAL - 5, IDEAL + 5, color='#f0f0f0', zorder=0)
ax.axvline(IDEAL, color='#555555', ls='--', lw=1.1, zorder=1)

for y, a in enumerate(order):
    v = [vals[a][(p, c)] for p, c, _col, _m in SER]
    ax.plot([min(v), max(v)], [y, y], color='#b9b9b9', lw=1.0, zorder=1)
    for (p, c, col, mk), x in zip(SER, v):
        sd = MC[a][c]['sd41' if p == '8G41' else 'sd39']
        ax.errorbar(x, y + (0.13 if c == 'B' else -0.13), xerr=sd, fmt='none', ecolor=col, elinewidth=0.8, capsize=1.5, alpha=0.7, zorder=2)
        ax.scatter(x, y + (0.13 if c == 'B' else -0.13), s=38, color=col, marker=mk,
                   edgecolor='white', linewidth=0.5, zorder=3)
    ax.annotate('%+.1f°' % (np.mean(v) - IDEAL), (141.5, y), ha='right', va='center', fontsize=8)

ax.set_yticks(range(len(order)), [LAB[a] for a in order], fontsize=7.5)
ax.invert_yaxis()
ax.set_ylim(len(order) - 0.45, -0.95)
ax.annotate('mean deviation\nfrom ideal', (141.5, -0.80), ha='right', va='center',
            fontsize=7.8, color='#444444', linespacing=1.15)
ax.set_xlim(85, 142)
ax.set_xlabel('Donor–Zn–donor angle (degrees)')
ax.spines[['top', 'right']].set_visible(False)

from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([], [], color='#205776', marker='o', ls='', ms=6, label='8G41 (NADH + water)'),
                   Line2D([], [], color='#ad5b2f', marker='s', ls='', ms=6, label='8G39 (NADH + formamide)'),
                   Line2D([], [], color='#555555', ls='--', lw=1.1, label='Ideal (109.5°)')],
          frameon=False, fontsize=8, loc='lower left', bbox_to_anchor=(0.0, 1.00),
          ncol=2, handlelength=1.5, columnspacing=1.6, borderaxespad=0.0)

fig.savefig('/home/claude/fig3v/ang.tif', dpi=600, pil_kwargs={'compression': 'tiff_lzw'})
fig.savefig('/home/claude/fig3v/ang_check.png', dpi=140)
print([(a, round(np.mean(list(vals[a].values())) - IDEAL, 2)) for a in order])
