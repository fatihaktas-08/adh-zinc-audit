"""Fig. 3 - within-model catalytic-minus-structural angular RMSD differences.
(a) by species, (b) by chemical class of the fourth catalytic donor."""
import csv, json, random, statistics as st, matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
D = '/home/claude/esm2/adh_structures/'
plt.rcParams.update({'font.size': 9, 'font.family': 'DejaVu Sans', 'axes.linewidth': 0.8})
rows = list(csv.DictReader(open(D + 'paired_archive_geometry.csv', encoding='utf-8')))
summ = {r['group']: r for r in csv.DictReader(open(D + 'paired_archive_summary.csv', encoding='utf-8'))}
cls = json.load(open('/home/claude/rev/entry_class.json'))
BLUE, ORANGE = '#205776', '#ad5b2f'
fig, (ax, bx) = plt.subplots(2, 1, figsize=(7.1, 5.6), layout='constrained', height_ratios=[2, 3.4])
lo, hi = float(summ['All']['bootstrap_low_deg']), float(summ['All']['bootstrap_high_deg'])
cm_all = float(summ['All']['construct_median_deg'])
def strip(axis, groups):
    rnd = random.Random(7)
    for y, (vals, col, mk) in enumerate(groups):
        if len(vals) > 10:
            q = st.quantiles(vals, n=4)
            axis.add_patch(Rectangle((q[0], y - 0.21), q[2] - q[0], 0.42, facecolor=col, alpha=0.16, edgecolor=col, lw=0.8, zorder=1))
            axis.plot([min(vals), max(vals)], [y, y], color=col, lw=0.9, zorder=1)
        for v in vals:
            axis.scatter(v, y + rnd.uniform(-0.15, 0.15), s=24, color=col, marker=mk, edgecolor='white', linewidth=0.4, zorder=3)
for axis in (ax, bx):
    axis.axvspan(lo, hi, color='#e9e9e9', zorder=0)
    axis.axvline(cm_all, color='#555555', ls='--', lw=1.1, zorder=1)
    axis.axvline(0, color='black', lw=0.6, zorder=1)
    axis.spines[['top', 'right']].set_visible(False)
    axis.set_xlim(-0.5, 9.6)
horse = [float(r['difference_deg']) for r in rows if r['uniprot'] == 'P00327']
human = [float(r['difference_deg']) for r in rows if r['uniprot'] != 'P00327']
strip(ax, [(horse, BLUE, 'o'), (human, ORANGE, 's')])
for y, grp in enumerate(['Horse ADH1E', 'Human class I']):
    s = summ[grp]
    ax.scatter(float(s['entry_median_deg']), y + 0.18, s=80, color='black', marker='D', zorder=5, edgecolor='white', linewidth=0.6)
    ax.scatter(float(s['construct_median_deg']), y - 0.18, s=95, color='#c0392b', marker='^', zorder=5, edgecolor='white', linewidth=0.6)
ax.set_yticks([0, 1], ['Horse ADH1E\n(76 entries; 31 constructs)', 'Human class I\n(4 entries; 2 constructs)'], fontsize=8)
ax.set_ylim(-0.5, 1.5)
order = ['Alcohol', 'Amide', 'Water', 'Other']
cols = {'Alcohol': '#4d7f3a', 'Amide': '#8a3b8f', 'Water': '#2b6ca3', 'Other': '#8c8c8c'}
groups, labels = [], []
for k in order:
    sel = [r for r in rows if cls[r['pdb_id']] == k]
    vals = [float(r['difference_deg']) for r in sel]
    cons = {}
    for r in sel: cons.setdefault(r['construct'], []).append(float(r['difference_deg']))
    cmed = st.median(st.median(v) for v in cons.values())
    groups.append((vals, cols[k], 'o'))
    nm = {'Alcohol': 'Alcohol O', 'Amide': 'Amide O', 'Water': 'Water O', 'Other': 'Other donor'}[k]
    labels.append('%s\n(%d entries; %d constructs)' % (nm, len(vals), len(cons)))
    y = order.index(k)
    bx.scatter(st.median(vals), y + 0.18, s=80, color='black', marker='D', zorder=5, edgecolor='white', linewidth=0.6)
    bx.scatter(cmed, y - 0.18, s=95, color='#c0392b', marker='^', zorder=5, edgecolor='white', linewidth=0.6)
strip(bx, groups)
bx.set_yticks(range(len(order)), labels, fontsize=8)
bx.set_ylim(-0.5, len(order) - 0.5)
bx.invert_yaxis(); ax.invert_yaxis()
bx.set_xlabel('Catalytic minus structural zinc tetrahedral angle RMSD (degrees)')
handles = [Patch(facecolor='#e9e9e9', label='All-construct 95%% resampling interval (%.2f–%.2f°)' % (lo, hi)),
           Line2D([], [], color='black', marker='D', ls='', ms=7, label='Entry-weighted median'),
           Line2D([], [], color='#555555', ls='--', lw=1.1, label='All-construct median (%.2f°)' % cm_all),
           Line2D([], [], color='#c0392b', marker='^', ls='', ms=8, label='Construct-weighted median')]
ax.legend(handles=handles, frameon=False, fontsize=8, loc='lower left', bbox_to_anchor=(0.0, 1.00), ncol=2,
          handlelength=1.6, columnspacing=1.6, borderaxespad=0.0, handletextpad=0.6)
for a, t in ((ax, '(a)'), (bx, '(b)')):
    a.text(-0.20, 1.02, t, transform=a.transAxes, fontweight='bold', fontsize=11, va='bottom')
fig.savefig('Fig3.tif', dpi=600, pil_kwargs={'compression': 'tiff_lzw'})
fig.savefig('fig3_check.png', dpi=140)
