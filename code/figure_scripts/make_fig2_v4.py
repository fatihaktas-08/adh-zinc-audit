"""Figure 2 (v3, Protein Science) - Within-model catalytic-minus-structural angular RMSD differences.
(A) Entries grouped by species.
(B) Entries grouped by chemical class of the modeled fourth catalytic donor.
"""
import csv
import io
import json
import random
import statistics as st
import zipfile
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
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


def read_zip_csv(name):
    with zipfile.ZipFile(ZIP_PATH) as zf:
        with zf.open('ADH_Zinc_Audit/archive/' + name) as fh:
            return list(csv.DictReader(io.TextIOWrapper(fh, encoding='utf-8')))


rows = read_zip_csv('paired_archive_geometry.csv')
summ = {r['group']: r for r in read_zip_csv('paired_archive_summary.csv')}
cls = json.loads((JSON_DIR / 'entry_class.json').read_text(encoding='utf-8'))

BLUE, ORANGE = '#0072B2', '#E69F00'  # horse, human

fig, (ax, bx) = plt.subplots(
    2, 1, figsize=(7.0, 5.5), layout='constrained', height_ratios=[2, 3.4]
)
lo = float(summ['All']['bootstrap_low_deg'])
hi = float(summ['All']['bootstrap_high_deg'])
cm_all = float(summ['All']['construct_median_deg'])


def strip(axis, groups):
    rnd = random.Random(7)
    for y, (vals, col, mk) in enumerate(groups):
        if len(vals) > 10:
            q = st.quantiles(vals, n=4)
            axis.add_patch(Rectangle(
                (q[0], y - 0.21), q[2] - q[0], 0.42,
                facecolor=col, alpha=0.16, edgecolor=col, lw=0.8, zorder=1,
            ))
            axis.plot([min(vals), max(vals)], [y, y], color=col, lw=0.9, zorder=1)
        for v in vals:
            axis.scatter(
                v, y + rnd.uniform(-0.15, 0.15), s=24, color=col, marker=mk,
                edgecolor='white', linewidth=0.4, zorder=3,
            )


for axis in (ax, bx):
    axis.axvspan(lo, hi, color='#e9e9e9', zorder=0)
    axis.axvline(cm_all, color='#555555', ls='--', lw=1.1, zorder=1)
    axis.axvline(0, color='black', lw=0.6, zorder=1)
    axis.spines[['top', 'right']].set_visible(False)
    axis.set_xlim(-0.5, 9.6)
    axis.tick_params(axis='x', labelsize=8.5)

# ---- Panel A: by species ----
horse = [float(r['difference_deg']) for r in rows if r['uniprot'] == 'P00327']
human = [float(r['difference_deg']) for r in rows if r['uniprot'] != 'P00327']
strip(ax, [(horse, BLUE, 'o'), (human, ORANGE, 's')])
for y, grp in enumerate(['Horse ADH1E', 'Human class I']):
    s = summ[grp]
    ax.scatter(
        float(s['entry_median_deg']), y + 0.18, s=80, color='black',
        marker='D', zorder=5, edgecolor='white', linewidth=0.6,
    )
    ax.scatter(
        float(s['construct_median_deg']), y - 0.18, s=95, color='#D55E00',
        marker='^', zorder=5, edgecolor='white', linewidth=0.6,
    )
ax.set_yticks(
    [0, 1],
    ['Horse ADH1E\n(76 entries; 31 constructs)', 'Human class I\n(4 entries; 2 constructs)'],
    fontsize=8,
)
ax.set_ylim(-0.5, 1.5)

# ---- Panel B: by fourth catalytic donor class ----
order = ['Alcohol', 'Amide', 'Water', 'Other']
cols = {'Alcohol': '#009E73', 'Amide': '#882255', 'Water': '#2C8FC9', 'Other': '#7F7F7F'}
groups, labels = [], []
class_stats = {}
for k in order:
    sel = [r for r in rows if cls[r['pdb_id']] == k]
    vals = [float(r['difference_deg']) for r in sel]
    cons = {}
    for r in sel:
        cons.setdefault(r['construct'], []).append(float(r['difference_deg']))
    cmed = st.median(st.median(v) for v in cons.values())
    emed = st.median(vals)
    class_stats[k] = (len(vals), len(cons), round(emed, 2), round(cmed, 2))
    groups.append((vals, cols[k], 'o'))
    nm = {'Alcohol': 'Alcohol O', 'Amide': 'Amide O', 'Water': 'Water O', 'Other': 'Other donor'}[k]
    labels.append('%s\n(%d entries; %d constructs)' % (nm, len(vals), len(cons)))
    y = order.index(k)
    bx.scatter(
        emed, y + 0.18, s=80, color='black', marker='D', zorder=5,
        edgecolor='white', linewidth=0.6,
    )
    bx.scatter(
        cmed, y - 0.18, s=95, color='#D55E00', marker='^', zorder=5,
        edgecolor='white', linewidth=0.6,
    )
strip(bx, groups)
bx.set_yticks(range(len(order)), labels, fontsize=8)
bx.set_ylim(-0.5, len(order) - 0.5)
bx.invert_yaxis()
ax.invert_yaxis()
bx.set_xlabel('Catalytic minus structural zinc tetrahedral angle RMSD (°)', fontsize=9)

handles = [
    Patch(facecolor='#e9e9e9', label='All-construct 95%% resampling interval (%.2f–%.2f°)' % (lo, hi)),
    Line2D([], [], color='black', marker='D', ls='', ms=7, label='Entry-weighted median'),
    Line2D([], [], color='#555555', ls='--', lw=1.1, label='All-construct median (%.2f°)' % cm_all),
    Line2D([], [], color='#D55E00', marker='^', ls='', ms=8, label='Construct-weighted median'),
]
ax.legend(
    handles=handles, frameon=False, fontsize=8, loc='lower left',
    bbox_to_anchor=(0.0, 1.01), ncol=2, handlelength=1.6,
    columnspacing=1.4, borderaxespad=0.0, handletextpad=0.6,
)

# ---- Panel letters (uppercase, bold, 12 pt) ----
for a, t in ((ax, 'A'), (bx, 'B')):
    a.text(-0.22, 1.03, t, transform=a.transAxes, fontweight='bold', fontsize=11, va='bottom', ha='left')

# ---- Save PDF and RGB 600 dpi LZW TIFF ----
pdf_path = OUT / 'Figure2.pdf'
tiff_path = OUT / 'Figure2.tiff'
fig.savefig(pdf_path)

buf = io.BytesIO()
fig.savefig(buf, format='png', dpi=600, facecolor='white')
buf.seek(0)
Image.open(buf).convert('RGB').save(
    tiff_path, format='TIFF', compression='tiff_lzw', dpi=(600, 600)
)
plt.close(fig)

print('Figure 2 saved:', tiff_path, pdf_path)
print('All-construct median: %.2f (95%% CI: %.2f-%.2f)' % (cm_all, lo, hi))
print('Species:', {g: (summ[g]['pdb_entries'], summ[g]['constructs'], summ[g]['entry_median_deg'], summ[g]['construct_median_deg']) for g in ['Horse ADH1E', 'Human class I']})
print('Donor classes (entries, constructs, entry_med, construct_med):', class_stats)
