"""Figure 1 (v3, Protein Science) - Archive coverage and zinc donor accounting.
(A) X-ray entries and catalytic zinc assignments by UniProt accession.
(B) Identity of the fourth catalytic donor across 252 catalytic site-conformer observations.
(C) Zn-donor distances by donor class.
"""
import collections
import csv
import io
import zipfile
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.gridspec import GridSpec
from PIL import Image

HERE = Path(__file__).resolve()
ZENODO = HERE.parents[2]
OUT = HERE.parents[3]
ZIP_PATH = ZENODO / 'data' / 'core_archive' / 'ADH_Zinc_Audit_v1.1.zip'

plt.rcParams.update({
    'font.size': 9,
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'Liberation Sans'],
    'pdf.fonttype': 42,
    'axes.linewidth': 0.8,
    'xtick.major.width': 0.8,
    'ytick.major.width': 0.8,
})

BLUE, ORANGE = '#0072B2', '#D55E00'  # catalytic Zn, structural Zn (paper-wide)


def read_zip_csv(name):
    with zipfile.ZipFile(ZIP_PATH) as zf:
        with zf.open('ADH_Zinc_Audit/archive/' + name) as fh:
            return list(csv.DictReader(io.TextIOWrapper(fh, encoding='utf-8')))


cov = {r['uniprot']: r for r in read_zip_csv('archive_coverage.csv')}
sites = read_zip_csv('archive_zinc_sites.csv')

fig = plt.figure(figsize=(7.0, 5.2))
gs = GridSpec(
    2, 2, figure=fig,
    width_ratios=[1.45, 1.0],
    height_ratios=[1.0, 1.08],
    hspace=0.38, wspace=0.48,
    left=0.165, right=0.975, top=0.915, bottom=0.095,
)

# ---- Panel A: archive coverage ----
axa = fig.add_subplot(gs[0, 0])
order_a = ['P07327', 'P00325', 'P00326', 'P00327']
labs_a = ['Human ADH1A', 'Human ADH1B', 'Human ADH1C', 'Horse ADH1E']
tot = [int(cov[i]['xray_entries']) for i in order_a]
cat = [int(cov[i]['entries_with_catalytic_zn']) for i in order_a]

axa.barh(labs_a, tot, color='#BFD7EA', label='All X-ray entries', height=0.62)
axa.barh(labs_a, cat, color=BLUE, label='Catalytic Zn assigned', height=0.62)
axa.invert_yaxis()
for y, (t, c) in enumerate(zip(tot, cat)):
    axa.annotate(
        '%d / %d' % (c, t), (t, y), xytext=(4, 0),
        textcoords='offset points', va='center', ha='left', fontsize=8,
    )
axa.set_xlim(0, 132)
axa.set_xticks([0, 20, 40, 60, 80, 100])
axa.set_xlabel('PDB entries', fontsize=9)
axa.tick_params(labelsize=8.5)
axa.spines[['top', 'right']].set_visible(False)
axa.legend(
    frameon=False, fontsize=8, loc='lower left',
    bbox_to_anchor=(0.0, 1.01), ncol=2, handlelength=1.3,
    columnspacing=1.0, borderaxespad=0.0, handletextpad=0.5,
)

# ---- Collect donor distances & fourth-donor census ----
cls = collections.defaultdict(list)
census = collections.Counter()
for r in sites:
    ds = [p for p in r['donors'].split('|') if p]
    extra = []
    for p in ds:
        res, num, atom, val = p.split(':')
        val = float(val)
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
        census[
            'None detected' if not extra else
            (extra[0] if len(extra) == 1 else 'Two candidates')
        ] += 1

# ---- Panel B: fourth catalytic donor census ----
axb = fig.add_subplot(gs[0, 1])
order_b = ['Ligand O', 'Water', 'Ligand N', 'Ligand S', 'None detected', 'Two candidates']
order_b = [o for o in order_b if census[o]]
axb.barh(range(len(order_b)), [census[o] for o in order_b], color=BLUE, height=0.6)
for i, o in enumerate(order_b):
    axb.annotate(
        str(census[o]), (census[o], i), xytext=(4, 0),
        textcoords='offset points', va='center', fontsize=8,
    )
axb.set_yticks(range(len(order_b)), order_b, fontsize=8)
axb.invert_yaxis()
axb.set_xlim(0, max(census.values()) * 1.24)
axb.set_xlabel('Catalytic zinc sites', fontsize=9)
axb.tick_params(axis='x', labelsize=8.5)
axb.spines[['top', 'right']].set_visible(False)

# ---- Panel C: Zn-donor distances by donor class ----
axc = fig.add_subplot(gs[1, :])
keys = [
    'Structural Zn\nCys Sγ',
    'Catalytic Zn\nCys Sγ',
    'Catalytic Zn\nHis Nε2',
    'Fourth donor\nO, N or S',
]
cols = [ORANGE, BLUE, '#332288', '#CC79A7']  # struct Cys, cat Cys, His, fourth donor
rng = np.random.default_rng(3)
medians = {}
for y, (k, c) in enumerate(zip(keys, cols)):
    v = np.array(cls[k])
    q1, med, q3 = np.percentile(v, [25, 50, 75])
    medians[k.replace('\n', ' ')] = (round(float(med), 2), int(v.size))
    axc.scatter(
        v, y + rng.uniform(-0.19, 0.19, v.size), s=7, color=c, alpha=0.30,
        linewidths=0, zorder=2,
    )
    axc.plot([q1, q3], [y, y], color=c, lw=5, solid_capstyle='butt', alpha=0.85, zorder=3)
    axc.plot([med, med], [y - 0.22, y + 0.22], color='black', lw=1.5, zorder=4)
    axc.annotate(
        '%.2f Å  (n = %d)' % (med, v.size), (3.26, y),
        ha='right', va='center', fontsize=8,
    )
axc.set_yticks(range(len(keys)), keys, fontsize=8.5)
axc.set_ylim(-0.6, len(keys) - 0.4)
axc.set_xlim(1.6, 3.30)
axc.set_xlabel('Zn–donor distance (Å)', fontsize=9)
axc.tick_params(axis='x', labelsize=8.5)
axc.spines[['top', 'right']].set_visible(False)

# ---- Panel letters (uppercase, bold, 12 pt) ----
fig.text(0.015, 0.975, 'A', fontweight='bold', fontsize=11, va='top', ha='left')
fig.text(0.555, 0.975, 'B', fontweight='bold', fontsize=11, va='top', ha='left')
fig.text(0.015, 0.485, 'C', fontweight='bold', fontsize=11, va='top', ha='left')

# ---- Save PDF and RGB 600 dpi LZW TIFF ----
pdf_path = OUT / 'Figure1.pdf'
tiff_path = OUT / 'Figure1.tiff'
fig.savefig(pdf_path)

buf = io.BytesIO()
fig.savefig(buf, format='png', dpi=600, facecolor='white')
buf.seek(0)
Image.open(buf).convert('RGB').save(
    tiff_path, format='TIFF', compression='tiff_lzw', dpi=(600, 600)
)
plt.close(fig)

print('Figure 1 saved:', tiff_path, pdf_path)
print('Panel A (cat/tot):', list(zip(labs_a, cat, tot)))
print('Panel B (census, total=%d):' % sum(census.values()), dict(census))
print('Panel C (medians, n):', medians)
