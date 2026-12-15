import csv, matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt

D = '/mnt/user-data/uploads/ADH Paper (2)/Konu Araştırma/adh_structures/'
plt.rcParams.update({'font.size': 9, 'font.family': 'DejaVu Sans',
                     'axes.linewidth': 0.8, 'xtick.major.width': 0.8,
                     'ytick.major.width': 0.8})

cov = {r['uniprot']: r for r in csv.DictReader(open(D + 'archive_coverage.csv', encoding='utf-8'))}
order = ['P07327', 'P00325', 'P00326', 'P00327']
labs = ['Human ADH1A', 'Human ADH1B', 'Human ADH1C', 'Horse ADH1E']

fig, ax = plt.subplots(1, 2, figsize=(7.1, 3.5), layout='constrained')

# ---- panel a ----
tot = [int(cov[i]['xray_entries']) for i in order]
cat = [int(cov[i]['entries_with_catalytic_zn']) for i in order]
ax[0].barh(labs, tot, color='#cbd8e0', label='All X-ray entries', height=0.62)
ax[0].barh(labs, cat, color='#205776', label='Catalytic Zn assigned', height=0.62)
ax[0].invert_yaxis()
for y, (t, c) in enumerate(zip(tot, cat)):
    ax[0].annotate('%d / %d' % (c, t), (t, y), xytext=(4, 0),
                   textcoords='offset points', va='center', ha='left', fontsize=8)
ax[0].set_xlim(0, 128)
ax[0].set_xticks([0, 20, 40, 60, 80, 100])
ax[0].set_xlabel('PDB entries')
ax[0].legend(frameon=False, fontsize=8, loc='lower left',
             bbox_to_anchor=(0.0, 1.00), ncol=2, handlelength=1.3,
             columnspacing=1.2, borderaxespad=0.0, handletextpad=0.5)

# ---- panel b ----
for r in csv.DictReader(open(D + 'matched_h51q.csv', encoding='utf-8')):
    idx = ['8G41', '8G39'].index(r['pdb_id'])
    ch = r['chain']
    for off, key, color, mk in [(-.16, 'catalytic_rms_deg', '#205776', 'o'),
                                (.16, 'structural_rms_deg', '#ad5b2f', 's')]:
        y = float(r[key])
        x = idx + off + (-.055 if ch == 'A' else .055)
        ax[1].scatter(x, y, c=color, marker=mk, s=34, zorder=3)
        ax[1].annotate(ch, (x, y), xytext=(-5 if ch == 'A' else 5, 0),
                       textcoords='offset points',
                       ha='right' if ch == 'A' else 'left', va='center', fontsize=8)
ax[1].scatter([], [], color='#205776', marker='o', s=34, label='Catalytic Zn')
ax[1].scatter([], [], color='#ad5b2f', marker='s', s=34, label='Structural Zn')
ax[1].legend(frameon=False, fontsize=8, loc='lower left',
             bbox_to_anchor=(0.0, 1.00), ncol=2, handlelength=1.3,
             columnspacing=1.2, borderaxespad=0.0, handletextpad=0.5)
ax[1].set_xticks([0, 1], ['8G41\nNADH binary', '8G39\nNADH + formamide'])
ax[1].set_xlim(-.45, 1.45)
ax[1].set_ylim(5, 14)
ax[1].set_ylabel('Tetrahedral angle RMSD (degrees)')

for panel, tag in zip(ax, 'ab'):
    panel.spines[['top', 'right']].set_visible(False)
    panel.text(-0.14, 1.11, tag, transform=panel.transAxes,
               fontweight='bold', fontsize=11, va='top', ha='left')

fig.savefig('/home/claude/figs/Fig1.tif', dpi=600, pil_kwargs={'compression': 'tiff_lzw'})
fig.savefig('/home/claude/figs/fig1_check.png', dpi=140)
print('ok', tot, cat)
