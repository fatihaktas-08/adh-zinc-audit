import csv, json, math, matplotlib, numpy as np
matplotlib.use('Agg')
from matplotlib import pyplot as plt
D='/home/claude/esm2/adh_structures/'
plt.rcParams.update({'font.size': 9, 'font.family': 'DejaVu Sans','axes.linewidth': 0.8})
cov = {r['uniprot']: r for r in csv.DictReader(open(D + 'archive_coverage.csv', encoding='utf-8'))}
order = ['P07327', 'P00325', 'P00326', 'P00327']; labs = ['Human ADH1A', 'Human ADH1B', 'Human ADH1C', 'Horse ADH1E']
fig, ax = plt.subplots(figsize=(4.45, 2.65), layout='constrained')
tot = [int(cov[i]['xray_entries']) for i in order]; cat = [int(cov[i]['entries_with_catalytic_zn']) for i in order]
ax.barh(labs, tot, color='#cbd8e0', label='All X-ray entries', height=0.62)
ax.barh(labs, cat, color='#205776', label='Catalytic Zn assigned', height=0.62); ax.invert_yaxis()
for y,(t,c) in enumerate(zip(tot,cat)): ax.annotate('%d / %d'%(c,t),(t,y),xytext=(4,0),textcoords='offset points',va='center',fontsize=8)
ax.set_xlim(0,132); ax.set_xticks([0,20,40,60,80,100]); ax.set_xlabel('PDB entries'); ax.spines[['top','right']].set_visible(False)
ax.legend(frameon=False,fontsize=8,loc='lower left',bbox_to_anchor=(0,1.0),ncol=2,handlelength=1.3,columnspacing=1.2,borderaxespad=0)
fig.savefig('cov.png',dpi=600)
fig, ax = plt.subplots(figsize=(2.45, 3.0), layout='constrained')
mc=json.load(open('/home/claude/rev/xtal.json'))['mc']
for r in csv.DictReader(open(D + 'matched_h51q.csv', encoding='utf-8')):
    idx=['8G41','8G39'].index(r['pdb_id']); ch=r['chain']
    for off,key,color,mk,sk in [(-.17,'catalytic_rms_deg','#205776','o','RMSD'),(.17,'structural_rms_deg','#ad5b2f','s','SRMSD')]:
        y=float(r[key]); x=idx+off+(-.06 if ch=='A' else .06)
        sd=mc[sk][ch]['sd41' if r['pdb_id']=='8G41' else 'sd39']
        ax.errorbar(x,y,yerr=sd,fmt='none',ecolor=color,elinewidth=0.8,capsize=2,alpha=0.7)
        ax.scatter(x,y,c=color,marker=mk,s=28,zorder=3)
        ax.annotate(ch,(x,y),xytext=(-5 if ch=='A' else 5,0),textcoords='offset points',ha='right' if ch=='A' else 'left',va='center',fontsize=7.5)
ax.scatter([],[],color='#205776',marker='o',s=28,label='Catalytic Zn'); ax.scatter([],[],color='#ad5b2f',marker='s',s=28,label='Structural Zn')
ax.legend(frameon=False,fontsize=7.5,loc='lower left',bbox_to_anchor=(0,1.0),ncol=1,handlelength=1.0,borderaxespad=0)
ax.set_xticks([0,1],['8G41\nwater','8G39\nformamide']); ax.set_xlim(-.5,1.5); ax.set_ylim(4,15); ax.set_ylabel('Tetrahedral angle RMSD (°)')
ax.spines[['top','right']].set_visible(False); fig.savefig('rms.png',dpi=600)
