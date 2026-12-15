import sys,csv,math,json,gzip,xml.etree.ElementTree as ET
import gemmi,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
d=Path('revision_work/density_validation')
sites=[('8G41','A',401,''),('8G41','B',401,''),('8G39','A',401,''),('8G39','B',401,''),('4XD2','A',401,'A'),('4XD2','A',401,'B'),('4XD2','B',401,'A'),('4XD2','B',401,'B'),('7U9N','C',402,'')]
dr=list(csv.DictReader(open('revision_work/crystal_selected_donors.csv',encoding='utf8')))
fig,axes=plt.subplots(3,3,figsize=(12,12),layout='constrained')
rows=[]
for ax,(pdb,chain,num,alt) in zip(axes.flat,sites):
 s=gemmi.read_structure(f'adh_structures/data/{pdb}.cif');s.merge_chain_parts()
 c=s[0][chain];res=next(r for r in c if str(r.seqid)==str(num) and any(a.element.name=='Zn' for a in r))
 zinc=next(a for a in res if a.element.name=='Zn' and (not a.has_altloc() or a.altloc==alt))
 pos=np.array([zinc.pos.x,zinc.pos.y,zinc.pos.z])
 rlist=[r for r in dr if r['pdb_id']==pdb and r['chain']==chain and r['zinc_residue']==str(num) and r['conformer']==alt]
 atoms=[]
 for r in rlist:
  rr=next(x for x in c if x.name==r['donor_residue'] and str(x.seqid)==r['donor_number'])
  a=next(a for a in rr if a.name==r['donor_atom'] and (not a.has_altloc() or a.altloc==r['donor_altloc']))
  atoms.append((r,a,np.array([a.pos.x,a.pos.y,a.pos.z])-pos))
 v1=atoms[0][2];e1=v1/np.linalg.norm(v1)
 v2=atoms[1][2];v2=v2-e1*np.dot(e1,v2);e2=v2/np.linalg.norm(v2);e3=np.cross(e1,e2)
 grid=[]
 for t in ['2fo-fc','fo-fc']:
  m=gemmi.read_ccp4_map(str(d/f'cmm_{pdb.lower()}_{pdb.lower()}_{t}_map_coef.map'),setup=True).grid
  arr=np.array(m,copy=False);mean=float(arr.mean());std=float(arr.std());grid.append((m,mean,std))
 xx=np.linspace(-3.5,3.5,101); yy=np.linspace(-3.5,3.5,101); a1=np.empty((101,101));a2=np.empty((101,101))
 for iy,y in enumerate(yy):
  for ix,x in enumerate(xx):
   v=pos+x*e1+y*e2;point=gemmi.Position(*v)
   a1[iy,ix]=(grid[0][0].interpolate_value(point)-grid[0][1])/grid[0][2]
   a2[iy,ix]=(grid[1][0].interpolate_value(point)-grid[1][1])/grid[1][2]
 ax.contour(xx,yy,a1,levels=[1],colors=['#246ba0'],linewidths=.7)
 for level,color in [(-3,'#d44848'),(3,'#2f914b')]:
  if a2.min()<level<a2.max():ax.contour(xx,yy,a2,levels=[level],colors=[color],linewidths=.8,linestyles='dashed')
 ax.scatter([0],[0],s=36,c='#853cb0',zorder=5);ax.annotate('Zn',(0,0),xytext=(0.6,0.6),textcoords='data',fontsize=8,color='#632580',ha='left',va='bottom',arrowprops=dict(arrowstyle='-',lw=0.5,color='#632580'))
 for r,a,v in atoms:
  x,y,z=np.dot(v,e1),np.dot(v,e2),np.dot(v,e3)
  ax.scatter(x,y,marker='o' if abs(z)<.5 else 'x',s=18,c='black',zorder=5)
  nrm=max((x*x+y*y)**0.5,1e-6); f=1.4 if r['donor_residue'] not in ('CYS','HIS') else 0.9; lx,ly=x+f*x/nrm,y+f*y/nrm
  lx=max(min(lx,3.2),-3.2); ly=max(min(ly,3.2),-3.2)
  ax.annotate(r['donor_residue']+str(r['donor_number'])+' '+r['donor_atom'],(x,y),xytext=(lx,ly),textcoords='data',fontsize=6.5,ha='center',va='center',arrowprops=dict(arrowstyle='-',lw=0.5,color='0.3'),bbox=dict(boxstyle='round,pad=0.15',fc='white',ec='none',alpha=0.85))
  pt=gemmi.Position(a.pos.x,a.pos.y,a.pos.z)
  rows.append({'pdb_id':pdb,'chain':chain,'zinc_altloc':alt,'atom':r['donor_residue']+r['donor_number']+':'+r['donor_atom'],'distance_A':r['distance'],'plane_offset_A':round(float(z),3),'2fofc_sigma_at_atom':round((grid[0][0].interpolate_value(pt)-grid[0][1])/grid[0][2],2),'fofc_sigma_at_atom':round((grid[1][0].interpolate_value(pt)-grid[1][1])/grid[1][2],2)})
 znpoint=zinc.pos
 rows.append({'pdb_id':pdb,'chain':chain,'zinc_altloc':alt,'atom':'ZN','distance_A':0,'plane_offset_A':0,'2fofc_sigma_at_atom':round((grid[0][0].interpolate_value(znpoint)-grid[0][1])/grid[0][2],2),'fofc_sigma_at_atom':round((grid[1][0].interpolate_value(znpoint)-grid[1][1])/grid[1][2],2)})
 ax.set(xlim=(-3.5,3.5),ylim=(-3.5,3.5),aspect='equal',title=f'{pdb} {chain}:{num} {alt}',xlabel='Plane axis 1 (Å)',ylabel='Plane axis 2 (Å)')
 ax.grid(alpha=.15)
fig.suptitle('Deposited-model map planes through zinc and first two contacts; blue 1σ, green/red ±3σ',fontsize=11)
fig.savefig('/home/claude/rev/FigS2_map_planes.png',dpi=300);plt.close(fig)
with open('/home/claude/rev/selected_map_samples_rerun.csv','w',encoding='utf8',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print('done',len(rows))
