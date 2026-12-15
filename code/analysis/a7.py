import csv,json,itertools,math
import gemmi,numpy as np
D='data/'
ents=list(csv.DictReader(open('../revision_work/all_21_nadh_entries.csv')))
pairs=list(csv.DictReader(open('../revision_work/all_210_nadh_pairs.csv')))
cells={};red={}
for e in ents:
    p=e['pdb_id']; s=gemmi.read_structure(D+p+'.cif'); c=s.cell; cells[p]=c
    gv=gemmi.GruberVector(c,'P',True); gv.niggli_reduce(); red[p]=gv.get_cell()
def metric(c1,c2):
    a=c1.parameters; b=c2.parameters
    e=max(abs(a[i]-b[i])/((a[i]+b[i])/2)*100 for i in range(3)); g=max(abs(a[i]-b[i]) for i in range(3,6))
    return e,g
tol=[(5,3),(2,1),(1,1),(0.5,0.5)]
cons={e['pdb_id']:e['construct'] for e in ents}; sg={e['pdb_id']:e['spacegroup'] for e in ents}
cls={e['pdb_id']:('B' if e['pdb_id'] in('4XD2','8G41') else 'T') for e in ents}
counts={t:[0,0] for t in tol}; diffs=[]
for p in pairs:
    a,b=p['pdb_a'],p['pdb_b']
    if not(cons[a]==cons[b] and sg[a]==sg[b]): continue
    e0,g0=metric(cells[a],cells[b]); e1,g1=metric(red[a],red[b])
    # for niggli, angles near 90 can flip to 180-x; also compare all-acute/obtuse variant
    diffs.append((a,b,round(e0,3),round(g0,2),round(e1,3),round(g1,2)))
    for t in tol:
        if e1<=t[0] and g1<=t[1]:
            counts[t][0 if cls[a]!=cls[b] else 1]+=1
print('niggli pass counts (binary-ternary, cand-cand):',counts)
print([d for d in diffs if abs(d[2]-d[4])>0.01 or abs(d[3]-d[5])>0.05])
print('H51Q',[d for d in diffs if {d[0],d[1]}=={'8G39','8G41'}])
print('reduced 8G41',red['8G41'],'8G39',red['8G39'])
# ---- Zn f' f''
import periodictable.xsf as x
from periodictable import Zn
for wl in [1.5418,0.9537]:
    f1,f2=x.xray_sff(Zn, wavelength=wl) if False else Zn.xray.scattering_factors(wavelength=wl)
    print('lambda',wl,'f1',round(float(f1),3),'fprime',round(float(f1)-30,3),'f2',round(float(f2),3))
# wavelength for all qualifying entries
