import json,math,itertools,gemmi,sys
sys.path.insert(0,'/home/claude/rev')
TH=math.degrees(math.acos(-1/3))
def site(path,ch,lig):
    s=gemmi.read_structure(path); s.merge_chain_parts(); c=s[0][ch]
    zn=[a for r in c if r.seqid.num==401 for a in r if a.element.name=='Zn'][0]; at={}
    for r in c:
        for a in r:
            for pos,name,lab in [(46,'SG','Cys46'),(67,'NE2','His67'),(174,'SG','Cys174')]:
                if r.seqid.num==pos and a.name==name and (not a.has_altloc() or a.altloc=='A'): at[lab]=a
    ox=[a for r in c if r.name==lig for a in r if a.element.name=='O']
    at['Oxygen']=min(ox,key=lambda a:a.pos.dist(zn.pos))
    ang={f'{a} / {b}':math.degrees(gemmi.calculate_angle(at[a].pos,zn.pos,at[b].pos)) for a,b in itertools.combinations(sorted(at),2)}
    return dict(ang=ang,rms=math.sqrt(sum((v-TH)**2 for v in ang.values())/6),zno=zn.pos.dist(at['Oxygen'].pos))
lig={'41':'HOH','39':'CXF'}
def stats(log):
    L=[l for l in open(log)]; i=max(k for k,l in enumerate(L) if 'Ncyc  CCI' in l)
    rows=[l.split() for l in L[i:] if l.strip() and l.split()[0].isdigit()]
    return dict(r0=[float(rows[0][3]),float(rows[0][4])],rf=[float(rows[-1][3]),float(rows[-1][4])],rmsbond=float(rows[-1][7]),rmsangle=float(rows[-1][9]))
O={}
for prot in ('iso','aniso'):
    O[prot]={}
    for p in ('41','39'):
        O[prot]['8G'+p]=dict(stats=stats(f'/home/claude/rr/r{p}_{prot}.log'),site={c:site(f'/home/claude/rr/r{p}_{prot}.mmcif',c,lig[p]) for c in 'AB'})
    O[prot]['delta']={c:{**{k:O[prot]['8G39']['site'][c]['ang'][k]-O[prot]['8G41']['site'][c]['ang'][k] for k in O[prot]['8G41']['site'][c]['ang']},'RMSD':O[prot]['8G39']['site'][c]['rms']-O[prot]['8G41']['site'][c]['rms']} for c in 'AB'}
json.dump(O,open('/home/claude/rev/common_refine.json','w'),indent=1)
for prot in O:
    print(prot,{p:O[prot][p]['stats'] for p in ('8G41','8G39')})
    for c in 'AB': print(' ',c,{k:round(v,2) for k,v in O[prot]['delta'][c].items()})
    print('  zno',{p:[round(O[prot][p]['site'][c]['zno'],3) for c in 'AB'] for p in ('8G41','8G39')},'rms',{p:[round(O[prot][p]['site'][c]['rms'],2) for c in 'AB'] for p in ('8G41','8G39')})
