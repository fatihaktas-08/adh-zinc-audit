import csv,math,itertools,json,sys,collections
from statistics import median
import gemmi, numpy as np
D='data/'
rows=list(csv.DictReader(open('archive_zinc_sites.csv')))
TH=math.degrees(math.acos(-1/3))
_cache={}
def st(p):
    if p not in _cache:
        s=gemmi.read_structure(D+p+'.cif'); s.merge_chain_parts(); s.setup_entities(); _cache[p]=s
    return _cache[p]
def find_atoms(p,chain,resnum,conf):
    s=st(p); ch=s[0][chain]; zn=None
    for res in ch:
        if str(res.seqid)==resnum:
            for a in res:
                if a.element.name=='Zn' and (not a.has_altloc() or not conf or a.altloc==conf): zn=a
    return ch,zn
def donor_atoms(p,chain,row,zn):
    s=st(p); out=[]
    for d in row['donors'].split('|'):
        rn,seq,an,dist=d.split(':')
        best=None
        for chn in s[0]:
            for res in chn:
                if res.name==rn and str(res.seqid)==seq:
                    for a in res:
                        if a.name==an and (not a.has_altloc() or not row['conformer'] or a.altloc==row['conformer']):
                            dd=a.pos.dist(zn.pos)
                            if abs(dd-float(dist))<0.002: best=a
        out.append((rn,an,best))
    return out
def tau(angles):
    a=sorted(angles,reverse=True); b,al=a[0],a[1]
    t4=(360-(b+al))/141
    t4p=(b-al)/(360-TH)+(180-b)/(180-TH)
    return t4,t4p
names={}
out=[]
for r in rows:
    if r['coordination_number']!='4' or not r['tetrahedral_rms_deg']: continue
    p=r['pdb_id']; ch,zn=find_atoms(p,r['chain'],r['zinc_residue'],r['conformer'])
    dn=donor_atoms(p,r['chain'],r,zn)
    if any(a is None for *_,a in dn): print('miss',p,r['chain']); continue
    ang=[math.degrees(gemmi.calculate_angle(a.pos,zn.pos,b.pos)) for (_,_,a),(_,_,b) in itertools.combinations(dn,2)]
    t4,t4p=tau(ang)
    rms=math.sqrt(sum((x-TH)**2 for x in ang)/6)
    fourth=[x for x in dn if x[0] not in('CYS','HIS')]
    f=fourth[0] if fourth else None
    out.append(dict(pdb=p,chain=r['chain'],conf=r['conformer'],site=r['site'],res=float(r['resolution']),rms=round(rms,3),rms_csv=r['tetrahedral_rms_deg'],tau4=round(t4,3),tau4p=round(t4p,3),fourth=(f[0]+':'+f[1]) if f else '',strict=r['coordination_strict'],relaxed=r['coordination_relaxed']))
# chem comp names
cc={}
for p in {o['pdb'] for o in out}:
    b=gemmi.cif.read_file(D+p+'.cif').sole_block()
    t=b.find('_chem_comp.',['id','name'])
    for x in t: cc[x[0]]=gemmi.cif.as_string(x[1])
json.dump(out,open('./tau.json','w')); json.dump(cc,open('./ccnames.json','w'))
print(len(out), max(abs(o['rms']-float(o['rms_csv'])) for o in out))
for site in('catalytic','structural'):
    v=[o for o in out if o['site']==site and o['strict']==o['relaxed']=='4']
    print(site,len(v),'tau4 med',round(median(o['tau4'] for o in v),3),'tau4p',round(median(o['tau4p'] for o in v),3),'range',min(o['tau4'] for o in v),max(o['tau4'] for o in v))
codes=collections.Counter(o['fourth'].split(':')[0] for o in out if o['site']=='catalytic')
for c,n in codes.most_common(): print(c,n,cc.get(c,''))
