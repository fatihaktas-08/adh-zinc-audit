import csv,math,itertools,json,collections
from statistics import median
import gemmi,numpy as np
D='data/'
rows=list(csv.DictReader(open('archive_zinc_sites.csv')))
cat=[r for r in rows if r['site']=='catalytic']
def S(p):
    s=gemmi.read_structure(D+p+'.cif'); s.merge_chain_parts(); return s
out={}
# --- Glu68 min distance to catalytic Zn (per row, both OE atoms, any altloc), via symmetry-aware search
g=[]
cache={}
for r in cat:
    p=r['pdb_id']; s=cache.get(p) or S(p); cache[p]=s
    ch=s[0][r['chain']]
    zn=[a for res in ch if str(res.seqid)==r['zinc_residue'] for a in res if a.element.name=='Zn' and (not r['conformer'] or not a.has_altloc() or a.altloc==r['conformer'])][0]
    best=None
    for res in ch:
        if res.seqid.num==68 and res.name=='GLU':
            for a in res:
                if a.name in('OE1','OE2'):
                    d=a.pos.dist(zn.pos)
                    if best is None or d<best[0]: best=(d,a.name,a.altloc)
    g.append(dict(pdb=p,chain=r['chain'],conf=r['conformer'],d=round(best[0],2) if best else None,atom=best[1] if best else '',n=r['coordination_number']))
ok=[x for x in g if x['d']]
ents={x['pdb'] for x in g}
print('Glu68 rows',len(g),'with Glu68',len(ok),'entries',len(ents),'median',median(x['d'] for x in ok),'min',min(ok,key=lambda x:x['d']),'<3.0:',[ (x['pdb'],x['chain'],x['conf'],x['d']) for x in ok if x['d']<3.0])
print('Glu68 dist quantiles',np.quantile([x['d'] for x in ok],[0,.05,.25,.5,.75,.95,1]).round(2))
print('no Glu68',[ (x['pdb'],x['chain']) for x in g if not x['d']][:10])
out['glu68']=g
# --- nicotinamide pucker for NAI entries
nai=sorted({r['pdb_id'] for r in cat if r['cofactor_ccd']=='NAI'})
pk=[]
for p in nai:
    s=cache[p]
    for ch in s[0]:
        for res in ch:
            if res.name!='NAI': continue
            at={a.name:a for a in res if not a.has_altloc() or a.altloc=='A'}
            if not all(k in at for k in ['N1N','C2N','C3N','C4N','C5N','C6N']): continue
            P=np.array([[at[k].pos.x,at[k].pos.y,at[k].pos.z] for k in ['C2N','C3N','C5N','C6N']])
            c=P.mean(0); u,sv,vt=np.linalg.svd(P-c); n=vt[2]
            dC4=float(np.dot(np.array(at['C4N'].pos.tolist())-c,n)); dN1=float(np.dot(np.array(at['N1N'].pos.tolist())-c,n))
            # boat if both on same side
            pk.append(dict(pdb=p,chain=ch.name,res=str(res.seqid),dC4=round(abs(dC4),3),dN1=round(abs(dN1),3),same_side=bool(dC4*dN1>0)))
print('pucker rows',len(pk),'entries',len({x['pdb'] for x in pk}))
for p in nai:
    v=[x for x in pk if x['pdb']==p]
    print(p,[(x['chain'],x['dC4'],x['dN1'],x['same_side']) for x in v])
out['pucker']=pk
json.dump(out,open('./misc1.json','w'))
