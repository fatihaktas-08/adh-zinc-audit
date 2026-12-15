import csv,sys
from collections import defaultdict
from statistics import median
sys.path.insert(0,'.')
rows=list(csv.DictReader(open('archive_zinc_sites.csv')))
def paired(rows,res=2.0,minocc=None,noalt=False):
    groups=defaultdict(lambda: defaultdict(list)); alt=set()
    for r in rows:
        if r['conformer']: alt.add((r['pdb_id'],r['chain']))
    for r in rows:
        if not(r['tetrahedral_rms_deg'] and r['coordination_strict']==r['coordination_relaxed']=='4' and float(r['zinc_occupancy'])>=0.5 and (res is None or float(r['resolution'])<=res) and not r['symmetry_candidates'] and not r['interchain_candidates']): continue
        if minocc and float(r['minimum_donor_occupancy'])<minocc: continue
        if noalt and (r['pdb_id'],r['chain']) in alt: continue
        groups[r['pdb_id'],r['chain'],r['construct'],r['uniprot']][r['site']].append(float(r['tetrahedral_rms_deg']))
    ent=defaultdict(list)
    for (p,c,k,u),s in groups.items():
        if 'catalytic' in s and 'structural' in s: ent[p,k,u].append((median(s['catalytic']),median(s['structural']),c))
    return {p:dict(construct=k,uniprot=u,n=len(v),cat=median(a for a,_,_ in v),str=median(b for _,b,_ in v),diff=median(a-b for a,b,_ in v),chains=v) for (p,k,u),v in ent.items()}
prim=paired(rows); nores=paired(rows,None); occ1=paired(rows,minocc=1.0); noalt=paired(rows,noalt=True)
print(len(prim),len(nores),len(occ1),len(noalt))
neg=[(p,e) for p,e in nores.items() if e['diff']<=0]
meta={r['pdb_id']:r for r in rows}
for p,e in neg:
    m=meta[p]; print('NEG',p,e['diff'],e['cat'],e['str'],e['chains'],m['resolution'],m['r_free'],m['uniprot'],m['citation'][:80])
    for r in rows:
        if r['pdb_id']==p: print('  ',r['chain'],r['site'],r['conformer'],r['zinc_occupancy'],r['tetrahedral_rms_deg'],r['donors'],r['coordination_strict'],r['coordination_relaxed'])
print('occ1==noalt sets:',set(occ1)==set(noalt), sorted(set(occ1)^set(noalt)))
# extra entries in no-res-limit by resolution band
extra=[p for p in nores if p not in prim]
print('extra',len(extra),sorted((float(meta[p]['resolution']),p,round(nores[p]['diff'],2)) for p in extra))
import statistics
for lo,hi in [(0,1.5),(1.5,2.0),(2.0,2.5),(2.5,9)]:
    v=[e['diff'] for p,e in nores.items() if lo<float(meta[p]['resolution'])<=hi]
    cat=[e['cat'] for p,e in nores.items() if lo<float(meta[p]['resolution'])<=hi]
    st_=[e['str'] for p,e in nores.items() if lo<float(meta[p]['resolution'])<=hi]
    print(lo,hi,len(v),round(median(v),2) if v else '-',round(median(cat),2) if cat else '-',round(median(st_),2) if st_ else '-', sum(x>0 for x in v))
import json; json.dump({p:{k:v for k,v in e.items() if k!='chains'} for p,e in nores.items()},open('./paired_nores.json','w'))
