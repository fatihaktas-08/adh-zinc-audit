import csv,gemmi,json,collections,os,sys
D=sys.argv[1] if len(sys.argv)>1 else 'data'
rows=list(csv.DictReader(open('archive_zinc_sites.csv')))
cache={}
def conns(pdb):
    if pdb in cache: return cache[pdb]
    st=gemmi.read_structure(os.path.join(D,pdb.lower()+'.cif')) if os.path.exists(os.path.join(D,pdb.lower()+'.cif')) else gemmi.read_structure(os.path.join(D,pdb+'.cif'))
    m={}
    for c in st.connections:
        if c.type!=gemmi.ConnectionType.MetalC: continue
        for a,b in ((c.partner1,c.partner2),(c.partner2,c.partner1)):
            if a.res_id.name=='ZN':
                k=(a.chain_name,str(a.res_id.seqid.num))
                alt=(a.altloc if a.altloc!='\x00' else '') or (b.altloc if b.altloc!='\x00' else '')
                m.setdefault(k,[]).append((alt,(b.res_id.name,str(b.res_id.seqid.num),b.atom_name)))
    cache[pdb]=m; return m
cnt=collections.Counter(); bysite=collections.Counter(); ex=[]
for r in rows:
    ours={tuple(x.split(':')[:3]) for x in r['donors'].split('|') if x}
    m=conns(r['pdb_id']); L=m.get((r['chain'],r['zinc_residue']))
    dep=None if L is None else {x for alt,x in L if alt in ('',r['conformer'])}
    if dep is None: cat='no_metalc_records'
    elif dep==ours: cat='identical'
    elif dep<ours: cat='ours_has_extra'
    elif ours<dep: cat='deposited_has_extra'
    else: cat='different'
    cnt[cat]+=1; bysite[(r['site'],cat)]+=1
    if cat not in('identical','no_metalc_records') and len(ex)<40: ex.append([r['pdb_id'],r['chain'],r['site'],r['conformer'],sorted(ours-(dep or set())),sorted((dep or set())-ours)])
n=len(rows); 
entries_with=sum(1 for p in {r['pdb_id'] for r in rows} if conns(p))
out=dict(n_obs=n,counts=dict(cnt),by_site={f'{a}|{b}':v for (a,b),v in bysite.items()},entries_with_metalc=entries_with,n_entries=len({r['pdb_id'] for r in rows}),examples=ex)
json.dump(out,open('/home/claude/rev/structconn.json','w'),indent=1); print(json.dumps({k:v for k,v in out.items() if k!='examples'},indent=1)); 
for e in ex[:25]: print(e)
