import csv,json,gemmi,collections
D='data/'
COF={"NAD","NAJ","NAI","NAP","NDP","APR","CND","PAD"}; W={'HOH','DOD'}
rows=[r for r in csv.DictReader(open('archive_zinc_sites.csv')) if r['site']=='catalytic' and r['cofactor_ccd']=='NAI']
old=list(csv.DictReader(open('../revision_work/crystal_pocket_sensitivity.csv')))
res=collections.defaultdict(lambda: {4:set(),6:set(),8:set(),'shell':set()})
for r in rows:
    p=r['pdb_id']; s=gemmi.read_structure(D+p+'.cif'); s.merge_chain_parts(); m=s[0]
    ns=gemmi.NeighborSearch(m,s.cell,8.5).populate(include_h=False)
    zn=[a for res_ in m[r['chain']] if str(res_.seqid)==r['zinc_residue'] for a in res_ if a.element.name=='Zn' and (not r['conformer'] or not a.has_altloc() or a.altloc==r['conformer'])][0]
    for mk in ns.find_atoms(zn.pos,'\0',radius=8.0):
        cra=mk.to_cra(m)
        if cra.atom.occ<=0 or cra.atom.element.name in('H','D','Zn'): continue
        if cra.residue.label_seq or cra.residue.name in W or cra.residue.name in COF: continue
        d=s.cell.find_nearest_pbc_image(zn.pos,cra.atom.pos,mk.image_idx).dist()
        for R in (4,6,8):
            if d<=R: res[p][R].add(cra.residue.name)
    res[p]['shell']|=set(x for x in r['coordinating_components'].split('|') if x)
tab=[]
for p in sorted(res):
    v=res[p]; tab.append(dict(pdb=p,shell=','.join(sorted(v['shell'])) or 'None',r4=','.join(sorted(v[4])) or 'None',r6=','.join(sorted(v[6])) or 'None',r8=','.join(sorted(v[8])) or 'None'))
for t in tab: print(t)
for R in (4,6,8): print(R,sum(1 for p in res if res[p][R]))
json.dump(tab,open('./pocket.json','w'))
