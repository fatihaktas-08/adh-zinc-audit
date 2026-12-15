import gemmi, json, numpy as np
D='data/'
out={}
def contacts(p):
    s=gemmi.read_structure(D+p+'.cif'); s.merge_chain_parts(); s.remove_hydrogens(); s.remove_waters(); m=s[0]
    ns=gemmi.NeighborSearch(m,s.cell,5).populate()
    res={}
    for ch in m:
        if ch.name not in 'AB': continue
        zn=[a for r in ch if r.seqid.num==401 for a in r if a.element.name=='Zn'][0]
        lat=set(); lat_near=set()
        for r in ch:
            if not gemmi.find_tabulated_residue(r.name) or not gemmi.find_tabulated_residue(r.name).is_amino_acid(): continue
            for a in r:
                for mk in ns.find_atoms(a.pos,'\0',radius=4.0):
                    cra=mk.to_cra(m)
                    d=s.cell.find_nearest_pbc_image(a.pos,cra.atom.pos,mk.image_idx).dist()
                    if d<=4.0 and a.pos.dist(cra.atom.pos)>d+0.01:
                        lat.add(r.seqid.num)
                        if a.pos.dist(zn.pos)<=15: lat_near.add(r.seqid.num)
        res[ch.name]=(lat,lat_near)
    return res
c41,c39=contacts('8G41'),contacts('8G39')
for ch in 'AB':
    a,b=c41[ch][0],c39[ch][0]; an,bn=c41[ch][1],c39[ch][1]
    out[ch]=dict(n41=len(a),n39=len(b),shared=len(a&b),jacc=round(len(a&b)/len(a|b),2),near41=sorted(an),near39=sorted(bn))
    print(ch,out[ch])
json.dump(out,open('/home/claude/rev/packing.json','w'))
