import gemmi,glob,itertools,math,json,numpy as np
TH=math.degrees(math.acos(-1/3))
def site(path,ch,lig):
    s=gemmi.read_structure(path); s.merge_chain_parts(); c=s[0][ch]
    zn=[a for r in c if r.seqid.num==401 for a in r if a.element.name=='Zn']
    if not zn: return None
    zn=zn[0]; at={}
    for r in c:
        for a in r:
            for pos,name,lab in [(46,'SG','Cys46'),(67,'NE2','His67'),(174,'SG','Cys174')]:
                if r.seqid.num==pos and a.name==name and (not a.has_altloc() or a.altloc=='A'): at[lab]=a
    ox=[a for r in c if r.name==lig for a in r if a.element.name=='O']
    at['Oxygen']=min(ox,key=lambda a:a.pos.dist(zn.pos))
    ang={f'{a} / {b}':math.degrees(gemmi.calculate_angle(at[a].pos,zn.pos,at[b].pos)) for a,b in itertools.combinations(sorted(at),2)}
    rms=math.sqrt(sum((v-TH)**2 for v in ang.values())/6)
    return dict(ang=ang,rms=rms,zno=zn.pos.dist(at['Oxygen'].pos),aniso=zn.aniso.nonzero())
out={}
jobs={'8G41':{'dep':'0000000001','omitA':'0000000002','omitB':'0000000003'},'8G39':{'dep':'0000000004','omitA':'0000000005','omitB':'0000000006'}}
lig={'8G41':'HOH','8G39':'CXF'}
for p,js in jobs.items():
    out[p]={}
    out[p]['deposited']={c:site(f'/home/claude/esm2/adh_structures/data/{p}.cif',c,lig[p]) for c in 'AB'}
    for stage in ['0cyc','besttls','final']:
        f=glob.glob(f"{js['dep']}/*_{stage}.cif")[0]
        out[p][stage]={c:site(f,c,lig[p]) for c in 'AB'}
    # non-omitted chain from omit jobs, final
    out[p]['omitA_final_B']=site(glob.glob(f"{js['omitA']}/*_final.cif")[0],'B',lig[p])
    out[p]['omitB_final_A']=site(glob.glob(f"{js['omitB']}/*_final.cif")[0],'A',lig[p])
    for k in ['deposited','0cyc','besttls','final']:
        print(p,k,{c:(round(out[p][k][c]['rms'],2),round(out[p][k][c]['zno'],3),out[p][k][c]['aniso']) for c in 'AB'})
    print(p,'omit-job other chain', round(out[p]['omitA_final_B']['rms'],2), round(out[p]['omitB_final_A']['rms'],2))
# deltas
res={}
for stage in ['deposited','final']:
    for c in 'AB':
        a=out['8G41'][stage][c]; b=out['8G39'][stage][c]
        res[f'{stage}_{c}']={k:round(b['ang'][k]-a['ang'][k],2) for k in a['ang']}; res[f'{stage}_{c}']['RMSD']=round(b['rms']-a['rms'],2)
for k,v in res.items(): print(k,v)
fin={p:{c:{'rms':round(out[p]['final'][c]['rms'],2),'zno':round(out[p]['final'][c]['zno'],3),'ang':{k:round(v,2) for k,v in out[p]['final'][c]['ang'].items()}} for c in 'AB'} for p in out}
json.dump({'delta':res,'final':fin},open('/home/claude/rev/redo_geom.json','w'),indent=0)
