import gemmi, json, re, glob, numpy as np
JOBS={'p41_OA':('8G41.cif','A','HOH',548,'O'),'p41_OB':('8G41.cif','B','HOH',590,'O'),
 'p39_CA':('8G39.cif','A','CXF',None,'O9'),'p39_CB':('8G39.cif','B','CXF',None,'O9'),
 'p41_ZnA':('8G41.cif','A','ZN',401,'ZN'),'p41_ZnB':('8G41.cif','B','ZN',401,'ZN'),
 'p39_ZnA':('8G39.cif','A','ZN',401,'ZN'),'p39_ZnB':('8G39.cif','B','ZN',401,'ZN')}
out={}
for j,(mf,ch,rn,num,an) in JOBS.items():
    f=glob.glob(f'{j}/*polder_map_coeffs.mtz')
    if not f: continue
    log=open(f'{j}/log.txt').read()
    cc=re.findall(r'CC\(1,3\): ([\d.-]+)',log); cc23=re.findall(r'CC\(2,3\): ([\d.-]+)',log)
    mtz=gemmi.read_mtz_file(f[0])
    st=gemmi.read_structure(mf); st.merge_chain_parts()
    atom=[a for r in st[0][ch] if r.name==rn and (num is None or r.seqid.num==num) for a in r if a.name==an][0]
    res={}
    for lab in ('polder','omit'):
        g=mtz.transform_f_phi_to_map(f'mFo-DFc_{lab}',f'PHImFo-DFc_{lab}',sample_rate=3)
        arr=np.array(g,copy=False); sd=arr.std(); mu=arr.mean()
        v=g.interpolate_value(atom.pos)
        # max within 0.7 A
        best=-1e9
        for dx in np.linspace(-0.7,0.7,8):
            for dy in np.linspace(-0.7,0.7,8):
                for dz in np.linspace(-0.7,0.7,8):
                    if dx*dx+dy*dy+dz*dz>0.49: continue
                    best=max(best,g.interpolate_value(gemmi.Position(atom.pos.x+dx,atom.pos.y+dy,atom.pos.z+dz)))
        res[lab]=(round(float((v-mu)/sd),2),round(float((max(best,v)-mu)/sd),2))
    out[j]=dict(cc13=float(cc[0]),cc23=float(cc23[0]),cc13_peak=float(cc[1]),polder_at=res['polder'][0],polder_max=res['polder'][1],omit_at=res['omit'][0],likely='likely to show' in log)
    print(j,out[j])
json.dump(out,open('/home/claude/rev/polder.json','w'),indent=0)
