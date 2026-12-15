import csv,math,itertools,json
from statistics import median
import gemmi,numpy as np
D='data/'; TH=math.degrees(math.acos(-1/3))
def blk(p): return gemmi.cif.read_file(D+p+'.cif').sole_block()
def f(b,t): return float(b.find_value(t))
res={}
# ---- DPI
for p in ['8G41','8G39','4XD2']:
    b=blk(p); s=gemmi.read_structure(D+p+'.cif'); s.merge_chain_parts()
    na=int(b.find_value('_refine_hist.number_atoms_total')); nobs=f(b,'_refine.ls_number_reflns_obs'); C=f(b,'_refine.ls_percent_reflns_obs')/100
    d=f(b,'_refine.ls_d_res_high'); rf=f(b,'_refine.ls_R_factor_R_free')
    dpi=math.sqrt(na/nobs)*C**(-1/3)*d*rf
    bavg=np.mean([a.b_iso for m in [s[0]] for ch in m for r in ch for a in r])
    res[p]=dict(Na=na,Nobs=nobs,C=C,d=d,Rfree=rf,DPI=round(dpi,4),Bavg=round(float(bavg),2),ESU_Rfree=b.find_value('_refine.pdbx_overall_ESU_R_Free'),wl=b.find_value('_diffrn_source.pdbx_wavelength_list'))
print(json.dumps(res,indent=0))
# ---- Monte Carlo angle esd for H51Q
rng=np.random.default_rng(20261206)
def site_atoms(p,chain,lig):
    s=gemmi.read_structure(D+p+'.cif'); s.merge_chain_parts(); ch=s[0][chain]
    zn=[a for r in ch if r.seqid.num==401 for a in r if a.element.name=='Zn'][0]
    at={}
    for r in ch:
        for a in r:
            for pos,name,lab in [(46,'SG','Cys46'),(67,'NE2','His67'),(174,'SG','Cys174')]:
                if r.seqid.num==pos and a.name==name: at[lab]=a
    ox=[a for r in ch if r.name==lig for a in r if a.element.name=='O']
    at['Oxygen']=min(ox,key=lambda a:a.pos.dist(zn.pos))
    return zn,at
def angles(Z,A):
    out={}
    for a,b in itertools.combinations(sorted(A),2):
        v1=A[a]-Z; v2=A[b]-Z
        out[f'{a} / {b}']=np.degrees(np.arccos(np.sum(v1*v2,-1)/np.linalg.norm(v1,axis=-1)/np.linalg.norm(v2,axis=-1)))
    return out
N=20000; mc={}
for p,lig in [('8G41','HOH'),('8G39','CXF')]:
    for c in 'AB':
        zn,at=site_atoms(p,c,lig)
        def samp(a):
            sig=res[p]['DPI']*math.sqrt(a.b_iso/res[p]['Bavg'])
            return np.array(a.pos.tolist())+rng.normal(0,sig,(N,3))
        Z=samp(zn); A={k:samp(v) for k,v in at.items()}
        ang=angles(Z,A)
        rms=np.sqrt(np.mean([(v-TH)**2 for v in ang.values()],axis=0))
        dzo=np.linalg.norm(A['Oxygen']-Z,axis=1)
        mc[p,c]=dict(ang=ang,rms=rms,dzo=dzo)
def struct_atoms(p,chain):
    s=gemmi.read_structure(D+p+'.cif'); s.merge_chain_parts(); ch=s[0][chain]
    zn=[a for r in ch if r.seqid.num==402 for a in r if a.element.name=='Zn'][0]
    at={f'Cys{n}':[a for r in ch if r.seqid.num==n for a in r if a.name=='SG'][0] for n in (97,100,103,111)}
    return zn,at
for p in ['8G41','8G39']:
    for c in 'AB':
        zn,at=struct_atoms(p,c)
        def samp(a):
            sig=res[p]['DPI']*math.sqrt(a.b_iso/res[p]['Bavg'])
            return np.array(a.pos.tolist())+rng.normal(0,sig,(N,3))
        Z=samp(zn); A={k:samp(v) for k,v in at.items()}
        ang=angles(Z,A); mc[p,c]['srms']=np.sqrt(np.mean([(v-TH)**2 for v in ang.values()],axis=0))
summ={}
for c in 'AB':
    a,b=mc['8G41',c],mc['8G39',c]
    for k in a['ang']:
        d=b['ang'][k]-a['ang'][k]
        summ.setdefault(k,{})[c]=dict(sd41=round(float(a['ang'][k].std()),2),sd39=round(float(b['ang'][k].std()),2),delta=round(float(np.median(d)),2),sd_delta=round(float(d.std()),2))
    d=b['rms']-a['rms']; summ.setdefault('RMSD',{})[c]=dict(sd41=round(float(a['rms'].std()),2),sd39=round(float(b['rms'].std()),2),delta=round(float(np.median(d)),2),sd_delta=round(float(d.std()),2))
    summ.setdefault('ZnO',{})[c]=dict(sd41=round(float(a['dzo'].std()),3),sd39=round(float(b['dzo'].std()),3))
    summ.setdefault('SRMSD',{})[c]=dict(sd41=round(float(a['srms'].std()),2),sd39=round(float(b['srms'].std()),2))
for k,v in summ.items(): print(k,v)
res['mc']=summ
# ---- chain mapping: direct CA RMSD (same P1 frame) and superposed
def cas(p):
    s=gemmi.read_structure(D+p+'.cif'); s.merge_chain_parts()
    return {ch.name:{r.seqid.num:np.array(r['CA'][0].pos.tolist()) for r in ch if r.find_atom('CA','*')} for ch in s[0] if ch.name in 'AB'}
a41,a39=cas('8G41'),cas('8G39')
def rmsd(x,y): return float(np.sqrt(((x-y)**2).sum(1).mean()))
def kabsch(P,Q):
    pc,qc=P.mean(0),Q.mean(0); H=(P-pc).T@(Q-qc); U,S_,Vt=np.linalg.svd(H); dd=np.sign(np.linalg.det(Vt.T@U.T)); Dm=np.diag([1,1,dd]); R=Vt.T@Dm@U.T
    return rmsd((R@(P-pc).T).T+qc,Q)
cm={}
for m,(x,y) in {'AA_BB':('A','B'),'AB_BA':('B','A')}.items():
    k1=sorted(set(a41['A'])&set(a39[x])); k2=sorted(set(a41['B'])&set(a39[y]))
    P=np.vstack([np.array([a41['A'][i] for i in k1]),np.array([a41['B'][i] for i in k2])])
    Q=np.vstack([np.array([a39[x][i] for i in k1]),np.array([a39[y][i] for i in k2])])
    cm[m]=dict(direct=round(rmsd(P,Q),2),superposed_dimer=round(kabsch(P,Q),2))
print('chainmap',cm); res['chainmap']=cm
cell41=gemmi.read_structure(D+'8G41.cif').cell; cell39=gemmi.read_structure(D+'8G39.cif').cell
print(cell41,cell39)
json.dump(res,open('/home/claude/rev/xtal.json','w'),default=str)
print('Zn sigma_x 8G41 A', res['8G41']['DPI'])
