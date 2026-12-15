import json,itertools,random,statistics as st,csv,collections
import numpy as np, pandas as pd, statsmodels.formula.api as smf
R=json.load(open('S25.json'))
def mk(unres):
    out=[]
    for r in R:
        s=r[3].lower() if r[3] not in('','Unresolved') else None
        if s is None:
            if unres=='one': s='unresolved'
            elif unres=='sep': s='unres_'+r[0]
            else: continue
        out.append(dict(e=r[0],con=r[2],src=s,cls=r[5],res=float(r[6]),d=float(r[7])))
    return out
rows=mk('one'); O={}
# exact permutation within constructs with both alcohol & amide
bl={}
for r in rows:
    if r['cls'] in('Alcohol','Amide'): bl.setdefault(r['con'],[]).append((r['cls'],r['d']))
bl={k:v for k,v in bl.items() if len({c for c,_ in v})==2}
per={}
for k,v in bl.items():
    a=[d for c,d in v if c=='Alcohol']; m=[d for c,d in v if c=='Amide']
    per[k]=dict(n_alc=len(a),n_amide=len(m),med_alc=st.median(a),med_amide=st.median(m),diff=st.median(m)-st.median(a))
obs=sum(p['diff'] for p in per.values())
opts=[]
for k,v in bl.items():
    ds=[d for _,d in v]; nm=sum(c=='Amide' for c,_ in v); L=[]
    for idx in itertools.combinations(range(len(ds)),nm):
        m=[ds[i] for i in idx]; a=[ds[i] for i in range(len(ds)) if i not in idx]
        L.append(st.median(m)-st.median(a))
    opts.append(L)
tot=0; ge=0
for combo in itertools.product(*opts):
    tot+=1; ge+= sum(combo)>=obs-1e-12
O['exact_perm']=dict(per_construct=per,obs=obs,n_perm=tot,n_ge=ge,p=ge/tot)
# cluster bootstrap over constructs
cons=sorted({r['con'] for r in rows}); by=collections.defaultdict(list)
for r in rows: by[r['con']].append(r)
rng=np.random.default_rng(20261206); B=20000; de=[]; dc=[]
for b in range(B):
    pick=rng.choice(len(cons),len(cons),replace=True); S=[r for i in pick for r in by[cons[i]]]
    al=[r['d'] for r in S if r['cls']=='Alcohol']; am=[r['d'] for r in S if r['cls']=='Amide']
    if not al or not am: continue
    de.append(np.median(am)-np.median(al))
    ca=[np.median([r['d'] for r in by[cons[i]] if r['cls']=='Alcohol']) for i in pick if any(r['cls']=='Alcohol' for r in by[cons[i]])]
    cm=[np.median([r['d'] for r in by[cons[i]] if r['cls']=='Amide']) for i in pick if any(r['cls']=='Amide' for r in by[cons[i]])]
    dc.append(np.median(cm)-np.median(ca))
al=[r['d'] for r in rows if r['cls']=='Alcohol']; am=[r['d'] for r in rows if r['cls']=='Amide']
O['cluster_boot']=dict(B=len(de),entry_diff=float(np.median(am)-np.median(al)),entry_ci=[float(np.percentile(de,2.5)),float(np.percentile(de,97.5))],
  construct_diff=6.19-0.98,construct_ci=[float(np.percentile(dc,2.5)),float(np.percentile(dc,97.5))])
# crossed random effects, source coding sensitivity
for code in ('one','sep','excl'):
    df=pd.DataFrame(mk(code)); df['cls']=pd.Categorical(df['cls'],categories=['Alcohol','Amide','Water','Other']); df['g']=1
    m=smf.mixedlm('d ~ C(cls) + res',df,groups='g',vc_formula={'con':'0+C(con)','src':'0+C(src)'}).fit(reml=True)
    k='C(cls)[T.Amide]'; ci=m.conf_int().loc[k]
    O['crossed_'+code]=dict(n=len(df),n_con=df.con.nunique(),n_src=df.src.nunique(),amide=[float(m.params[k]),float(m.bse[k]),float(ci[0]),float(ci[1])],res=[float(m.params['res']),float(m.bse['res'])],vc={n:float(v) for n,v in zip(m.model.exog_vc.names,m.vcomp)},resid=float(m.scale))
    g=df.groupby(['src','cls'],observed=True)['d'].median().reset_index()
    O['srcmed_'+code]={c:[int((g.cls==c).sum()),float(g[g.cls==c].d.median())] for c in ['Alcohol','Amide']}
# shared sources across classes
sc=collections.defaultdict(set)
for r in rows: sc[r['src']].add(r['cls'])
O['sources_multi_class']={s:sorted(c) for s,c in sc.items() if len(c)>1}
# alcohol 1.5-2.0 band
z=list(csv.DictReader(open('/home/claude/esm2/adh_structures/archive_zinc_sites.csv')))
cof={}
for x in z: cof.setdefault(x['pdb_id'],set()).add(x['cofactor_ccd'])
O['alc_band']=[[r['e'],r['res'],r['d'],sorted(cof.get(r['e'],[]))] for r in rows if r['cls']=='Alcohol' and 1.5<r['res']<=2.0]
# distance distributions
D=collections.defaultdict(list)
for x in z:
    for t in x['donors'].split('|'):
        if not t: continue
        rn,num,at,dist=t.split(':'); el=at[0]; D[el].append(float(dist))
O['dist']={el:dict(n=len(v),median=float(np.median(v)),p5=float(np.percentile(v,5)),p95=float(np.percentile(v,95)),max=float(max(v)),n_above=int(sum(d>(2.4 if el in 'NO' else 2.5) for d in v))) for el,v in D.items()}
json.dump(O,open('round3.json','w'),indent=1)
print(json.dumps({k:v for k,v in O.items() if k not in('alc_band',)},indent=1)[:3500]); print(O['alc_band'])
