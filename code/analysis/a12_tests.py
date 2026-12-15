import json,itertools,random,statistics as st
import numpy as np
from scipy.stats import mannwhitneyu,kruskal
R=json.load(open('S25.json'))
rows=[dict(e=r[0],con=r[2],src=r[3].lower() if r[3] not in ('','Unresolved') else 'unresolved',cls=r[5],res=float(r[6]),d=float(r[7])) for r in R]
out={}
al=[r['d'] for r in rows if r['cls']=='Alcohol']; am=[r['d'] for r in rows if r['cls']=='Amide']
out['entry_MW']=dict(n=[len(al),len(am)],p=mannwhitneyu(al,am).pvalue)
def agg(key,cls):
    g={}
    for r in rows:
        if r['cls']==cls: g.setdefault(r[key],[]).append(r['d'])
    return [st.median(v) for v in g.values()]
for key in ('con','src'):
    a,b=agg(key,'Alcohol'),agg(key,'Amide')
    out[key+'_MW']=dict(n=[len(a),len(b)],medians=[st.median(a),st.median(b)],p=mannwhitneyu(a,b).pvalue)
    groups=[agg(key,c) for c in ('Alcohol','Amide','Water','Other')]
    out[key+'_KW']=dict(n=[len(g) for g in groups],p=kruskal(*groups).pvalue)
# within-construct stratified exact permutation (alcohol vs amide)
blocks={}
for r in rows:
    if r['cls'] in('Alcohol','Amide'): blocks.setdefault(r['con'],[]).append((r['cls'],r['d']))
blocks={k:v for k,v in blocks.items() if len({c for c,_ in v})==2}
def stat(bl):
    s=0
    for v in bl.values():
        s+=st.median([d for c,d in v if c=='Amide'])-st.median([d for c,d in v if c=='Alcohol'])
    return s
obs=stat(blocks)
rng=random.Random(20261206); N=100000; ge=0
for i in range(N):
    nb={}
    for k,v in blocks.items():
        labs=[c for c,_ in v]; rng.shuffle(labs); nb[k]=list(zip(labs,[d for _,d in v]))
    if stat(nb)>=obs-1e-12: ge+=1
out['within_perm']=dict(constructs={k:[sum(c=='Alcohol' for c,_ in v),sum(c=='Amide' for c,_ in v)] for k,v in blocks.items()},obs=obs,p=(ge+1)/(N+1),draws=N)
# mixed model
try:
    import pandas as pd, statsmodels.formula.api as smf
    df=pd.DataFrame(rows); df['cls']=pd.Categorical(df['cls'],categories=['Alcohol','Amide','Water','Other'])
    m=smf.mixedlm('d ~ C(cls) + res',df,groups=df['con']).fit(reml=True)
    out['mixed_con']={k:[float(m.params[k]),float(m.bse[k]),float(m.pvalues[k])] for k in m.params.index if k.startswith('C(') or k=='res'}
    m2=smf.mixedlm('d ~ C(cls) + res',df,groups=df['src']).fit(reml=True)
    out['mixed_src']={k:[float(m2.params[k]),float(m2.bse[k]),float(m2.pvalues[k])] for k in m2.params.index if k.startswith('C(') or k=='res'}
except Exception as e: out['mixed_err']=str(e)
json.dump(out,open('tests.json','w'),indent=1); print(json.dumps(out,indent=1))
