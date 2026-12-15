import json,collections
from statistics import median
S=json.load(open('/home/claude/rev/S25.json'))  # pdb,uni,construct,src,rule,class,res,diff
by=collections.defaultdict(lambda: collections.defaultdict(list))
for p,u,c,src,rule,cl,res,d in S: by[c][cl].append((p,float(d),src,float(res)))
out={'within':[]}
for c,cls in by.items():
    if len(cls)>1:
        for cl,v in sorted(cls.items()):
            out['within'].append([c,cl,len(v),round(median(x[1] for x in v),2),', '.join(sorted(x[0] for x in v)),len({x[2] for x in v}),f"{min(x[3] for x in v):.2f}–{max(x[3] for x in v):.2f}"])
for r in out['within']: print(r)
# class medians: entry-weighted, source-weighted, excluding big series
big='10.1107/s2059798322008361'
for cl in ['Alcohol','Amide','Water','Other']:
    v=[(float(d),src) for p,u,c,src,rule,k,res,d in S if k==cl]
    srcs=collections.defaultdict(list)
    for d,src in v: srcs[src if src!='Unresolved' else 'Unresolved:'+str(len(srcs))].append(d)
    # unresolved: pooled as one group too
    s2=collections.defaultdict(list)
    for d,src in v: s2[src].append(d)
    ex=[d for d,src in v if src!=big]
    out[cl]=dict(n=len(v),entry=round(median(d for d,_ in v),2),src_groups=len(s2),src_weighted=round(median(median(x) for x in s2.values()),2),excl_big_n=len(ex),excl_big=round(median(ex),2) if ex else None,n_big=sum(1 for _,s in v if s==big))
    print(cl,out[cl])
# resolution band x class counts with number of sources
bands=[(0,1.5),(1.5,2.0)]
out['bands']=[]
for lo,hi in bands:
    for cl in ['Alcohol','Amide','Water','Other']:
        v=[(float(d),src) for p,u,c,src,rule,k,res,d in S if k==cl and lo<float(res)<=hi]
        if v: out['bands'].append([f"{lo:.2f}–{hi:.2f}" if lo else f"≤{hi:.2f}",cl,len(v),len({s for _,s in v}),round(median(d for d,_ in v),2)])
for r in out['bands']: print(r)
json.dump(out,open('/home/claude/rev/within.json','w'),indent=0)
