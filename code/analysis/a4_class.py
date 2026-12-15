import json,csv,collections
from statistics import median
tau=json.load(open('./tau.json'))
CL={'HOH':'Water'}
for c in 'PFB ETF B7F DFB BRB VTG EOH 24B'.split(): CL[c]='Alcohol'
for c in 'CXF BNF NMH FPI IBO NWH CCB HPL FXY'.split(): CL[c]='Amide'
for c in 'SSB DMS'.split(): CL[c]='Sulfoxide'
for c in 'PYZ PZO'.split(): CL[c]='Pyrazole N'
for c in 'DKA COD CND'.split(): CL[c]='Other'
rows=list(csv.DictReader(open('archive_zinc_sites.csv')))
meta={r['pdb_id']:r for r in rows}
paired=json.load(open('./paired_nores.json'))
prim={p:e for p,e in paired.items() if float(meta[p]['resolution'])<=2.0}
assert len(prim)==80
# stable catalytic rows (4 contacts at all cutoffs)
cat=[t for t in tau if t['site']=='catalytic' and t['strict']==t['relaxed']=='4']
by=collections.defaultdict(list)
for t in cat: by[CL[t['fourth'].split(':')[0]]].append(t)
print('Class | rows | entries | median RMSD | median tau4 | median tau4p | in primary paired set: entries, median diff, constructs')
res={}
unres={'8E7U','8ECS','8ECT','8ECU','8EE3','9CM6','9CMQ','9NKK'}
# entry class = class of fourth donor (majority over rows) among primary paired entries
entcls={}
for t in cat:
    entcls.setdefault(t['pdb'],collections.Counter())[CL[t['fourth'].split(':')[0]]]+=1
for k in ['Water','Alcohol','Amide','Sulfoxide','Pyrazole N','Other']:
    v=by[k]; ents={t['pdb'] for t in v}
    pe=[p for p in prim if entcls.get(p) and entcls[p].most_common(1)[0][0]==k]
    cons={prim[p]['construct'] for p in pe}
    cm=[median([prim[p]['diff'] for p in pe if prim[p]['construct']==c]) for c in cons]
    res[k]=dict(rows=len(v),entries=len(ents),rms=round(median(t['rms'] for t in v),2),tau4=round(median(t['tau4'] for t in v),3),tau4p=round(median(t['tau4p'] for t in v),3),
      paired_entries=len(pe),paired_diff=round(median(prim[p]['diff'] for p in pe),2) if pe else None,paired_cat=round(median(prim[p]['cat'] for p in pe),2) if pe else None,constructs=len(cons),construct_median=round(median(cm),2) if cm else None,
      res_med=round(median(float(meta[p]['resolution']) for p in pe),2) if pe else None)
    print(k,res[k])
# mixed-class entries
print('mixed',[ (p,dict(c)) for p,c in entcls.items() if len(c)>1 and p in prim])
# amide: resolved vs unresolved source
am=[p for p in prim if entcls[p].most_common(1)[0][0]=='Amide']
print('amide entries',sorted((p,round(prim[p]['diff'],2),meta[p]['resolution'],meta[p]['doi']) for p in am))
# non-amide summary
na=[p for p in prim if entcls[p].most_common(1)[0][0]!='Amide']
print('non-amide entries',len(na),round(median(prim[p]['diff'] for p in na),2))
# CXF entries resolved vs unresolved
cx=[p for p in am if 'CXF' in meta[p]['coordinating_components'] or any(t['fourth'].startswith('CXF') for t in cat if t['pdb']==p)]
print('CXF',len(cx),'unres',[round(prim[p]['diff'],2) for p in cx if p in unres],'res',[(p,round(prim[p]['diff'],2)) for p in cx if p not in unres])
# resolution of unresolved vs resolved
print('res unresolved',[meta[p]['resolution'] for p in unres],'median res resolved',median(float(meta[p]['resolution']) for p in prim if p not in unres))
# structural vs catalytic tau medians in primary set rows
json.dump(res,open('./class.json','w'),indent=1)
