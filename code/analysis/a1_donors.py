import csv,collections,statistics as st,sys
sys.path.insert(0,'.')
rows=list(csv.DictReader(open('archive_zinc_sites.csv')))
cat=[r for r in rows if r['site']=='catalytic']; stc=[r for r in rows if r['site']=='structural']
print(len(cat),len(stc))
def parse(r): return [d.split(':') for d in r['donors'].split('|') if d]
C=collections.Counter(); D=collections.defaultdict(list)
for site,rs in (('cat',cat),('str',stc)):
  for r in rs:
    for res,seq,atom,dist in parse(r):
      if res=='CYS' and atom=='SG': k=f'{site}_CysSG'
      elif res=='HIS': k=f'{site}_His{atom}'
      elif res in('HOH','DOD'): k=f'{site}_water_{atom[0]}'
      else: k=f'{site}_other_{res}_{atom[0]}'
      C[k]+=1; D[k.split('_')[0]+'_'+k.split('_')[1]].append(float(dist))
for k,v in sorted(C.items()): print(k,v)
for k,v in D.items(): print(k,len(v),round(st.median(v),3))
# structural totals
print('struct total contacts',sum(len(parse(r)) for r in stc))
# catalytic rows missing protein donor
print('--- catalytic rows lacking a Cys46/His67/Cys174 donor or with !=4')
for r in cat:
  ds=parse(r); prot={(x[0],x[2]) for x in ds if x[0] in('CYS','HIS')}
  seqs=[x[1] for x in ds if x[0] in ('CYS','HIS')]
  ncys=sum(1 for x in ds if x[0]=='CYS'); nhis=sum(1 for x in ds if x[0]=='HIS')
  nonprot=[f"{x[0]}:{x[2]}:{x[3]}" for x in ds if x[0] not in('CYS','HIS')]
  if ncys!=2 or nhis!=1 or len(ds)!=4:
    print(r['pdb_id'],r['chain'],r['conformer'] or '-',r['zinc_occupancy'],'n=',len(ds),'Cys',ncys,'His',nhis,'nonprot',nonprot,'res',r['resolution'])
