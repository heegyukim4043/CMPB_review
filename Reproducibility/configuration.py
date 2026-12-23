"""Reproduce Rev26I Tables S39 and S40 and the counts used in Figure 6. Python 3.9, NumPy 2.0.2."""
from pathlib import Path
import numpy as np
import sys, math, csv, io
from fractions import Fraction
from collections import defaultdict,Counter
from statistics import median
from decimal import Decimal
if not __debug__:raise RuntimeError("Run without -O")
D=Path(sys.argv[1]);rng=np.random.default_rng(20261221)
def read(n):
 name,=D.glob('D%02d_*.csv'%n)
 with name.open(encoding="utf-8-sig",newline="")as f:return list(csv.DictReader(f))
def deliver(name,rows):
 s=io.StringIO();wr=csv.DictWriter(s,fieldnames=list(rows[0]),lineterminator='\n')
 wr.writeheader();wr.writerows(rows)
 if len(sys.argv)==3:
  with (Path(sys.argv[2])/name).open("x",encoding='utf-8-sig',newline='')as fp:fp.write(s.getvalue())
 else:assert (D/name).read_text("utf-8-sig")==s.getvalue(),name
def groups(records,fn):
 g=defaultdict(list)
 for x in records:g[x["screen_id"]].append(fn(x))
 return [np.array(a)for a in g.values()]
def draws(n):return rng.integers(0,n,size=(10000,n))
def boot(g,mode):
 idx=draws(len(g))
 if mode=='median':
  return np.fromiter((np.median(np.concatenate([g[j] for j in ii]))for ii in idx),float)
 k=np.array([sum(a>0) for a in g]); n=np.array([len(a)for a in g])
 if mode=='equal':return (100*k/n)[idx].mean(axis=1)
 return 100*k[idx].sum(axis=1)/n[idx].sum(axis=1)
def exact(pairs):
 # Exact nonparametric bootstrap distribution by integer convolution of cluster counts.
 m=len(pairs); types=Counter(pairs);q=Counter({(0,0):1})
 for _ in range(m):
  new=Counter()
  for (x,n),p in q.items():
   for (u,v),weight in types.items():new[x+u,n+v]+=p*weight
  q=new
 assert sum(q.values())==m**m
 freq=Counter()
 for (x,n),p in q.items():
  assert n>0
  freq[Fraction(x,n)]+=p
 def pct(target):
  s=0
  for val,weight in sorted(freq.items()):
   s+=weight
   if s*1000>=target*m**m:return 100*float(val)
 return [pct(25),pct(975)]
S=[];T=[]
def store(key,unit,clusters,point,how,bounds):
 S.append(dict(summary=key,unit=unit,clusters=clusters,estimate=round(float(point),6),method=how,low_2_5=round(float(bounds[0]),6),high_97_5=round(float(bounds[1]),6)))
r1=groups(read(12),lambda x:float(x['abs_pp']))
r2=groups([x for x in read(13)if x['temporal_primary']=='1'],lambda x:float(x['difference']))
r3=groups([x for x in read(14)if x['primary']=='1'],lambda x:float(x['delta_pp']))
r4=[int(int(x['perturbation'])>0 and int(x['refits'])>0) for x in read(16)]
assert [len(g)for g in (r1,r2,r3,r4)]==[143,51,19,98]
store('RQ1 median absolute difference','pp',len(r1),np.median(np.concatenate(r1)),'MC10000_reports',np.percentile(boot(r1,'median'),[2.5,97.5]))
for key,g in [('RQ2',r2),('RQ3',r3)]:
 k=[int(sum(a>0)) for a in g];n=list(map(len,g));per=[a/b for a,b in zip(k,n)]
 for mode in ('pooled','equal'):
  e=sum(k)/sum(n)if mode=='pooled'else np.mean(per)
  store(key+' '+mode,'percent',len(g),100*e,'MC10000_reports',np.percentile(boot(g,mode),[2.5,97.5]))
 if key=='RQ3':
  store(key+' pooled','percent',len(g),100*sum(k)/sum(n),'exact_reports',exact(list(zip(k,n))))
 a=sum(np.median(x)>0 for x in g);b=sum(np.median(x)<0 for x in g)
 p=2*sum(math.comb(int(a+b),i) for i in range(int(min(a,b))+1))/2**int(a+b)
 print(key,'report medians positive / zero / negative',a,len(g)-a-b,b,'two-sided sign p',format(p,'.8g'))
store('RQ4 joint assessment','percent',len(r4),100*sum(r4)/len(r4),'exact_reports',exact([(a,1) for a in r4]))
d=read(36);y=np.array([[float(r[k])for k in ['y00','y10','y01','y11']]for r in d])
b0=y[:,1]-y[:,0];b1=y[:,3]-y[:,2];diff=b1-b0
p=b1>0;rev=p & (b0<0)
assert (len(d),int(sum(p)),int(sum(rev)))==(113,110,17)
for group in ('screen_id','research_block'):
 ids=list(dict.fromkeys(x[group] for x in d))
 idx=[np.where(np.array([x[group]==i for x in d]))[0]for i in ids]
 ct=[(int(rev[v].sum()),int(p[v].sum()))for v in idx]
 if group=='screen_id':
  k,n=np.array(ct).T;t=draws(len(idx))
  store('Reversal','percent',len(idx),100*sum(k)/sum(n),'MC10000_reports',np.percentile(100*k[t].sum(1)/n[t].sum(1),[2.5,97.5]))
  # Preserve the stream used for the independent mean-difference check.
  tt=draws(len(idx));a=np.array([diff[v].sum()for v in idx]);b=np.array(list(map(len,idx)))
  store('Mean difference in differences','pp',len(idx),diff.mean(),'MC10000_reports',np.percentile(a[tt].sum(1)/b[tt].sum(1),[2.5,97.5]))
  for i,(k1,n1)in zip(ids,ct):
   src=next(x for x in read(37)if x['screen_id']==i)
   assert (k1,n1)==(int(src['reversals']),int(src['positive_full']))
  print('Figure 6A, reports with a conditional reversal',sum(k1>0 for k1,n1 in ct),'of',len(idx))
 store('Reversal','percent',len(idx),100*rev.sum()/p.sum(),'exact_'+('reports' if group=='screen_id' else 'assumed_groups'),exact(ct))
for cut in ['0','0.5','1']:
 for omit in [None,'B1616']:
  good=[q for q in d if q['screen_id']!=omit and Decimal(q['d1_pp'])>0]
  found=[q for q in good if Decimal(q['d1_pp'])>Decimal(cut)and Decimal(q['d0_pp'])<-Decimal(cut)]
  print('Fig 6B',cut,omit,len(found),len(good))
# Project each observed two-by-two table onto the additive model by removing its interaction.
add=y.copy();add[:,0]-=diff/4;add[:,3]-=diff/4;add[:,1]+=diff/4;add[:,2]+=diff/4
assert np.allclose(add[:,1]-add[:,0],add[:,3]-add[:,2])
for sd in [0.25,0.5,0.75,1.,1.5,2.,3.]:
 yy=add[None,:,:]+rng.normal(0,sd,(2000,len(d),4))
 c=yy[:,:,3]>yy[:,:,2]
 rate=100*(c & (yy[:,:,1]<yy[:,:,0])).sum(axis=1)/c.sum(axis=1)
 T.append(dict(cell_sd_pp=sd,draws=len(rate),mean_reversal_pct=round(float(rate.mean()),6),low_2_5_pct=round(float(np.percentile(rate,2.5)),6),high_97_5_pct=round(float(np.percentile(rate,97.5)),6)))
deliver('D43_Cluster_summaries.csv',S);deliver('D44_Additive_scenarios.csv',T)
print('Checked D43 and D44. Cell errors independent, no participant-level inference.')

scan=read(42)
assert len(scan)==488 and {q['screen_id']for q in scan}=={q['screen_id']for q in read(1)}
assert all(len(q['source_sha256'])==64 for q in scan)
assert {q['screen_id']for q in scan if int(q['original_D36'])}=={x['screen_id'] for x in d}
assert (sum(int(q['candidate']) for q in scan),sum(int(q['candidate'])*int(q['original_D36'])for q in scan))==(396,8)
assert (sum(int(q['table_screen']) for q in scan),sum(int(q['table_screen'])*int(q['contributed'])for q in scan),sum(int(q['table_screen'])*int(q['original_D36'])for q in scan))==(287,176,12)
gr=defaultdict(dict)
for x in read(45):
 assert x['screen_id']=='B0634'
 gr[x['task']][x['MSAC']+x['intra']+x['inter']]=Decimal(x['accuracy_pct'])
assert len(gr)==8 and all(len(g)==8 for g in gr.values())
candidates=[(g['111']-g['110'],g[key+'1']-g[key+'0'])for g in gr.values()for key in ('01','10')]
assert len(candidates)==16 and all(a>0 and b>0 for a,b in candidates)
assert not any(x['screen_id']=='B0634' for x in d)
print('D42: 287 leads across 488 reports, including 176 of 260 contributors.')
print('D45: 16 additional contrasts. No loss among 16 gains. Illustrative combined fraction 17/126.')
