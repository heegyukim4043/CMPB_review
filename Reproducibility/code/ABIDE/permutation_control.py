from pathlib import Path
from collections import Counter,defaultdict
import csv,statistics as st, json,hashlib,re
p=Path(__file__).resolve().parent/'models'
t=Path(__file__).parent
D=t/'materials'
D.mkdir(exist_ok=True)
def get(tag): return next(p.glob('*/'+tag+'*.csv'))
def read(tag):return list(csv.DictReader((next(D.glob(tag+'*.csv')) if tag.startswith('Data_S') else get(tag)).open(encoding='utf-8-sig')))
def out(n,rows):
 with (D/('Data_S'+n+'.csv')).open('w',newline='',encoding='utf-8-sig') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
import os,sys,time
import torch,numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score as AUC
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
sys.path.insert(0,str((p/'temporal').resolve()))
import run_adjacency_comparison as orig
from fetch_abide_aal import series_path
torch.set_num_threads(2)
torch.use_deterministic_algorithms(True)
start=time.time()
def clock(msg):
 print(round(time.time()-start,1),msg,flush=True)
def meta():
 w,u,people,manifest,ids=orig.load_inputs()
 assert len(people)==506
 base=list(csv.DictReader((orig.HERE/'ABIDE_Input_Manifest_2026-12-09.csv').open(encoding='utf-8-sig')))
 assert len(base)==len(manifest) and all(b['sha256']==m['sha256'] and b['status']==m['status'] for b,m in zip(base,manifest))
 return torch.from_numpy(w),torch.from_numpy(u),people
w,u,people=meta()
fn=orig.HERE/'ABIDE_HeldOut_Predictions_2026-12-09.csv'
fixed=sorted(csv.DictReader(fn.open(encoding='utf-8-sig')),key=lambda r:int(r['analysis_index']))
sites=np.array([r['SITE_ID'] for r in people]); y=np.array([int(r['DX_GROUP']=='1') for r in people])
labels=torch.from_numpy(y).float()
assert all(int(a['analysis_index'])==i and sites[i]==a['site'] and int(a['label'])==y[i] for i,a in enumerate(fixed))
fd=np.array([float(z['func_mean_fd'] or 'nan') for z in people])
assert np.isfinite(fd).sum()==505 and np.nanmin(fd)>=0
slist=list(orig.SITE_NAMES)
def pred(k):return np.array([float(r[k]) for r in fixed])

assert orig.SHUFFLES==16 and len(orig.SEEDS)==2
# Seed averaging is common to both prediction summaries.
scores=np.zeros((2,2,17,len(y)),float)
arms=('ordered','shuffled')
for j,s in enumerate(slist):
 test=np.flatnonzero(sites==s);train=np.flatnonzero(sites!=s)
 for i,seed in enumerate(orig.SEEDS):
  for h,arm in enumerate(arms):
   mod=orig.fit(w,labels,train,arm,seed)
   rng=np.random.default_rng(71191+j)
   scores[h,i,0,test]=orig.predict(mod,w[test])
   for k in range(1,17):scores[h,i,k,test]=orig.predict(mod,orig.shuffled_windows(w[test],rng))
   np.testing.assert_allclose(scores[h,i,1:][:,test].mean(0),orig.predict(mod,w[test],71191+j),atol=1e-12)
 clock(s)
probs=scores.mean(1)
err=max(np.abs(probs[0,0]-pred('ordered')).max(),np.abs(probs[1,1:].mean(0)-pred('shuffled')).max())
clock(('max error',err))
assert err<2e-6
rng=np.random.default_rng(412013)
B=2000
res=[];boots=[];out0=[]
for s in slist:
 mask=(sites==s)
 a,b=[np.flatnonzero(mask&(y==i)) for i in (1,0)]
 x=np.concatenate([probs,probs[:,1:].mean(1,keepdims=True)],1).reshape(36,-1)
 # Each site-class bootstrap draw is shared across all test and training conditions.
 v=x[:,a,None]-x[:,None,b]
 v=(v>0).astype(float)+.5*(v==0)
 wt=[rng.multinomial(len(g),[1/len(g)]*len(g),size=B)/len(g) for g in (a,b)]
 bs=np.einsum('bi,mij,bj->bm',wt[0],v,wt[1],optimize=True).reshape(B,2,18)
 base=v.mean((1,2)).reshape(2,18)
 for h,arm in enumerate(arms):
  for k in range(18):
   out0.append(dict(site=s,training=arm,test=('original' if k==0 else 'mean_probability' if k==17 else f'draw_{k:02}'),auroc=base[h,k],subjects=int(sum(mask)),seeds='104729 + 130363',permutation_seed=71191+slist.index(s)))
 res.append(base);boots.append(bs)
out('44_ABIDE_draw_AUROCs',out0)
def summary(r):
 v=np.stack([r[...,0],r[...,1:17].mean(-1),r[...,17]],axis=-1)
 return v.reshape(-1,6)
vals=summary(np.mean(res,0))[0];rep=summary(np.mean(boots,0))
labels=['ordered/original','ordered/mean_draw_AUC','ordered/AUC_mean_prob','shuffled/original','shuffled/mean_draw_AUC','shuffled/AUC_mean_prob']
out1=[]
for i,j in [(i,None) for i in range(6)]+[(0,1),(0,2),(0,3),(0,4),(0,5),(2,1),(5,4),(3,4),(3,5),(1,4),(2,5)]:
 def diff(arr):return arr[...,i]-(arr[...,j] if j!=None else 0)
 lo,hi=np.quantile(diff(rep),[.025,.975])
 out1.append(dict(condition_A=labels[i],condition_B=labels[j] if j!=None else '',estimate=diff(vals),lower=lo,upper=hi,n_boot=B,bootstrap_seed=412013,max_error_reference=err))
 print(i,j,*[round(float(v),6) for v in (diff(vals),lo,hi)])
out('45_ABIDE_permutation_control',out1)
clock('done')

