from pathlib import Path
from collections import Counter,defaultdict
import csv,statistics as st, json,hashlib,re
p=Path(__file__).resolve().parent/'models'
t=Path(__file__).parent
D=t/'materials'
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
def macro(a,mask):
 return np.mean([AUC(y[(sites==s)&mask],a[(sites==s)&mask]) for s in slist])
def bstrap(a,b,mask,seed):
 rng=np.random.default_rng(seed); deltas=[]
 for s in slist:
  I=[np.flatnonzero((sites==s)&mask&(y==j)) for j in [0,1]]
  aa,bb=[rng.choice(ind,(2000,len(ind)),replace=True) for ind in I]
  def scores(v):
   pair=v[bb][:,:,None]-v[aa][:,None,:]
   return (np.sum(pair>0,axis=(1,2))+.5*np.sum(pair==0,axis=(1,2)))/(len(I[0])*len(I[1]))
  deltas.append(scores(a)-scores(b))
 return np.quantile(np.mean(deltas,axis=0),[.025,.975])
outrows=[]
def compare(a,b,condition,mask=None,desc='ordered minus shuffled'):
 if mask is None:mask=np.ones(len(y),bool)
 av=macro(a,mask); bv=macro(b,mask)
 lo,hi=bstrap(a,b,mask,30017+len(outrows))
 outrows.append(dict(post_hoc_contrast=desc,condition=condition,held_out=len(y[mask]),cases=int(y[mask].sum()),site_mean_auroc_A=av,site_mean_auroc_B=bv,difference=av-bv,lo_95=lo,hi_95=hi))
 out('19_ABIDE_sensitivity_final',outrows)
 clock((condition,mask.sum(),[round(z,4) for z in (av,bv,av-bv,lo,hi)]))
a=pred('ordered'); b=pred('shuffled')
assert abs(macro(a,np.ones(506,bool))-.54593716)<1e-6
for v in [.2,.3]:compare(a,b,'Mean FD <= '+str(v)+' mm, evaluation only',fd<=v)
lr=np.zeros(len(y))
for s in slist:
 test=sites==s
 X=u.numpy().reshape(len(y),-1)
 clf=make_pipeline(StandardScaler(),LogisticRegression(C=1.,class_weight='balanced',solver='liblinear',max_iter=1500,random_state=30017))
 lr[test]=clf.fit(X[~test],y[~test]).predict_proba(X[test])[:,1]
compare(pred('pooled_pearson'),lr,'Static FC (108 time points) projected onto the same 12 columns',desc='static graph-GRU minus logistic regression')
extseeds=(155921,196613,262147)
seedrows=[]
for tr,seedset in [(18,orig.SEEDS+extseeds),(9,orig.SEEDS),(27,orig.SEEDS)]:
 if tr!=18:
  orig.WINDOWS=108//tr;orig.WINDOW_LENGTH=tr
  wn=orig.load_inputs()
  assert len(wn[2])==len(people) and all(r['SUB_ID']==q['SUB_ID'] for r,q in zip(people,wn[2]))
  w=torch.from_numpy(wn[0])
  assert w.shape[1]==108//tr
 arr=np.zeros((len(seedset),len(y),2))
 for j,s in enumerate(slist):
  test=np.flatnonzero(sites==s);train=np.flatnonzero(sites!=s)
  for i,seed in enumerate(seedset):
   for z,arm in enumerate(('ordered','shuffled')):
    mod=orig.fit(w,labels,train,arm,seed)
    arr[i,test,z]=orig.predict(mod,w[test],71191+j if z else None)
    seedrows.append(dict(frames_per_window=tr,number_of_windows=108//tr,site=s,seed=seed,arm=arm,auroc=AUC(y[test],arr[i,test,z])))
  clock((tr,s))
 aa,bb=arr.mean(axis=0).T
 if tr==18:
  print('original two seeds: maximum error',np.max(np.abs(arr[:2].mean(axis=0)-np.stack([a,b],axis=1))),flush=True)
  np.testing.assert_allclose(arr[:2].mean(axis=0),np.stack([a,b],axis=1),atol=1e-6,rtol=1e-6)
  compare(aa,bb,'18 TR five seeds')
 else:
  compare(aa,bb,str(tr)+' TR two seeds')
 out('20_ABIDE_new_seed_results_final',seedrows)
clock('done')

