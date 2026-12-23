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
import numpy as np,torch
sys.path.insert(0,str((p/'masking').resolve()))
import run_abide_mask_sensitivity as s
o=s.original
torch.set_num_threads(2)
torch.use_deterministic_algorithms(True)
graphs,basis,people,saved,previous=o.load_verified_graphs()
pooled=torch.from_numpy(np.stack([a@basis for a in graphs]));inputs=o.as_static_sequence(pooled)
sites=np.array([a['site'] for a in people]);labels=np.array([int(a['label']=='1') for a in people])
y=torch.from_numpy(labels).float()
base=np.empty(len(y))
ps=np.empty((len(y),2,3,3,o.MASK_DRAWS));jac=np.empty((len(y),3))

from itertools import combinations
from sklearn.metrics import roc_auc_score
seeds=o.SEEDS+(155921,196613,262147)
pairs=list(combinations(range(len(seeds)),2))
jac=np.empty((len(y),len(o.SIZES),len(pairs)))
acc=[]
for site in o.SITE_NAMES:
 test,train=np.flatnonzero(sites==site),np.flatnonzero(sites!=site)
 avg=graphs[train].mean(axis=0)
 mods=[o.fit(inputs,y,train,'pooled_pearson',seed) for seed in seeds]
 base[test],(_,_,rank)=o.rank_rois(mods[:2],graphs[test],basis,pooled[test])
 err=max(abs(base[i]-float(saved[i]['pooled_pearson'])) for i in test)
 print('reproduced',site,err,flush=True)
 assert err<1e-6
 pred,ranks=o.rank_rois(mods,graphs[test],basis,pooled[test])
 acc.append(dict(site=site,heldout=len(test),n_seeds=5,auroc=roc_auc_score(labels[test],pred)))
 for k,i in enumerate(test):
  for z,n in enumerate(o.SIZES):
   sets=[set(a[k,:n]) for a in ranks[:-1]]
   for ix,(a,b) in enumerate(pairs):
    jac[i,z,ix]=len(sets[a]&sets[b])/len(sets[a]|sets[b])
  keep=o.masks_for_participant(graphs[i],rank[k],int(i))[:,[0,2],:,:]
  keep=np.concatenate((keep,s.inclusive_keep(graphs[i],rank[k],int(i))[:,None,:,:]),axis=1)
  ps[i,0]=o.apply_masks(mods[:2],graphs[i],basis,keep)
  ps[i,1]=s.replace_with_mean(mods[:2],graphs[i],avg,basis,keep)
out('38_ABIDE_static_5_seed_AUROC',acc)
rows=[]
for j,(a,b) in enumerate(pairs+[(None,None)]):
 xx=jac.mean(axis=2) if a is None else jac[:,:,j]
 v,bs=o.equal_site_bootstrap(xx,labels,sites)
 if j==0:np.testing.assert_allclose(v,[float(r['observed_same_participant_two_seed_jaccard']) for r in read('Data_S16_map')],atol=1e-6)
 if a is None:print('All pairs',v)
 for z,n in enumerate(o.SIZES):
  rows.append(dict(seed1=seeds[a] if a is not None else 'mean of all ten pairs',seed2=seeds[b] if a is not None else '',rois=n,mean_jaccard=v[z],conditional_low=np.quantile(bs[:,z],.025),conditional_high=np.quantile(bs[:,z],.975)))
out('39_ABIDE_static_seed_pairs',rows)
rows=[]
for N in [4,8,12,16,20,24]:
 resp=100*np.abs(ps[...,:N]-base[:,None,None,None,None]).mean(axis=-1)
 gap=(resp[:,:,:,:1]-resp[:,:,:,1:])
 v,bs=o.equal_site_bootstrap(gap.mean(axis=2).reshape(len(y),-1),labels,sites)
 print('masks',N,v,flush=True)
 if N==24:np.testing.assert_allclose(v,[float(r['selected_minus_random_absolute_probability_change_pp']) for r in read('Data_S8_RQ4') if not r['masked_rois'].isdigit()],atol=1e-5)
 for j,est in enumerate(v):
  rows.append(dict(first_n_draws=N,intervention=s.MASK_TYPES[j//2],random_pool=s.POOLS[j%2],selected_minus_random_pp=est,conditional_low=np.quantile(bs[:,j],.025),conditional_high=np.quantile(bs[:,j],.975)))
out('40_ABIDE_mask_draws',rows)

