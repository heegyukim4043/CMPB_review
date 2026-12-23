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
for site in o.SITE_NAMES:
 test,train=np.flatnonzero(sites==site),np.flatnonzero(sites!=site)
 avg=graphs[train].mean(axis=0)
 mods=[o.fit(inputs,y,train,'pooled_pearson',seed) for seed in o.SEEDS]
 base[test],(_,_,oldrank)=o.rank_rois(mods,graphs[test],basis,pooled[test])
 err=max(abs(base[i]-float(saved[i]['pooled_pearson'])) for i in test)
 print('reproduction max difference',site,err,flush=True)
 assert err<1e-6
 g=pooled[test].detach().requires_grad_(True)
 prob=sum(m(o.as_static_sequence(g)).sigmoid() for m in mods)/len(mods)
 j=torch.autograd.grad(prob.sum(),g)[0].detach().numpy()@basis.T
 # Each undirected edge changes both entries in the input matrix. Exclude the fixed diagonal.
 j=j+j.transpose(0,2,1);v=np.arange(o.ROI_COUNT);j[:,v,v]=0
 rank=np.argsort(-np.abs(j).sum(axis=2),axis=1,kind='stable')
 for k,i in enumerate(test):
  for z,n in enumerate(o.SIZES):
   j1,j2=set(rank[k,:n]),set(oldrank[k,:n]);jac[i,z]=len(j1&j2)/len(j1|j2)
  keep=o.masks_for_participant(graphs[i],rank[k],int(i))[:,[0,2],:,:]
  keep=np.concatenate((keep,s.inclusive_keep(graphs[i],rank[k],int(i))[:,None,:,:]),axis=1)
  ps[i,0]=o.apply_masks(mods,graphs[i],basis,keep)
  ps[i,1]=s.replace_with_mean(mods,graphs[i],avg,basis,keep)
 print(site,flush=True)
response=100*np.abs(ps-base[:,None,None,None,None]).mean(axis=-1)
gap=response[:,:,:,:1]-response[:,:,:,1:]
gap=np.concatenate([gap,gap.mean(axis=2,keepdims=True)],axis=2)
v,bs=o.equal_site_bootstrap(gap.reshape(len(y),-1),labels,sites)
bounds=np.quantile(bs,[.025,.975],axis=0)
r=[]
for idx,val in enumerate(v):
 i,k,z=np.unravel_index(idx,gap.shape[1:])
 r.append(dict(importance='sum of absolute symmetric probability gradients per ROI',intervention=s.MASK_TYPES[i],masked_rois=(*o.SIZES,'all_doses')[k],random_pool=s.POOLS[z],delta_probability_pp=val,lower=bounds[0,idx],upper=bounds[1,idx],participant_site_bootstrap_draws=o.BOOTSTRAP_DRAWS))
out('21_ABIDE_gradient_only',r)
v,bs=o.equal_site_bootstrap(jac,labels,sites)
out('22_ABIDE_ranking_agreement',[dict(rois=n,jaccard=v[j],lo=np.quantile(bs[:,j],.025),hi=np.quantile(bs[:,j],.975)) for j,n in enumerate(o.SIZES)])
print('completed')

