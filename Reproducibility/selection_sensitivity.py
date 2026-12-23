"""Hypothetical selection sensitivity, conditioned on fixed full-model labels.
Input D36; joint projection reproduces model C. No new source extraction.
"""
import csv,sys
from pathlib import Path
import numpy as np
d=list(csv.DictReader(open(sys.argv[1],encoding='utf-8-sig')))
cells={}; idx=[]
for r in d:
    ids=[]
    for q in ('00','10','01','11'):
        k=tuple(r[x] for x in ('screen_id','location','task','y'+q+'_row'))
        value=float(r['y'+q]); cell=cells.setdefault(k,(len(cells),value))
        assert cell[1]==value
        ids.append(cell[0])
    idx.append(ids)
idx=np.array(idx); y=np.array([s[1] for s in cells.values()])
A=np.zeros((len(idx),len(y)))
A[np.arange(len(idx))[:,None],idx]=[1,-1,-1,1]
mu=y-np.linalg.pinv(A)@(A@y)
assert (len(y),np.linalg.matrix_rank(A))==(312,105)
assert np.max(np.abs(A@mu))<1e-9
def rates(s):
    gain=s[:,:,3]>s[:,:,2]; rev=gain&(s[:,:,1]<s[:,:,0])
    selected=s[:,:,3]>s[:,:,:3].max(axis=2)
    assert np.all(~selected|gain)
    return np.stack([rev.sum(1)/gain.sum(1), (rev&selected).sum(1)/selected.sum(1), selected.sum(1)],axis=1)
obs=rates(y[idx][None,:,:])[0]
assert round(obs[0]*110)==17 and obs[2]==109 and round(obs[1]*109)==17
results=[]
for sd in (.25,.5,.75,1.,1.5,2.,3.):
    rng=np.random.default_rng(20261222)
    a=np.concatenate([rates((mu[None,:]+rng.normal(0,sd,(500,len(y))))[:,idx]) for _ in range(40)])
    assert np.all(np.isfinite(a))
    for i,rule in enumerate(('positive_full','full_strict_max')):
        q=np.percentile(a[:,i]*100,[2.5,97.5])
        results.append(dict(sd_pp=sd,rule=rule,draws=len(a),mean_pct=a[:,i].mean()*100,q025=q[0],q975=q[1],mean_strict_max=a[:,2].mean()))
with open(sys.argv[2],'w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=results[0]);w.writeheader();w.writerows(results)
print('observed',obs)
for r in results:print(r)
