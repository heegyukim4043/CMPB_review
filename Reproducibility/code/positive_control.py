"""Synthetic paired order task with the original GraphGRU and optimization routines.
No ABIDE data are read. Run only to repeat model fitting. Python, NumPy, torch, sklearn and matplotlib.
"""
from pathlib import Path
import sys,csv,hashlib,json
import numpy as np
import torch
from sklearn.metrics import roc_auc_score
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here/'ABIDE'/'models'/'temporal'))
import run_adjacency_comparison as base
out=here.parent/'synthetic_output'
out.mkdir(exist_ok=True)
def auc(x):return round(float(roc_auc_score(y[test],x)),6)
def write(name,rs):
 with (out/name).open('w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,rs[0]);w.writeheader();w.writerows(rs)
torch.set_num_threads(2)
torch.use_deterministic_algorithms(True)
# Data generator fixed across initializations. Independent pairs and exactly six phases per block.
rng=np.random.default_rng(140016)
P=360;J=240
basis=np.linalg.qr(np.random.default_rng(41001).normal(size=(116,12)))[0].astype(np.float32)
rows=[];inds=[];canonical=[]
for i in range(P):
 raw=rng.standard_normal((6,18,116)).astype(np.float32)
 latent=rng.standard_normal((6,18,1)).astype(np.float32)
 raw[:,:,:32]+=latent
 raw[:3,:,32:64]+=latent[:3];raw[3:,:,32:64]-=latent[3:]
 feat=base.correlation(raw)@basis
 # Randomize identities within each state. Each pair has exactly the same six observations.
 perm=np.r_[rng.permutation(3),3+rng.permutation(3)]
 f=feat[perm]
 p1,p2=[np.roll(np.asarray(z),i%6) for z in [[0,1,2,3,4,5],[0,3,1,4,2,5]]]
 assert np.array_equal(f[p1][np.argsort(p1)],f[p2][np.argsort(p2)])
 rows.extend([f[p1],f[p2]]);canonical.extend([f,f]);inds.extend([p1,p2])
x=torch.tensor(np.stack(rows));c=torch.tensor(np.stack(canonical))
y=np.tile([0,1],P);labels=torch.tensor(y,dtype=torch.float32)
train=np.arange(2*J);test=np.arange(2*J,2*P)
avg=c.mean(dim=1,keepdim=True).expand_as(x)
assert len(set(train//2)&set(test//2))==0
for s in (train,test):
 idx=np.asarray(inds)[s]
 for col in range(6):assert np.array_equal(np.sort(idx[::2,col]),np.sort(idx[1::2,col]))
print('Protocol locked',x.shape,len(train),len(test),flush=True)
res=[];probe=[]
for seed in [104729,130363,15485863,32452843,49979687]:
 model=base.fit(x,labels,train,'ordered',seed)
 preds=base.predict(model,x[test])
 mix=np.random.default_rng(seed+500)
 pert=np.stack([base.predict(model,base.shuffled_windows(x[test],mix)) for _ in range(16)])
 shared=np.random.default_rng(seed+600).random((P-J,6)).argsort(axis=1).repeat(2,axis=0)
 matched=c[test][np.arange(len(test))[:,None],shared]
 paired=base.predict(model,matched)
 assert np.array_equal(paired[::2],paired[1::2])
 shuffle_model=base.fit(x,labels,train,'shuffled',seed)
 mean_model=base.fit(avg,labels,train,'ordered',seed)
 score=base.predict(shuffle_model,x[test])
 static=base.predict(mean_model,avg[test])
 vals=[auc(z) for z in pert]
 r=dict(seed=seed,ordered=auc(preds),permutation_mean=round(float(np.mean(vals)),6),permutation_ensemble=auc(pert.mean(axis=0)),paired_common_order=auc(paired),trained_shuffled_test_original=auc(score),trained_mean=auc(static),positive_pair_rate=round(float((preds[1::2]>preds[::2]).mean()),6))
 print(r,flush=True);res.append(r)
 for j,h in enumerate(test):
  probe.append(dict(seed=seed,pair=h//2,label=int(y[h]),original=preds[j],common=paired[j],shuffled_training=score[j],static=static[j],**{'perm_%02d'%(k+1):z[j] for k,z in enumerate(pert)}))
write('Synthetic_runs.csv',res);write('Synthetic_test.csv',probe)
(out/'Synthetic_design.json').write_bytes(json.dumps(dict(train_pairs=J,test_pairs=P-J,phase_balance=6,data_seed=140016,basis_seed=41001,windows=base.WINDOWS,frames_per_window=base.WINDOW_LENGTH,epochs=base.EPOCHS,parameters=sum(v.numel()for v in model.parameters()),model_sha256=hashlib.sha256(Path(base.__file__).read_bytes()).hexdigest(),inputs_sha256=hashlib.sha256(x.numpy().tobytes()).hexdigest(),torch=str(torch.__version__),numpy=np.__version__,python=sys.version.split()[0]),indent=2).encode('utf8'))
