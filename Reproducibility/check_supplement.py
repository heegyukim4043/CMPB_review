"""Recalculate the S3 screens, contrasts, S4 shared-score checks and S6 aggregate crosswalk.
Adapted from the S7 audit. Use Python 3.9+ with NumPy. No source documents or predictions are read.
python -B -X utf8 Reproducibility/check_supplement.py "Review_data.zip" results_supp
"""
from collections import Counter
from pathlib import Path
import csv,sys,io,itertools
from collections import defaultdict
from zipfile import ZipFile

from decimal import Decimal as D
import numpy as np

if not __debug__: raise RuntimeError('Assertions are required.')
u=ZipFile(sys.argv[1])
out=Path(sys.argv[2])
out.mkdir(exist_ok=True,parents=True)
if any(out.iterdir()):raise ValueError('Please provide an empty output directory.')
inp=Path(__file__).resolve().parent/'data'
def read(b):return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig').replace('\r',''))))
def data(n):return read(u.read(next(k for k in u.namelist() if '/D%02d_'%n in k)))
def write(name,rows):
 with (out/(name+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
def group(rows,key='screen_id'):
 a=defaultdict(list)
 for q in rows:a[q[key]].append(q)
 return dict(a)
def nrep(rows):return len(group(rows))
def mean(v):
 v=list(v);return sum(v)/len(v)
log=[]
def check(test,result,expected):
 if result!=expected:raise ValueError((test,result,expected))
 log.append(dict(test=test,observed=str(result),expected=str(expected),check='PASS'))

d36=data(36)
d37=data(37)
cell={};idx=[]
for r in d36:
 keys=[]
 for j in ('00','10','01','11'):
  key=tuple(r[x] for x in ('screen_id','location','task','y'+j+'_row'))
  val=D(r['y'+j])
  if key not in cell:cell[key]=(len(cell),val)
  assert cell[key][1]==val,key
  keys.append(cell[key][0])
 idx.append(keys)
 r['d1']=D(r['y11'])-D(r['y01']);r['d0']=D(r['y10'])-D(r['y00'])
 r['I']=r['d1']-r['d0'];r['gain']=int(r['d1']>0);r['rev']=int(r['gain'] and r['d0']<0)
 assert (r['d0'],r['d1'],r['I'],r['gain'],r['rev'])==(D(r['d0_pp']),D(r['d1_pp']),D(r['I_pp']),int(r['positive_full']),int(r['reversal']))
g=group(d36,'grid_id');f=group(d36,'family');reports=group(d36)
def stat(rows,cut=0):return sum(x['d1']>cut and x['d0']< -cut for x in rows),sum(x['gain']for x in rows)
check('S3 scores, directed contrasts, grids, families, reports',(len(d36)*4,len(d36),len(g),len(f),len(reports)),(452,113,105,63,12))
check('S3 distinct score quadruples by source-cell identity',len({tuple(sorted(k)) for k in idx}),105)
cmap={r['contrast_id']:r for r in d36}
imap={r['contrast_id']:v for r,v in zip(d36,idx)}
for k,q in g.items():assert len({tuple(sorted(imap[x['contrast_id']])) for x in q})==1
assert all(len({(x['screen_id'],x['task'],x['target'],x['d1'],x['research_block'],x['source_group']) for x in q})==1 for q in f.values())
check('S3 gains and losses',stat(d36),(17,110))
check('S3 reports with reversals',[k for k,q in sorted(reports.items()) if stat(q)[0]],['B0435','B0558','B1538','B1595','B1616'])
check('S3 strictly highest',sum(D(x['y11'])>max(D(x[j])for j in ['y00','y10','y01'])for x in d36),109)
check('S3 Zhu example',[(float(x['d1']),float(x['d0']),float(x['I'])) for x in d36 if x['screen_id']=='B1538' and x['d0']==D('-9.35')],[(7.34,-9.35,16.69)])
tkeys={r['unit_key']for r in data(13)if r['temporal_primary']=='1'}
check('S3 D13 both or neither primary',Counter(sum(x[j]in tkeys for j in ['d0_RQ2_unit_key','d1_RQ2_unit_key']) for x in d36),Counter({2:108,0:5}))
d42=data(42)
s1={x['screen_id']for x in d42 if x['candidate']=='1'}
s2={x['screen_id']for x in d42 if x['table_screen']=='1'}
extra=set(group(data(45)))
check('S3 original and revised cues; known recovered',(len(s1),len(s1&reports.keys()),len(s2),len(s2&reports.keys()),len(s2&extra)),(396,8,287,12,1))
ld={k:{x['MSAC']+x['intra']+x['inter']:D(x['accuracy_pct']) for x in rows}for k,rows in group(data(45),'task').items()}
check('S3 D45 additional gains without reversal',sum(v['111']>v['110'] and v[m+'1']>v[m+'0'] for v in ld.values()for m in ('01','10')),16)
def to_rate(s):return s[0]/s[1]*100
# Same four source cells can identify contrasts for different focal components.
single=[q[0]for q in g.values()if len(q)==1];twice=[q for q in g.values()if len(q)==2]
check('Extra: single and double orientations',(len(single),len(twice),set(x['screen_id']for l in twice for x in l)),(97,8,{'B1616'}))
dist=Counter(stat(single+list(choice)) for choice in itertools.product(*twice))
write('S3_orientation_256',[dict(reversals=k[0],gains=k[1],pct=to_rate(k),orientations=count) for k,count in sorted(dist.items(),key=lambda r:to_rate(r[0]))])
ratio=[stat(q)[0]/stat(q)[1] for q in g.values()if stat(q)[1]]
check('Extra: 1 role/grid limits (%)',[round(h(map(to_rate,dist)),2) for h in [min,max]],[15.53,16.67])
check('Extra: equal weight per grid with >=1 gain',(len(ratio),round(100*mean(ratio),2)),(103,16.02))
check('Extra: remove all dual-orientation grids',stat(single),(16,95))

# Reconstruct the purposive sample from D42 and the temporal evidence ledgers.
temporal={r['screen_id'] for n in (33,34) for r in data(n) if r['rq']=='RQ2'}
temporal.update(r['screen_id'] for r in data(13) if r['temporal_primary']=='1')
outside={r['screen_id']:r for r in d42 if r['table_screen']=='0'}
priority={k for k,v in outside.items() if v['priority']=='1'}
selected=read((inp/'S3_targeted_check_9.csv').read_bytes())
focus=priority | (temporal & outside.keys())
assert focus=={x['screen_id'] for x in selected}
assert len(outside)==201 and len(focus)==len(selected)==9
assert len(priority)==len(temporal & outside.keys())==5
assert len(s1 & s2)==254
for row in selected:
 key=row['screen_id']
 assert outside[key]['source_sha256']==row['source_sha256']
 assert (int(row['temporal_ledger']),int(row['initial_priority']))==(int(key in temporal),int(key in priority))
assert set(group(data(45)))=={'B0634'}
assert 'B0660' in group(data(1)) and 'B0660' in outside and 'B0660' not in reports
lookup={row['Screen ID']:row for row in read((inp/'S7b_source_index.csv').read_bytes())}
assert len(lookup)==14 and set(lookup)==set(reports)|{'B0660','B0634'}
for row in d37:
 assert row['doi'].lower()==lookup[row['screen_id']]['DOI'].lower()
def effects(one,zero):
 return dict(d1=one,d0=zero,gain=int(one>0))
added45=[effects(v['111']-v['110'],v[m+'1']-v[m+'0']) for v in ld.values() for m in ('01','10')]
added66=[]
d33={r['key']:r for r in data(33)}
for row in read((inp/'S3_B0660_TAM.csv').read_bytes()):
 q=d33[row['D33_full_pair']]
 assert q['screen_id']==row['screen_id']=='B0660' and q['doi'].lower()==row['doi'].lower()
 assert q['task'].startswith(row['task']) and q['in_D03']=='0'
 r00,r10,r01,r11=[D(row[s]) for s in ('y00_SRM_TRM','y10_SRM_TAM','y01_SCM_TRM','y11_SCM_TAM')]
 assert (r01,r11)==(D(q['acc_a_pct']),D(q['acc_b_pct']))
 d1=r11-r01
 d0=r10-r00
 assert (d1,d0,d1-d0)==tuple(D(row[k]) for k in ('d1_pp','d0_pp','I_pp'))
 assert int(d1>0>d0)==int(row['reversal'])
 added66.append(effects(d1,d0))
scenarios=[]
for j,k in ((0,0),(1,0),(0,1),(1,1)):
 rows=d36+added45*j+added66*k
 n,m=stat(rows)
 scenarios.append(dict(include_D45_B0634=j,include_candidate_B0660=k,contrasts=len(rows),
                       gains=m,reversals=n,pct=100*n/m,gt_half=stat(rows,D('0.5'))[0],gt_one=stat(rows,1)[0]))
check('S3 optional scopes',[(s['reversals'],s['gains'],s['gt_one']) for s in scenarios],
      [(17,110,8),(17,126,8),(18,112,8),(18,128,8)])
write('S3_conditional_scenarios',scenarios)
def r3(x):return round(float(x),3)
siteci=[q for q in data(19) if q['series']=='paired_control'and q['condition_A']=='ordered/original']
baseci=next(q for q in siteci if not q['condition_B'])
pairci=next(q for q in siteci if q['condition_B']=='ordered/mean_draw_AUC')
check('S6 D19 paired control ordered AUROC, fixed difference',[[r3(s[k])for k in ['estimate','lower','upper']]for s in (baseci,pairci)],[[.546,.490,.604],[-.021,-.058,.015]])
arch_summary=read((inp/'S6_order_summary_5.csv').read_bytes())
check('S6 separate condition runs (archive)',[[r3(s[k]) for k in ('estimate','lo','hi')]for s in arch_summary],[[.546,.490,.603],[.577,.521,.631],[.578,.521,.633],[.597,.539,.653],[.576,.520,.630]])
out_ci=[dict(**q,seed='13007-13012',basis='ABIDE_Order_Results_2026-12-09.json')for q in arch_summary]
out_ci.append(dict(condition='ordered / paired_control',estimate=baseci['estimate'],lo=baseci['lower'],hi=baseci['upper'],seed=baseci['bootstrap_seed'],basis='D19 paired_control'))

assert abs(float(baseci['estimate'])-float(arch_summary[0]['estimate']))<1e-12
assert baseci['bootstrap_seed']=='412013'
write('S6_AUROC_interval_sources',out_ci)
# Additional sensitivity: share noise by source-cell ID, retaining the original directed denominator rule.
# The joint fit minimizes squared error across distinct source cells, subject to I=0 for every contrast.
idx=np.array(idx);y=np.array([float(x[1]) for x in cell.values()])
A=np.zeros((len(idx),len(y)))
for j,ii in enumerate(idx): A[j,ii]=[1,-1,-1,1]
local=y[idx]-(A@y)[:,None]*np.array([1,-1,-1,1])[None,:]/4
joint=y-np.linalg.pinv(A)@(A@y)
assert np.max(np.abs(A@joint))<1e-9
assert np.max(np.abs(local[:,0]-local[:,1]-local[:,2]+local[:,3]))<1e-9
check('Extra: unique score cells, independent additive constraints',(len(y),int(np.linalg.matrix_rank(A))),(312,105))
def prop(samples):
 gain=samples[:,:,3]>samples[:,:,2]
 return (gain & (samples[:,:,1]<samples[:,:,0])).sum(axis=1)*100/gain.sum(axis=1)
mc=[]
for noise in [.25,.5,.75,1,1.5,2,3]:
 # 20000 draws per setting. Resetting the seed across SDs provides common random numbers.
 rng=np.random.default_rng(20261221)
 arr=defaultdict(list)
 for i in range(40):
  err=rng.normal(0,noise,size=(500,len(idx),4))
  shared=rng.normal(0,noise,size=(500,len(y)))
  arr['A independent entries, separate fits'].append(prop(local[None,:,:]+err))
  arr['B shared errors, separate fits'].append(prop(local[None,:,:]+shared[:,idx]))
  arr['C shared scores, joint additive projection'].append(prop((joint[None,:]+shared)[:,idx]))
 for model,seq in arr.items():
  series=np.concatenate(seq)
  lo,hi=np.quantile(series,[.025,.975])
  mc.append(dict(model=model,cell_sd_pp=noise,simulations=len(series),seed=20261221,mean_rate_pct=series.mean(),low_2_5_pct=lo,high_97_5_pct=hi,mc_se_of_mean_pct=series.std(ddof=1)/np.sqrt(len(series))))
  if noise==2:print(model,series.mean(),lo,hi,flush=True)
write('Extra_shared_score_noise',mc)

check('S4 noise at 2 pp',[round(q['mean_rate_pct'],1) for q in mc if q['cell_sd_pp']==2],[15.8,15.8,16.9])
print('Completed',len(log),'aggregate checks. No participant data were resampled.')
