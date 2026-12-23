"""Check S4 directly from D36 and the separate marginal SD inputs. No participant data.
python -X utf8 check_S4.py "Review_data.zip" output_dir
Requires Python 3.9+, NumPy and SciPy. Use a new empty output directory.
"""
from pathlib import Path
import csv,sys,io,itertools
from collections import defaultdict
from zipfile import ZipFile
from fractions import Fraction
from decimal import Decimal as D
import numpy as np
from scipy.stats import t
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
for r in d36:
 r['d1']=D(r['y11'])-D(r['y01'])
 r['d0']=D(r['y10'])-D(r['y00'])
 r['I']=r['d1']-r['d0']
 r['rev']=int(r['d1']>0>r['d0'])
cmap={x['contrast_id']:x for x in d36}
assert len(cmap)==113 and sum(q['rev']for q in d36)==17
flip=[]
for key in ('screen_id','research_block','source_group'):
 clusters=group(d36,key)
 values={k:mean([mean([Fraction(x['I']) for x in fam])for fam in group(q,'family').values()]) for k,q in clusters.items()}
 total=2**len(values)
 exceed=sum(abs(sum(a*b for a,b in zip(signs,values.values())))>=abs(sum(values.values())) for signs in itertools.product([-1,1],repeat=len(values)))
 flip.append(dict(unit=key,clusters=len(values),mean_I_pp=float(mean(values.values())),as_extreme=exceed,enumerated=total,p=exceed/total))
write('S4_exact_sign_flips',flip)
check('S4 exact sign flips',[(round(q['mean_I_pp'],2),round(q['p'],4))for q in flip],[(1.19,.0142),(.79,.1094),(.89,.0625)])
sd23=read((inp/'SD_inputs_23.csv').read_bytes())
all_sd=[]
for q in sd23:
 cid=q['contrast_id'];row=cmap[cid]
 sd=np.array([float(q['sd'+k])for k in ('00','10','01','11')])
 assert row['screen_id']==q['screen_id']
 for n in [2,int(q['n_upper'])]:
  for rho in [-.3,0.,.5,.8,.9,.95,.99,1.]:
   # -d0, d1, and their sum I
   coefs=np.array([[1,-1,0,0],[0,0,-1,1],[1,-1,-1,1]])
   cov=(rho*np.outer(sd,sd)+(1-rho)*np.diag(sd**2))/n
   se=np.sqrt(np.maximum(np.diag(coefs@cov@coefs.T),0))
   limits=np.array([float(-row['d0']),float(row['d1']),float(row['I'])])-t.ppf(.975,n-1)*se
   all_sd.append(dict(contrast=cid,screen_id=row['screen_id'],n_eff=n,rho=rho,lower_negative_d0=limits[0],lower_d1=limits[1],lower_I=limits[2],both_positive=int(min(limits[:2])>0)))
write('S4_paired_SD_scenarios_368',all_sd)
check('S4 marginal SD coverage',(nrep(sd23),len(sd23),sum(cmap[q['contrast_id']]['rev']for q in sd23),len(all_sd)),(4,23,2,368))
check('S4 both lower limits positive',[(q['contrast'],q['n_eff'],q['rho'])for q in all_sd if q['both_positive']],[('C013',5,1.),('C014',5,1.)])
for entry in log:print(entry['check'],entry['test'],entry['observed'])
