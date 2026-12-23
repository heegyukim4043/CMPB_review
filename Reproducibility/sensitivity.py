"""Compute D32 from published tables. Unit is a contrast. All medians use Decimal."""
import statistics
from decimal import Decimal as D
from collections import defaultdict
def calculate(d):
 med=statistics.median
 out=[]
 def summarize(label,query,rows):
  group=defaultdict(list)
  for sid,v in rows:group[sid].append(v)
  x=[v for r,v in rows]
  out.append(dict(scenario=label,rq=query,measure='Absolute difference' if query=='RQ1'else 'Signed difference',reports=str(len(group)),positive_reports=str(sum(med(v)>0 for v in group.values()))if query=='RQ2'else '',zero_reports=str(sum(med(v)==0 for v in group.values()))if query=='RQ2'else '',contrasts=str(len(rows)),higher=''if query=='RQ1'else str(sum(v>0 for v in x)),equal=str(sum(v==0 for v in x)),lower=''if query=='RQ1'else str(sum(v<0 for v in x)),median_pp=format(med(x),'f'),median_of_report_medians_pp=format(med(med(v)for v in group.values()),'f')))
 def a(v):return [(r['screen_id'],D(r['abs_pp']))for r in v]
 def b(v):return [(r['screen_id'],D(r['delta_pp']))for r in v]
 def c(v):return [(r['screen_id'],D(r['difference']))for r in v]
 g=d[12];t=[r for r in d[13]if r['temporal_primary']=='1']
 special=lambda r:r['nonparticipant_check']=='1'
 acc=lambda r:r['metric']=='Accuracy in percent'
 g0=a(g);t0=c(t)
 def gr(label,rr):summarize(label,'RQ1',rr)
 def tm(label,rr):summarize(label,'RQ2',rr)
 gr('G01 Primary',g0)
 gr('G02 Flagged state, task or region targets only',a(r for r in g if special(r)))
 gr('G03 Omit flagged targets',a(r for r in g if not special(r)))
 gr('G04 Ordinary accuracy only',a(r for r in g if acc(r)))
 gr('G05 Ordinary accuracy, omit flagged targets',a(r for r in g if not special(r) and acc(r)))
 gr('G06 G05 excluding B1750 (class-specific results)',a(r for r in g if not special(r)and acc(r)and r['screen_id']!='B1750'))
 for j,cat in enumerate(['Edge definition','Parcellation']):
  gr(f'G{7+2*j:02} '+cat,a(r for r in g if r['design']==cat))
  gr(f'G{8+2*j:02} '+cat+', omit flagged targets',a(r for r in g if r['design']==cat and not special(r)))
 g1=a(r for r in d[29]if r['rq']=='RQ1'and r['scenario']=='Site detail')
 g2=a(r for r in d[33]if r['rq']=='RQ1')
 gr('G11 Primary plus D29 sites',g0+g1)
 gr('G12 Primary plus D33 GNN inputs',g0+g2)
 gr('G13 Primary plus D29 sites and D33',g0+g1+g2)
 tm('T01 Primary',t0)
 tm('T02 Omit GraphCorr task decoding only',c(r for r in t if not special(r)))
 tm('T03 Omit all GraphCorr',c(r for r in t if r['screen_id']!='B1263'))
 tm('T04 Add both pooling contrasts per Luo task',t0+c(r for r in d[13]if r['comparison_type']in ('pool_on','pool_off')))
 t1=b(r for r in d[29]if r['rq']=='RQ2')
 t2=b(r for r in d[33]if r['screen_id']=='B0660')
 t3=b(r for r in d[33]if r['contrast']=='Temporal module')
 t4=b(r for r in d[33]if r['contrast']=='Repetition-time input')
 tm('T05 Primary plus D29',t0+t1)
 tm('T06 Primary plus temporal masking contrast (B0660)',t0+t2)
 tm('T07 Primary plus tmLSTM (inferred metric)',t0+t3)
 tm('T08 Primary plus TR (inferred metric)',t0+t4)
 tm('T09 Primary plus all D33 temporal rows',t0+t2+t3+t4)
 tm('T10 Primary plus D29 and D33, omit inferred metric',t0+t1+t2)
 tm('T11 Primary plus D29 and all D33 temporal rows',t0+t1+t2+t3+t4)
 tm('T12 tmLSTM contrasts only, inferred metric',t3)
 tm('T13 TR contrasts only, inferred metric',t4)
 g3=a(r for r in d[34]if r['rq']=='RQ1')
 t5=b(r for r in d[34]if r['rq']=='RQ2')
 t6=b(r for r in d[34]if r['rq']=='RQ2' and r['design']!='Joint spatiotemporal aggregation')
 gr('G14 Primary plus all additional graph comparisons (D29 site rows, D33, D34)',g0+g1+g2+g3)
 tm('T14 Add D34 temporal rows to primary only',t0+t5)
 tm('T15 T10 plus D34, omit joint spatiotemporal removal',t0+t1+t2+t6)
 tm('T16 T10 plus D34, omit inferred metric',t0+t1+t2+t5)
 tm('T17 T11 plus D34, including inferred and mixed designs',t0+t1+t2+t3+t4+t5)
 tm('T18 B1884 averages instead of site details',c(r for r in d[13]if r['use_in_mean_alternative']=='1'))
 tm('T19 Expanded architecture comparisons',c(r for r in d[13]if r['expanded']=='1'))
 tm('T20 Omit five architecture contrasts',c(r for r in d[13]if r['minus_five']=='1'))
 tm('T21 Temporal component or factorial',c(r for r in d[13]if r['component_or_factorial']=='1'))
 tm('T22 B1884 site detail only',c(r for r in t if r['screen_id']=='B1884'))
 gr('G15 Omit B0607 and B1252 for scan-count sensitivity',a(r for r in g if r['screen_id']not in {'B0607','B1252'}))
 tm('T23 Omit B1612 and B1436 for scan-count sensitivity',c(r for r in t if r['screen_id']not in {'B1612','B1436'}))
 # The initial sets already exclude supplemental and site-average rows.
 units={r['unit_key']:r['unit_of_prediction_or_map'] for r in d[30]}
 def label(r):return units[r['unit_key']]
 keep=lambda r:label(r)!='Participant, provisional'
 participant=lambda r:label(r)=='Participant'
 gr('G16 Omit provisional prediction units',a(r for r in g if keep(r)))
 gr('G17 Exact Participant label only',a(r for r in g if participant(r)))
 temp=[r for r in t if keep(r)]
 tm('T24 Omit provisional prediction units',c(temp))
 tm('T25 Exact Participant label only',c(r for r in t if participant(r)))
 # Post hoc concentration check. Rank contributions by row count, not by effect.
 from collections import Counter
 by_size=Counter(r['screen_id']for r in temp)
 largest=sorted(by_size,key=lambda s:(-by_size[s],s))[:2]
 tm('T26 T24 without the two highest-volume reports (post hoc)',c(r for r in temp if r['screen_id']not in largest))
 return out
if __name__=='__main__':
 import csv,sys
 from pathlib import Path
 path=Path(sys.argv[1])if len(sys.argv)>1 else Path(__file__).resolve().parent.parent/'Supplementary_Data'
 def read(i):
  with next(path.glob(f'D{i:02}_*.csv')).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
 result=calculate({i:read(i)for i in [12,13,29,30,33,34]})
 if result!=read(32):raise ValueError('D32 differs from source values')
 print('D32 validated:',len(result),'scenarios')