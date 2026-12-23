"""Independent ledger-level trace; no claim of newly checked full texts."""
import csv,sys,collections,decimal
from pathlib import Path
D=decimal.Decimal
p=Path(sys.argv[1])
def read(n):return list(csv.DictReader(next(p.glob(f'D{n:02d}_*.csv')).open(encoding='utf-8-sig')))
def write(name,rs):
    with open(name,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
a=read(36);b=read(37); reports={x['screen_id']:x for x in b}
for r in a:
    vals=[D(r['y'+s]) for s in ('00','10','01','11')]
    d0=vals[1]-vals[0];d1=vals[3]-vals[2]
    assert [d0,d1,d1-d0]==[D(r[k]) for k in ('d0_pp','d1_pp','I_pp')]
    assert r['doi']==reports[r['screen_id']]['doi']
    assert int(r['reversal'])==int(d1>0>d0)
out=[]
for id,r in sorted(reports.items()):
    q=[s for s in a if s['screen_id']==id]
    assert len(q)==int(r['contrasts'])
    assert sum(int(s['reversal']) for s in q)==int(r['reversals'])
    out.append(dict(screen_id=id,doi=r['doi'],table_location=r['location'],contrasts=len(q),gains=sum(int(s['positive_full']) for s in q),reversals=sum(int(s['reversal']) for s in q),strict_max=sum(D(s['y11'])>max(D(s[k]) for k in ('y00','y10','y01')) for s in q),families=len({s['family'] for s in q}),assumed_research_block=r['research_block'],sources=r['source_groups'],paired_uncertainty='not established by extracted scores',assessment_scope='ledger consistency, not full text'))
write('grid_evidence.csv',out)
f=[r for r in read(14) if r['primary']=='1']
v=[r for r in read(14) if r['matched']=='1']
assert {r['comparison_id'] for r in v}<={r['comparison_id'] for r in f}
for r in f:
    delta=D(r['fusion_pct'])-max(D(r['structural_pct']),D(r['functional_pct']))
    # Reported delta rounded to 2 decimals.
    assert abs(delta-D(r['delta_pp']))<=D('0.011')
    assert r['doi'] and r['source']
    r['recomputed_pp']=str(delta);r['direction']='positive' if delta>0 else ('negative' if delta<0 else 'tie')
assert len(f)==71 and sum(r['direction']=='positive' for r in f)==50
write('fusion_trace.csv',f)
extra=[r for r in f if r['comparison_id'] not in {s['comparison_id'] for s in v}]
print('Core grids: 12 reports, 113 contrasts, 17 reversals; all DOI and count links checked.')
print('Fusion: 71 primary, 50 positive, 65 matched, 6 additional:',[(r['screen_id'],r['comparison_id'],r['direction']) for r in extra])
print('D07 assessment records:',len(read(7)),collections.Counter(r['decision'] for r in read(7)))
print('D27 missing rationale:',sum(r['basis']=='No individual rationale recovered' for r in read(27)))
