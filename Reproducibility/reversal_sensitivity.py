"""Rebuild D40 and D41 from D36 and cross-check D39. Python 3.9+, standard library."""
import csv
import sys
from collections import Counter, defaultdict
from decimal import Decimal as D, ROUND_HALF_UP
from pathlib import Path

THRESHOLDS = (('0',D('0')),('0p5',D('0.5')),('1',D('1')))
def check(ok,msg):
    if not ok:
        raise ValueError(msg)

def table(data,n):
    f,=data.glob('D%02d_*.csv'%n)
    with f.open(encoding='utf-8-sig',newline='') as stream:
        return list(csv.DictReader(stream))

def pct(n,d,places=8):
    return str((D(n)*100/D(d)).quantize(D(1).scaleb(-places),rounding=ROUND_HALF_UP))

def passes(d1,d0,t):
    return d1>t and d0 < -t

def derive(raw,positive):
    """All 113 rows are retained. A blank flag denotes a nonpositive full difference."""
    check(len(raw)==len(set(r['contrast_id'] for r in raw))==113,'D36 identifiers')
    families=defaultdict(list)
    out=[]
    for r in raw:
        y00,y10,y01,y11=(D(r[k])for k in ('y00','y10','y01','y11'))
        d1,d0=y11-y01,y10-y00
        check(d1==D(r['d1_pp']) and d0==D(r['d0_pp']) and d1-d0==D(r['I_pp']),r['contrast_id'])
        check((int(d1>0),int(passes(d1,d0,0)))==(int(r['positive_full']),int(r['reversal'])),'signs '+r['contrast_id'])
        item={k:r[k]for k in ('contrast_id','screen_id','family','grid_id','task','target','alternative')}
        item.update(d1_pp=str(d1),d0_pp=str(d0),positive_full=str(int(d1>0)))
        for label,t in THRESHOLDS:
            item['reversal_gt_'+label+'_pp']=str(int(passes(d1,d0,t))) if d1>0 else ''
        out.append(item)
        families[r['family']].append((r,d1,d0))
    index={r['family']:r for r in positive}
    check(len(families)==63 and len(index)==len(positive)==61,'family totals')
    groups=defaultdict(list)
    included=set()
    for family,values in sorted(families.items()):
        shared=('screen_id','task','target','y01_row','y11_row','y01','y11')
        check(len({tuple(r[k]for k in shared)for r,_,_ in values})==1,'shared full comparison '+family)
        check(len({r['alternative']for r,_,_ in values})==len(values),'alternative identity')
        first,d1,_=values[0]
        if d1<=0:
            continue
        included.add(family)
        f=index[family]
        check(f['screen_id']==first['screen_id'] and D(f['d1_pp'])==d1,'D39 full contrast')
        check(sorted(f['contrast_ids'].split(' | '))==sorted(r['contrast_id'] for r,_,_ in values),'D39 mapping')
        ds=[a for _,_,a in values]
        check(len(ds)==int(f['n_alternatives']) and len(ds) in (1,2),'size '+family)
        switch=int(min(ds)<0<max(ds))
        check(switch==int(f['both_signs']) and sum(x<0 for x in ds)==int(f['n_negative']),'D39 signs')
        if len(ds)==2:
            groups[first['screen_id']].append((family,switch,int(max(ds)<0),int(0 in ds)))
    check(included==set(index),'D39 family universe')
    total=sum(map(len,groups.values()))
    hits=sum(v[1]for g in groups.values() for v in g)
    rows=[]
    for key,group in sorted(groups.items()):
        n=len(group)
        mix=sum(v[1]for v in group)
        rows.append(dict(screen_id=key,family_ids=' | '.join(v[0] for v in group),
                         two_alternative_families=str(n),opposite_signs=str(mix),
                         both_negative=str(sum(v[2]for v in group)),any_zero=str(sum(v[3]for v in group)),
                         within_report_pct=pct(mix,n),omitted_remaining_reports=str(len(groups)-1),
                         omitted_remaining_families=str(total-n),omitted_opposite_signs=str(hits-mix),
                         omitted_pooled_pct=pct(hits-mix,total-n)))
    return out,rows

def summaries(d40,d41):
    pool=[r for r in d40 if r['positive_full']=='1']
    counts=[]
    for label,t in THRESHOLDS:
        keep=[r for r in pool if r['reversal_gt_'+label+'_pp']=='1']
        counts.append((len(keep),len({r['screen_id']for r in keep})))
    n=sum(int(x['two_alternative_families']) for x in d41)
    y=sum(int(x['opposite_signs']) for x in d41)
    pct_by_report=[D(x['opposite_signs'])*100/D(x['two_alternative_families'])for x in d41]
    weighted=sum(pct_by_report)/len(d41)
    omitted=[D(x['omitted_opposite_signs'])*100/D(x['omitted_remaining_families'])for x in d41]
    return len(pool),counts,n,y,weighted,min(omitted),max(omitted)

def verify(data):
    for _,t in THRESHOLDS:
        check(not passes(t,-t-1,t) and not passes(t+1,-t,t) and passes(t+D('0.01'),-t-D('0.01'),t),'strict cutoffs')
    a,b=derive(table(data,36),table(data,39))
    check(a==table(data,40) and b==table(data,41),'D40 or D41 mismatch')
    fixed,pairs,n,h,w,lo,hi=summaries(a,b)
    check(fixed==110 and pairs==[(17,5),(12,5),(8,4)],'counts and reports')
    check(len(b)==7 and n==49 and h==15 and sum(int(r['opposite_signs'])>0 for r in b)==4,'report coverage')
    check(sum(int(r['both_negative']) for r in b)==0 and sum(int(r['any_zero']) for r in b)==2,'negative pairs and ties')
    check((pct(w,100,1),pct(lo,100,1),pct(hi,100,1))==('24.6','17.6','36.6'),'weighted and deletion results')
    b16,=[r for r in b if r['screen_id']=='B1616']
    check((b16['opposite_signs'],b16['two_alternative_families'],b16['omitted_opposite_signs'],b16['omitted_remaining_families'])==('9','15','6','34'),'B1616')
    for (_,t),(y,k) in zip(THRESHOLDS,pairs):
        print(f'D40 | d1 > {t} and d0 < {(-t if t else 0)} pp | {y}/{fixed} ({pct(y,fixed,1)}%), {k} reports')
    print(f'D41 | Opposite signs in {h}/{n} families ({pct(h,n,1)}%), 4/7 reports. Both negative in 0/49.')
    print(f'D41 | Equal report weight {w:.1f}%. Seven single-report omissions {lo:.1f}% to {hi:.1f}%.')
    print('D41 | Excluding B1616 leaves 6/34 families (17.6%).')
    retained=[v for v in a if v['positive_full']=='1' and v['screen_id']!='B1616']
    check(len(retained)==80,'joint sensitivity denominator')
    for (_,t),(expected_count,expected_reports) in zip(THRESHOLDS,[(8,4),(6,4),(4,3)]):
        v=[x for x in retained if passes(D(x['d1_pp']),D(x['d0_pp']),t)]
        papers=set(x['screen_id'] for x in v)
        check((len(v),len(papers))==(expected_count,expected_reports),'omission and magnitude')
        if t==1:check({x['contrast_id'] for x in v}=={'C013','C045','C053','C077'},'strict threshold IDs')
        print(f'D40 | Without B1616, t = {t} pp | {len(v)}/{len(retained)} from {len(papers)} reports')

if __name__=='__main__':
    verify(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent/'Supplementary_Data')
