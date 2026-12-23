"""Recalculate D35 and D38 from D03, D36 and D37. Standard library, Python 3.9+.
Read-only. Run as: python Reproducibility/robustness.py Supplementary_Data
"""
import csv,sys
from pathlib import Path
from collections import defaultdict,Counter
from statistics import median
from fractions import Fraction as F
from decimal import Decimal as D, ROUND_HALF_UP

def group(rr,k):
    d=defaultdict(list)
    for r in rr:d[r[k]].append(r)
    return dict(sorted(d.items()))
def avg(x):
    t=list(x)
    return sum(t,F(0))/len(t)
def num(t,n=8):
    if t=='':return ''
    x=F(t)
    return str((D(x.numerator)/D(x.denominator)).quantize(D(1).scaleb(-n),rounding=ROUND_HALF_UP))
def require(cond,label):
    if not cond:raise ValueError(label)
def load(base,n):
    f,=base.glob('D%02d_*.csv'%n)
    with f.open(encoding='utf-8-sig',newline='') as h:return list(csv.DictReader(h))
SETS={
 'RQ1_design':['RQ1_graph_design'],
 'RQ2_temporal':['RQ2_primary'],
 'RQ2_architecture':['RQ2_primary','RQ2_architecture_extension'],
 'RQ3_all':['RQ3_matched_imaging','RQ3_shared_covariates'],
 'RQ3_matched':['RQ3_matched_imaging'],
 'RQ4_overlap':['RQ4_quantitative','RQ4_descriptive']}
def review(t):
    out=[]
    for label,scopes in SETS.items():
        r=[x for x in t if x['scope'] in scopes]
        require(all(x['in_inventory']=='1' for x in r),'inventory')
        g=group(r,'screen_id')
        q1=label.startswith('RQ1')
        q4=label.startswith('RQ4')
        if q4:
            test={k:{x['analysis_group'] for x in h} for k,h in g.items()}
            both={'Perturbation, restriction or model fidelity','Resampling, folds or repeated fits'}
        else:
            vals={}
            for k,h in g.items():
                vals[k]=[]
                for x in h:
                    b=max(F(x['value1']),F(x['value2'])) if x['rq']=='RQ3' else F(x['value1'])
                    y=F(x['joint']) if x['rq']=='RQ3' else F(x['value2'])
                    require(y-b==F(x['difference']),x['unit_key'])
                    vals[k].append(abs(y-b) if q1 else y-b)
        for omitted in ['']+list(g):
            left=[k for k in g if k!=omitted]
            row=dict(analysis=label,omit_screen_id=omitted,omit_report_id=g[omitted][0]['report_id'] if omitted else '',
                     reports=len(left),rows=sum(len(g[k]) for k in left),
                     metric='overlap_of_tests' if q4 else ('absolute_pp' if q1 else 'signed_pp'),
                     numerator='',denominator='',fraction_pct='',equal_report_pct='',
                     row_median_pp='',median_of_report_medians_pp='',reports_positive_median='')
            if q4:
                n=sum(both<=test[k] for k in left)
                row.update(numerator=n,denominator=len(left),fraction_pct=num(F(n*100,len(left))))
            else:
                v=[x for k in left for x in vals[k]]
                m=[median(vals[k]) for k in left]
                row.update(row_median_pp=num(median(v)),median_of_report_medians_pp=num(median(m)))
                if not q1:
                    n=sum(x>0 for x in v)
                    mean_rate=avg(F(sum(x>0 for x in vals[k]),len(vals[k])) for k in left)
                    row.update(numerator=n,denominator=len(v),fraction_pct=num(F(n*100,len(v))),
                               equal_report_pct=num(100*mean_rate),reports_positive_median=sum(x>0 for x in m))
            out.append(row)
    return out
def scores(raw):
    result=[]
    for a in raw:
        x,y,z,w=[F(a[n]) for n in ['y00','y10','y01','y11']]
        require(0<=min(x,y,z,w) and max(x,y,z,w)<=100,'score outside 0-100')
        d0,d1=y-x,w-z
        require([d0,d1,d1-d0]==[F(a[n])for n in ('d0_pp','d1_pp','I_pp')],a['contrast_id'])
        require(int(a['reversal'])==int(d0<0<d1) and int(a['positive_full'])==int(d1>0),a['contrast_id'])
        require(len({a[u+'_row']for u in ('y00','y10','y01','y11')})==4,'four distinct configurations per contrast')
        result.append(dict(a,d0=d0,d1=d1,I=d1-d0))
    return result
def events(rr):
    return sum(x['d0']<0<x['d1'] for x in rr),sum(x['d1']>0 for x in rr)
def component(raw,sources):
    r=scores(raw)
    require(len(r)==len(group(r,'contrast_id'))==113,'contrast ID')
    require(len(group(r,'grid_id'))==105 and len(group(r,'family'))==63,'grid or family')
    for h in group(r,'family').values():
        require(len(set((x['screen_id'],x['target'],x['task'],x['y01'],x['y11'],x['source_group'],x['research_block']) for x in h))==1,'nonconstant family')
    src=group(sources,'screen_id')
    require(len(src)==len(sources)==12 and set(src)==set(group(r,'screen_id')),'report mapping')
    for k,h in group(r,'screen_id').items():
        s=src[k][0]
        require(all(row['doi']==s['doi'] and row['research_block']==s['research_block'] for row in h),'source')
        require([len(h),*events(h)]==[int(s[j]) for j in ['contrasts','reversals','positive_full']],k)
    out=[]
    def add(level,rr,unit,omit=''):
        fam=group(rr,'family')
        g=group(rr,unit)
        # Compute a separate conditional rate with the same weighting hierarchy.
        def summarize(rows,selector):
            if unit=='contrast_id':return [selector(x) for x in rows]
            return [avg(avg(selector(x) for x in f) for f in group(a,'family').values()) for a in group(rows,unit).values()]
        values=summarize(rr,lambda x:x['I'])
        rates=summarize([x for x in rr if x['d1']>0],lambda x:int(x['d0']<0))
        best=sum(F(x['y11'])>max(F(x[k]) for k in ('y00','y10','y01')) for x in rr)
        pos=[v for v in fam.values() if v[0]['d1']>0]
        n,den=events(rr)
        out.append(dict(level=level,omitted=omit,units=len(g),reports=len(group(rr,'screen_id')),
                   contrasts=len(rr),mean_I_pp=num(avg(values)),reversals=n,positive_full=den,
                   raw_reversal_pct=num(F(100*n,den)),conditional_units=len(rates),
                   weighted_reversal_pct=num(100*avg(rates)),full_strictly_highest=best,
                   families=len(fam),positive_families=len(pos),
                   any_reversal=sum(any(x['d0']<0 for x in h)for h in pos),
                   mean_reversal=sum(avg(x['d0'] for x in h)<0 for h in pos),
                   all_reversal=sum(all(x['d0']<0 for x in h)for h in pos)))
    for level,unit in [('contrast','contrast_id'),('family','family'),('report','screen_id'),
                       ('research_block','research_block'),('data_source','source_group')]:
        add(level,r,unit)
        if unit in ('screen_id','research_block','source_group'):
            for omit in group(r,unit):
                add(level,[x for x in r if x[unit]!=omit],unit,omit)
    return out
def calc(base):
    t=load(base,3);raw=load(base,36);sources=load(base,37)
    ids={x['screen_id']:x['doi'].lower() for x in load(base,1)}
    require(all(ids[r['screen_id']]==r['doi'].lower() for r in sources),'D01 origins')
    by_id={x['unit_key']:x for x in t if x['scope']=='RQ2_primary'}
    linked=[]
    for x in raw:
        for side,a,b in [('d0','y00','y10'),('d1','y01','y11')]:
            key=x[side+'_RQ2_unit_key']
            if key:
                r=by_id[key]
                require(r['screen_id']==x['screen_id'] and F(r['value1'])==F(x[a]) and F(r['value2'])==F(x[b]),'link '+key)
            require(x[side+'_scope']==('Primary temporal comparison' if key else 'Exploratory component check only'),'scope '+x['contrast_id'])
        if x['d0_RQ2_unit_key'] and x['d1_RQ2_unit_key']:linked.append(x)
    require(len(linked)==108 and events(scores(linked))==(17,105),'restricted source check')
    require(sum(bool(x['d1_RQ2_unit_key'])for x in raw)==108,'full-model linkage')
    require(sum(not (x['d0_RQ2_unit_key'] or x['d1_RQ2_unit_key'])for x in raw)==5,'separate configurations')
    return review(t),component(raw,sources)
def canon(rows):return [{k:str(v) for k,v in r.items()} for r in rows]
def describe(rr,gg):
    for k,h in group(rr,'analysis').items():
        b=h[0]
        def rng(col):
            v=[D(r[col]) for r in h[1:] if r[col]!='']
            return (min(v),max(v)) if v else ()
        print(k, 'N',b['reports'],b['rows'],'median',b['row_median_pp'],b['median_of_report_medians_pp'],
          'pooled %, equal-report %',b['fraction_pct'],b['equal_report_pct'],'positive report medians',b['reports_positive_median'],
          'omit one, pp',*rng('row_median_pp'),'omit one, %',*rng('fraction_pct'))
    print('D36 reversals / positive, families (any, mean, all) / positive',*[gg[0][k] for k in ('reversals','positive_full','any_reversal','mean_reversal','all_reversal','positive_families')])
    for k,h in group(gg,'level').items():
        v=[D(x['mean_I_pp']) for x in h[1:]]
        print(k,'units',h[0]['units'],'mean I',h[0]['mean_I_pp'],'conditional units',h[0]['conditional_units'],'weighted reversal %',h[0]['weighted_reversal_pct'],'omission range',*([min(v),max(v)]if v else []))
        if k=='report':
            rates=[D(x['raw_reversal_pct'])for x in h[1:]]
            print('Reversal percentage after removing each report',min(rates),max(rates))
if __name__=='__main__':
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent/'Supplementary_Data'
    rr,gg=calc(path)
    for n,got in ((35,rr),(38,gg)):
        require(canon(got)==load(path,n),f'D{n} differs from recomputation')
        print(f'D{n} verified: {len(got)} rows')
    print('D36 links to both primary RQ2 pairs: 108, with 17 reversals among 105 positive full contrasts. One link: 0. Neither: 5.')
    describe(rr,gg)
