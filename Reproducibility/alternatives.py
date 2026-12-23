"""Recalculate D39 from the source-cell scores in D36. Standard library, Python 3.9+."""
import csv,sys
from collections import defaultdict, Counter
from decimal import Decimal as D
from pathlib import Path

def read(data,n):
    path,=data.glob('D%02d_*.csv'%n)
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def check(ok,what):
    if not ok: raise ValueError(what)

def derive(raw):
    grouped=defaultdict(list)
    for a in raw:
        x,y,z,w=[D(a[name])for name in ('y00','y10','y01','y11')]
        d0,d1=y-x,w-z
        check((d0,d1,d1-d0)==tuple(D(a[n])for n in ('d0_pp','d1_pp','I_pp')),a['contrast_id'])
        check((int(d1>0),int(d1>0>d0))==(int(a['positive_full']),int(a['reversal'])),a['contrast_id'])
        grouped[a['family']].append((a,d0,d1))
    check(len(raw)==len({a['contrast_id'] for a in raw})==113 and len(grouped)==63,'D36 raw sample')
    out=[]
    for family,items in sorted(grouped.items()):
        items.sort(key=lambda z:z[0]['contrast_id'])
        same=('screen_id','doi','task','target','y01','y11','y01_row','y11_row')
        check(len({tuple(v[k]for k in same)for v,_,_ in items})==1,'inconsistent full comparison '+family)
        a,_,d1=items[0]
        if d1<=0: continue
        vals=[d0 for _,d0,_ in items]
        alts=[v['alternative']for v,_,_ in items]
        check(len(set(alts))==len(alts),'duplicate alternative '+family)
        nneg=sum(v<0 for v in vals)
        out.append(dict(family=family,screen_id=a['screen_id'],task=a['task'],target=a['target'],d1_pp=str(d1),
            n_alternatives=str(len(items)),contrast_ids=' | '.join(v['contrast_id']for v,_,_ in items),
            alternatives=' | '.join(alts),d0_pp_in_order=' | '.join(map(str,vals)),
            n_negative=str(nneg),all_negative=str(int(nneg==len(vals))),
            both_signs=str(int(min(vals)<0<max(vals))),doi=a['doi'],
            n_zero=str(vals.count(0)),negative_mean=str(int(sum(vals)<0))))
    return out

def validate(data):
    rows=derive(read(data,36))
    check(rows==read(data,39),'D39 has changed')
    check(len(rows)==61 and sum(int(r['n_alternatives'])for r in rows)==110,'positive denominator')
    ties=[a['contrast_id'] for a in read(data,36) if D(a['d1_pp'])>0 and D(a['d0_pp'])==0]
    check(sorted(ties)==['C039','C043'],'alternative ties')
    print('D39 | 113 contrasts in 63 families. 110 positive full contrasts in 61 families. Two zero alternatives retained.')
    for k,exp in ((1,(12,2,2,0)),(2,(49,15,0,15))):
        part=[r for r in rows if int(r['n_alternatives'])==k]
        got=(len(part),sum(int(r['n_negative'])>0 for r in part),sum(int(r['all_negative'])for r in part),sum(int(r['both_signs'])for r in part))
        check(got==exp,'alternatives per family')
        print('D39 | Alternatives',k,'| Families, any negative, all negative, both signs:',*got)
    check(sum(int(r['negative_mean']) for r in rows)==7,'mean negative in seven families')

if __name__=='__main__':
    validate(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent/'Supplementary_Data')
