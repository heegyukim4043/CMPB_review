"""Reconstruct the 95 post hoc primary RQ2 additions from transcribed accuracy columns.
Inputs are transcriptions of the indicated tables, not redistributable article files.
The checks do not constitute independent human review or establish an exhaustive search.
"""
import sys,csv
from collections import Counter,defaultdict
from pathlib import Path
from decimal import Decimal as D, ROUND_HALF_UP
from statistics import median
def need(test,label):
    if not test:raise ValueError(label)
def read(p):
    with p.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def source_table():
    v={}
    def grid(bid,conditions,tasks,table,pairs,factor='1'):
        rows={n:list(map(D,values.split())) for n,values in table.items()}
        need(all(len(x)==len(tasks) for x in rows.values()),bid)
        for col,(comp,(u,w)) in enumerate(zip(conditions,pairs)):
            for j,t in enumerate(tasks):
                k=(bid,t,comp)
                need(k not in v,k)
                v[k]=rows[u][j]*D(factor),rows[w][j]*D(factor)
    # Wu, PDF p. 11, Table 8. ACC is the first column in each diagnostic task.
    grid('B0435',['CW-STWNet 1 to 3','CW-STWNet 2 to 5','CW-STWNet 4 to 7'],
         ['NC/LMCI','NC/EMCI','EMCI/LMCI','NC/EMCI/LMCI'],
         {1:'79.13 83.27 82.85 71.86',2:'85.75 87.86 87.79 84.31',3:'88.31 86.55 85.25 86.51',
          4:'87.44 89.80 89.28 78.35',5:'91.23 88.52 93.34 86.51',7:'90.49 89.18 88.91 90.58'},[(1,3),(2,5),(4,7)])
    # Tables 4 and 5, PDF pp. 9–10. Mean accuracy in fractions, SD excluded.
    grid('B0558',['RWKV restored without GASO'],['ABIDE II ASD/HC','AD/HC','AD/MCI'],
         {'w/oGR':'.577 .793 .697','w/oG':'.561 .787 .723'},[('w/oGR','w/oG')],'100')
    # Table III, PDF p. 8. The table prints "Ous" as the label for the numbered models.
    grid('B1501',['LII baseline to Ous1','LII Ous2 to Ous4','LII Ous3 to Ous5'],
         ['ADNI HC/ILL','ADNI HC/SMC','ADNI HC/EMCI','ADNI SMC/EMCI','PD HC/ILL','PD HC/TDPD','PD HC/PIGD-PD','PD TDPD/PIGD-PD'],
         {0:'82.26 84.62 81.92 72.31 73.82 73.13 72.83 73.91',1:'86.71 87.62 83.57 76.15 74.91 76.56 74.16 74.09',
          2:'88.74 89.48 85.82 78.46 77.64 80.44 76.17 76.73',3:'87.31 88.74 85.00 77.50 76.18 76.25 73.50 74.91',
          4:'89.21 90.29 90.22 80.83 82.32 83.67 77.95 79.55',5:'89.14 89.53 86.54 82.50 78.91 80.50 76.29 77.00'},
         [(0,1),(2,4),(3,5)])
    # Tables IV and V, PDF p. 9. Task order within each table follows the printed blocks.
    grid('B1554',['ST2GCN baseline to Scheme 1','ST2GCN Scheme 2 to 4','ST2GCN Scheme 3 to 5'],
         ['NC/TLE+FLE','NC/FLE','NC/TLE','TLE/FLE','NC/SMC+EMCI','NC/SMC','NC/EMCI','SMC/EMCI'],
         {0:'69.3 69.0 70.1 62.5 77.9 83.0 77.3 70.8',1:'77.4 75.6 79.5 71.3 85.0 86.0 86.6 76.4',
          2:'74.2 73.0 77.0 69.4 83.2 83.9 81.3 73.6',3:'73.2 71.5 76.5 70.6 80.1 84.8 80.0 74.1',
          4:'80.4 81.6 79.9 71.3 90.3 91.1 90.7 88.9',5:'78.8 82.6 78.4 72.8 86.3 89.5 87.3 81.5'},[(0,1),(2,4),(3,5)])
    # Yuan, Table III, PDF p. 9. Each label identifies the omitted module(s).
    grid('B1616',['Restore cross-time without confidence','Restore attention without confidence',
                  'Restore cross-time without attention','Restore attention without cross-time'],
         ['NC/SMC+EMCI','NC/SMC','NC/EMCI','SMC/EMCI','NC/TDPD+PIGDPD','NC/TDPD','NC/PIGDPD','TDPD/PIGDPD'],
         {'C':'82.71 82.42 84.06 70.00 75.39 74.09 76.28 74.02','X':'87.73 88.42 86.89 78.46 80.39 81.21 80.55 75.81',
          'T':'87.26 87.42 88.08 76.53 80.58 81.58 80.88 72.18','CX':'84.61 83.66 84.50 74.15 78.63 78.86 76.77 71.63',
          'CT':'81.28 82.38 79.78 74.61 75.99 72.87 73.66 73.00','XT':'85.16 86.99 83.46 75.15 76.77 72.27 76.88 73.90'},
         [('CX','C'),('CT','C'),('XT','T'),('XT','X')])
    return v
def main(data):
    def table(n):return read(next(data.glob(f'D{n:02d}_*.csv')))
    side=Path(__file__).resolve().parent/'data'
    ctx=read(side/'RQ2_contexts.csv')
    source=read(side/'Source_check_206.csv')
    hashes={x['screen_id']:x['sha256'] for x in read(side/'Candidate_sources.csv')}
    reg={r['candidate']:r for r in source}
    need(len(reg)==len(source)==206 and len(ctx)==121,'input counts')
    need(Counter(x['rq']for x in source)=={'RQ1':89,'RQ2':117},'candidates')
    corrected={x['candidate'] for x in source if x['pi_difference']=='1'}
    need(corrected=={'A12-133','A12-144','A14-149','A14-157'},'correction IDs')
    raw=source_table()
    a={r['unit_key']:r for r in table(3)if r['scope']=='RQ2_primary'}
    b={r['unit_key']:r for r in table(13)if r['temporal_primary']=='1'}
    u={r['unit_key']:r for r in table(30)}
    c={r['contrast_id']:r for r in table(36)}
    need(a.keys()==b.keys() and len(a)==342,'D03 and D13 keys')
    old={k:v for k,v in a.items()if not k.startswith('RQ2-CTX-')}
    chosen=[r for r in ctx if r['unit_key']]
    need(len(raw)==len(chosen)==95 and set(a)-set(old)=={r['unit_key'] for r in chosen},'95 distinct observations')
    need(corrected<={r['id']for r in chosen},'all corrections used')
    link=set()
    for r in chosen:
        sid,k,ref=r['screen_id'],r['unit_key'],r['primary_reference_id']
        lhs,rhs=raw.pop((sid,r['context'],r['comparison']))
        oldrow=old[ref]
        check=reg[r['id']]
        need(r['scenario_group']=='existing task and target' and check['unit_key']==k and oldrow['screen_id']==sid,k)
        need(u[k]['unit_of_prediction_or_map']==u[ref]['unit_of_prediction_or_map'] and u[k]['task']==oldrow['task']==r['reference_task'],k)
        need((D(check['source_a_pct']),D(check['source_b_pct']))==(lhs,rhs)==(D(r['acc_a']),D(r['acc_b'])),k)
        need(a[k]['source_sha256']==hashes[sid]==u[k]['source_sha256'] and a[k]['location']==r['locator'],k)
        for t in [a[k],b[k]]:
            need(t['screen_id']==sid and t['task']==oldrow['task'],k)
            need((D(t['value1']),D(t['value2']),D(t['difference']))==(lhs,rhs,rhs-lhs),k)
        if r['D36']:
            g=c[r['D36']]
            need(g['d0_RQ2_unit_key']==k and g['d1_RQ2_unit_key']==ref and D(g['d0_pp'])==rhs-lhs,k)
            link.add(k)
    need(not raw and len(link)==75,'all comparisons and shared scores')
    print('PASS | 95 source pairs (190 accuracy values) from five reports and four corrected rows. D36 reuses 75 pairs.')
    original=[(v['screen_id'],D(v['difference']))for v in old.values()]
    added=[(v['screen_id'],D(v['difference']))for k,v in a.items()if k not in old]
    anchors={r['primary_reference_id'] for r in chosen}
    need(len(anchors)==39 and sum(D(old[k]['difference'])>0 for k in anchors)==37,'matched tasks')
    need(Counter(r['screen_id']for r in chosen)=={'B0435':12,'B0558':3,'B1501':24,'B1554':24,'B1616':32},'source reports')
    need(len({r['id']for r in ctx})==121,'candidate IDs')
    extra=[(r['screen_id'],D(r['acc_b'])-D(r['acc_a']))for r in ctx if r['scenario_group']=='new to RQ2']
    zhu=[(r['screen_id'],D(r['acc_b'])-D(r['acc_a']))for r in ctx if r['scenario_group']=='Zhu Table V']
    need(not {k for k,v in extra}&{k for k,v in original} and len(extra)==22 and len(zhu)==4,'separate additions')
    need(len({r['id'] for r in ctx if r['screen_id']!='B1538'}&set(reg))==117,'RQ2 register coverage')
    for sid in sorted({k for k,v in added}):
        x=[v for k,v in added if k==sid]
        print(sid,'positive',sum(t>0 for t in x),'of',len(x),'negative',sum(t<0 for t in x))
    def stats(tag,pairs,expected):
        groups=defaultdict(list)
        for k,v in pairs:groups[k].append(v)
        ds=[v for k,v in pairs]
        up=sum(v>0 for v in ds)
        need((len(groups),len(ds),up,ds.count(0),median(ds))==expected,tag)
        print(tag,'| reports',len(groups),'| higher',up,'of',len(ds),'| ties',ds.count(0),'| median pp',median(ds))
    full=original+added
    stats('Initial',original,(51,247,222,8,D('2.61')))
    need(sum(v>0 for k,v in added)==81 and sum(v<0 for k,v in added)==14,'new directions')
    stats('Primary',full,(51,342,303,8,D('2.715')))
    stats('Primary + Table V',full+zhu,(51,346,307,8,D('2.645')))
    stats('Primary + new reports',full+extra,(54,364,325,8,D('2.585')))
    stats('Primary + both',full+extra+zhu,(54,368,329,8,D('2.54')))
    graph=[D(r['abs_pp'])for r in table(12)]+[abs(D(r['source_delta_pp']))for r in source if r['rq']=='RQ1']
    need(len(graph)==922 and median(graph).quantize(D('0.01'),rounding=ROUND_HALF_UP)==D('2.49'),'graph candidates')
    print('PASS | RQ1 candidate analysis, 922 comparisons. Primary graph analysis unchanged.')
if __name__=='__main__':main(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent/'Supplementary_Data')
