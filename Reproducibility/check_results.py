"""Recalculate the main summaries from D01-D34. Python 3.9+, standard library only."""
from pathlib import Path
import csv, sys
from decimal import Decimal as D
from statistics import median, mean
from collections import Counter, defaultdict
from itertools import product

src = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent / 'Supplementary_Data'
checks = 0

def test(actual,expected,label):
    global checks
    if actual != expected:
        raise ValueError(f'{label}: got {actual!r}, expected {expected!r}')
    checks += 1

def load(index, count):
    matches=list(src.glob(f'D{index:02d}_*.csv'))
    test(len(matches),1,f'D{index:02d} file')
    with matches[0].open(encoding='utf-8-sig',newline='') as h:
        rows=list(csv.DictReader(h))
    test(len(rows),count,matches[0].name)
    return rows

def flag(rows,field):
    return [r for r in rows if r[field]=='1']

def ids(rows,field='report_id'):
    return {r[field] for r in rows}

def groups(rows,*fields):
    out=defaultdict(list)
    for r in rows:
        out[tuple(r[f] for f in fields)].append(r)
    return out

def report_stats(rows,field):
    v=[D(r[field]) for r in rows]
    m=[median(D(r[field]) for r in a) for a in groups(rows,'report_id').values()]
    return len(v),sum(x>0 for x in v),median(v),len(m),sum(x>0 for x in m),median(m)

def count_summary(rows):
    return len(ids(rows)),len(groups(rows,'report_id','rq')),len(rows)

def quant(x,places=4):
    return x.quantize(D(1).scaleb(-places))

def idx(rows):
    return ids(rows,'unit_key')

sizes=(488, 262, 1789, 28, 6, 203, 25, 1952, 49, 488, 20, 833, 396, 85, 464, 98, 18, 95, 428, 5, 5, 4007, 2111, 7, 7, 48, 228, 912, 70, 1200, 1629, 43, 32, 52)
a={i:load(i,n) for i,n in enumerate(sizes,1)}
print('Supplementary Data D01-D34 | aggregate validation')
test([int(x['exported']) for x in a[5]],[555,1702,690,772,195,93],'six searches')
test(Counter(x['db']for x in a[22]),{r['key']:int(r['exported']) for r in a[5]},'exports by database')
test(len({(x['db'],x['file'],x['record'])for x in a[22]}),4007,'row keys')
test(len(ids(a[22],'doi')-{''}),1998,'DOIs')
test(sum(not x['doi']for x in a[22]),118,'no DOI')
test(sum(x['link_rule'] not in ('DOI','Source ID')for x in a[22]),5,'cross index merges')
test(Counter(x['screen_id'] for x in a[22]),{r['screen_id']:int(r['n_exports'])for r in a[23]},'partition')
for k,rows in groups(a[22],'screen_id').items():
    test(len(ids(rows,'doi')-{''})<=1,True,'no different DOIs collapsed')
for k,rows in groups([x for x in a[22] if x['doi']],'doi').items():
    test(len(ids(rows,'screen_id')),1,'each DOI once')
test(Counter(x['stage'] for x in a[23]),{'Screen':1420,'Bibliographic':36,'Assessment':655},'stages')
test(Counter(x['decision']for x in a[23]if x['stage']=='Assessment'),{'Eligible':488,'Excluded':159,'Uncertain':8},'assessment')
test(Counter(x['criterion']for x in a[6]if x['stage']=='Bibliographic'),{'C1':10,'C2':2,'C4':1,'C5':23},'bibliographic exclusions')
test(Counter(x['criterion']for x in a[6]if x['stage']=='Assessment'),{'C1':22,'C2':77,'C4':40,'C5':17,'C6':3,'C7 uncertain':1,'C2 uncertain':3,'C1/C6 uncertain':1,'C5 uncertain':3},'evaluation')
test(ids(a[6])|ids(a[1]),ids(a[23])-{''},'coverage of candidates')
lookup={r['screen_id']:r for r in a[23]}
for r in a[1]+a[6]:
    row=lookup[r['screen_id']]
    test((row['report_id'],row['doi'].lower()),(r['report_id'],r['doi'].lower()),'report and DOI')
for r in a[7]:
    test(lookup[r['screen_id']]['report_id'],r['candidate_id'],'D07 subset')
test(Counter(r['decision'] for r in a[7]),{'Excluded':22,'Boundary':1,'Eligible without linked result':1,'Eligible with results':1},'subset')
eligible=ids(flag(a[1],'eligible'))
test(eligible,ids([r for r in a[23]if r['decision']=='Eligible']),'eligible IDs')
print('One search date | 4,007 rows, 2,111 screened, 691 candidates, 655 assessed, 159 excluded, 8 uncertain, 488 eligible')
ext=flag(a[3],'in_extended')
inv=flag(a[3],'in_inventory')
means={'RQ2-Prior-VER-RQ2-103','RQ2-Prior-VER-RQ2-109'}
test(idx(a[3])-idx(ext),means,'D03 mean alternatives excluded from both sets')
test(idx(flag(a[3],'alternative_only')),means,'D03 alternative-only flags')
test(idx(inv)-idx(ext),set(),'nesting')
test(idx(flag(a[13],'site_summary')),means,'D13 means')
for model in ('GCN','AGL'):
    block=[r for r in a[13] if r['screen_id']=='B1884' and r['model_in_B1884']==model]
    sites=[r for r in block if r['site_summary']=='0']
    meanrow=flag(block,'site_summary')
    test((len(sites),len(meanrow)),(5,1),'one summary per model')
    test({r['task'].split(' / ')[1] for r in sites},{'PKU','NYU','OHSU','NI','KKI'},'site names')
    for field in ('value1','value2'):
        site_mean=sum(D(r[field]) for r in sites)/5
        test(abs(site_mean-D(meanrow[0][field]))<=D('.05'),True,'mean of five sites '+model)
    test(idx(flag(block,'temporal_primary')),idx(sites),'site only')
    test(idx(flag(block,'use_in_mean_alternative')),idx(meanrow),'average only')
test(idx(flag(a[13],'use_in_mean_alternative')), (idx(flag(a[13],'temporal_primary'))-idx([r for r in a[13] if r['screen_id']=='B1884']))|means,'exclusive alternative')
print('B1884 | 10 site contrasts. The 2 means are alternatives only. No double counting.')
test(len(idx(a[3])),1789,'unique observation keys')
test(count_summary(inv),(260,323,1776),'inventory')
test(count_summary(ext),(262,325,1787),'extended inventory')
test(ids(inv),ids(flag(a[1],'primary_report')),'D01 to D03')
test(ids(a[3]),ids(a[2]),'D02 to D03')
test(ids(a[3])-eligible,set(),'eligible sources')
obs={r['unit_key']:r for r in a[3]}
rq=['RQ1','RQ2','RQ3','RQ4']
test(Counter(r['rq']for r in inv),dict(zip(rq,[842,392,71,471])),'question inventory')
test(Counter(r['rq']for r in inv if r['report_id']=='B1517'),{'RQ1':9,'RQ2':27,'RQ4':4},'Luo')
bc=Counter((r['report_id'],r['rq']) for r in inv)
ec=Counter((r['report_id'],r['rq']) for r in ext)
test(set(groups(a[8],'report_id','rq')),set(product(eligible,rq)),'all report/question pairs')
for r in a[8]:
    key=r['report_id'],r['rq']
    test((int(r['reference_n']),int(r['expanded_n'])),(bc[key],ec[key]),str(key))
for r in a[2]:
    values=[ec[r['report_id'],q] for q in rq]
    test([int(r[q])for q in rq+['total']],values+[sum(values)],r['report_id'])
test({key for r in a[4] for key in r['recovered_units'].split()},idx(ext)-idx(inv),'recovered units')
unresolved=[r for r in a[4] if not r['recovered_units']]
test((len(unresolved),len(ids(unresolved)),len(ids(unresolved)&ids(inv))),(26,25,6),'D04 qualitative only for specified RQ')
print('Eligible 488 | base (reports, report-question pairs, observations)',count_summary(inv))
print('Extended, including 11 RQ1 sensitivity-only comparisons',count_summary(ext))
print('Re-read 28 pairs | 26 retained as qualitative for that question in 25 reports, 6 in other questions')
test(idx(a[12]),idx([r for r in inv if r['scope']=='RQ1_graph_design']),'RQ1 linkage')
for r in a[12]:
    test(abs(D(r['delta_pp'])),D(r['abs_pp']),r['unit_key'])
    test(r['joint']=='1',r['explicit_pairing']=='1' and r['single_factor']=='Yes',r['unit_key']+' design')
test((len(flag(a[12],'explicit_pairing')),len(flag(a[12],'joint')),len(ids(flag(a[12],'joint')))),(6,3,2),'splits and single factor')
graph=[abs(D(r['difference'])) for r in inv if r['rq']=='RQ1']
extra=[r for r in a[11] if r['in_inventory']=='0']
test(idx(extra),idx(ext)-idx(inv),'D11 extension')
test([median(abs(D(r['delta_pp'])) for r in a[12]),median(graph),median(graph+[abs(D(r['difference'])) for r in extra])],[D('2.40'),D('2.41'),D('2.400')],'RQ1 medians')
print('RQ1 | median absolute differences in pp: 833 = 2.400, 842 = 2.410, 853 = 2.400')
print('Explicitly paired 6 | paired and single factor 3 in 2 reports')
sets=defaultdict(dict)
for r in extra:
    values=sets[r['study'],r['task']]
    for pos in ('1','2'):
        x=D(r['value'+pos])
        test(values.setdefault(r['arm'+pos],x),x,'repeated arm')
vals=[]
for amni,tremor in product(['Fully connected','Threshold','KNN'],['PC','SR','GCM']):
    changed=[]
    for (study,task),values in sets.items():
        ref=amni if study=='AMNI' else tremor
        changed += [abs(x-values[ref])for k,x in values.items() if k!=ref]
    test(len(changed),11,'reference rotation')
    vals.append(median(graph+changed))
    print(f'  AMNI {amni:<15} | tremor {tremor:<3} | n=853 | median {vals[-1]:.3f}')
test((min(vals),max(vals)),(D('2.4'),D('2.48')),'nine reference combinations')
test(idx(flag(a[13],'in_inventory')),idx([r for r in inv if r['rq']=='RQ2']),'RQ2 linkage')
test(idx(flag(a[13],'minus_five')),idx(flag(a[13],'temporal_primary'))-idx(flag(a[13],'flagged_five')),'five flagged comparisons')
print('RQ2 and RQ3 | n, positive, median pp, reports, positive report medians, median across reports pp')
for field,n,p,m in [('expanded',365,325,'2.82'),('temporal_primary',342,303,'2.715'),('minus_five',337,298,'2.67'),('component_or_factorial',246,222,'2.77')]:
    st=report_stats(flag(a[13],field),'difference')
    test(st[:3],(n,p,D(m)),field)
    print(' ',field,*st)
f=flag(a[14],'primary')
test(idx(f),idx([r for r in inv if r['rq']=='RQ3']),'RQ3 linkage')
for r in f:
    o=obs[r['unit_key']]
    test(D(o['joint'])-max(D(o['value1']),D(o['value2'])),D(o['difference']),r['unit_key'])
    test(D(r['delta_pp']),D(o['difference']),r['unit_key'])
for field,n,p,m,t,k,b in [('selected',34,33,'3.985',15,15,'3.53'),('lu_all',46,36,'3.21',15,14,'3.50'),('kong_added',49,39,'3.28',15,14,'3.53'),('matched',65,44,'2.76',17,15,'3.50'),('shared',79,49,'2.11',17,13,'3.14'),('primary',71,50,'3.01',19,17,'3.53')]:
    st=report_stats(flag(a[14],field),'delta_pp')
    test(st,(n,p,D(m),t,k,D(b)),field)
    print(' ',field,*st)
def mixed(rows):
    v=[D(r['delta_pp']) for r in rows]
    return min(v)<0<max(v)
multi={k[0]:v for k,v in groups(f,'report_id').items() if len(v)>1}
mixed_reports={k for k,v in multi.items() if mixed(v)}
within={k[0] for k,v in groups(f,'report_id','task').items() if mixed(v)}
test(len(multi),11,'multi-comparison reports')
test(within,{'OLD-153','OLD-154','SRCH-404A3655C715'},'configuration variation')
test(mixed_reports-within,{'OLD-150'},'task variation')
test(sum(all(D(r['delta_pp'])>0 for r in v)for v in multi.values()),7,'consistently positive')
test(sum(D(r['delta_pp'])<0 and r['report_id'] in {'OLD-153','SRCH-404A3655C715'} for r in f),19,'Chen + Lu negative contrasts')
print('RQ3 | 11 reports with multiple contrasts, 7 all positive, 3 mixed within task, 1 mixed across tasks only')
chen=[r for r in a[17] if r['role']=='Fusion']
six=[r for r in chen if r['delta_fixed_pp']]
test(idx(chen),idx([r for r in f if r['report_id']=='OLD-153']),'Chen source links')
test(set(r['new_observations'] for r in a[17]),{'0'},'no extra Chen comparisons')
for r in chen:
    y=D(r['accuracy_pct'])
    best=max(D(t['accuracy_pct'])for t in a[17] if r['atlas']==t['atlas'] and t['role']=='Single MRI reference')
    test(y-best,D(r['delta_vs_strong_pp']),'stronger single MRI')
    test(y-best,D(obs[r['unit_key']]['difference']),'Chen observation')
    if r in six:
        same=[t for t in a[17] if t['atlas']==r['atlas'] and t['edge']==r['edge'] and t['features']=='fMRI']
        test(len(same),1,'same-edge comparator')
        test(y-D(same[0]['accuracy_pct']),D(r['delta_fixed_pp']),'fixed-edge contrast')
for rows,field,n,p,m in [(chen,'delta_vs_strong_pp',14,4,'-16.10'),(six,'delta_vs_strong_pp',6,3,'-0.45'),(six,'delta_fixed_pp',6,5,'1.75')]:
    st=report_stats(rows,field)
    test(st[:3],(n,p,D(m)),field)
    print(' Chen',field,*st[:3])
test(idx(a[15]),idx([r for r in inv if r['scope'] in {'RQ4_quantitative','RQ4_descriptive'}]),'RQ4 linkage')
test(ids(a[15]),ids(a[16]),'RQ4 reports')
test((len(flag(a[15],'strict_numeric')),len(ids(flag(a[15],'strict_numeric')))),(444,83),'strict RQ4')
p,r,s=[ids([v for v in a[16]if int(v[k])>0])for k in ('perturbation','refits','sites')]
test((len(p),len(r),len(s),len(p|r|s),len(p&r)),(20,15,9,43,1),'RQ4 verification overlap')
print('RQ4 | 444 strict numeric observations from 83 reports. Within 98 reports: perturbation 20, refits 15, sites 9, union 43, perturbation and refits 1')
fixed=[r for r in a[19]if r['series']=='fixed_site' and r['training']=='ordered']
v=[D(r['original_minus_single_mean'])for r in fixed]
test((len(v),sum(int(r['n']) for r in fixed),quant(mean(v)),quant(median(v))),(6,506,D('-0.0208'),D('-0.0054')),'fixed model')
test(sum(abs(x)<D('0.006') for x in v),4,'small site differences')
test({(D(r['ordered']),D(r['paired_common_order']))for r in a[20]},{(D(1),D('0.5'))},'positive control')
print('ABIDE I | 506 participants, 6 sites. Ordered training, original minus mean single-permutation AUROC: mean -0.0208, median -0.0054')
print('Synthetic controls | ordered 1.0 and paired common order 0.5 for all five seeds')
# Table S22 and title terms
narrow=[r for r in inv if r['rq']!='RQ2' or r['scope']=='RQ2_primary']
numeric=[r for r in narrow if r['rq']!='RQ4' or r['scope']=='RQ4_quantitative']
test([count_summary(g)for g in (inv,narrow,numeric)],[(260,323,1776),(253,314,1726),(242,297,1699)],'S22 scopes')
import re
terms={'condition': {'AD / MCI': 'alzheimer|\\b(?:ad|mci)\\b|mild cognitive impairment', 'ASD': 'autis|\\basd\\b', 'Depression': 'depress|\\bmdd\\b'}, 'modality': {'fMRI': 'f[\\s-]?mri|functional magnetic resonance', 'sMRI': '\\bsmri\\b|structural (?:mri|magnetic resonance)', 'DTI': '\\bdti\\b|diffusion tensor'}, 'time': {'Dynamic': 'dynamic', 'Temporal': 'temporal', 'Time series': 'time[\\s-]?series'}, 'fusion': {'Multimodal': 'multi[\\s-]?modal', 'Fusion': 'fusion', 'Integration': 'integrat'}, 'explain': {'Explain': 'explain', 'Interpret': 'interpret', 'Attention': 'attention'}}
def classify(r):
 return dict(screen_id=r['screen_id'],report_id=r['report_id'],**{k:'|'.join(term for term,reg in opts.items() if re.search(reg,r['title'],re.I)) for k,opts in terms.items()})

test([classify(r)for r in flag(a[1],'eligible')],a[10],'title terms in eligible reports')
test([sum(bool(r[k]) for r in a[10])for k in terms],[176,71,112,100,103],'title cues')
test(len({r['criterion_id'] for r in a[9]}),49,'comparator criteria')
test({value for r in a[9] for value in list(r.values())[2:]},{'○','△','×'},'review comparison symbols')
print('488 eligible titles and three analysis scopes checked')
# Compare the published aggregates with the stored site and seed summaries.
for row in flag(a[13],'temporal_primary'):
    test(row['comparison_type']!='Spatial only',True,'temporal scope')
by_draw=groups([r for r in a[19] if r['series']=='draw_AUROC'],'training','site')
for row in (r for r in a[19] if r['series']=='fixed_site'):
    g=by_draw[row['training'],row['site']]
    draws=[D(r['auroc']) for r in g if r['test'].startswith('draw_')]
    test(len(draws),16,'single test orders')
    test(quant(mean(draws),10),quant(D(row['mean_AUROC']),10),'mean of AUROCs')
    for field,arm in [('original','original'),('AUROC_of_mean','mean_probability')]:
        test(quant(D(row[field]),10),quant(next(D(r['auroc']) for r in g if r['test']==arm),10),'site AUROC')
for series,pool,metric,expected in [
    ('input_gradient','random_candidate_pool','selected_minus_random_absolute_probability_change_pp',['9.08','6.93','3.62','2.72']),
    ('gradient_only','random_pool','delta_probability_pp',['5.87','5.24','2.97','2.58'])]:
    g=[r for r in a[18] if r['series']==series and r['masked_rois']=='all_doses']
    g.sort(key=lambda r:(r['intervention']!='zero',r[pool]!='outside_top_k'))
    test([quant(D(r[metric]),2) for r in g],list(map(D,expected)),'S29 '+series)
for n,expected in zip(('6','12','23'),['0.096','0.125','0.179']):
    g=[r for r in a[18] if r['series']=='seed_pairs' and r['rois']==n and r['seed2']]
    test(len(g),10,'number of seed pairs')
    test(quant(mean(D(r['mean_jaccard'])for r in g),3),D(expected),'S30 seed pairs')
print('ABIDE I | site-wise order averages, S29 masking and S30 seed-pair averages checked')
# Tables S25, S27 and S28 use two orders of aggregation.
ordered=[x for x in a[19] if x['series']=='fixed_site' and x['training']=='ordered']
for field,expected in [('original','0.54594'),('mean_AUROC','0.56673'),('AUROC_of_mean','0.57553')]:
    v=mean(D(row[field]) for row in ordered)
    test(quant(v,5),D(expected),'AUROC aggregation '+field)
    print('Ordered training | '+field,quant(v,5))
test(sum(len(v) for v in a.values()),18083,'all data rows')
test(len({x['candidate_id'] for x in a[7]}),25,'D07 identifiers')
test([v['refits'] for v in a[16] if v['report_id']=='OLD-125'],['70'],'S6 refits')
test(Counter(x['stage'] for x in a[7]),{'Bibliographic':3,'Assessed':22},'verification stages')
test({x['candidate_id'] for x in a[7] if x['stage']=='Bibliographic'}, {'B1782','B0276','B0138'},'metadata exclusions')
test(sum(bool(x['source_sha256']) for x in a[7]),22,'source files')

test(Counter(x['first_author']for x in a[21] if x['criterion']=='C5'),{'Wang':1,'Zhu':1,'Yu':1},'language exclusions')
test(ids(a[21])&ids(a[6]),ids([x for x in a[21]if x['decision']=='Excluded']),'C5 identity')
test(ids(a[21])&eligible,{'SRCH-B225C2323DA3','SRCH-2BE715EC34A9'},'full texts')
test([r['value2'] for r in inv if r['report_id']=='SRCH-B225C2323DA3'],['0.22','0.59','0.32'],'conditional associations')
test('SRCH-2BE715EC34A9' in ids(inv),False,'Dice is not participant classification')
test(len(ids(a[6])&ids(a[1])),0,'mutually exclusive final decisions')
test(Counter(x['online_date'][:4]for x in flag(a[1],'eligible')),dict(zip(map(str,range(2019,2027)),[1,7,21,56,42,93,121,147])),'annual counts')
test((4007-1891-5,2111-1420,691-36,655-159-8),(2111,691,655,488),'flow')
test(Counter(Counter(k[0]for k in bc).values()),{1:204,2:49,3:7},'questions per report')
test((len(eligible-ids(inv)), len(a[8])-len(bc),4*len(ids(inv))-len(bc),4*len(eligible-ids(inv))),(228,1629,717,912),'unlinked')
yu=next(x for x in a[21] if x['first_author']=='Yu')
test([yu[k] for k in ['language_applied','abstract_language','criterion','decision']],['Chinese','English','C5','Excluded'],'Yu article language')
test(yu['report_id'] in eligible,False,'Yu excluded')
print('Question coverage | 323 linked, 717 unlinked in contributing reports, 912 in other reports')
print('Li | 3 conditional clinical associations. Xie | cluster Dice retained in D21 only.')
# Trace every eligible report and every linked outcome back to an exported row.
screens18 = {r['report_id']:r['screen_id'] for r in a[23] if r['report_id']}
exports18 = defaultdict(set)
for rec in a[22]:
    exports18[rec['screen_id']].add(rec['db'])
test({r['screen_id']:set(r['sources'].split('|')) for r in a[23]}, dict(exports18), 'source coverage D22-D23')
for idx in (1,2,3,4,6,8,11,12,13,14,15,16,17,21,24,25,26,27,28,29):
    test(all(screens18[r['report_id']]==r['screen_id'] for r in a[idx]),True,'screening IDs D%02d' % idx)
test(sum(r['methods_only']=='1' for r in a[6]),13,'Methods-only subset')
test(all((r['stage'],r['disposition'])==('Assessment','Excluded') for r in a[6] if r['methods_only']=='1'), True,'Methods-only outcomes')
test(all(r['screen_id'] in exports18 for r in a[7]),True,'D07 export membership')
# First-online rule and issue-date scenario, independent of the 11 extra D03 comparisons.
uncertain = [r for r in a[6] if r['disposition']=='Uncertain']
test(ids(uncertain,'screen_id'), ids(a[24],'screen_id')|{'B0647'},'8 non-established reports')
test(ids(uncertain),ids([r for r in a[23] if r['decision']=='Uncertain']),'status D06/D23')
test(ids(uncertain) & eligible,set(),'uncertain outside primary')
test(ids(a[1]),eligible,'eligible-only D01')
test(all('2018-01-01'<=r['online_date']<='2026-11-30' for r in a[1]),True,'eligibility dates')
test(all(lookup[r['screen_id']]['criterion']==r['criterion_unconfirmed']+' uncertain' for r in a[24]),True,'D24 reasons')
test({r['screen_id']:r['date_online']for r in a[24] if r['date_online']},{'B1738':'2024-09-18','B0705':'2025-11-25','B0262':'2026-10-15','B1634':'2026-09-21'},'available online dates')
test(all(len(r['source_sha256'])==64 for r in a[24]),True,'PDF fingerprint presence')
test(ids(a[24])&ids(a[3]),set(),'boundary papers excluded from D03')
issue_only=flag(a[24],'in_date_scenario')
test(ids(issue_only,'screen_id'),{'B1805','B2034','B2111'},'issue date evidence')
test(len(eligible|ids(issue_only)),491,'issue-date count')
test(ids(a[25],'screen_id'),{'B2034','B2111'},'studies in date test')
test(ids(a[25])-ids(issue_only),set(),'study provenance')
test(Counter(r['screen_id']for r in flag(a[25],'matched_model')),{'B2034':4,'B2111':2},'named comparisons')
test([(r['model'],r['arm_a'],r['acc_a_pct'],r['acc_b_pct'])for r in a[25] if r['matched_model']=='0'],[('BrainCNN / BrainGNN','AAL116 (BrainCNN)','58.96','61.84')],'different names')
for row in a[25]:
    diff=D(row['acc_b_pct'])-D(row['acc_a_pct'])
    test((diff,abs(diff),row['primary']),(D(row['delta_b_minus_a_pp']),D(row['abs_pp']),'0'),'date scenario '+row['scenario_key'])
print('Decisions | 8 unconfirmed | 3 dates, 3 graph inputs, 1 input and sample alignment, 1 journal version')
print('Post hoc | issue evidence for three reports yields 491. No change to D01 or D03.')
for flag19,subset19,n19,value19 in [('matched',flag(a[25],'matched_model'),839,'2.400'),('assuming different names denote the same model',a[25],840,'2.410')]:
    series19=[D(r['abs_pp'])for r in a[12]+subset19]
    test((len(series19),median(series19)),(n19,D(value19)),'post hoc '+flag19)
    print('RQ1 date scenario |',flag19,len(series19),median(series19),'pp')

# Coverage and source-level reconciliation
counts=Counter()
for key,row in lookup.items():
    codes=exports18[key]
    test(int(row['n_searches']),len(codes),'distinct queries '+key)
    test(int(row['n_databases']),len({v[:2]for v in codes}),'distinct databases '+key)
    counts[min(len(codes),5)]+=1
test(counts,Counter({1:1020,2:488,3:417,4:171,5:15}),'Table S3')
test([r['screen_id']for r in a[23]if r['n_searches']!=r['n_exports']],['B0361'],'within-query duplicate')
test(lookup['B1634']['decision'],'Uncertain','author version vs journal')
test(lookup['B1634']['criterion'],'C7 uncertain','journal version')
test(set(lookup['B2111']['sources'].split('|')),{'SC','WS'},'cross-source version')
test([x['candidate_id']for x in a[7]],[x['screen_id']for x in a[7]],'neutral reviewer identifiers')
test(sum('Update' in x['status']for x in a[1]),0,'D01 status')
print('S3 | by distinct searches 1020, 488, 417, 171, 15. B0361 has 3 rows in 2 searches.')
inventory={r['unit_key']:r for r in a[3]}
for r in a[12]+a[13]+a[26]:
    if r.get('comparison_type')=='Spatial only':
        test(r['unit_key'] in inventory,False,'spatial control')
        continue
    original=inventory[r['unit_key']]
    for col in ('task','metric','arm1','arm2','nonparticipant_check','arm_a','arm_b','value1','value2'):
        if col in r:
            base=original[{'arm_a':'arm1','arm_b':'arm2'}.get(col,col)]
            test(D(r[col]) if col.startswith('value') else r[col],D(base) if col.startswith('value') else base,'context '+col+' '+r['unit_key'])
    if 'delta_pp' in r:test(D(r['delta_pp']),D(original['difference']),'difference by key')
test(len(groups(a[26],'screen_id','rq','task','metric','arm1','arm2','source')),48,'distinct contexts')
test(Counter(r['rq']for r in a[26]),{'RQ1':46,'RQ2':2},'resolved rows')
test(ids(a[26],'unit_key'),ids(flag(a[3],'context_audit'),'unit_key'),'D26 coverage')
test(len(flag(a[3],'task_label_flag')),161,'task label screening list')
sp=Counter(r['check']for r in a[12])
test(sp,{'Explicit same partitions reported':6,'Previous targeted audit':134,'Targeted context, no contrast-specific confirmation':108,'Text cue only, pairing unverified':399,'No positive statement established in text screen':186},'S3 split counts')
graph=a[12]
other=flag(graph,'nonparticipant_check')
acc=[r for r in graph if r['metric']=='Accuracy in percent']
test(Counter(r['screen_id']for r in other),{'B1797':6,'B0010':8,'B1263':8,'B1428':3},'target-specific counts')
test(Counter(r['screen_id']for r in graph if r['metric']=='Balanced accuracy in percent'),{'B0551':9},'BAC')
for tag,rows,expected in [('other targets',other,(25,'9.8')),('other targets removed',[r for r in graph if r not in other],(808,'2.30')),('ACC only',acc,(824,'2.475')),('both restrictions',[r for r in acc if r not in other],(799,'2.32'))]:
    value=median(D(r['abs_pp'])for r in rows)
    test((len(rows),value),(expected[0],D(expected[1])),'RQ1 '+tag)
    print('RQ1 |',tag,len(rows),value,'pp')
print('S3 | 6 explicit, 134 prior, 108 context, 399 cues, 186 no statement. Total 833.')
temporal=[r for r in a[13]if r['temporal_primary']=='1'or r['comparison_type'] in ('pool_on','pool_off')]
test((len(temporal),sum(D(r['difference'])>0 for r in temporal),median(D(r['difference'])for r in temporal)),(360,321,D('2.90')),'S4.1 augmented pooling contrasts')
print('S4.1 | pooling added to primary temporal comparisons 321/360 positive, median +2.90 pp')
test(ids(a[27]),ids(a[1])-ids(inv),'noncontributing reports')
test(set(groups(a[28],'report_id','rq')),set(product(ids(a[27]),['RQ1','RQ2','RQ3','RQ4'])),'228 x 4')
test(Counter(x['status']for x in a[28]),{'Prior comparison record':125,'Prior explanation record':31,'Qualitative only':20,'Expanded only':2,'Report-level assessment':4,'Source-specific assessment':4,'No local cue':270,'Cue to verify':456},'record depth')
test(Counter(x['basis']for x in a[27]),{'Qualitative only':19,'Expanded only':2,'D07 assessment':1,'D21 assessment':1,'Prior evidence for at least one question':122,'No individual rationale recovered':83},'reports by evidence record')
unlinked={x['screen_id']:x for x in a[27]}
for r in a[28]:
    test(unlinked[r['screen_id']][r['rq']],r['status'],'status')
    test(len(r['source_sha256']),64,'source digest')
    test(bool(r['basis']),True,'record description')
test(len([x for x in a[28]if x['status']in ('No local cue','Cue to verify')]),726,'no contrast-level decision')
print('D26 | 48 distinct comparisons from 7 source tables. D27-D28 | 228 reports, 912 pairs, 726 without a previous contrast-level disposition.')
test(Counter(x['screen_id'] for x in a[29]),{'B0577':12,'B1558':48,'B1920':2,'B1509':8},'D29 group size')
test(ids(a[29])&ids(a[3]),set(),'D29 disjoint reports')
test(ids(a[29]),ids([r for r in a[27]if r['later_evidence']]),'later observations by report')
test(len(ids(a[29],'key')),70,'D29 keys')
for x in a[29]:
    test(D(x['acc_b_pct'])-D(x['acc_a_pct']),D(x['delta_pp']),'D29 delta')
    test(abs(D(x['delta_pp'])),D(x['abs_pp']),'D29 magnitude')
    test((x['primary'],x['in_D03']),('0','0'),'standalone analysis')
late=groups([r for r in a[29]if r['scenario']=='Site detail'],'report_id','rq')
for i in [8,28]:
    for r in a[i]:
        test(int(r['D29_separate_rows']),len(late.get((r['report_id'],r['rq']),[])),'D29 link')
for name,candidates,expected in [('site',[r for r in a[29]if r['scenario']=='Site detail'],(887,D('2.44'))),('average',[r for r in a[29]if r['screen_id']!='B1558' or r['scenario']!='Site detail'],(855,D('2.49')))]:
    gr=list(map(lambda r:D(r['abs_pp']),a[12]+[r for r in candidates if r['rq']=='RQ1']))
    test((len(gr),median(gr)),expected,'RQ1 late '+name)
    print('D29 | RQ1',name,len(gr),median(gr),'pp')
ts=[D(r['difference'])for r in a[13]if r['temporal_primary']=='1']+[D(r['delta_pp'])for r in a[29]if r['rq']=='RQ2']
test((len(ts),sum(x>0 for x in ts),median(ts)),(350,311,D('2.81')),'RQ2 late')
print('D29 | RQ2 311 of 350 positive, median +2.81 pp. Site and average rows are alternatives.')

from sensitivity import calculate
test(len(list(src.glob('D*.csv'))),45,'supplement file count')
archived=[r for r in a[6] if r['reason_origin'].startswith('Archived')]
test(Counter(r['stage']for r in archived),{'Bibliographic':27,'Assessment':13},'decision sources')
test(all(r['source_link']and r['source_section'] for r in archived),True,'source locations')
test(any(r['basis']in ('','record_level')for r in a[6]),False,'D06 placeholders')
test(len([r for r in a[6]if 'Chinese main text'in r['basis']and r['criterion']=='C5']),3,'language exclusions')
test(next(r['language_evidence']for r in a[1]if r['screen_id']=='B1797'),'https://andjournal.sgu.ru/en/node/7718','journal English text')
test(any(r['assessor'].strip()=='' for r in a[7]),False,'D07 status')
print('D06 | 27 bibliographic rationales, 13 methods-level records, 3 language exclusions. B1797 English text documented.')
original={r['unit_key']:r for r in a[3]}
test(len(original),1789,'unit ids')
test(all(r['task'].strip() for r in a[3]),True,'filled task labels')
test(ids(flag(a[30],'prior_task_flag'),'unit_key'),ids(flag(a[3],'task_label_flag'),'unit_key'),'label provenance')
test(Counter(r['rq']for r in flag(a[30],'prior_task_flag')),{'RQ1':138,'RQ4':23},'prior task review flags')
def keyset(rs):return {u['unit_key']for u in rs}
test(len(flag(a[30],'prior_blank')),23,'literal blanks')
test(all((r['prior_blank']=='1')==(not r['prior_task'].strip()) and (r['label_edited']=='1')==(r['prior_task']!=r['task']) for r in a[30]),True,'prior task text')
test(len(flag(a[30],'label_edited')),146,'labels changed including FC-HGNN')
test(len(keyset(a[30])),1200,'D30 unique')
test(keyset(a[30]),keyset(a[12])|keyset(flag(a[13],'temporal_primary'))|means|keyset(flag(a[3],'task_label_flag')),'D30 scope')
for j in [12,13,15,30]:
    for r in a[j]:
        same=original.get(r['unit_key'])
        if same:
            test(same['task'],r['task'],'task text D%02d'%j)
            test(same['screen_id'],r['screen_id'],'unit report')
test(len([r for r in a[30] if not r['source_sha256']]),0,'source id D30')
g=[r for r in a[3] if r['screen_id']=='B0455'and r['rq']=='RQ1'and D(r['value1'])==D('89.88')and D(r['value2'])==D('93.40')]
test(all('Table 7'in x['location']for x in g)and bool(g),True,'FC-HGNN Table 7')
print('D30 | 1,200 labels, including 138 graph contrasts and 23 explanation observations with recovered task context.')
trace={r['pair_id']:r for r in a[31]}
test(set(trace),set(r['screen_id']+'-'+r['rq']for r in a[8]if int(r['reference_n'])==0),'D31 coverage')
test(len(trace),1629,'D31 unique')
test(ids(a[31],'screen_id'),ids(a[1],'screen_id'),'D31 reports')
test(all(s['followup_scope'] and s['followup_question']and s['followup_locator'] for s in a[27]),True,'D27 scope')
test(Counter(x['trace_scope']for x in a[31]),{'Recorded decision or scope':276,'Passage only':75,'Separate post hoc extraction':8,'Search only for this question':1270},'Table S32')
test(sum(r['cue_followup']=='1'for r in a[31]),144,'priority hits')
test(all((r['cue_followup']=='1')==(r['trace_scope']=='Search only for this question' and r['hit1_score']=='4') for r in a[31]),True,'cue rule')
test(all(r['cue_interpretation']for r in flag(a[31],'cue_followup')),True,'cue interpretation')
for r in a[31]:
    test(len(r['source_sha256']),64,'source key length')
    if r['hit1_flags']:
        test(sum(map(int,r['hit1_flags'])),int(r['hit1_score']),'cue strength')
print('D31 | 1,629 pairs checked for coverage. Passage review and keyword cues recorded separately.')
for j,expected in [(33,{'RQ1':6,'RQ2':26}),(34,{'RQ1':23,'RQ2':13,'RQ4':16})]:
    test(Counter(r['rq']for r in a[j]),expected,'D%d groups'%j)
    counts=Counter()
    for r in a[j]:
        sk=r['screen_id']+'-'+r['rq']
        counts[sk]+=1
        test(trace[sk]['report_id'],r['report_id'],'pair link')
        test(trace[sk]['source_sha256'],r['source_sha256'],'source link')
        test((r['primary'],r['in_D03']),('0','0'),'extra contrast')
        if r['rq']!='RQ4':
            test(D(r['acc_b_pct'])-D(r['acc_a_pct']),D(r['delta_pp']),'source difference')
            test(abs(D(r['delta_pp'])),D(r['abs_pp']),'absolute difference')
    for k in (8,28):
        for r in a[k]:test(int(r['D%d_separate_rows'%j]),counts[r['screen_id']+'-'+r['rq']],'pair linkage')
    if j==34:
        for r in a[31]:test(int(r['D34_n']),counts[r['pair_id']],'D34 links')
test(len({r['id']for r in a[34]}),52,'unique follow-up records')
test(len([r for r in a[34]if r['r']]),16,'reported associations')
test(len([r for r in a[34]if r['qualitative']]),0,'directions only')
sf={r['id']:r for r in a[34] if r['screen_id']=='B1862'}
test(set(sf),{'CX049','CX050','CX051','CX052'},'Safai existing records')
for sid,p,task,roi,coef,pval in [('CX049','A','AAO','precuneus','-0.44','0.0003'),('CX050','C','AAO','Cerebellum','-0.38','0.002'),('CX051','D','AAO','Thalamus','-0.36','0.003'),('CX052','B','LEDD','Pallidum','-0.39','0.001')]:
    row=sf[sid]
    test((row['location'][-1],row['task'],roi in row['figure_axis'],row['r'],row['p'],row['uncorrected_p'],row['n']),(p,task,True,coef,pval,'1',''),'Fig. 4 '+p)
    test(len(row['coefficient_source_sha256']),64,'Safai figure hash')
print('Safai | Fig. 4A, C, D, B. Four uncorrected associations. All 16 post hoc clinical rows have r.')
test(len({r['pair_id']for r in a[34]}),9,'other pairs')
test(sum(int(r['D34_n'])>0 and r['cue_followup']=='1' for r in a[31]),7,'four-signal pairs with additional records')
test(len([r for r in a[33]if r['screen_id']=='B0535'and r['metric_basis'].startswith('Inferred')]),24,'inferred metric')
added=[r for r in a[29]if r['scenario']=='Site detail']+a[33]+a[34]
test((len(ids(added)),len(groups(added,'report_id','rq')),len(added)),(15,17,146),'post hoc scope')
test(Counter(r['rq']for r in added),{'RQ1':83,'RQ2':47,'RQ4':16},'extra observations')
test(calculate(a),a[32],'all sensitivity scenarios')
sc={r['scenario'][:3]:r for r in a[32]}
for label,n,up,delta in [('G01', 833, '', '2.400'), ('G02', 25, '', '9.8'), ('G03', 808, '', '2.30'), ('G04', 824, '', '2.475'), ('G05', 799, '', '2.32'), ('G06', 771, '', '2.3'), ('G07', 222, '', '4.0'), ('G08', 216, '', '3.91'), ('G09', 256, '', '1.57'), ('G10', 237, '', '1.45'), ('G11', 887, '', '2.44'), ('G12', 839, '', '2.400'), ('G13', 893, '', '2.44'), ('T01', 342, '303', '2.715'), ('T02', 330, '293', '2.715'), ('T03', 305, '272', '2.57'), ('T04', 360, '321', '2.9'), ('T05', 350, '311', '2.81'), ('T06', 344, '305', '2.685'), ('T07', 354, '315', '2.9'), ('T08', 354, '315', '2.86'), ('T09', 368, '329', '2.97'), ('T10', 352, '313', '2.795'), ('T11', 376, '337', '3.00'), ('T12', 12, '12', '10.38'), ('T13', 12, '12', '5.44'), ('G14', 916, '', '2.495'), ('T14', 355, '314', '2.82'), ('T15', 360, '320', '2.895'), ('T16', 365, '324', '2.9'), ('T17', 389, '348', '3.05'), ('T18', 334, '301', '2.74'), ('T19', 365, '325', '2.82'), ('T20', 337, '298', '2.67'), ('T21', 246, '222', '2.77'), ('T22', 10, '4', '0.0'), ('G15', 828, '', '2.395'), ('T23', 338, '299', '2.715'), ('G16', 496, '', '2.1845'), ('G17', 443, '', '2.0'), ('T24', 146, '113', '2.09'), ('T25', 134, '103', '1.955'), ('T26', 61, '45', '1.81')]:
    r=sc[label]
    test((int(r['contrasts']),r['higher'],D(r['median_pp'])),(n,up,D(delta)),label)
# Exact source IDs for each question, including interleaved comparisons.
actual_source_ids=[]
for trace in a[31]:
    rows_for_pair=[r for r in a[34]if r['pair_id']==trace['pair_id']]
    exact_ids=[r['id']for r in rows_for_pair]
    locs=list(dict.fromkeys(r['location']for r in rows_for_pair))
    test(int(trace['D34_n']),len(exact_ids),'D34 trace count')
    expected=('D34 '+', '.join(exact_ids)+' / '+' | '.join(locs)) if exact_ids else ''
    test(trace['second_pass'],expected,'D34 exact IDs by pair '+trace['pair_id'])
    actual_source_ids.extend(exact_ids)
test(len(set(actual_source_ids)),52,'D34 IDs')
test(sum(r['trace_scope']=='Search only for this question' and not int(r['D34_n'])for r in a[31]),1262,'cue-level pairs after targeted checks')
test(sum(r['context_check']=='Existing label and source cue'for r in a[30]),533,'D30 provisional context')
test(sum(int(r['prior_blank'])for r in a[30]),23,'D30 formerly empty labels')
print('D31 | All 52 D34 IDs matched to 9 pairs. 1,262 pairs remain at search or cue level.')
test(Counter(r['rq']for r in a[30]if r['context_check']=='Existing label and source cue'),{'RQ1':337,'RQ2':196},'remaining prediction targets')
test(sum(int(r['context_rechecked'])for r in a[30]),363,'D30 additionally checked')
for y in a[30]:
    if y['context_rechecked']=='1':
        src=original[y['unit_key']]
        test(src['prediction_target']+' | '+src['target_basis'],y['context_basis'],'paired task metadata')
test({r['unit_key']for r in a[30] if r['analysis_role']=='Summary alternative'},means,'D30 alternatives')
test((sc['T01']['positive_reports'],sc['T01']['zero_reports'],sc['T01']['median_of_report_medians_pp'],sc['T18']['positive_reports']),('48','1','2.805','49'),'B1884 report summaries')
print('D30 | 363 targeted source-context checks. 337 RQ1 and 196 RQ2 predictions still provisional.')
context=[r for r in a[30] if r['target_context_note']]
test((len(context),len({r['screen_id']for r in context})),(533,125),'source label context')
test(all(r['accuracy_denominator_check']and r['target_context_locator']for r in context),True,'context locator and scope')
test(Counter(r['repeated_scan_scenario'] for r in context if r['repeated_scan_scenario']),{'G15':5,'T23':4},'scan sensitivity members')
for code,n,m,pos in [('G15',828,'2.395',''),('T23',338,'2.715','299')]:
    row=next(x for x in a[32]if x['scenario'].startswith(code+' '))
    test((int(row['contrasts']),D(row['median_pp']),row['higher']),(n,D(m),pos),'scan-count sensitivity '+code)
print('D30 | 125 reports, 533 provisional contrasts with task context. G15 and T23 omit 5 and 4 comparisons in separate analyses.')
print('D32 | 43 scenarios. After omitting 12 task comparisons, 293 of 330 positive, median +2.72 pp.')
print('D33-D34 | 32 and 52 additional rows. D29 site rows plus D33 and D34 cover 146 observations in 15 reports.')
print('S33 | 324 of 365 positive without inferred metric, 348 of 389 including it. These targeted additions remain separate.')
# Validate primary contrast counts separately from the retrospective unit restrictions.
unit_labels={r['unit_key']:r['unit_of_prediction_or_map']for r in a[30]}
test(len(sc),43,'unique sensitivity codes')
for code,primary,label_count in [('G',a[12],337),('T',flag(a[13],'temporal_primary'),196)]:
    units=Counter(unit_labels[r['unit_key']] for r in primary)
    test(units['Participant, provisional'],label_count,code+' omitted labels')
    test(units['Participant'],443 if code=='G' else 134,code+' exact label')
for k,n,studies,positive,md in [('G16',496,52,'','2.1845'),('G17',443,48,'','2.0'),('T24',146,8,'113','2.09'),('T25',134,8,'103','1.955'),('T26',61,6,'45','1.81')]:
    x=sc[k]
    test((int(x['contrasts']),int(x['reports']),x['higher'],D(x['median_pp'])),(n,studies,positive,D(md)),k+' target subset')
    if k in ['T24','T25','T26']:
        test((int(x['positive_reports']),D(x['median_of_report_medians_pp'])),(5,D('1.5325'))if k=='T26'else(7,D('1.5975')),k+' report medians')
rest=[r for r in flag(a[13],'temporal_primary')if unit_labels[r['unit_key']]!='Participant, provisional']
sizes_by_report=Counter(v['screen_id']for v in rest)
test(sizes_by_report.most_common(2),[('B1616',48),('B1263',37)],'concentration after target restriction')
test(len(sizes_by_report),8,'T24 reports')
test(sum(v for k,v in sizes_by_report.items() if k in {'B1616','B1263'}),85,'two leading reports')
print('G16 and G17 | absolute medians 2.1845 pp in 496 and 2.00 pp in 443 contrasts.')
print('T24 and T25 | 113/146 (+2.09 pp) and 103/134 (+1.96 pp). In T24 two of eight reports supply 85/146 contrasts.')
print('T26 | 45/61 (+1.81 pp) in six reports after omitting B1616 and B1263 from T24.')
# Compare the actual two conditions used in the effect, not all three RQ3 inputs.
def ordered_pair(r):
    if r['rq']=='RQ3':
        return max(D(r['value1']),D(r['value2'])),D(r['joint'])
    return D(r['value1']),D(r['value2'])
pairs_by_source=defaultdict(list)
keyed={r['unit_key']:r for r in a[3]}
for row in a[3]:
    if row['in_inventory']=='1' and row['rq'] in {'RQ1','RQ2','RQ3'}:
        pair=ordered_pair(row)
        pairs_by_source[(row['screen_id'],tuple(sorted(pair)))].append(row)
shared=[rs for rs in pairs_by_source.values() if len({r['rq']for r in rs})>1]
test([len(rs)for rs in shared],[2]*4,'reused accuracy pairs')
test(set(r['unit_key']for rs in shared for r in rs),{r['unit_key']for r in a[3]if r['cross_rq_pair']},'complete correspondence')
test(Counter(r['screen_id']for rs in shared for r in rs),{'B0747':2,'B1770':2,'B1875':4},'reports with shared pairs')
expected_pairs={'XQ01':('B0747','RQ2','6','6'),'XQ02':('B1770','RQ3','4.51','4.51'),'XQ03':('B1875','RQ3','17.5','-17.5'),'XQ04':('B1875','RQ3','18.2','-18.2')}
test({rs[0]['cross_rq_pair']for rs in shared},set(expected_pairs),'shared-pair IDs')
for rs in shared:
    left,right=sorted(rs,key=lambda r:r['rq'])
    tag=left['cross_rq_pair']
    sid,rq1,xdelta,ydelta=expected_pairs[tag]
    orientation='same'if ordered_pair(left)==ordered_pair(right)else 'reversed'
    test((left['screen_id'],left['rq'],right['rq'],D(left['difference']),D(right['difference'])),(sid,'RQ1',rq1,D(xdelta),D(ydelta)),tag+' conditions')
    for r,peer in [(left,right),(right,left)]:
        test((r['cross_rq_pair'],r['cross_rq_peer_key'],r['cross_rq_orientation']),(tag,peer['unit_key'],orientation),tag+' reciprocal link')
        v0,v1=ordered_pair(r)
        test(v1-v0,D(r['difference']),tag+' direction')
print('D03 | Four accuracy pairs in three reports account for eight question-specific rows. Two pairs reverse direction.')
cas=keyed['RQ1-Prior-CLOSE-RQ1-0192']
test(ordered_pair(cas),(D('73.43'),D('78.75')),'CAS-GNN displayed ACC')
test(D(cas['value2'])-D(cas['value1']),D('5.32'),'CAS-GNN displayed difference')
test(D(cas['difference']),D('5.32'),'CAS-GNN retained difference')
test(ordered_pair(keyed['RQ3-Prior-F037']),(D('74.24'),D('78.75')),'CAS-GNN stronger modality')
test(all('5.28%'in row and '5.32 pp'in row for row in [cas['notes'],next(r['design_caveat']for r in a[12]if r['unit_key']==cas['unit_key'])]),True,'source-text discrepancy noted')
print('CAS-GNN | 78.75 - 73.43 = 5.32 pp. RQ3 uses 78.75 - 74.24 = 4.51 pp.')
print('PASS | arithmetic, counts and cross-file links. These tests do not perform independent adjudication or retraining.')
