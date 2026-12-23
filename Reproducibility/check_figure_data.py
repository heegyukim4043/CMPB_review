"""Recalculate numerical panels in Figs. 4, 7, 8 and S5 from the supplied ledgers and the archived Zhu table."""
import csv, json, sys
from decimal import Decimal as D, ROUND_HALF_UP
from statistics import median, quantiles
from pathlib import Path
from math import comb
from collections import defaultdict

def check(ok,label):
    if not ok:
        raise ValueError(label)
def exact(x,dp=2):
    return format(D(str(x)).quantize(D(1).scaleb(-dp),rounding=ROUND_HALF_UP),'.%df'%dp)
def read(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
def vector(row,keys):
    return [D(row[k]) for k in keys]
def match(rows,**spec):
    r,=[v for v in rows if all(v[k]==x for k,x in spec.items())]
    return r
def equal(xs,ys,label):
    check(len(xs)==len(ys) and all(abs(D(x)-D(y))<D('1e-11')for x,y in zip(xs,ys)),label)

def run(folder):
    here=Path(__file__).resolve().parent/'data'
    f=json.loads((here/'Figure_values.json').read_text(encoding='utf-8'),parse_float=D)
    def r(n):
        path,=folder.glob(f'D{n:02d}_*.csv')
        return read(path)
    g=f['4']
    graphs=r(12)
    for cat in g['quartiles']:
        values=[abs(D(x['delta_pp'])) for x in graphs if x['design']==cat['design'] or cat['design']=='All comparisons']
        check(len(values)==cat['n'] and [exact(t) for t in quantiles(values,n=4,method='inclusive')]==cat['display'],'D12 IQR '+cat['design'])
    for i,model in enumerate(('ACSI-SGNN','GATv2','GAT','GCN')):
        for j,cohort in enumerate(('HABS R1','HABS R2','ADNI')):
            check(any(x['screen_id']=='B0643' and f'| {cohort} {model} |' in x['location'] and D(x['delta_pp'])==g['yang'][i][j]for x in graphs),'Yang comparison')
    raw=r(3)
    for i in range(2):
        v=match(raw,unit_key='RQ1-Prior-METHODS-DEC10-00'+str(i+1))
        equal(vector(v,['value1','value2','difference']),g['density'][i],'Zhang')
    grid=[[sum((v['single_factor']=='Yes')==a and (v['explicit_pairing']=='1')==b for v in graphs)for b in (True,False)]for a in (True,False)]
    check(grid==g['cross'] and sum(v['indices_verified']=='Yes'for v in graphs)==0,'D12 design criteria')
    print('Fig. 4 | Seven sets of quartiles, model/site differences and split criteria.')
    t=f['5']
    z=read(here/'Fig5A_Zhu.csv')
    temporal=r(13)
    check(len(z)==len({v['row_id']for v in z})==96,'Zhu observations')
    contexts=[x['context']for x in z if x['metric']=='accuracy']
    check(len(set(contexts))==32 and contexts==t['zhu_context'],'paired contexts')
    for i,name in enumerate(('accuracy','F1','AUROC')):
        d=[]
        for label in contexts:
            x=match(z,metric=name,context=label)
            diff=D(x['on'])-D(x['off'])
            check(diff==D(x['delta']),'Zhu value')
            if i==0:
                v=match(temporal,unit_key='RQ2-Prior-'+x['row_id'])
                check(v['screen_id']=='B1538' and v['temporal_primary']=='1' and v['task']==label and D(v['value1'])==D(x['off']) and D(v['value2'])==D(x['on']),'D13 Zhu accuracy')
            d.append(diff)
        cnt=[sum(a>0 for a in d),d.count(0),sum(a<0 for a in d)]
        check(cnt==t['zhu_summary'][i]['counts'] and d==t['zhu'][i],'Zhu comparisons')
        equal([D(exact(D(100)*n/32,1))for n in cnt],t['zhu_summary'][i]['pct'],'Zhu rounding')
        print('Fig. 7A |',name,'higher, tied, lower:',*cnt)
    check((sum(D(v['difference'])>0 for v in temporal if v['temporal_primary']=='1'),sum(v['temporal_primary']=='1'for v in temporal))==(t['n_up'],t['n_total']),'RQ2 total')
    visits=r(19)
    c=match(visits,series='paired_control',condition_A='ordered/original',condition_B='ordered/mean_draw_AUC')
    equal(vector(c,['estimate','lower','upper']),t['contrasts'][0],'fixed-model interval')
    for i,(arm,ref)in enumerate([('ordered','shuffled'),('shuffled','window_mean'),('ordered','window_mean'),('ordered','pooled_pearson')],1):
        v=match(visits,series='paired',target_arm=arm,reference_arm=ref,weighting='equal_site')
        equal(vector(v,['delta_auroc','paired_95pct_bootstrap_low','paired_95pct_bootstrap_high']),t['contrasts'][i],'AUROC contrast')
    for name,n,z0 in t['sites']:
        a=match(visits,series='fixed_site',training='ordered',site=name.replace(' ','_'))
        equal([D(a['original'])-D(a['mean_AUROC'])],[z0],'fixed site '+name)
    checks=[]
    common=match(visits,series='paired_control',condition_A='ordered/original',condition_B='')
    for arm in ('ordered','shuffled'):
        sites=[v for v in visits if v['series']=='fixed_site' and v['training']==arm]
        check(len(sites)==6,'fixed_site')
        for metric,field in [('mean_draw_AUC','mean_AUROC'),('AUC_mean_prob','AUROC_of_mean')]:
            key=arm+'/'+metric
            control=match(visits,series='paired_control',condition_A='ordered/original',condition_B=key)
            mean=sum(D(v[field])for v in sites)/6
            equal([D(common['estimate'])-mean],[control['estimate']],'independent site average')
            interval=vector(control,['estimate','lower','upper'])
            if key=='shuffled/AUC_mean_prob':
                equal(interval[:1],t['contrasts'][1][:1],'common separate-training estimate')
                interval=t['contrasts'][1]
            checks.append(interval)
    check(len(t['training_by_aggregation'])==4,'four order intervals')
    for a0,b0 in zip(checks,t['training_by_aggregation']):equal(a0,b0,'Fig 5B interval')
    check([exact(v[0],3) for v in checks]==['-0.021','-0.030','-0.033','-0.031'],'rounded order differences')
    print('Fig. 7B–D | Four training and aggregation combinations, three control contrasts and six sites.')
    ff=f['6'];data=r(14)
    for i,key in enumerate(('selected','lu_all','kong_added','matched','shared','primary')):
        subset=[x for x in data if x[key]=='1']
        per=defaultdict(list)
        for v in subset:
            a,b,c0=vector(v,['structural_pct','functional_pct','fusion_pct'])
            check(c0-max(a,b)==D(v['delta_pp']),'D14 raw scores')
            per[v['screen_id']].append(D(v['delta_pp']))
        values=[D(v['delta_pp'])for v in subset]
        equal([sum(x>0 for x in values),len(values),sum(median(v)>0 for v in per.values()),len(per),D(exact(median(values)))],ff['sets'][i],key)
    for omit in ff['sensitivity']:
        t1=[D(x['delta_pp'])for x in subset if x['screen_id']not in omit['exclude']]
        check((sum(v>0 for v in t1),len(t1))==(omit['positive'],omit['total']),'D14 omissions')
    for i,start in enumerate((39,42,45,48,32)):
        equal([D(match(data,comparison_id=f'F{j:03d}',screen_id='B0330')['delta_pp'])for j in range(start,start+3)],ff['lu'][i],'Lu')
    chen=r(17)
    six=[x for x in chen if x['delta_fixed_pp']]
    for i,k in enumerate(['strong_single_pct','fixed_edge_reference_pct']):
        ds=[D(x['accuracy_pct'])-D(x[k])for x in six]
        equal([sum(v>0 for v in ds),len(ds),median(ds)],ff['paired'][i],'D17 paired')
    equal(vector(match(six,atlas='AAL',edge='GMM'),['strong_single_pct','fixed_edge_reference_pct','accuracy_pct']),ff['aal'],'AAL references')
    print('Fig. 8 | Six analysis sets, three omissions, 15 Lu comparisons and six paired Chen configurations.')
    a=f['7'];masks=r(18)
    for i,(tx,pool)in enumerate((tx,pool)for tx in ['zero','training_site_excluded_mean']for pool in ['outside_top_k','all_strength_matched_rois']):
        for j,k in enumerate(['6','12','23','all_doses']):
            v=match(masks,series='input_gradient',intervention=tx,random_candidate_pool=pool,masked_rois=k)
            equal(vector(v,['selected_minus_random_absolute_probability_change_pp','conditional_ci_low_pp','conditional_ci_high_pp']),a['masks'][i][j],'D18 mask')
    for k,x,expected,ratio in a['ranks']:
        k=int(k)
        v=match(masks,series='uniform_reference',masked_rois=str(k))
        u=D(v['observed_same_participant_two_seed_jaccard'])
        j0=sum(D(j)*comb(k,j)*comb(116-k,k-j)/(2*k-j)for j in range(k+1))/comb(116,k)
        equal([u,j0,u/j0],[x,expected,ratio],'expected overlap')
    d=r(16)
    cross=[[sum((int(x['perturbation'])>0)==i and (int(x['refits'])>0)==j for x in d)for j in (True,False)]for i in (True,False)]
    counts=[int(x['refits']) for x in d]
    check(cross==a['cross'] and (max(counts),sum(counts))==(a['refit_max'],a['refit_total']),'explanation categories')
    classified=r(15)
    reports={v['screen_id']for v in classified}
    pert={v['screen_id']for v in classified if v['analysis_group']=='Perturbation, restriction or model fidelity'}
    repeat={v['screen_id']for v in classified if v['analysis_group']=='Resampling, folds or repeated fits'}
    check((len(classified),len(reports),len(pert),len(repeat))==(464,98,20,15),'D15 report sets')
    check(cross==[[len(pert&repeat),len(pert-repeat)],[len(repeat-pert),len(reports-(pert|repeat))]],'D15/D16 overlap')
    print('Fig. S5 | Sixteen masking estimates, three expected overlaps and the 98-report D15/D16 classification.')
if __name__=='__main__':
    if hasattr(sys.stdout, 'reconfigure'):sys.stdout.reconfigure(encoding='utf-8')
    run(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent/'Supplementary_Data')
