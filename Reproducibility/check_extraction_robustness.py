"""Independent audit of the extraction sensitivity analysis. Python 3.9+, standard library.
Run with Supplementary_Data and Reproducibility/data as positional arguments.
Optional --out DIR writes CSV tables. All score calculations use decimal inputs.
"""
from pathlib import Path
from math import ceil, comb, fsum
from collections import Counter, defaultdict
from decimal import Decimal as D
from fractions import Fraction as F
from statistics import median
from itertools import accumulate
import csv, argparse

def read(p):
    with p.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))

def save(name,rows):
    if args.out is None: return
    args.out.mkdir(parents=True,exist_ok=True)
    with (args.out/(name+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def dfile(n):
    p,=args.tables.glob(f'D{n:02d}_*.csv')
    return read(p)

def equal(a,b,tol=D('0.0051')):
    assert abs(D(a)-D(b))<=tol,(a,b)

def source_check():
    # Use raw paired values, not the supplied discrepancy flag, to locate corrections.
    source=read(args.extra/'Source_check_206.csv')
    prev=Counter()
    changed=[]
    linked=0
    for r in source:
        a,b,c,d=map(D,[r[k] for k in ('pi_a_pct','pi_b_pct','source_a_pct','source_b_pct')])
        equal(d-c,r['source_delta_pp'])
        diff=(a,b)!=(c,d)
        assert diff==bool(int(r['pi_difference']))
        u=r['unit_key']
        if u in base:
            ref=base[u]
            assert ref['screen_id']==r['screen_id'] and (D(ref['value1']),D(ref['value2']))==(c,d)
            linked+=1
        prev[r['rq'],u in base]+=1
        if diff:
            changed.append(dict(candidate=r['candidate'],report=r['screen_id'],location=r['locator'],
                    task=r['source_context'],contrast=r['source_contrast'],unit_key=u,
                    old_a=a,old_b=b,corrected_a=c,corrected_b=d,old_diff=b-a,new_diff=d-c,
                    sign_flip=int((b-a)*(d-c)<0),D36=r['D36']))
    save('corrections',changed)
    n=len(source)
    print('Source register:',n,'rows,',len(set(r['screen_id']for r in source)),'reports,',linked,'linked to primary RQ2.')
    print('RQ1 sensitivity / RQ2 sensitivity / primary RQ2:',prev['RQ1',False],prev['RQ2',False],prev['RQ2',True])
    assert sum(prev.values())==206 and linked==95
    assert {r['candidate'] for r in changed}=={'A12-133','A12-144','A14-149','A14-157'}
    cells=[r for r in d36 if r['contrast_id'] in ('C103','C105')]
    assert len(cells)==2 and len({key(r,'y00')for r in cells})==1 and all(D(r['y00'])==D('72.27')for r in cells)
    print('Changed comparisons:',len(changed),'from',len(set(r['report']for r in changed)),'reports. C103 and C105 share y00.')
    def interval(k):
        # Invert the CDF via the recurrence for adjacent binomial probabilities.
        def quantile(t,target):
            l,h=0.,1.
            for _ in range(65):
                p=(l+h)/2
                mass=(1-p)**n
                cdf=mass
                for i in range(t):
                    mass*=((n-i)/(i+1))*p/(1-p)
                    cdf+=mass
                if cdf>target:l=p
                else:h=p
            return (l+h)/2
        return quantile(k-1,.975),quantile(k,.025)
    ci=[]
    for name,k in [('value',len(changed)),('sign',sum(r['sign_flip'] for r in changed))]:
        lo,hi=interval(k)
        print('Binomial reference only (nonrandom, dependent):',name,k,'/',n,f'{k/n:.4%} [{lo:.4%}, {hi:.4%}]')
        ci.append(dict(event=name,comparisons=n,changed=k,proportion=k/n,iid_reference_low=lo,iid_reference_high=hi))
    save('reference_only',ci)
    prior_values(source)


def prior_values(source):
    # Counterfactual only. Change the affected paired values back to those
    # in the candidate file and keep the selection of rows fixed.
    old={r['unit_key']:(D(r['pi_a_pct']),D(r['pi_b_pct'])) for r in source if r['pi_difference']=='1'}
    assert len(old)==4 and all(base[u]['scope']=='RQ2_primary'for u in old)
    scores={}
    for r in d36:
        for j in range(2):
            u=r[f'd{j}_RQ2_unit_key']
            if u not in old: continue
            for i in range(2):
                k=f'y{i}{j}'
                if old[u][i]!=D(r[k]):
                    z=key(r,k)
                    assert scores.setdefault(z,old[u][i])==old[u][i]
    assert len(scores)==2
    out=[]
    for prior in [True,False]:
        ds=[(old[u][1]-old[u][0]) if prior and u in old else D(r['difference'])
            for u,r in base.items() if r['scope']=='RQ2_primary']
        reuses=0
        den=num=0
        for r in d36:
            ks=('y00','y10','y01','y11')
            if prior and any(key(r,k) in scores for k in ks):reuses+=1
            a,b,c,d=[scores.get(key(r,k),D(r[k])) if prior else D(r[k]) for k in ks]
            den+=int(d>c)
            num+=int(d>c and b<a)
        row=dict(values='prior_candidate_values' if prior else 'current_ledger',
                 RQ2_positive=sum(x>0 for x in ds),n=len(ds),median_pp=median(ds),
                 changed_D36_contrasts=reuses,reversals=num,gains=den)
        print('Fixed selection:',row['values'],row['RQ2_positive'],'/',len(ds),
              'median',format(median(ds),'.3f'),'pp, reversals',num,'/',den)
        out.append(row)
    save('candidate_counterfactual',out)

def max_losses_under_cap(pairs,cap):
    # 0/1 knapsack. Unlike the random stopping rule this never exceeds cap.
    best=[0]*(cap+1)
    for m,g in pairs:
        for s in range(cap,m-1,-1):best[s]=max(best[s],best[s-m]+g)
    return best[cap]


def integrity():
    rows=[r for r in d3 if r['rq'] in {'RQ1','RQ2','RQ3'}]
    counts=Counter()
    for r in rows:
        a,b=D(r['value1']),D(r['value2'])
        assert 0<=a<=100 and 0<=b<=100
        if r['rq']=='RQ3':
            assert 0<=D(r['joint'])<=100
            x=D(r['joint'])-max(a,b)
        else:x=b-a
        equal(x,r['difference'])
        counts[r['rq']]+=1
    print('D03 arithmetic:',len(rows),*[f'{q}={counts[q]}' for q in sorted(counts)])
    sets=[('D12',d12,['delta_pp'],['difference']),('D13',d13,['value1','value2','difference'],['value1','value2','difference']),
          ('D14',d14,['structural_pct','functional_pct','fusion_pct','delta_pp'],['value1','value2','joint','difference'])]
    coverage=[]
    for name,ds,keys,refs in sets:
        linked=set()
        for r in ds:
            if name=='D12':equal(abs(D(r['delta_pp'])),r['abs_pp'])
            if name=='D13':equal(D(r['value2'])-D(r['value1']),r['difference'])
            if name=='D14':equal(D(r['fusion_pct'])-max(D(r['functional_pct']),D(r['structural_pct'])),r['delta_pp'])
            u=r['unit_key']
            if u not in base:continue
            assert u not in linked and base[u]['screen_id']==r['screen_id']
            linked.add(u)
            for k,j in zip(keys,refs):equal(r[k],base[u][j])
        rq={'D12':'RQ1','D13':'RQ2','D14':'RQ3'}[name]
        unmatched=Counter(r['scope'] for r in rows if r['rq']==rq and r['unit_key'] not in linked)
        coverage.append(dict(ledger=name,ledger_rows=len(ds),D03_rows=counts[rq],matched=len(linked),only_ledger=len(ds)-len(linked),only_D03=counts[rq]-len(linked),fields=' + '.join(keys)))
        print(f"{name}: {len(linked)}/{len(ds)} linked by unit key. D03 only: {dict(unmatched)}")
    assert sum(r['matched']for r in coverage)==1298
    save('coverage',coverage)
    both=0
    for r in d36:
        full=True
        for j in range(2):
            v,w=[D(r['y%d%d'%(i,j)]) for i in range(2)]
            equal(w-v,r['d%d_pp'%j])
            u=r[f'd{j}_RQ2_unit_key']
            if u in base:
                s=base[u]
                assert s['scope']=='RQ2_primary' and s['screen_id']==r['screen_id']
                equal(s['value1'],v)
                equal(s['value2'],w)
            else:
                assert r['screen_id']=='B1503'
                full=False
        equal(D(r['d1_pp'])-D(r['d0_pp']),r['I_pp'])
        both+=int(full)
    print('D36:',len(d36),'internally checked,',both,'with both pairs in D03.')
    assert both==108

def key(r,k):
    return (r['screen_id'],r['location'],r['task'],r[k+'_row'])

def tie_sensitivity():
    '''Examine the tied cells only, with all nonzero signs held fixed.'''
    from itertools import product
    ties={}
    for r in d36:
        for left,right in [('y00','y10'),('y01','y11')]:
            if D(r[left])==D(r[right]):
                ties[r['contrast_id']]=key(r,right)
    assert set(ties)=={'C015','C039','C043'} and len(set(ties.values()))==3

    # A small step implements a sign assumption, not an estimate of hidden digits.
    # Use the same shift wherever a source score reappears.
    step=D('0.001')
    rows=[]
    for primary,first,second in product([0,1],repeat=3):
        shifts={ties['C015']:step*primary,
                ties['C039']:-step*first,ties['C043']:-step*second}
        gains=losses=0
        for r in d36:
            a,b,c,d=[D(r[k])+shifts.get(key(r,k),0)
                     for k in ('y00','y10','y01','y11')]
            if D(r['d0_pp'])!=0:
                assert (b-a)*D(r['d0_pp'])>0
            if D(r['d1_pp'])!=0:
                assert (d-c)*D(r['d1_pp'])>0
            gains+=int(d>c)
            losses+=int(d>c and b<a)
        assert gains==110+primary and losses==17+first+second
        rows.append(dict(C015_full_gain=primary,C039_alternative_loss=first,
                         C043_alternative_loss=second,reversals=losses,
                         full_gains=gains,reversal_pct=round(100*losses/gains,6)))
    save('tie_scenarios',rows)
    print('Alternative ties C039 and C043 treated as losses: '
          f"{rows[3]['reversals']}/{rows[3]['full_gains']}. "
          f"If C015 also becomes a full gain: {rows[7]['reversals']}/{rows[7]['full_gains']}.")


def cell_check():
    # Map repetitions of a source cell into every ablation using it.
    cells={}
    links=defaultdict(list)
    vals=[]
    grids=set()
    for i,r in enumerate(d36):
        keys=[]
        for j,k in enumerate(('y00','y10','y01','y11')):
            z=key(r,k)
            v=D(r[k])*100
            assert v==int(v) and cells.setdefault(z,int(v))==v
            keys.append(z)
            links[z].append((i,j))
        assert len(set(keys))==4
        grids.add(frozenset(keys))
        a,b,c,d=(cells[z] for z in keys)
        vals.append((b-a,d-c))
        assert int(r['reversal'])==int(b<a and d>c)
    n=sum(y>0 for x,y in vals)
    g=sum(x<0<y for x,y in vals)
    assert (len(cells),len(grids),n,g)==(312,105,110,17)
    print('D36: 312 unique cells, 105 sets, 113 contrasts, baseline 17/110.')
    results=[]
    examples=[]
    bycontrast=[]
    for eps in (6,50,100):
        # Exact over the entire continuous interval: strict sign changes only
        # at integer hundredth boundaries. Check both boundaries and midpoints.
        outcomes=Counter()
        removed,created=set(),set()
        witness={}
        for z,uses in links.items():
            steps={-2*eps,0,2*eps}
            for i,j in uses:
                v=vals[i][j//2]
                kink=2*v*(1 if j%2==0 else -1)
                steps.update(q for q in (kink-1,kink,kink+1) if abs(q)<=2*eps)
            for step in sorted(steps):
                if not 0<=cells[z]*2+step<=20000:continue
                a,b=g,n
                changes=[]
                for i,j in uses:
                    x,y=vals[i]
                    xx=2*x+(-step if j==0 else step if j==1 else 0)
                    yy=2*y+(-step if j==2 else step if j==3 else 0)
                    dc=int(xx<0<yy)-int(x<0<y)
                    dn=int(yy>0)-int(y>0)
                    a+=dc
                    b+=dn
                    code=d36[i]['contrast_id']
                    if dc>0:created.add(code)
                    if dc<0:removed.add(code)
                    if dc or dn:changes.append(code)
                outcomes[a,b]+=1
                ex=witness.get((a,b))
                if not ex or (abs(step)%2,abs(step))<(abs(ex[0])%2,abs(ex[0])):
                    witness[a,b]=(step,z,changes)
        small=min(outcomes,key=lambda t:F(*t))
        large=max(outcomes,key=lambda t:F(*t))
        excounts=sorted(set(a for a,b in outcomes))
        print(f'One cell <= {eps/100:.2f} pp: counts {excounts}, shares {small[0]}/{small[1]} to {large[0]}/{large[1]}, individually removable {len(removed)}, creatable {len(created)}.')
        results.append(dict(max_pp=eps/100,min_count=min(excounts),max_count=max(excounts),min_fraction=f'{small[0]}/{small[1]}',max_fraction=f'{large[0]}/{large[1]}',min_percent=round(100*small[0]/small[1],6),max_percent=round(100*large[0]/large[1],6),removable_individually=len(removed),creatable_individually=len(created)))
        for a,b in sorted(outcomes):
            st,z,changes=witness[a,b]
            examples.append(dict(max_pp=eps/100,numerator=a,denominator=b,share=a/b,report=z[0],location=z[1],task=z[2],row=z[3],score=cells[z]/100,shift_pp=st/200,changed_flags='|'.join(changes)))
        for code in sorted(removed|created):
            bycontrast.append(dict(max_pp=eps/100,contrast=code,possible_change='remove' if code in removed else 'create'))
    save('one_cell',results)
    save('one_cell_witnesses',examples)
    save('individual_vulnerability',bycontrast)
    li=read(args.extra/'S3_B0660_TAM.csv')
    for direction in ['temporal','spatial']:
        for r in li:
            a,b,c,d=[D(r[k]) for k in ('y00_SRM_TRM','y10_SRM_TAM','y01_SCM_TRM','y11_SCM_TAM')]
            if direction=='spatial':b,c=c,b
            n+=int(d>c)
            g+=int(d>c and b<a)
        label='temporal only' if direction=='temporal' else 'temporal and spatial combined'
        assert (g,n)==((18,112) if direction=='temporal' else (19,114))
        print(f'B0660 added to D36 ({label}): {g}/{n}')


def exact_stop(group,threshold):
    # At a random-order stopping point, a specified set of j reports
    # followed by a specified final report has probability 1/(R*C(R-1,j)).
    R=len(group)
    outcomes=defaultdict(float)
    for last,freq in Counter(group).items():
        others=group.copy()
        others.remove(last)
        states=Counter({(0,0,0):1})
        for m,g in others:
            if m>=threshold: continue
            ext={}
            for (j,r,t),count in states.items():
                if r+m<threshold:
                    ext[j+1,r+m,t+g]=count
            states.update(ext)
        m,g=last
        for (j,r,t),count in states.items():
            if r+m>=threshold:
                outcomes[r+m,t+g]+=freq*count/(R*comb(R-1,j))
    assert abs(fsum(outcomes.values())-1)<1.e-10
    return outcomes

def quantile(distribution,q):
    mass=0.
    for val,p in sorted(distribution.items()):
        mass+=p
        if mass>=q-1e-12:return val
    raise RuntimeError('invalid distribution')

def group_results(q,values,rates):
    groups=defaultdict(list)
    for k,v in values:groups[k].append(v)
    by={k:(len(v),sum(x>0 for x in v))for k,v in groups.items()}
    report_gain={k:F(g,n)for k,(n,g)in by.items()}
    pairs=list(by.values())
    R=len(by)
    N=len(values)
    P=sum(g for m,g in pairs)
    med=[median(g)for g in groups.values()]
    a=sum(m>0 for m in med)
    b=sum(m<0 for m in med)
    nn=a+b
    def pvalue(z):
        return min(1.,2.*sum(comb(nn,i)for i in range(min(z,nn-z)+1))/2**nn)
    ks=next(k for k in range(a+1) if pvalue(a-k)>=.05)
    def report_tip(amounts,den):
        return next(j+1 for j,x in enumerate(accumulate(sorted(amounts,reverse=True))) if 2*(sum(amounts)-x)<=den)
    pooled=report_tip([g for n,g in pairs],N)
    equalweight=report_tip(list(report_gain.values()),R)
    rows=P-N//2
    eq=float(sum(report_gain.values())/R)
    tip=dict(question=q,pooled_positive=P,n_rows=N,pooled=P/N,mean_report_share=eq,
             changes_for_at_most_half=rows,changes_for_below_half=P-(N-1)//2,
             min_reports_pooled=pooled,min_reports_equal=equalweight,n_reports=R,positive_medians=a,
             negative_medians=b,tied_medians=R-nn,sign_p=pvalue(a),sign_flips_for_p_ge_05=ks,
             p_one_flip_before=pvalue(a-ks+1),p_at_threshold=pvalue(a-ks))
    print(f'{q}: {P}/{N}, equal reports {eq:.2%}. At most half after {rows} gains or {pooled}/{R} reports (pooled), {equalweight}/{R} (equal).')
    print(f'Signs +{a} -{b} ties {R-nn}, p={pvalue(a):.6g}. Need {ks} positive-to-negative medians: p={pvalue(a-ks+1):.5g} to {pvalue(a-ks):.5g}.')
    out=[]
    for rate in rates:
        K=ceil(rate*N)
        dist=exact_stop(pairs,K)
        hits=Counter()
        remaining=Counter()
        for (m,g),w in dist.items():
            hits[m]+=w
            remaining[P-g]+=w
        prob=fsum(pr for x,pr in remaining.items()if x>N/2)
        mean_rows=fsum(h*w for h,w in hits.items())
        lo,hi=quantile(remaining,.025),quantile(remaining,.975)
        print(f'{q} target {rate:.3%} ({K} rows). Covered {min(hits)}-{max(hits)}, mean {mean_rows:.2f}/{N} ({mean_rows/N:.1%}). Minimum {min(remaining)/N:.2%}, central 95% {lo/N:.2%}-{hi/N:.2%}. P(>half) {prob:.5%}.')
        out.append(dict(question=q,target=rate,n=N,stop_rows=K,min_if_coverage_capped_at_K=(P-max_losses_under_cap(pairs,K))/N,min_covered=min(hits),max_covered=max(hits),
                mean_covered=mean_rows,mean_covered_share=mean_rows/N,median_covered=quantile(hits,.5),
                expected_flipped=fsum((P-x)*w for x,w in remaining.items()),min_share=min(remaining)/N,
                q025=lo/N,q50=quantile(remaining,.5)/N,q975=hi/N,max_share=max(remaining)/N,
                probability_gt_half=min(1.,prob)))
    return tip,out

def bounds():
    xs=[abs(D(r['difference']))for r in d3 if r['scope']=='RQ1_graph_design']
    ys=[(r['screen_id'],D(r['difference']))for r in d3 if r['scope']=='RQ2_primary']
    zs=[(r['screen_id'],D(r['difference']))for r in d3 if r['scope'] in ('RQ3_matched_imaging','RQ3_shared_covariates')]
    assert (len(xs),len(ys),len(zs))==(833,342,71)
    n=len(xs)
    y=sum(v>0 for k,v in ys)
    z=sum(v>0 for k,v in zs)
    print('RQ1 median',format(median(xs),'.2f'),'pp. To fall below 2 pp:',n//2+1-sum(x<2 for x in xs),'rows.')
    row=[]
    for rate in (.049,.1,.2):
        i,j,k=[ceil(len(items)*rate)for items in [xs,ys,zs]]
        # Direct adversarial replacement of the largest or smallest observations.
        lo=median(sorted(xs)[:-i]+[D(0)]*i)
        up=median(sorted(xs)[i:]+[D(100)]*i)
        ymin=max(0,y-j)/len(ys)
        ymax=min(1.,(y+j)/len(ys))
        zmin=max(0,z-k)/len(zs)
        zmax=min(1.,(z+k)/len(zs))
        print(f'{rate:.3%} -> k={i}/{j}/{k}, {lo:.2f}-{up:.2f} pp, {ymin:.1%}-{ymax:.1%}, {zmin:.1%}-{zmax:.1%}')
        row.append(dict(target=rate,k_RQ1=i,k_RQ2=j,k_RQ3=k,RQ1_min=lo,RQ1_max=up,RQ2_min=ymin,RQ2_max=ymax,RQ3_min=zmin,RQ3_max=zmax))
    save('row_bounds',row)
    a,c=group_results('RQ2',ys,[.049,.1,.2])
    b,d=group_results('RQ3',zs,[.049,.1,.2])
    save('tipping',[a,b])
    save('whole_reports_exact',c+d)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('tables',type=Path)
    cli.add_argument('extra',type=Path)
    cli.add_argument('--out',type=Path)
    args=cli.parse_args()
    d3,d12,d13,d14,d36=map(dfile,(3,12,13,14,36))
    base={r['unit_key']:r for r in d3}
    assert len(base)==len(d3)
    integrity()
    source_check()
    bounds()
    cell_check()
    tie_sensitivity()
    print('Checks use the distributed ledgers and reconciliation log. No independent re-extraction or estimate of omissions.')
