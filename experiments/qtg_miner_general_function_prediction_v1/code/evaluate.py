"""Frozen-fold evaluation of the published SD score; no retraining or fusion."""
import json,sys,math,hashlib
from pathlib import Path
from collections import defaultdict,Counter
import numpy as np
O=Path(__file__).resolve().parents[1];sys.path[:0]=[str(O),str(O/'code')]
from prepare import P,E,H,T,V2,read,save,js,sha
from integration_api import QTGMiner
CUTS=[('50',50),('100',100),('500',500),('1000',1000)]+[(f'{p}pct',p/100) for p in [1,5,10,20,30]]
METHOD='QTG_Miner_SD_lowconf'

def calculate(fold,model,genes,space,score):
    ids=genes.copy();universe=set(ids);lookup={g:i for i,g in enumerate(ids)}
    native=np.array([model.index.get(model.reverse.get(g,''),-1) for g in ids]);covered=native>=0
    q=np.zeros(len(ids),dtype=np.int32);n1=q.copy();n2=q.copy()
    q[covered]=score['q'][native[covered]];n1[covered]=score['N1'][native[covered]];n2[covered]=score['N2'][native[covered]]
    support=q>0;direct=n1>0;test=fold['test'];den=fold['original_n'];present=sum(g in universe for g in test)
    assert len(ids)==len(universe) and not universe&set(fold['train']) and set(fold['train']).isdisjoint(test) and den>=len(test)
    values=np.sort(q[support]);n=len(ids);ns=len(values);harmonic=np.r_[0.,np.cumsum(1/np.arange(1,ns+1))]
    positive=[];rrsum=0.;hits={label:0. for label,k in CUTS};definite={label:0 for label,k in CUTS};possible={label:0 for label,k in CUTS}
    c1=0;c2=0;test_covered=0
    for g in test:
        i=lookup.get(g);lo=hi=None;value=None
        if i is None:status='OUTSIDE_THIS_CANDIDATE_SPACE'
        elif g not in model.reverse:status='NO_STRICT_V4_MAPPING'
        elif not covered[i]:status='OUTSIDE_NATIVE_NETWORK'
        elif q[i]<=0:status='NO_NETWORK_SUPPORT'
        else:
            status='SCORED';value=int(q[i]);lo=ns-int(np.searchsorted(values,value,side='right'))+1;hi=ns-int(np.searchsorted(values,value,side='left'))
            rrsum+=(harmonic[hi]-harmonic[lo-1])/(hi-lo+1);c2+=1;c1+=int(n1[i]>0)
        if i is not None and covered[i]:test_covered+=1
        row=dict(method=METHOD,trait=fold['trait'],fold=fold['fold'],cohort=fold['cohort'],space=space,gene_id_v5=g,original_gene_id=model.reverse.get(g),original_test_denominator=den,status=status,N1=int(n1[i]) if i is not None and covered[i] else None,N2=int(n2[i]) if i is not None and covered[i] else None,score=value/100 if value is not None else None,rank_min=lo,rank_max=hi)
        for label,k in CUTS:
            budget=max(1,int(math.floor(k*n))) if isinstance(k,float) else k
            expected=0 if lo is None else min(1.,max(0.,(budget-lo+1)/(hi-lo+1)))
            sure=lo is not None and hi<=budget;may=lo is not None and lo<=budget
            hits[label]+=expected;definite[label]+=sure;possible[label]+=may
            row['expected_hit@'+label]=expected;row['definite_hit@'+label]=int(sure);row['possible_hit@'+label]=int(may)
        positive.append(row)
    result=dict(method=METHOD,trait=fold['trait'],fold=fold['fold'],cohort=fold['cohort'],space=space,status='COMPUTED',original_test_denominator=den,test_ids_observed=len(test),test_in_space=present,candidates=n,strict_native_covered_candidates=int(covered.sum()),score_coverage=float(covered.mean()) if n else None,
      positive_score_candidates=ns,first_hop_candidates=int(direct.sum()),first_hop_candidate_fraction_full44303=float(direct.sum()/44303),two_hop_candidate_fraction_full44303=ns/44303,first_hop_test_hits=c1,two_hop_test_hits=c2,
      first_hop_Recall=c1/den,two_hop_candidate_Recall=c2/den,strict_network_test_coverage=test_covered/den,theoretical_mapping_network_recall_ceiling=test_covered/den,
      first_hop_random_expected_Recall=(direct.sum()/n*present/den) if n else None,two_hop_random_expected_Recall=(ns/n*present/den) if n else None,MRR=rrsum/den,
      reference_seed_count=len(score['seeds']),raw_frozen_train_count=len(fold['train']),seed_native_ids=score['seeds'],candidate_hash=hashlib.sha256('\n'.join(sorted(ids)).encode()).hexdigest())
    result['first_hop_enrichment']=result['first_hop_Recall']/result['first_hop_random_expected_Recall'] if result['first_hop_random_expected_Recall'] else None
    result['two_hop_enrichment']=result['two_hop_candidate_Recall']/result['two_hop_random_expected_Recall'] if result['two_hop_random_expected_Recall'] else None
    for label,k in CUTS:
        budget=max(1,int(math.floor(k*n))) if isinstance(k,float) else k;actual=min(budget,ns);random=actual/n*present/den if n else 0
        result['budget@'+label]=budget;result['actual_budget@'+label]=actual;result['Recall@'+label]=hits[label]/den;result['Recall_in_space@'+label]=hits[label]/present if present else None
        result['expected_hits@'+label]=hits[label];result['definite_hits@'+label]=definite[label];result['possible_hits@'+label]=possible[label];result['random_Recall@'+label]=random;result['enrichment@'+label]=hits[label]/den/random if random else None
    return result,positive

def main():
    pilot='--pilot' in sys.argv;model=QTGMiner();folds=json.loads((V2/'frozen_protocol_folds.json').read_text(encoding='utf-8'))
    history=[r for r in read(V2/'per_fold_metrics.csv') if r['mode']=='strict' and r['space']=='frozen_full' and r['stage']=='model' and r['method'] in ['INM_only','S11_semantic_INM_RRF']]
    baseline={(r['trait'],r['fold'],r['method']):r for r in history};eligible={(r['trait'],r['fold']) for r in history if r['method']=='INM_only' and r['status']=='COMPUTED'}
    if pilot:
        folds=[next(f for f in folds if f['trait']==trait and (f['trait'],f['fold']) in eligible) for trait in ['kernel_development','tassel_branch_number','days_to_anthesis']]
    else:folds.sort(key=lambda f:(f['cohort']!='v03_source_grouped_exploratory',f['trait'],f['fold']))
    with (E/'maize_multitrait_v0_3/gene_registry.csv').open(encoding='utf-8-sig',newline='') as f:
        import csv
        genes=np.array([r['gene_id_v5'] for r in csv.DictReader(f)])
    assert len(genes)==len(set(genes))==44303
    legacy=read(P/'collaboration/MaizeGene_24Traits_Prediction_Base_v1/data/id_mapping/strict_common_identity_25289.csv');old_cross={r['gene_id_v5']:r['gene_id_original'] for r in legacy};assert len(old_cross)==25289
    manifest=[];metrics=[];positives=[];comparison=[]
    for number,f in enumerate(folds,1):
        key=(f['trait'],f['fold']);assert len(f['test'])==len(set(f['test'])) and not set(f['train'])&set(f['test'])
        train=sorted(set(model.native(g) for g in f['train'] if model.native(g) in model.index));old_train={old_cross[g] for g in f['train'] if g in old_cross}
        for role in ['train','test']:
            for g in f[role]:manifest.append(dict(trait=f['trait'],fold=f['fold'],cohort=f['cohort'],role=role,gene_id_v5=g,original_gene_id=model.native(g),native_network_covered=model.native(g) in model.index,mapping_status='strict_three_source' if g in model.reverse else 'NO_STRICT_MAPPING',frozen_original_n=f['original_n'],source_keys=f.get('source_keys',[]),original_source_overlap=f['inm_source_overlap']))
        if key not in eligible or not train:
            reason='source_overlap' if f['inm_source_overlap'] else 'no_network_reference_seed' if not train else 'historical_network_arm_unavailable'
            metrics.append(dict(method=METHOD,trait=f['trait'],fold=f['fold'],cohort=f['cohort'],space='all',status='NA',reason=reason,original_test_denominator=f['original_n'],raw_frozen_train_count=len(f['train']),reference_seed_count=len(train)));continue
        print('Fold',number,'/',len(folds),f['trait'],f['fold'],'native seeds',len(train),flush=True)
        cachekey=hashlib.sha256(json.dumps(f,sort_keys=True).encode()).hexdigest()[:20];path=O/'cache'/f'fold_{cachekey}.npz'
        if path.exists():
            z=np.load(path,allow_pickle=False);assert z['seeds'].tolist()==train;s={'seeds':train,'N1':z['N1'],'N2':z['N2'],'q':z['q']}
        else:
            s=model.score(train);np.savez_compressed(path,N1=s['N1'],N2=s['N2'],q=s['q'],seeds=np.array(train))
        full=~np.isin(genes,f['train']);common=np.array([g in model.reverse and model.reverse[g] in model.index for g in genes])
        frozen=np.array([g in old_cross for g in genes]) if f['base']=='historical_inm_common' else np.ones(len(genes),bool);frozen&=full
        assert hashlib.sha256('\n'.join(sorted(genes[frozen])).encode()).hexdigest()==f['candidate_hash']
        for space,mask in [('full_v5',full),('network_strict_v5',full&common),('historical_frozen',frozen)]:
            row,pos=calculate(f,model,genes[mask],space,s);row['original_seed_mapping_unchanged']=set(train)==old_train
            metrics.append(row);positives.extend(pos)
            if space!='historical_frozen':continue
            for name in ['INM_only','S11_semantic_INM_RRF']:
                previous=baseline.get((f['trait'],f['fold'],name));valid=bool(previous and previous['status']=='COMPUTED' and int(previous['candidates'])==row['candidates'] and int(previous['test_n'])==f['original_n'] and set(train)==old_train)
                for k in [50,100,500,1000]:
                    old=float(previous['Recall@'+str(k)]) if previous and previous['status']=='COMPUTED' else None;new=row['Recall@'+str(k)]
                    comparison.append(dict(trait=f['trait'],fold=f['fold'],cohort=f['cohort'],space=space,baseline_method=name,network_version='historical lowconf; not highconf',K=k,status='COMPARABLE_FIXED_SPLIT' if valid else 'SEED_MAPPING_OR_UNIVERSE_MISMATCH',baseline_Recall=old,QTG_Recall=new,paired_difference=new-old if valid else None,result='IMPROVED' if valid and new-old>1e-12 else 'DECLINED' if valid and new-old< -1e-12 else 'TIED' if valid else 'NA',candidates=row['candidates'],original_test_denominator=f['original_n'],reference_seed_count=len(train),original_seed_count=len(old_train),reason='current conservative mapping is not silently replaced by older25289 identity'))
        # Checkpoint the exported tables every completed fold; no silent skips.
        prefix='pilot_' if pilot else ''
        if number%10==0 or number==len(folds):save(prefix+'per_fold_metrics.csv',metrics);save(prefix+'positive_rank_bounds.csv',positives);save(prefix+'seed_manifest.csv',manifest)
    prefix='pilot_' if pilot else ''
    save(prefix+'per_fold_metrics.csv',metrics);save(prefix+'positive_rank_bounds.csv',positives);save(prefix+'seed_manifest.csv',manifest)
    comparison.append(dict(baseline_method='INM_highconf',status='NA_NO_MATCHED_HIGHCONF_CACHE',reason='V2 actual fixed_branches.py reads lowconf full graph; no new highconf method invented or mislabeled'))
    save(prefix+'method_comparison.csv',comparison)
    grouped=defaultdict(list)
    for r in metrics:
        if r['status']=='COMPUTED':grouped[r['cohort'],r['trait'],r['space']].append(r)
    summary=[]
    for (cohort,trait,space),rr in grouped.items():
        den=sum(r['original_test_denominator'] for r in rr);row=dict(method=METHOD,cohort=cohort,trait=trait,space=space,folds=len(rr),test_appearances=den,mean_candidates=float(np.mean([r['candidates'] for r in rr])),mean_reference_seeds=float(np.mean([r['reference_seed_count'] for r in rr])),first_hop_Recall=float(np.mean([r['first_hop_Recall'] for r in rr])),two_hop_candidate_Recall=float(np.mean([r['two_hop_candidate_Recall'] for r in rr])),mean_first_hop_candidate_count=float(np.mean([r['first_hop_candidates'] for r in rr])),mean_two_hop_candidate_count=float(np.mean([r['positive_score_candidates'] for r in rr])),MRR=float(np.mean([r['MRR'] for r in rr])),mean_network_test_coverage=float(np.mean([r['strict_network_test_coverage'] for r in rr])))
        pp=[p for p in positives if p['cohort']==cohort and p['trait']==trait and p['space']==space]
        row['independent_test_gene_count']=len({p['gene_id_v5'] for p in pp})
        for label,k in CUTS:
            vals=[r['Recall@'+label] for r in rr];row['Recall@'+label]=float(np.mean(vals));row['SD@'+label]=float(np.std(vals,ddof=1)) if len(vals)>1 else None;row['micro_Recall@'+label]=sum(r['expected_hits@'+label] for r in rr)/den
            row['distinct_definite_genes@'+label]=len({p['gene_id_v5'] for p in pp if p['definite_hit@'+label]});row['distinct_possible_genes@'+label]=len({p['gene_id_v5'] for p in pp if p['possible_hit@'+label]})
        summary.append(row)
    save(prefix+'trait_metrics.csv',summary)
    for r in read(O/'source_manifest.csv'):assert sha(r['path'])==r['sha256']
    js(prefix+'evaluation_verification.json',{'status':'PASS','fold_records':len(folds),'eligible_fold_count':len({(r['trait'],r['fold']) for r in metrics if r['status']=='COMPUTED'}),'computed_space_rows':sum(r['status']=='COMPUTED' for r in metrics),'NA_folds':sum(r['status']=='NA' for r in metrics),'positive_rank_rows':len(positives),'zero_score_policy':'unranked; no tie mass for no-evidence genes','weights':[1,.01],'full_genome':44303,'new_fusions':0,'new_trainings':0,'historical_hashes_unchanged':True})
    print('EVALUATION_COMPLETE',json.dumps({'pilot':pilot,'eligible_folds':len({(r['trait'],r['fold']) for r in metrics if r['status']=='COMPUTED'}),'spaces':len(grouped),'paired_rows':sum(r.get('status')=='COMPARABLE_FIXED_SPLIT' for r in comparison)}),flush=True)
if __name__=='__main__':main()
