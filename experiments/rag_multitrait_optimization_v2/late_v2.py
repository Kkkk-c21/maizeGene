"""Evaluate token-level late chunks for deduplicated, short, source-safe contexts."""

from collections import defaultdict
import json
from hashlib import sha256
import time

import numpy as np

from prepare_v2 import OUT, old, json_in, json_out, read, sha, write
from encode_v2 import MODEL, MODEL_HASH, local, post
from evaluate_v2 import GOBranch, Network, SPACES, additional_models, cutstats, fuse, go_rr, safe_corr, summarize

LATE_MODELS=('S11_semantic_INM_RRF','S11_A2_INM_RRF')


def atom_list(row, masked=False):
    return tuple(x['text'] for x in row['strict'] if not(masked and x['source']=='expression'))


def encode_late():
    assert sha(MODEL)==MODEL_HASH
    records=[json.loads(line) for line in (OUT/'gene_chunk_recipes.jsonl').open(encoding='utf-8')]
    folds=json_in(OUT/'frozen_protocol_folds.json')
    contexts={atom_list(r) for r in records}
    if any(f['mask_expr'] for f in folds):contexts.update(atom_list(r,True) for r in records)
    contexts=sorted(contexts-{()});json_out('S11_contexts.json',contexts);key=sha(OUT/'S11_contexts.json')
    cfg=OUT/'S11_checkpoint.json';path=OUT/'S11_context_vectors.npy';count=0
    if cfg.exists():
        ck=json_in(cfg);assert ck['contexts_sha256']==key and ck['model_sha256']==MODEL_HASH
        count=ck['done'];v=np.load(path,mmap_mode='r+',allow_pickle=False)
    else:v=np.lib.format.open_memmap(path,mode='w+',dtype=np.float32,shape=(len(contexts),768))
    elapsed=time.perf_counter()
    with local('none') as (url,_):
        tau={}
        for atom in sorted(set().union(*(set(x) for x in contexts))):
            for p in (atom,' '+atom):tau[p]=post(url,'/tokenize',{'content':p,'add_special':False})['tokens']
        def aligned(ctx):
            text=' '.join(ctx);all_tokens=post(url,'/tokenize',{'content':text,'add_special':True})['tokens']
            lengths=[len(tau[(' ' if j else '')+s]) for j,s in enumerate(ctx)]
            flat=sum([tau[(' ' if j else '')+s] for j,s in enumerate(ctx)],[])
            starts=[j for j in range(len(all_tokens)-len(flat)+1) if all_tokens[j:j+len(flat)]==flat]
            assert len(starts)==1,(ctx,len(starts))
            return text,all_tokens,np.r_[starts[0],starts[0]+np.cumsum(lengths)]
        def batch_encode(items):
            plans=list(map(aligned,items))
            result=sorted(post(url,'/embeddings',{'content':[x[1] for x in plans]}),key=lambda r:r['index'])
            assert [r['index'] for r in result]==list(range(len(plans)))
            output=[]
            for r,(_, tokens, bounds) in zip(result,plans):
                z=np.array(r['embedding'],dtype=np.float32)
                assert z.shape==(len(tokens),768) and np.isfinite(z).all()
                if len(bounds)>2:
                    a=np.stack([z[lo:hi].mean(axis=0) for lo,hi in zip(bounds[:-1],bounds[1:])])
                else:a=z[bounds[0]:bounds[-1]].mean(axis=0,keepdims=True)
                norm=np.linalg.norm(a,axis=1);assert (norm>0).all()
                output.append((a/norm[:,None]).mean(axis=0))
            return output
        if count==0:
            v[:2]=batch_encode(contexts[:2]);v.flush()
            count=2
            json_out('S11_checkpoint.json',dict(contexts_sha256=key,model_sha256=MODEL_HASH,done=count,total=len(contexts)))
            print('S11 exact prefix/token and batch proof; cohort contexts',len(contexts),flush=True)
        for offset in range(count,len(contexts),6):
            xs=contexts[offset:offset+6];v[offset:offset+len(xs)]=batch_encode(xs);n=offset+len(xs)
            if (offset-count)%120==0 or n==len(contexts):
                v.flush();json_out('S11_checkpoint.json',dict(contexts_sha256=key,model_sha256=MODEL_HASH,done=n,total=len(contexts)))
                print('S11 CONTEXTS',n,'/',len(contexts),'seconds',round(time.perf_counter()-elapsed,1),flush=True)
    assert np.isfinite(v).all() and (np.linalg.norm(v,axis=1)>0).all()
    json_out('S11_receipt.json',dict(status='PASS',contexts=len(contexts),contexts_sha256=key,model_sha256=MODEL_HASH,
               bytes=path.stat().st_size,seconds=time.perf_counter()-elapsed,endpoint='native /embeddings (pooling none)',
               method='mean of normalized token-span means; original historic full context remains its own fixed vector'))


def integrate_late():
    roots=json_in(OUT/'frozen_protocol_folds.json'); ctexts=json_in(OUT/'encoding_vocabulary.json');lex={t:i for i,t in enumerate(ctexts)}
    current=np.load(OUT/'vectors.npy',mmap_mode='r',allow_pickle=False)
    contexts={tuple(v):i for i,v in enumerate(json_in(OUT/'S11_contexts.json'))}; late=np.load(OUT/'S11_context_vectors.npy',mmap_mode='r',allow_pickle=False)
    check=json_in(OUT/'S11_receipt.json');assert check['contexts']==len(contexts);assert check['contexts_sha256']==sha(OUT/'S11_contexts.json')
    db=[json.loads(line) for line in (OUT/'gene_chunk_recipes.jsonl').open(encoding='utf-8')];ids=np.array([r['gene'] for r in db]);lookup={g:i for i,g in enumerate(ids)}
    cross={r['gene_id_v5']:r['gene_id_original'] for r in read(old.COMMON)}
    common=np.isin(ids,list(cross));has_ctx=np.array([bool(atom_list(r)) for r in db])
    network=Network(cross);go=GOBranch(set().union(*(set(f['train']) for f in roots)))
    plan_ids={b:np.array([contexts.get(atom_list(r,b),-1) for r in db]) for b in {False}|{f['mask_expr'] for f in roots}}
    atoms={b:np.array([len(atom_list(r,b)) for r in db]) for b in plan_ids}
    old_card=np.asarray(np.load(old.EMB/'maize_gene_emb.npy',mmap_mode='r',allow_pickle=False));norm=np.linalg.norm(old_card,axis=1)
    query=json_in(OUT/'query_provenance.json')['queries']; groups=defaultdict(list)
    for f in roots:groups[f['trait']].append(f)
    late_names={'S11',*LATE_MODELS}
    scores=[r for r in read(OUT/'per_fold_metrics.csv') if r['method'] not in late_names]
    positives=[r for r in read(OUT/'positive_rank_bounds.csv') if r['method'] not in late_names]
    cover=[];bias=[];verify=[];sample_arrays={}
    measure={k:np.array([r['card_stats'][k] for r in db]) for k in ('length','PMIDs','evidence_ids')}
    for number_traits,(trait,variants) in enumerate(query.items(),1):
        if 'Q0' not in variants:continue
        q=current[lex[variants['Q0'][0]]];term_score=current@q;context_score=late@q
        strict_scores={k:np.where(at>=0,context_score[np.maximum(at,0)],np.nan) for k,at in plan_ids.items()}
        extra=np.array([sum(term_score[lex[x['text']]] for x in r['extra']) for r in db]);extra_n=np.array([len(r['extra']) for r in db])
        complete=(np.nan_to_num(strict_scores[False])*atoms[False]+old_card@q/norm+extra)/(atoms[False]+1+extra_n)
        for mode,base_vector in [('strict',strict_scores[False]),('full',complete)]:
            cover.append(dict(trait=trait,condition=mode,stage='chunk',method='S11',gene_n=len(ids),scored=int(np.isfinite(base_vector).sum()),
                 full_genome_coverage=float(np.isfinite(base_vector).mean()),evaluation_folds=len(groups[trait])))
            if groups[trait]:
                n=atoms[False]+(1+extra_n if mode=='full' else 0)
                bias.append(dict(trait=trait,condition=mode,stage='chunk',method='S11',finite_n=int(np.isfinite(base_vector).sum()),
                    rho_chunk_count=safe_corr(n,base_vector),rho_original_card_chars=safe_corr(measure['length'],base_vector),
                    rho_archived_PMID_title_count=safe_corr(measure['PMIDs'],base_vector),rho_card_evidence_id_count_proxy=safe_corr(measure['evidence_ids'],base_vector)))
            for f in groups[trait]:
                v=strict_scores[f['mask_expr']] if mode=='strict' else base_vector
                x=common.copy() if f['base']=='historical_inm_common' else np.ones(len(ids),bool)
                x[[lookup[g] for g in f['train']]]=False
                assert sha256('\n'.join(sorted(ids[x])).encode()).hexdigest()==f['candidate_hash']
                shared=x&common&(np.isfinite(v) if mode=='strict' and f['mask_expr'] else has_ctx)
                train_net=[g for g in f['train'] if g in cross]
                eligible=bool(train_net) and not(mode=='strict' and f['inm_source_overlap'])
                net=np.full(len(ids),np.nan)
                if eligible:
                    i=x&common
                    net[i]=network.score(trait,train_net,f['test'],ids[i])
                goe=gos=None
                if mode=='full' and eligible and f['train']:
                    goe=np.full(len(ids),np.nan);gos=goe.copy()
                    goe[x],gos[x],_=go.score(f['train'],f['test'],ids[x])
                for space,mask in zip(SPACES,(x,shared)):
                    meta=dict(cohort=f['cohort'],mode=mode,space=space,stage='chunk',method='S11',trait=trait,fold=f['fold'])
                    candidates=ids[mask];sem=v[mask]; ns=net[mask]
                    vals=[(meta,sem,'')]
                    vals.append((meta|dict(stage='model',method=LATE_MODELS[0]),fuse(sem,ns) if eligible else None,'no admissible network seed'))
                    a2=None
                    if goe is not None:
                        gfn=.5*go_rr(goe[mask],True)+.5*go_rr(gos[mask],True)
                        a2=fuse(fuse(sem,gfn,True),ns)
                    vals.append((meta|dict(stage='model',method=LATE_MODELS[1]),a2,'GO masked or no admissible network seed'))
                    for key,value,reason in vals:
                        if value is None:
                            scores.append(key|dict(status='NA',reason=reason,test_n=f['original_n']))
                            continue
                        r,pr=cutstats(value,candidates,f['test'],f['original_n'])
                        scores.append(key|dict(status='COMPUTED',reason='',**r))
                        positives.extend(key|dict(gene_id_v5=g,rank_min=lo,rank_max=hi) for g,lo,hi in pr)
                        if key['stage']=='chunk' and r['positive_scored'] and len(verify)<12 and meta['space']=='frozen_full':
                            number=len(verify)
                            verify.append(key|dict(index=number,test=f['test'],original_n=f['original_n']))
                            sample_arrays[f'{number}_genes']=candidates
                            sample_arrays[f'{number}_scores']=value
        if number_traits%25==0:
            print('Scored S11 and fixed fusion traits',number_traits,'of',len(query),flush=True)
    typed=[]
    identity={'cohort','mode','space','stage','method','trait','fold','status','reason'}
    for row in scores:
        clean={}
        for k,v in row.items():
            if k in identity or k.startswith('definite_ids'):clean[k]=v
            elif v in ('','NA',None):clean[k]=None
            elif k in ('candidates','candidate_scores','test_n','test_in_space','positive_scored'):clean[k]=int(v)
            else:clean[k]=float(v)
        if clean['status']=='COMPUTED' and clean['stage']=='model':
            key=tuple(clean[k] for k in ('cohort','mode','space','stage','trait','fold'));additional_models[key,clean['method']]=clean
        typed.append(clean)
    summarize(typed)
    write('per_fold_metrics.csv',typed);write('positive_rank_bounds.csv',positives)
    coverage=[r for r in read(OUT/'coverage_statistics.csv') if r['method']!='S11'];write('coverage_statistics.csv',coverage+cover)
    old_bias=[r for r in read(OUT/'bias_analysis.csv') if r['method']!='S11'];write('bias_analysis.csv',old_bias+bias)
    costs=[r for r in read(OUT/'computational_cost.csv') if r['step']!='late_context_encoding'];
    write('computational_cost.csv',costs+[dict(step='late_context_encoding',seconds=check['seconds'],units=check['contexts'],reused='deduplicated compact source-safe contexts',bytes=check['bytes'])])
    np.savez_compressed(OUT/'S11_verification_score_samples.npz',**sample_arrays)
    json_out('S11_verification_samples.json',verify)
    print('S11 scored',sum(r['method']=='S11' and r['status']=='COMPUTED' for r in typed),'fold-condition-space rows',flush=True)


if __name__=='__main__':
    import sys
    (integrate_late if 'score' in sys.argv[1:] else encode_late)()
