"""Independent, offline adapters for published MaizeNetome/INM operations.
Direct neighborhoods and module sets are unranked; no QTG score is invented.
"""
import argparse,csv,json,re
from pathlib import Path
from itertools import combinations
import numpy as np
from scipy.sparse import coo_matrix
ROOT=Path(__file__).resolve().parent

class NativeNetwork:
    def __init__(self,path):
        x=np.load(path,allow_pickle=False)
        self.nodes=x['nodes'].astype(str);self.u=x['u'];self.v=x['v'];self.w=x['w']
        self.index={g:i for i,g in enumerate(self.nodes)};n=len(self.nodes)
        a=coo_matrix((np.ones(2*len(self.u),dtype=np.uint8),(np.r_[self.u,self.v],np.r_[self.v,self.u])),shape=(n,n)).tocsr()
        a.data[:]=1;self.adj=a
    def neighbors(self,g):
        if g not in self.index:return set()
        i=self.index[g];return set(self.nodes[self.adj.indices[self.adj.indptr[i]:self.adj.indptr[i+1]]])
    def direct(self,seeds):
        present=set(seeds)&self.index.keys();selected=set()
        for g in present:selected.update(self.neighbors(g));selected.add(g)
        si=np.array([self.index[g] for g in selected],dtype=np.int32)
        induced=np.isin(self.u,si)&np.isin(self.v,si)
        seedidx=np.array([self.index[g] for g in present],dtype=np.int32)
        incident=np.isin(self.u,seedidx)|np.isin(self.v,seedidx);evidence={}
        for u,v,w in zip(self.u[incident],self.v[incident],self.w[incident]):
            a,b=self.nodes[u],self.nodes[v]
            for seed,cand in [(a,b),(b,a)]:
                if seed in present and cand not in present:evidence.setdefault(cand,[]).append({'seed':str(seed),'weight':float(w)})
        return selected,int(induced.sum()),evidence
    def pair(self,a,b):
        if a not in self.index or b not in self.index:return {'distance':None,'status':'NO_NETWORK_COVERAGE','intermediates':[]}
        if a==b:return {'distance':0,'status':'SELF','intermediates':[]}
        na=self.neighbors(a)
        if b in na:return {'distance':1,'status':'DIRECT','intermediates':[]}
        shared=(na&self.neighbors(b))-{a,b}
        if shared:return {'distance':2,'status':'ONE_INTERMEDIATE','intermediates':sorted(shared)}
        return {'distance':None,'status':'NO_PATH_WITHIN_TWO; longer/unreachable not distinguished','intermediates':[]}

class Predictor:
    def __init__(self,root=ROOT):
        self.root=Path(root);self.config=json.loads((self.root/'network_config.json').read_text(encoding='utf-8'))
        self.identity=json.loads((self.root/'cache/strict_identity.json').read_text(encoding='utf-8'))
        self.forward=self.identity['v4_to_v5'];self.reverse={v:k for k,v in self.forward.items()}
        self.kg=json.loads((self.root/'cache/functional_knowledge.json').read_text(encoding='utf-8'))
        self._loaded=None;self._network=None
    def native(self,g):
        if re.fullmatch(r'Zm00001d\d{6}',g):return g
        return self.reverse.get(g)
    def graph(self,name):
        if name not in self.config or not self.config[name].get('cache'):raise ValueError('Network unavailable: '+name)
        if self._loaded!=name:self._network=NativeNetwork(self.root/self.config[name]['cache']);self._loaded=name
        return self._network
    @staticmethod
    def normalized(text):return re.sub(r'[^a-z0-9\u4e00-\u9fff]+',' ',text.casefold()).strip()
    def retrieve_seeds(self,query,exclude_genes=(),exclude_publications=(),retrieved_gene_ids=None):
        """Frozen KG functional export; optional RAG hits never become labels."""
        q=self.normalized(query);matches=set(self.kg['aliases'].get(q,[]))
        if not matches:
            for alias,ids in self.kg['aliases'].items():
                word_match=len(alias)>3 and (' '+alias+' ') in (' '+q+' ')
                chinese_match=bool(re.search(r'[\u4e00-\u9fff]',alias)) and len(alias)>=3 and alias in q
                if word_match or chinese_match:matches.update(ids)
        if len(matches)!=1:return {'status':'AMBIGUOUS_TRAIT' if matches else 'NO_VERIFIED_TRAIT_MATCH','possible_traits':sorted(matches),'seeds':[]}
        trait=next(iter(matches));blocked=set(exclude_genes);blocked_native={self.native(g) for g in blocked};blocked_dois={x.lower().strip() for x in exclude_publications};rows=[]
        for row in self.kg['labels']:
            if row['trait_id']!=trait or not row['approved']:continue
            if row['gene_id_v5'] in blocked or row['gene_id_v4'] in blocked_native:continue
            if set(row['dois'])&blocked_dois:continue
            rows.append(row)
        return {'status':'OK' if rows else 'NO_QUALIFIED_FUNCTIONAL_SEED','trait_id':trait,'seeds':rows,
          'retrieval_mode':'frozen_KG_exact_phenotype_and_alias_lookup',
          'rag_hit_count':None if retrieved_gene_ids is None else len(set(retrieved_gene_ids)),
          'rag_admission_rule':'semantic hits alone do not admit functional seeds'}
    def query(self,genes=None,trait=None,network='slimio_lowconf',method='direct',exclude_genes=(),exclude_publications=(),region=None,retrieved_gene_ids=None):
        if method=='qtg':return {'status':'BLOCKED','reason':'Original QTG normalization, unreachable/self-distance and tie rules unavailable; no substitute formula','candidates':[]}
        if region is not None:return {'status':'BLOCKED_INTERVAL_ANNOTATION','reason':'AGPv4 coordinate annotation not verified; v3/v5 coordinates cannot filter a v4 graph','candidates':[]}
        retrieval=None;provenance={}
        if trait is not None:
            retrieval=self.retrieve_seeds(trait,exclude_genes,exclude_publications,retrieved_gene_ids)
            if retrieval['status']!='OK':return dict(retrieval,candidates=[])
            seeds=[s['gene_id_v4'] for s in retrieval['seeds']];provenance={s['gene_id_v4']:s['dois'] for s in retrieval['seeds']}
        else:seeds=[self.native(g) for g in genes or []]
        excluded={self.native(g) for g in exclude_genes};seeds=sorted(set(g for g in seeds if g and g not in excluded))
        if not seeds:return {'status':'NO_QUALIFIED_SEED','candidates':[]}
        graph=self.graph(network);covered=sorted(set(seeds)&graph.index.keys())
        if not covered:return {'status':'NO_SEED_NETWORK_COVERAGE','seed_genes':seeds,'candidates':[]}
        selected,edgecount,evidence=graph.direct(covered)
        if method=='module':
            modulepath=self.config[network].get('module')
            if not modulepath:return {'status':'BLOCKED','reason':'Original MCL membership unavailable','candidates':[]}
            selected=set();evidence={};modids=[]
            for i,line in enumerate((self.root/modulepath).read_text(encoding='utf-8').splitlines(),1):
                members=set(line.split());hit=members&set(covered)
                if hit:
                    modids.append(i);selected.update(members)
                    for g in members:evidence.setdefault(g,[]).append({'module_line':i,'module_reference_seeds':sorted(hit)})
            edgecount=None
        elif method!='direct':raise ValueError('Supported methods: direct, module, qtg; pathway uses pathway()')
        rows=[]
        for g in sorted(selected-set(seeds)):
            ev=evidence.get(g,[]);connected=sorted({v['seed'] for v in ev}) if method=='direct' else sorted(graph.neighbors(g)&set(covered))
            rows.append({'gene_id_v5':self.forward.get(g),'original_gene_id':g,'trait':retrieval['trait_id'] if retrieval else trait,
              'prediction_method':'INM_net_direct_unranked' if method=='direct' else 'author_MCL_module_membership_unranked',
              'original_score':None,'rank':None,'seed_genes':covered,'connected_seed_genes':connected,
              'network_type':network,'network_evidence':ev,
              'supporting_literature':{'reference_seed_literature':{s:provenance.get(s,[]) for s in connected}},
              'prediction_status':'METHOD_REPRODUCTION_UNRANKED_CANDIDATE; website equivalence unverified',
              'mapping_status':'strict_three_source_reciprocal_one_to_one' if g in self.forward else 'NO_STRICT_V5_TRANSFER'})
        result={'status':'METHOD_REPRODUCTION','module':method,'score_status':'NA_NO_PUBLISHED_GENE_SCORE_FOR_THIS_MODULE',
          'retrieval':retrieval,'seed_genes':seeds,'covered_seeds':covered,'missing_seeds':sorted(set(seeds)-set(covered)),
          'candidate_count':len(rows),'strict_v5_candidates':sum(r['gene_id_v5'] is not None for r in rows),
          'selected_nodes':len(selected),'induced_edge_records':edgecount,'candidates':rows,
          'warning':'Associations are hypotheses. ID display order is not a score ranking. No QTG score generated.'}
        if method=='module':result['module_lines']=modids
        return result
    def pathway(self,genes,network='interactome_highconf'):
        valid=sorted(set(g for g in [self.native(x) for x in genes] if g));graph=self.graph(network);rows=[]
        for a,b in combinations(valid,2):
            pair=graph.pair(a,b);d=pair['distance']
            rows.append(dict(source=a,target=b,network_type=network,**pair,supports_literal_less_than_2=d is not None and d<2,supports_table_1_or_2=d is not None and d<=2))
        return {'status':'PARTIAL_REPRODUCTION','rows':rows,'warning':'Supplement says distance<2; S1/help includes distance2. Both interpretations retained.'}

def main():
    p=argparse.ArgumentParser();p.add_argument('--trait');p.add_argument('--genes',nargs='*');p.add_argument('--method',default='direct',choices=['direct','module','qtg','pathway']);p.add_argument('--network',default='slimio_lowconf');p.add_argument('--exclude',nargs='*',default=[]);p.add_argument('--exclude-doi',nargs='*',default=[]);p.add_argument('--region');p.add_argument('--output')
    a=p.parse_args();api=Predictor();result=api.pathway(a.genes or [],a.network) if a.method=='pathway' else api.query(a.genes,a.trait,a.network,a.method,a.exclude,a.exclude_doi,a.region)
    text=json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False)
    if a.output:
        out=Path(a.output).resolve()
        if not out.is_relative_to(ROOT):raise ValueError('Output must remain within this experiment')
        if out.exists():raise FileExistsError('Refusing to overwrite '+str(out))
        out.write_text(text,encoding='utf-8')
    else:print(text)
if __name__=='__main__':main()
