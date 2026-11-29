"""QTG-Miner published SD scoring with fixed1/0.01 weights; no fitting/fusion."""
import argparse,csv,json,re,importlib.util
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import dijkstra
from scipy.stats import rankdata
ROOT=Path(__file__).resolve().parent;PROJECT=ROOT.parents[1]
PREVIOUS=PROJECT/'experiments/maizenetome_function_prediction_reproduction_v1'
NETWORK=PROJECT/'experiments/multi_trait_prediction_v1/kernel_development_INM_v1/candidate_ranking_20261125_v1/cache'

class QTGMiner:
    def __init__(self):
        spec=importlib.util.spec_from_file_location('_existing_seed_lookup',PREVIOUS/'integration_api.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
        self.lookup=m.Predictor();self.forward=self.lookup.forward;self.reverse=self.lookup.reverse
        self.nodes=np.array((NETWORK/'node_order.txt').read_text(encoding='utf-8-sig').splitlines());self.index={g:i for i,g in enumerate(self.nodes)}
        self.graph=sparse.load_npz(NETWORK/'full_binary_undirected_no_selfloops.npz').tocsr()
        assert self.graph.shape==(30966,30966) and len(self.index)==30966 and not self.graph.diagonal().any()
        self._distances={};self.coordinate=None
    def native(self,g):return self.lookup.native(g)
    def distance(self,g):
        if g not in self.index:raise ValueError('Seed outside native network: '+g)
        if g not in self._distances:
            path=ROOT/'cache'/f'distance_{g}.npy'
            if path.exists():a=np.load(path,allow_pickle=False)
            else:
                print('Computing missing fixed-rule two-hop column '+g,flush=True)
                row=dijkstra(self.graph,directed=False,unweighted=True,indices=self.index[g],limit=2)
                a=np.where(np.isfinite(row),row,3).astype(np.uint8);np.save(path,a)
            assert a.shape==(len(self.nodes),) and a[self.index[g]]==0 and np.all(a<=3)
            self._distances[g]=a
        return self._distances[g]
    def score(self,seeds):
        native=sorted(set(g for g in seeds if g in self.index))
        if not native:return None
        d=np.stack([self.distance(g) for g in native]);n1=(d==1).sum(axis=0);n2=(d==2).sum(axis=0)
        return {'seeds':native,'N1':n1,'N2':n2,'q':100*n1+n2,'D':d}
    def coordinates(self):
        if self.coordinate is None:
            p=PROJECT/'experiments/maize_multitrait_v0_3/gene_registry.csv'
            with p.open(encoding='utf-8-sig',newline='') as f:self.coordinate={r['gene_id_v5']:r for r in csv.DictReader(f)}
        return self.coordinate
    def query(self,trait=None,genes=None,exclude_genes=(),exclude_publications=(),region=None,retrieved_gene_ids=None):
        literature={};retrieval=None
        if trait is not None:
            retrieval=self.lookup.retrieve_seeds(trait,exclude_genes,exclude_publications,retrieved_gene_ids)
            if retrieval['status']!='OK':return dict(retrieval,candidates=[])
            native=[r['gene_id_v4'] for r in retrieval['seeds']];literature={r['gene_id_v4']:r['dois'] for r in retrieval['seeds']}
        else:native=[self.native(g) for g in genes or []]
        exclude={self.native(g) for g in exclude_genes};native=sorted(set(g for g in native if g and g not in exclude))
        present=sorted(set(native)&self.index.keys());missing=sorted(set(native)-set(present))
        if not present:return {'status':'INSUFFICIENT_REFERENCE_EVIDENCE','seeds':native,'missing_seeds':missing,'candidates':[]}
        s=self.score(present);q=s['q'];eligible=(q>0)&~np.isin(self.nodes,present)
        ids=[g for g in self.nodes[eligible] if g in self.forward];raw_count=int(eligible.sum())
        region_meta=None
        if region:
            match=re.fullmatch(r'(B73v5|AGPv4):(?:chr)?([^:]+):(\d+)-(\d+)',region,re.I)
            if not match:return {'status':'INVALID_REGION','reason':'Use B73v5:7:134000000-136000000; coordinate version is mandatory','candidates':[]}
            assembly,chrom,start,end=match.groups();start=int(start);end=int(end)
            if assembly.lower()!='b73v5':return {'status':'BLOCKED_AGPV4_ANNOTATION','reason':'No verified original AGPv4 coordinate annotation; no v3/v5 coordinate substitution','candidates':[]}
            if not(0<start<=end):return {'status':'INVALID_REGION','candidates':[]}
            coord=self.coordinates();kept=[]
            for g in ids:
                row=coord.get(self.forward[g],{})
                if row.get('chromosome','').lower().removeprefix('chr')==chrom.lower().removeprefix('chr') and row.get('start','').isdigit() and row.get('end','').isdigit() and int(row['start'])<=end and int(row['end'])>=start:kept.append(g)
            ids=kept;region_meta={'assembly':'B73v5','chromosome':chrom,'start':start,'end':end,'rule':'overlap gene-registry B73v5 inclusive coordinates; score computed in native graph first'}
        ix=np.array([self.index[g] for g in ids],dtype=int);values=q[ix]
        lo=rankdata(-values,method='min').astype(int) if len(values) else [];hi=rankdata(-values,method='max').astype(int) if len(values) else []
        records=[]
        for j,(g,i) in enumerate(zip(ids,ix)):
            first=[r for r,d in zip(s['seeds'],s['D'][:,i]) if d==1];second=[r for r,d in zip(s['seeds'],s['D'][:,i]) if d==2]
            records.append({'trait':retrieval['trait_id'] if retrieval else None,'gene_id_v5':self.forward[g],'original_gene_id':str(g),'reference_seeds':s['seeds'],
              'one_hop_seeds':first,'two_hop_seeds':second,'N1':int(s['N1'][i]),'N2':int(s['N2'][i]),'original_network_score':float(q[i]/100),
              'rank':int(lo[j]),'rank_min':int(lo[j]),'rank_max':int(hi[j]),'network_type':'INM_SlimIO_lowconf_original_native_AGPv4',
              'network_evidence':{'distance':'unweighted undirected shortest path','zero_or_greater_than_two_contribution':0,'source_algorithm':'TBNnetwork/sd.pl','weight1':1,'weight2':.01},
              'reference_seed_literature':literature,'mapping_status':'three_source_strict_reciprocal_one_to_one',
              'prediction_status':'potential_functional_association_not_experimental_validation'})
        records.sort(key=lambda r:(-r['original_network_score'],r['original_gene_id']))
        return {'status':'SCORED' if records else 'NO_SUPPORTED_CANDIDATE','trait':retrieval['trait_id'] if retrieval else trait,'retrieval':retrieval,
          'algorithm':'QTG-Miner public SD; not established equivalent to MaizeNetome QTGFinder','reference_seeds':s['seeds'],'missing_reference_seeds':missing,
          'native_nonseed_positive_score_count':raw_count,'strict_v5_nonseed_positive_score_count_before_region':sum(g in self.forward for g in self.nodes[eligible]),
          'candidate_count':len(records),'mapping_loss_count':raw_count-sum(g in self.forward for g in self.nodes[eligible]),'region':region_meta,
          'tie_rule':'same integer hundredths score -> same competition rank; ID order is display only','candidates':records}

def main():
    p=argparse.ArgumentParser();p.add_argument('--trait');p.add_argument('--genes',nargs='*');p.add_argument('--exclude',nargs='*',default=[]);p.add_argument('--exclude-doi',nargs='*',default=[]);p.add_argument('--region');p.add_argument('--output');a=p.parse_args()
    result=QTGMiner().query(a.trait,a.genes,a.exclude,a.exclude_doi,a.region)
    text=json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False)
    if a.output:
        path=Path(a.output).resolve()
        if not path.is_relative_to(ROOT):raise ValueError('Output must remain inside this experiment')
        if path.exists():raise FileExistsError(path)
        path.write_text(text,encoding='utf-8')
    else:print(text)
if __name__=='__main__':main()
