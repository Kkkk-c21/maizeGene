"""Reuse the original INM topology and unchanged GO-BP scoring for frozen folds."""

from collections import Counter
import pickle

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import dijkstra
from scipy.stats import hypergeom, rankdata

from build_cards import old

NET = old.H/'kernel_development_INM_v1/candidate_ranking_20261125_v1/cache'
GOC = old.GO/'cache'


def load(path):
    with path.open('rb') as handle:
        return pickle.load(handle)


def ranks(scores):
    x=np.asarray(scores)
    valid=np.isfinite(x)
    rank=np.full(x.shape,np.nan)
    rank[valid]=rankdata(-x[valid],method='average')
    return rank


def rr(x, positive=False):
    x=np.asarray(x)
    accept=np.isfinite(x)&((x>0) if positive else True)
    r=ranks(x)
    return np.where(accept,1/(60+r),0.)


class Network:
    def __init__(self, crosswalk):
        self.graph=sparse.load_npz(NET/'full_binary_undirected_no_selfloops.npz').tocsr()
        names=(NET/'node_order.txt').read_text(encoding='utf-8-sig').splitlines()
        pos={g:i for i,g in enumerate(names)}
        self.v5={g:pos[v] for g,v in crosswalk.items()}
        assert len(self.v5)==25289 and len(pos)==30966 and self.graph.shape==(30966,30966)
        assert not self.graph.diagonal().any() and (self.graph!=self.graph.T).nnz==0
        degree=self.graph.getnnz(axis=1)
        self.inv=np.divide(1.,np.sqrt(degree),out=np.zeros(len(degree)),where=degree>0)
        self.distances={}

    def score(self, trait, train, test, genes):
        assert set(train).isdisjoint(test) and set(train).isdisjoint(genes) and len(train)
        nodes=np.array([self.v5[g] for g in train]);target=np.array([self.v5[g] for g in genes]);assert len(set(nodes))==len(nodes)
        if trait!='tassel_branch_number':
            signal=np.asarray(self.graph[:,nodes]@self.inv[nodes]).ravel()
            return self.inv[target]*signal[target]/len(nodes)
        needed=[i for i in nodes if i not in self.distances]
        if needed:
            x=dijkstra(self.graph,directed=False,unweighted=True,indices=needed,limit=2)
            self.distances.update({i:np.where(np.isfinite(row),row,3).astype(np.uint8) for i,row in zip(needed,x)})
        x=np.stack([self.distances[i][target] for i in nodes]);return (x==1).sum(axis=0)+.01*(x==2).sum(axis=0)


class GOBranch:
    def __init__(self, train_genes):
        self.base=load(GOC/'base.pkl');self.meta=load(GOC/'BP_metadata.pkl')
        self.ix={g:i for i,g in enumerate(self.base['genes'])}
        self.reference={g:i for i,g in enumerate(self.base['refids'])}
        self.cache=np.load(GOC/'BP_gene_to_reference_BMA.npy',mmap_mode='r',allow_pickle=False)
        self.eligible=np.flatnonzero(self.meta['eligible'])
        self.pe=sparse.load_npz(GOC/'BP_propagated.npz')[:,self.eligible].tocsr()
        self.degree=np.asarray(self.pe.sum(axis=1)).ravel()
        self.frequency=self.meta['freq'][self.eligible];self.ic=self.meta['IC'][self.eligible]
        self.extra=self.extension(sorted(g for g in train_genes if g not in self.reference and self.meta['present'][self.ix[g]]))

    def extension(self, refs):
        """Original Resnik+BMA for training reference genes absent from the historical cache."""
        if not refs:
            return {}
        m=self.meta
        A=sparse.load_npz(GOC/'BP_terminal.npz').tocsr()
        ref_rows=[self.ix[g] for g in refs]; termsets=[m['terminal'][i] for i in ref_rows]
        terms=sorted(set().union(*map(set,termsets)));pos={t:j for j,t in enumerate(terms)}
        n=len(m['terms']);u=len(terms);assert 4*u*(n+A.shape[0])<536870912
        descendants=[[] for _ in range(n)]
        for i,ancestors in enumerate(m['ancestors']):
            for a in ancestors:
                descendants[a].append(i)
        sim=np.zeros((n,u),np.float32)
        for j,t in enumerate(terms):
            for ancestor in sorted(m['ancestors'][t],key=lambda a:m['IC'][a]):
                sim[descendants[ancestor],j]=m['IC'][ancestor]
        nz=np.flatnonzero(np.diff(A.indptr)); starts=A.indptr[nz]
        best=np.zeros((A.shape[0],u),np.float32)
        for j in range(u):
            best[nz,j]=np.maximum.reduceat(sim[A.indices,j],starts)
        design=np.zeros((u,len(refs)),np.float32)
        for j,ts in enumerate(termsets):
            design[[pos[t] for t in ts],j]=1/len(ts)
        result=best@design
        denominator=np.maximum(m['gene_annotation_count'],1)
        for j,ts in enumerate(termsets):
            result[:,j]+=(A@sim[:,[pos[t] for t in ts]].max(axis=1))/denominator
        result*=.5
        assert np.isfinite(result).all() and (result>=0).all()
        for j,ts in enumerate(termsets):
            for i in (ref_rows[j],int(nz[0]),int(nz[len(nz)//2])):
                other=m['terminal'][i]
                check=np.array([[max((m['IC'][k] for k in m['ancestors'][a]&m['ancestors'][b]),default=0.) for b in ts] for a in other]);expected=.5*(check.max(axis=1).mean()+check.max(axis=0).mean())
                assert np.isclose(result[i,j],expected,atol=3e-6,rtol=3e-6),(refs[j],i,result[i,j],expected)
        return dict(zip(refs,result.T))

    def score(self, train, test, genes):
        assert set(train).isdisjoint(test)
        usable=[g for g in train if self.meta['present'][self.ix[g]]]
        idx=[self.ix[g] for g in genes]
        if not usable:
            return np.zeros(len(genes)),np.zeros(len(genes)),0
        support=np.asarray(self.pe[[self.ix[g] for g in usable]].sum(axis=0)).ravel()
        p=hypergeom.sf(support-1,self.meta['N_background'],self.frequency,len(usable))
        order=np.argsort(p);q=np.empty(len(p));q[order]=np.minimum(1,np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1])
        selected=(q<=.05)&(support>=2)
        weights=np.where(selected,-np.log10(np.maximum(q,1e-300))*self.ic,0.);norm=np.linalg.norm(weights)
        e=np.asarray(self.pe[idx]@weights).ravel()/np.sqrt(np.maximum(self.degree[idx],1))/norm if norm>0 else np.zeros(len(idx))
        columns=[(self.cache[:,self.reference[g]] if g in self.reference else self.extra[g])[idx] for g in usable]
        s=np.asarray(np.stack(columns).mean(axis=0),dtype=float)
        assert np.isfinite(e).all() and np.isfinite(s).all()
        return e,s,int(selected.sum())


def methods(semantic, network, gene_ontology):
    out={'semantic':semantic,'INM':network}
    out['semantic+INM']=np.where(np.isfinite(semantic)|np.isfinite(network),.5*rr(semantic)+.5*rr(network),np.nan)
    if gene_ontology is not None:
        e,s=gene_ontology
        go_function=.5*rr(e,positive=True)+.5*rr(s,positive=True)
        a2=np.where(np.isfinite(semantic)|(go_function>0),.5*rr(semantic)+.5*rr(go_function,positive=True),np.nan)
        out['semantic+GO']=a2
        out['semantic+GO+INM']=np.where(np.isfinite(a2)|np.isfinite(network),.5*rr(a2)+.5*rr(network),np.nan)
    return out
