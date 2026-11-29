import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import rankdata

from build_features import OUT,FEATURES,digest

def main():
    sys.stdout.reconfigure(encoding="utf-8")
    results=pd.read_csv(OUT/"regional_candidate_scores.csv",low_memory=False,float_precision="round_trip")
    summary=pd.read_csv(OUT/"trait_ranking_summary.csv")
    e=pd.read_csv(OUT/"functional_gene_rankings.csv",low_memory=False)
    s=pd.read_csv(OUT/"ranking_sensitivity_analysis.csv",low_memory=False)
    check=["scenario","trait_author_code","evaluation_group_id","original_gene_id"]
    assert not results.duplicated(check).any()
    assert summary.groupby("scenario").trait_author_code.nunique().eq(23).all()
    assert results.loc[results.gene_id_v5.isna(),["B2_score","B3_score","B4_score","B5_score"]].isna().all().all()
    for _,region in results.groupby(check[:3]):
        for branch in ("B0","B1","B2_raw","B2","B3","B4_raw","B4","B5"):
            ok=region[branch+"_score"].notna()
            assert np.allclose(rankdata(-region.loc[ok,branch+"_score"]),region.loc[ok,branch+"_rank"])
    for field in ("B2","B3","B4"):
        assert all(g not in groups.split("|") for g,groups in zip(
            results.evaluation_group_id,results[field+"_positive_support_groups"].fillna("")))
    a=results[results.scenario.eq("archive_all")]
    b=results[~results.scenario.eq("archive_all")]
    pair=a.merge(b,on=check[1:],validate="one_to_one")
    assert len(pair)==len(b) and np.array_equal(pair.B0_score_x,pair.B0_score_y)
    assert e.loc[e.scenario.eq("archive_all"),["trait_id","gene_id_v5"]].drop_duplicates().shape[0]==4
    assert not e.duplicated(["trait_id","scenario","gene_id_v5","method"]).any()
    assert set(s.analysis_type)=={"exclude_low_lrt_hqtl","remove_one_support_region",
        "within_region_degree_bias","branch_complementarity","region_size_association","matched_support_null"}
    genes=pd.read_csv(FEATURES/"gene_index_coverage.csv").set_index("gene_id_v5")
    expression=np.load(FEATURES/"expression_blocks.npz")
    n=sparse.load_npz(FEATURES/"inm_binary.npz")
    g=sparse.load_npz(FEATURES/"go_idf_l2.npz")
    d=sparse.load_npz(FEATURES/"interpro_idf_l2.npz")
    def ref_scores(idx,peer):
        deg=genes.inm_degree_induced_v5.to_numpy()
        net_valid=genes.inm_available.to_numpy()
        selected=peer[net_valid[peer]]
        degree_score=None
        if net_valid[idx] and len(selected):
            weight=np.sqrt(np.maximum(1,deg[idx])*np.maximum(1,deg[selected]))
            degree_score=float(np.mean(n.getrow(idx)[:,selected].toarray().ravel()/weight))
        pair_scores=[]
        inputs=[
            ((expression["transcriptome_log1p_l2"],"transcriptome_usable"),
             (expression["translatome_log1p_l2"],"translatome_usable")),
            ((g,"go_available"),(d,"domain_available")),
        ]
        for branch in inputs:
            values=[]
            for x,flag in branch:
                cover=genes[flag].to_numpy()
                partners=peer[cover[peer]]
                if not cover[idx] or not len(partners):
                    continue
                if sparse.issparse(x):
                    values.append(float((x[partners] @ x[idx].T).mean()))
                else:
                    values.append(float(np.mean(x[partners] @ x[idx])))
            pair_scores.append(np.mean(values) if values else None)
        return [degree_score,*pair_scores]
    for trait in ("DTA","TBN","PH"):
        c=a[a.trait_author_code.eq(trait)]
        chosen=c.dropna(subset=["B2_score","B3_score","B4_score"]).sort_values("B5_rank").iloc[0]
        idx=int(genes.loc[chosen.gene_id_v5,"gene_index"])
        values=[]
        for group,peers in c.groupby("evaluation_group_id"):
            if group==chosen.evaluation_group_id:
                continue
            peer=genes.loc[peers.gene_id_v5.dropna(),"gene_index"].to_numpy(int)
            assert idx not in peer
            values.append(ref_scores(idx,peer))
        for branch,seq in zip(("B2","B3","B4"),zip(*values)):
            observed=[x for x in seq if x is not None]
            assert np.isclose(chosen[branch+"_score"],np.mean(observed),rtol=3e-6,atol=1e-9)
        print("MANUAL_REGION_MEAN_PASS",trait,chosen.gene_id_v5)
    for file in [FEATURES/"input_hashes.json",OUT/"ranking_input_hashes.json"]:
        frozen=json.loads(file.read_text(encoding="utf-8"))
        assert all(digest(Path(path))==sha for path,sha in frozen.items())
        print("INPUT_HASH_PASS",len(frozen),file)
    print("VERIFIED",len(results),len(summary),len(e),len(s))

if __name__=="__main__":
    main()

