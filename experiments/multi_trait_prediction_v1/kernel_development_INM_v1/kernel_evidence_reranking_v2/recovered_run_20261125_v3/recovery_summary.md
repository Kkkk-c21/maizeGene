# Expression linkage recovery completed

The prior failure was at line92: tissues=sorted(expr.end_id.unique()); assert len(tissues)==23. This was the complete filtered expression dataset, NOT a per-gene requirement. It became empty because prior lines85-88 required optional original_record_id and removed rows lacking that metadata.

Exact traced source row371671 for EVIDENCE:sekon_b7f24ea620e1e2 has only6 fields, while the header has11 fields; original_record_id and subsequent optional fields are genuinely absent. This is not a pandas type error. Explicit v5 expression key Zm00001eb238960, accepted strict original-v4 Zm00001d016207, all23 tissue records and all23 exact evidence-ID matches are present. The optional metadata check was incorrectly used as an identity join/filter.

Repair: use existing explicit v5 expression keys plus previously audited strict mapping; require exact evidence-ID match for every source record; mark missing original-v4 provenance instead of treating it as an ID mismatch. Stop if an explicitly recorded original-v4 contradicts accepted mapping (actual0 conflicts). Keep optional missing metadata visible. No fuzzy/ambiguous mapping and no fabricated values. Tissue schema23 is checked against nodes_expression.csv globally; pivot missing tissue cells remain NaN, with no per-gene23-tissue assertion.

Small check: traced gene restored23/23 rows. A naturally partial gene Zm00001eb000010 has17 observed tissues and6 missing cells, all preserved as NaN. Full eligible network expression17140 nodes /38 known seeds, function23276 nodes /59 known seeds;60/62 seeds have accepted v5 links. Partial/missing features do not remove test genes from the17 denominator. Exact old input hashes remained unchanged.

All100 saved45/17 splits completed. Network fold metrics exactly matched historical N metrics (1e-12 tolerance); no network build or propagation rerun. Functional IDF and centroid fit only45 training genes. This intentionally strengthens the prior pre-evaluation protocol, documented before computing new metrics. Final N scores and ranks read unchanged. Functional final profile uses all62 seeds; final candidates exclude all62.

Selected NF based on predeclared internal performance gate: Recall@500 gain0.113529,81/100 paired wins,AP andRecall@1000 noninferior. NE andNEF remain exploratory because expression source/sample independence is unconfirmed. No claim of independent external improvement or biological accuracy.

All30904 candidates and25229 accepted v5 candidates retained. Main file: tables/MaizeGene_kernel_candidates_v5_evidence_v2.csv. Top100/500/1000 refer to mapped subset; original-universe TopK files are separate. Missing raw expression/function scores remain blank; neutral0.5 is only a documented fusion normalization convention, not an expression imputation. Original ranks and all four scheme ranks are retained. No server, website, Neo4j, jxcgj or v1 changes.
