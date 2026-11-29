"""Check literature hypotheses against reference IDs and provenance, without reading scores."""
import csv
from pathlib import Path
import re
import sys
from functools import lru_cache
import joblib
import pandas as pd

from audit_evaluation import BASE,PROJECT,OUT


ROWS=[
 ("42619542","Opaque1","Zm00001eb193160","verified_B73_locus","2026 paper mapped o1-2995 and o1-tan62; v1.2 audit B73 ID","GO:0051301",
  "EMS allelism/mapping and altered subsidiary-cell division; term for review only","Earlier Opaque1 functional work; historical test ID is dispositive","https://pubmed.ncbi.nlm.nih.gov/42619542/",""),
 ("42827471","ZmEIL2","Zm00001eb111680|Zm00001eb054060","alias_collision","Local alias ZmEIL2 matches eil2 and ein1; TF description supports 111680 but B104 construct crosswalk incomplete","GO:0009414",
  "B104 two KO and two OE lines with altered drought survival; BP candidate","Earlier ZmEIL2 cloning and expression cited by this paper","https://pmc.ncbi.nlm.nih.gov/articles/PMC13630690/","https://doi.org/10.13430/j.cnki.jpgr.20220920002"),
 ("42773404","ZmSPL12","Zm00001eb233320","reference_locus_supported_construct_unconfirmed","2024 primary paper explicitly names B73v5 233320; 2026 paper cites the same research lineage; local name alone also matches not1","GO:0009414",
  "Field and glasshouse maize overexpression and mutant root responses under drought; BP candidate","SPL12 was already experimentally studied in maize; drought-pair novelty depends on sources","https://doi.org/10.1111/nph.71592","https://pmc.ncbi.nlm.nih.gov/articles/PMC11678858/"),
 ("42773404","ZmSPL12","Zm00001eb233320","reference_locus_supported_construct_unconfirmed","2024 primary paper explicitly names B73v5 233320; verify tested construct","GO:0006355",
  "DAP-seq and repression of YUC5 reporter in maize protoplasts; transcription BP candidate","Prior 2022 repression of D1 establishes earlier transcription evidence","https://doi.org/10.1111/nph.71592","https://pmc.ncbi.nlm.nih.gov/articles/PMC11678858/"),
 ("42773404","ZmYUC5","Zm00001eb306140","unique_v4_crosswalk_construct_unconfirmed","Prior primary article reports Zm00001d019527; unique local MaizeGDB crosswalk; C01 edited allele still needs assay-specific verification","GO:0009851",
  "C01 KO and auxin-related measurements support a BP candidate; exact enzyme assay not established","Prior B73v4 YUC5 reports; exact GO pair and older computational annotation need checks","https://pmc.ncbi.nlm.nih.gov/articles/PMC13669809/","https://doi.org/10.1093/jxb/erab094"),
 ("42802109","ZmLACS9","Zm00001eb195860","curated_B73_reference_construct_unconfirmed","MaizeGDB links the same 2026 paper to locus 9038712; sole B73v5 model 195860, synteny crosswalk from Zm00001d052399","GO:0009651",
  "Publisher abstract reports mutant and OE growth under salt; BP candidate; materials/construct details need full text","2023 primary study already reports this protein and heat phenotypes; salt source novelty unproved","https://doi.org/10.1071/FP26135","https://maizegdb.org/gene_center/gene/9038712"),
 ("42802109","ZmLACS9","Zm00001eb195860","curated_B73_reference_construct_unconfirmed","MaizeGDB locus 9038712 linked to this paper; synteny-derived v5 model 195860","GO:0009507",
  "2026 chloroplast phenotypes do not localize the protein; 2023 paper reports localization, verify assay","Independent 2026 CC evidence is not established; prior localization is a possible earlier source","https://doi.org/10.1071/FP26135","https://www.sciencedirect.com/science/article/pii/S2667064X23001380"),
 ("42689198","Wilty3/TUBA4","Zm00001eb215710","verified_B73_locus","2026 full text reports both v4 Zm00001d013367 and v5 215710; local MaizeGDB crosswalk matches","GO:0010089",
  "Mo17-origin E196K mapping and vascular bundle histochemistry; xylem-development BP scope needs curator check","Same E196K as previously cloned Dos1; 2026 paper relies on 2024 functional transgene validation; PF00091 is domain evidence","https://pmc.ncbi.nlm.nih.gov/articles/PMC13537293/",""),
 ("42621114","dizzy1","","unresolved_causal_gene","BonnMu F2 mutant mapped to a broad chr2 interval without one causal gene","",
  "Primary mutant physiology and expression support locus study only","No gene-level GO row can be registered","https://pubmed.ncbi.nlm.nih.gov/42621114/",""),
 ("31548423","se1","Zm00001eb115450","verified_B73_locus","Prior GOA GPI and v4 Zm00001d007657 cross-reference","GO:0009960",
  "Old GOA IMP row; W822G near-isogenic lines/RNAi support kernel phenotype and carbohydrate metabolism; exact GO process pending","2019 paper; old graph lacks per-record PMIDs","https://doi.org/10.1073/pnas.1902747116",""),
]


def records(path):
    with path.open(encoding="utf-8-sig",newline="") as s:
        yield from csv.DictReader(s)


def main():
    old=BASE.parent/"run_20261109_snapshot_proxy"
    history={role:{r["gene_id"] for r in records(old/f"splits/{role}_gene_ids.csv")}
             for role in ("train","validation","test")}
    pilot=[r for r in records(BASE.parent/"external_goa_pilot/independent_test_eligibility.csv") if r["eligible"].lower()=="true"]
    history["GOA_pilot"]={r["gene_id"] for r in pilot}
    pilot_pmids={p for r in pilot for p in re.findall(r"\d+",r["PMID"])}
    terms={r["GO_id"]:r for r in records(old/"data/term_catalog.csv")}
    vocab={r["GO_id"] for r in records(BASE/"evaluation/fold_vocabulary.csv")}
    # Read audited provenance for proposed pairs only. The prior trace source
    # already excluded the ordinary historical test ID roster.
    proposed={(g,t) for _,_,gs,_,_,t,*_ in ROWS for g in gs.split("|") if g and t and g not in history["test"]}
    candidate_genes={g for g,_ in proposed}
    sys.path.insert(0,str(BASE.parent/"src"))
    from prepare_labels import read_ontology
    from audit_evaluation import digest
    import json
    spec=json.loads((old/"data/manifest.json").read_text(encoding="utf-8"))["inputs"]["ontology"]
    ontology_path=Path(spec["path"])
    assert digest(ontology_path)==spec["sha256"]
    _,alternate,parents,_=read_ontology(ontology_path)

    @lru_cache(None)
    def ancestors(term):
        pending=list(parents.get(term,()))
        seen=set()
        while pending:
            parent=pending.pop()
            if parent not in seen:
                seen.add(parent)
                pending.extend(parents.get(parent,()))
        return seen

    bundle=joblib.load(BASE/"audit/feature_bundle.joblib")
    gene_idx={gene:i for i,gene in enumerate(bundle["genes"])}
    historic_ids=set.union(*history.values())
    historical_components={
        key:{bundle["groups"][key][gene_idx[g]] for g in historic_ids}
        for key in ("pan","ortholog","joint")
    }
    prior_trace=Path("C:/Users/21186/Documents/Codex/2026-11-09/files-pasted-by-the-user-v1/outputs/go_source_trace_v1.1/go_annotation_provenance.csv")
    graph=set()
    computed=set()
    domain=set()
    derived_ancestors=set()
    sources={}
    for row in records(prior_trace):
        gene,term=row["gene_id"],row["go_id"]
        if gene in candidate_genes and row["evidence_class"] in {"computational_domain","phylogenetic_or_homology"}:
            derived_ancestors.update((gene,a) for a in ancestors(alternate.get(term,term)) if (gene,a) in proposed)
        pair=gene,term
        if pair not in proposed:
            continue
        if row["v1_graph_pair_present"].lower()=="true":
            graph.add(pair)
        if row["pannzer_exact_pair_present"].lower()=="true" or row["evidence_class"]=="phylogenetic_or_homology":
            computed.add(pair)
        if row["goa_domain_pair_present"].lower()=="true" or row["evidence_class"]=="computational_domain":
            domain.add(pair)
        sources.setdefault(pair,set()).add(row["annotation_source"])
    archive=list(records(BASE/"validation/experimental_go_annotations.csv"))
    output=[]
    for pmid,gene,gs,mapping,basis,go,experiment,risk,url,identity_url in ROWS:
        ids=set(filter(None,gs.split("|")))
        membership=[f"{g}:{role}" for role,items in history.items() for g in sorted(ids & items)]
        overlaps=[f"{g}:{','.join(sorted(sources.get((g,go),set())))}" for g in sorted(ids) if (g,go) in sources]
        official=[r for r in archive if "PMID:"+pmid in r["PMID"].split("|") and r["GO_id"]==go and r["gene_id"] in ids]
        if not gs:
            status="EXCLUDED_UNRESOLVED_GENE"
        elif ids & (history["test"]|history["train"]|history["validation"]|history["GOA_pilot"]) and len(ids)==1:
            status="EXCLUDED_HISTORICAL_GENE"
        else:
            status="SOURCE_INDEPENDENCE_UNVERIFIABLE"
        output.append(dict(PMID=pmid,gene_symbol=gene,B73_v5_candidates=gs,mapping_status=mapping,mapping_basis=basis,
                           draft_GO_ID=go,namespace=terms.get(go,{}).get("namespace",""),
                           ontology_term=terms.get(go,{}).get("GO_name",""),term_observed_in_dev_fold_vocab=go in vocab,
                           archived_official_exact_record="|".join(f"{r['evidence_code']}:{r['record_id']}" for r in official),
                           experimental_evidence=experiment,historical_membership="|".join(membership),
                           previously_used_pilot_pmid=pmid in pilot_pmids,
                           old_graph_exact_pair="|".join(g for g in sorted(ids) if (g,go) in graph),
                           old_computed_exact_pair="|".join(g for g in sorted(ids) if (g,go) in computed),
                           old_domain_exact_pair="|".join(g for g in sorted(ids) if (g,go) in domain),
                           possible_computed_ancestor="|".join(g for g in sorted(ids) if (g,go) in derived_ancestors),
                           shared_historical_family="|".join(f"{g}:{key}" for g in sorted(ids-historic_ids)
                               for key,components in historical_components.items()
                               if bundle["groups"][key][gene_idx[g]] in components),
                           audited_pair_sources="|".join(overlaps),source_independence_reason=risk,
                           candidate_status=status,strict_independent=False,primary_source=url,mapping_or_prior_source=identity_url))
    df=pd.DataFrame(output)
    df.to_csv(OUT/"independent_candidate_review.csv",index=False,encoding="utf-8-sig")
    print(df[["gene_symbol","B73_v5_candidates","draft_GO_ID","historical_membership","old_graph_exact_pair",
              "old_computed_exact_pair","old_domain_exact_pair","candidate_status"]].to_string(index=False))


if __name__=="__main__":
    main()

