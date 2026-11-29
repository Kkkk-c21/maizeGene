from pathlib import Path
import csv, json, shutil, sys
from collections import Counter, defaultdict
from hashlib import file_digest

root=Path(sys.argv[1])
raw=root/"screening_raw"
def read(p):
    with p.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))
def write(name,rows,cols=None):
    with (root/name).open("x",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fieldnames=cols or list(rows[0]))
        w.writeheader()
        w.writerows(rows)
def sha(p):
    with p.open("rb") as f:
        return file_digest(f,"sha256").hexdigest()

source=[
("GOA local GAF","https://geneontology.org/docs/download-go-annotations/downloads/","PARSED","GOA_prior_2026-07-28","771 experimental records; cached pre-freeze export"),
("GOA local GPI","https://geneontology.org/docs/download-go-annotations/downloads/","PARSED","GOA_prior_2026-07-28","cross-references only; not evidence of GO function"),
("GOA current GAF","https://current.geneontology.org/annotations/gaf/MAIZE-uniprot.gaf.gz","UNAVAILABLE","current_gaf.gz.network.log","TLS handshake failure after initial DNS failure"),
("GOA current GPI","https://current.geneontology.org/annotations/gpi/MAIZE-uniprot.gpi.gz","UNAVAILABLE","current_gpi.gz.network.log","TLS handshake failure after initial DNS failure"),
("RefSeq B73 v5","https://www.ncbi.nlm.nih.gov/refseq/annotation_euk/Zea_mays/GCF_902167145.1-RS_2025_02/","METADATA_ONLY","refseq_gaf.gz.network.log","release verified; download TLS handshake failed"),
("MaizeGDB official","https://download.maizegdb.org/Zm-B73-REFERENCE-NAM-5.0/","METADATA_ONLY","prior source inventory","local MaizeGDB aggregate and native UniProt table lack relation-level PMID/experimental provenance"),
("MaizeGDB se1","https://maizegdb.org/gene_center/gene/Zm00001eb115450","REVIEWED","se1 record","historical v5 crosswalk marked inferred by synteny; same accession supported by GPI"),
("Europe PMC recent search","https://www.ebi.ac.uk/europepmc/webservices/rest/search","UNAVAILABLE","recent_europepmc.json.network.log","bounded direct API search failed TLS handshake; indexed targeted searches checked"),
("PubMed and publishers","https://pubmed.ncbi.nlm.nih.gov/","REVIEWED","paper_review.csv","6 recent leads dated after local GOA snapshot; exact GO relations not curated or validated"),
]
write("source_inventory.csv",[dict(zip(("source","url","status","artifact_or_release","finding"),v)) for v in source])
ann=read(raw/"experimental_source_records.csv")
by_gene=defaultdict(set)
for a in ann:
    if a["gene_id"] and a["original_gene_id"]:
        by_gene[a["gene_id"]].add(a["original_gene_id"])
for a in ann:
    a["mapping_review_status"] = ("historical_test_redacted" if a["primary_exclusion"]=="historical_test_gene" else
        "conflicting_or_one_to_many" if "non_unique_B73_v5_mapping" in a["exclusion_reasons"].split("|") else
        "unmapped" if not a["gene_id"] else
        "multiple_source_products_map_to_one_B73_gene" if len(by_gene[a["gene_id"]])>1 else "unique_B73_target")
    a["source_independence_status"]="SOURCE_INDEPENDENCE_UNVERIFIABLE"
    if a["record_id"]=="GOA_prior_2026-07-28:8263":
        a["experimental_material"]="W822Gse/W822GSe near-isogenic maize and RNAi maize; exact GO process remains under review"
write("experimental_go_annotations.csv",ann)
write("mapping_review.csv",[a for a in ann if a["mapping_review_status"] in
                           {"conflicting_or_one_to_many","multiple_source_products_map_to_one_B73_gene"}])
relations=read(raw/"candidate_relations.csv")
for r in relations:
    r["source_independence_status"]="SOURCE_INDEPENDENCE_UNVERIFIABLE"
    if r["gene_id"]=="Zm00001eb115450" and r["GO_id"]=="GO:0009960":
        r["experimental_material"]="W822Gse/W822GSe near-isogenic maize and RNAi maize"
        r["independence_decision"]="manual_review_only"
write("screened_relations.csv",relations)
manual=[r for r in relations if r["independence_decision"]=="manual_review_only"]
write("source_independence_unverifiable.csv",manual)
write("independent_candidates.csv",[],["gene_id","GO_id","namespace","PMID","evidence_code","family_group",
                                      "independence_status","source_record_id","experimental_material"])
review=read(raw/"paper_review_queue.csv")
for row in review:
    row["verified_publication_date"]="2019-09-23" if row["PMID"]=="PMID:31548423" else ""
    row["paper_title"]="Maize sugary enhancer1 (se1) is a gene affecting endosperm starch metabolism" if row["PMID"]=="PMID:31548423" else ""
    row["confirmed_experimental_material"]="W822Gse/W822GSe near-isogenic maize and RNAi maize" if row["PMID"]=="PMID:31548423" else ""
    row["verified_result"]="se1 deletion/knockdown changes kernel phenotype and carbohydrate metabolism in a su1-ref background" if row["PMID"]=="PMID:31548423" else ""
    row["review_status"]="SOURCE_INDEPENDENCE_UNVERIFIABLE" if row["PMID"]=="PMID:31548423" else "OUTSIDE_FROZEN_VOCABULARY"
write("paper_review.csv",review)
leads=[
("42619542","2026-09-01","issue","Recessive antimorph alleles reveal novel functions of the Opaque1 myosin XI in maize","Opaque1","Zm00001eb193160","EMS-derived o1-2995 and o1-tan62 maize","Mapping/allelism tests and mutant architecture and cell division phenotypes","EXCLUDED_HISTORICAL_TEST_GENE","Ordinary ID list only; gene was also characterized before 2026","https://pmc.ncbi.nlm.nih.gov/articles/PMC13579333/"),
("42827471","2026-09-18","online","ZmEIL2 positively regulates drought tolerance in maize by modulating stomatal movement, hormonal homeostasis, and antioxidant defense","ZmEIL2","","B104 WT and OE1/OE3 and KO3/KO4 maize lines","Maize knockout and overexpression alter drought response and survival","SOURCE_INDEPENDENCE_UNVERIFIABLE","Exact experimental sequence-to-B73 mapping and exact GO annotation unavailable; authors cite 2023 cloning and stress-expression work","https://doi.org/10.3389/fpls.2026.1946405"),
("42773404","2026-11","issue","Coordination of drought-adaptive root growth plasticity through auxin homeostasis by the ZmSPL12–ZmYUC5 module in maize","ZmSPL12;ZmYUC5","","Maize transgenic lines; C01 ZmYUC5 knockout","Maize perturbation and auxin assays support role in root drought response","SOURCE_INDEPENDENCE_UNVERIFIABLE","Exact B73 crosswalk and term-level curation pending","https://doi.org/10.1111/nph.71592"),
("42802109","2026-09-28","online","Lipidomic and transcriptomic analyses reveal that the gene ZmLACS9 enhances salt stress tolerance by regulating chloroplast lipid metabolism and maintaining photosynthetic performance in maize","ZmLACS9","","Maize mutant and overexpression lines per abstract","Loss and gain of function alter growth under salt stress","SOURCE_INDEPENDENCE_UNVERIFIABLE","Exact materials, B73 crosswalk and term-level curation pending","https://doi.org/10.1071/fp26135"),
("","2026-09-02","online","Zea mays Drought-Overly Sensitive1/TUBA4 Is Wilty3, and Transcriptome Co-Expression Analysis of Shoot Meristem Mutant Tissues Reveals Wilty2/TUB6:Wi3 Interactions Associated With Stem Vascular Bundle Development","ZmDOS1;TUBA4","","EMS-induced Wilty maize; Mo17 origin proposed for Wi3","Bulk segregant sequencing links Wi3 to alpha-tubulin4 and mutant vascular phenotypes","SOURCE_INDEPENDENCE_UNVERIFIABLE","Exact B73 crosswalk and term-level curation pending; phenotype and co-expression have different evidentiary scope","https://doi.org/10.1002/pld3.70189"),
("","2026-08-05","online","dizzy1 coordinates shoot and root development, constitutive stress responses, and phytohormone signaling in maize","diz1","","BonnMu F2 family 1-A-0328","Root and shoot mutant phenotypes; mapping interval remains approximately 52 Mb","EXCLUDED_UNRESOLVED_CAUSAL_GENE","Primary article does not resolve a causal gene","https://doi.org/10.3389/fpls.2026.1927522"),
]
write("recent_literature_leads.csv",[dict(zip(("PMID","publication_date","date_kind","title","reported_gene",
"confirmed_B73_id","experimental_material","reported_result","screen_status","remaining_evidence","primary_source"),v)) for v in leads])
for name in ("branch_summary.csv","exclusion_summary.csv"):
    shutil.copyfile(raw/name,root/name)
shutil.copyfile(raw/"source_manifest.json",root/"source_screening_manifest.json")
assert len(ann)==771 and len(relations)==178 and len({r["gene_id"] for r in relations})==75
assert len(manual)==1 and manual[0]["namespace"]=="BP" and manual[0]["PMID"]=="PMID:31548423"
assert sum(r["frozen_vocabulary_member"]=="True" for r in relations)==65
assert len(review)==11 and len(leads)==6
assert all(not a["GO_id"] for a in ann if a["primary_exclusion"]=="historical_test_gene")
assert len(read(root/"independent_candidates.csv"))==0
print(f"QA passed: {len(ann)} raw experimental, {len(relations)} mapped relations, 65 vocabulary overlap, {len(manual)} pending, 0 strict, {len(leads)} paper leads.")
