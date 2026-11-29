from pathlib import Path
import pandas as pd, json, hashlib
OUT=Path(r"D:\cyq\maizeGene\experiments\maize_trait_kg_v0_1")
LOG=OUT/"logs"/"task2_independent_validation.log"
files={n:pd.read_csv(OUT/n,encoding="utf-8-sig",low_memory=False) for n in ["trait_registry.csv","gene_trait_evidence.csv","gene_trait_summary.csv","trait_eligibility_summary.csv","trait_label_verification.csv","trait_label_statistics.csv","cross_trait_gene_overlap.csv","missing_literature_manifest.csv"]}
reg,ev,summ,elig,ver,stats,over,miss=[files[n] for n in files]
assert reg.trait_id.notna().all() and reg.trait_id.is_unique
assert len(reg[reg.record_scope.eq("CORE_INVENTORY")])==25
assert len(elig)==25 and elig.trait_id.is_unique
assert len(stats)==25 and stats.trait_id.is_unique
assert summ.duplicated(["trait_id","gene_key"]).sum()==0
assert ev.unified_evidence_class.isin(["F","G","K","P","U"]).all()
assert not ev.loc[ev.unified_evidence_class.eq("P"),"allow_reliable_training_positive"].astype(str).str.lower().isin(["true","1"]).any()
assert not ev.loc[ev.label_role.astype(str).str.contains("author_control",case=False,na=False),"allow_reliable_training_positive"].astype(str).str.lower().isin(["true","1"]).any()
assert set(ver.trait_id).issubset(set(elig.trait_id))
assert not ev.loc[ev.allow_reliable_training_positive.astype(str).str.lower().isin(["true","1"]),"gene_id_v5"].isna().any()
# structural checks and exact row counts for the saved artifact
assert len(ev)==70978 and len(summ)==66685 and len(ver)==787
checks={n:{"rows":len(df),"columns":len(df.columns),"duplicate_primary_key_rows":int(df.duplicated(["trait_id","gene_key"]).sum()) if {"trait_id","gene_key"}.issubset(df.columns) else None} for n,df in files.items()}
checks["evidence_class_counts"]=ev.unified_evidence_class.value_counts().to_dict()
checks["evidence_role_counts"]=ev.label_role.value_counts().head(20).to_dict()
checks["verification_trait_counts"]=ver.groupby("trait_id").size().to_dict()
checks["input_inventory_sha256"]={}
for p in [OUT/"trait_inventory.csv",OUT/"trait_source_manifest.csv"]:
 checks["input_inventory_sha256"][p.name]=hashlib.sha256(p.read_bytes()).hexdigest()
LOG.write_text(json.dumps(checks,ensure_ascii=False,indent=2)+"\nVALIDATION=PASS\n",encoding="utf-8")
print("VALIDATION PASS")
print("CORE TRAITS",len(reg[reg.record_scope.eq("CORE_INVENTORY")]),"registry rows",len(reg),"evidence rows",len(ev),"gene-trait unique rows",len(summ),"verification rows",len(ver))
print("EVIDENCE CLASSES",ev.unified_evidence_class.value_counts().to_dict())
print("\nTRAIT ELIGIBILITY SUMMARY")
cols=["trait_id","trait_name_zh","strict_functional_positive_genes_v5","reliable_training_positive_genes_v5","evaluation_positive_genes_v5","genetic_association_candidates_reported","indirect_knowledge_genes_v5","historical_prediction_genes_v5","unresolved_evidence_records","supervised_training_eligibility"]
display=elig.merge(stats[["trait_id","unresolved_evidence_records"]],on="trait_id",how="left",validate="one_to_one")
print(display[cols].to_string(index=False))
