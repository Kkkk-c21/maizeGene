from collections import Counter, defaultdict
import csv
import io
import re
import zipfile

from catalog import *

RICE_KEYWORDS = {
 "leaf senescence":"leaf_senescence","early leaf senescence":"leaf_senescence",
 "root development":"root_development","root system architecture":"root_development","root architecture":"root_development",
 "crown root development":"root_development","adventitious root formation":"root_development",
 "lateral root length":"lateral_root_elongation","lateral root number":"lateral_root_number",
 "flowering time":"flowering_time","flowering":"flowering_time","heading date":"flowering_time",
 "seed development":"kernel_development","embryo development":"embryo_development",
 "endosperm development":"endosperm_development","starch biosynthesis":"starch_biosynthesis",
 "starch accumulation":"grain_starch_content","grain protein content":"grain_protein_content",
 "photosynthesis":"photosynthesis","nitrogen use efficiency":"nitrogen_use_efficiency",
 "phosphate acquisition":"phosphorus_acquisition_utilization","phosphate transport":"phosphorus_acquisition_utilization",
 "potassium uptake":"potassium_uptake_transport","water use efficiency":"water_use_efficiency",
 "drought tolerance":"drought_tolerance","drought resistance":"drought_tolerance",
 "heat tolerance":"heat_tolerance","cold tolerance":"cold_tolerance","salt tolerance":"salt_tolerance",
 "salinity tolerance":"salt_tolerance","grain yield":"grain_yield",
 "grain weight":"kernel_weight","grain length":"kernel_length","grain width":"kernel_width",
}

PLANTEOME_ZIP = SNAP/"planteome_to_annotations_v6.zip"
PLANTEOME_DOI="10.5281/zenodo.18637006"

def gaffile(bundle,name):
    stream=io.TextIOWrapper(bundle.open(name),encoding="utf-8-sig")
    with stream:
        for n,line in enumerate(stream,1):
            if not line.strip() or line.startswith("!"):
                continue
            c=line.rstrip("\n\r").split("\t")
            assert len(c)==17,(name,n,len(c))
            yield n,c

def ontology_trait(traits,x):
    if x in traits.ont:
        return traits.o_term(x)
    return traits.add(x,node_kind="external_annotation_term_pending",source_namespace="Planteome")

def read_rice(path):
    # Snapshot has a small number of incompatible text bytes. Preserve source
    # files and use replacement only in human-readable fields. ID joins are ASCII.
    with path.open(encoding="utf-8-sig",errors="replace",newline="") as f:
        for i,r in enumerate(csv.DictReader(f,delimiter="\t",quoting=csv.QUOTE_NONE),2):
            if None in r:
                raise ValueError(f"Inconsistent TSV columns in {path.name} line {i}")
            yield i,r

def rice_ids(s):
    return set(re.findall(r"\bOs\d{2}g\d{7}\b",str(s),re.I)) | set(re.findall(r"\bLOC_Os\d{2}g\d{5}\b",str(s),re.I))

def maestro_align(ident):
    p=DATA/"supplementary/ortholog/edges_gene_ortholog.csv"
    d=rd(p,usecols=["start_id","end_id","homology_type","target_perc_id","evidence_id","dataset_release_id"])
    x=d[d.end_id.str.fullmatch(r"Os\d{2}g\d{7}") & d.start_id.isin(ident.master)].drop_duplicates(["start_id","end_id","homology_type"])
    return {k.casefold():tuple(g.itertuples(index=False)) for k,g in x.groupby("end_id",sort=False)}

def metadata_for_rice():
    refs=SNAP/"funrice_references.tsv"
    master=SNAP/"funrice_gene.tsv"
    msu=defaultdict(set)
    declared=set()
    if master.exists():
        for _,r in read_rice(master):
            targets={s for s in rice_ids(r["RAPdb"]) if s.lower().startswith("os")}
            declared.update(s.casefold() for s in targets)
            if len(targets)==1:
                for key in rice_ids(r["MSU"]):
                    msu[key.casefold()].update(targets)
    by_title=defaultdict(list)
    if refs.is_file():
        for i,r in read_rice(refs):
            by_title[norm(r["Title"])].append((i,r))
    return declared,msu,by_title

def cross_association(src,n,trait,foreign,species,taxon,original,phenotype,reference,doi,pmid,note,orth,study="",**meta):
    matches=orth.get(foreign.casefold(),())
    if not matches:
        yield dict(source_id=src,source_locator=n,trait_id=trait,foreign_gene_id=foreign,foreign_species=species,
                   foreign_taxon=taxon,foreign_original_id=original,phenotype_as_reported=phenotype,primary_reference=reference,
                   doi=doi,pmid=pmid,reference_resolution=note,evidence_type=study,gene_id_v5="",
                   maize_orthology_status="no_supported_maize_projection",eligible_as_maize_functional_label=False,
                   eligible_as_independent_test=False,**meta)
    for r in matches:
        yield dict(source_id=src,source_locator=n,trait_id=trait,foreign_gene_id=foreign,foreign_species=species,
                   foreign_taxon=taxon,foreign_original_id=original,phenotype_as_reported=phenotype,primary_reference=reference,
                   doi=doi,pmid=pmid,reference_resolution=note,evidence_type=study,gene_id_v5=r.start_id,
                   maize_orthology_status=r.homology_type,orthology_percent_identity=r.target_perc_id,
                   orthology_evidence_id=r.evidence_id,orthology_release=r.dataset_release_id,
                   eligible_as_maize_functional_label=False,eligible_as_independent_test=False,**meta)

def external(traits,ident,emit):
    cross=[]
    census=defaultdict(Counter)
    orth=maestro_align(ident)
    declared,mp,refs=metadata_for_rice()
    pk=SNAP/"funrice_keywords.tsv"
    if pk.exists():
        for i,r in read_rice(pk):
            census["funRiceGenes_keywords"]["source_rows"]+=1
            key=r["Keyword"].strip().casefold()
            trait=RICE_KEYWORDS.get(key)
            if not trait:
                continue
            traits.add(trait)
            ids={s for s in rice_ids(r["RAPdb"]) if s.casefold() in declared}
            if not ids:
                ids={a for msu in rice_ids(r["MSU"]) for a in mp.get(msu.casefold(),set()) if len(mp[msu.casefold()])==1}
            if not ids:
                census["funRiceGenes_keywords"]["filtered_no_accession"]+=1
                continue
            if len(ids)>1:
                census["funRiceGenes_keywords"]["filtered_ambiguous_accession"]+=1
                continue
            ff=next(iter(ids))
            rs=refs.get(norm(r["Title"]),[])
            full=rs[0][1] if len(rs)==1 else {}
            census["funRiceGenes_keywords"]["keyword_scoped_rows"]+=1
            cross.extend(cross_association("funRiceGenes_keywords",f"funrice_keywords.tsv:{i}",trait,ff,"Oryza sativa","4530",
                        pipe([r["RAPdb"],r["MSU"]]),r["Keyword"],r["Title"],"","",
                        "exact keyword + listed title; rice assay and maize transfer unverified",orth,
                        study="rice_keyword_literature_association",
                        foreign_symbol=r["Symbol"],year=full.get("Year",""),journal=full.get("Journal",""),
                        trait_crosswalk_status="cross_species_related_keyword_only",
                        source_annotation_reference_row=rs[0][0] if len(rs)==1 else "",
                        licence="funRiceGenes website CC BY-SA 3.0 CN; source article terms apply"))
    if PLANTEOME_ZIP.exists():
        assert hashlib.md5(PLANTEOME_ZIP.read_bytes()).hexdigest()=="32d1081087faca00a588ef198e5168a9"
        with zipfile.ZipFile(PLANTEOME_ZIP) as z:
            members=[n for n in z.namelist() if n.startswith("to_gene_") and n.endswith(".assoc")]
            members+=["to_qtl_Zea_mays_Gramene.assoc"]
            assert "to_gene_Z.mays_PPPP.assoc" in members
            for member in members:
                for n,c in gaffile(z,member):
                    db,obj,symbol,qual,term,ref,ec,_,_,detail,aliases,kind,taxon,date,author,_,_=c
                    census[member]["source_rows"]+=1
                    t=ontology_trait(traits,term)
                    tax=taxon.removeprefix("taxon:").split("|")[0]
                    maize=tax=="4577"
                    dd=pipe(dois(ref))
                    pm="|".join(re.findall(r"PMID:(\d+)",ref))
                    locator=f"{member}:{n}"
                    if maize:
                        raw=pipe(V5.findall(detail+" "+aliases)+V4.findall(detail+" "+aliases)+V3.findall(detail+" "+aliases))
                        g,status=ident.locate(raw,remap=True)
                        # An IMP annotations entry is database-curated evidence; original
                        # endpoint, gene attribution and context still need study adjudication.
                        cat="genetic_association" if kind.casefold()=="qtl" else "curated_phenotype_annotation"
                        emit("Planteome_TO_maize",locator,t,raw or obj,g,category=cat,
                             evidence_type=f"GAF {kind}; {ec}",original_grade=ec,mapping_status=status if raw else "numeric_locus_or_QTL_without_strict_gene_id",
                             original_phenotype=detail or term,original_trait_id=term,
                             gene_symbol=symbol,doi=dd,pmid=pm,original_reference=ref,assay_condition=qual,
                             source_role="database_curated_IMP_review_primary" if cat!="genetic_association" else "literature_QTL_record_no_gene_assignment",
                             label_polarity="reported_annotation_not_admitted",
                             source_url="https://doi.org/"+PLANTEOME_DOI,original_source_record_id=obj,
                             locus_id=obj if kind.casefold()=="qtl" else "",external_increment=True,
                             association_unit="QTL" if cat=="genetic_association" else "",
                             provenance_note=f"{db}; {author}; {date}; {taxon}; gene identity from embedded accession where present",
                             training_prior_allowed=False)
                        census[member]["strict_v5_rows"]+=bool(g)
                    else:
                        raw=rice_ids(detail+" "+aliases+" "+obj) if tax=="4530" else set()
                        if len(raw)==1:
                            rr=next(iter(raw))
                            if rr.casefold() in mp and len(mp[rr.casefold()])==1:
                                rr=next(iter(mp[rr.casefold()]))
                        else:
                            rr=f"{db}:{obj}"
                        cross.extend(cross_association("Planteome_TO_nonmaize",locator,t,rr,
                                     {"4530":"Oryza sativa","3847":"Glycine max",
                                      "3880":"Medicago truncatula","4081":"Solanum lycopersicum"}.get(tax,tax),
                                     tax,obj,detail or term,ref,dd,pm,"original database citation retained",orth,
                                     study=f"GAF {kind}; {ec}",foreign_symbol=symbol,trait_crosswalk_status="source_TO_ontology_trait",
                                     annotation_qualifier=qual,licence="CC BY 4.0; DOI "+PLANTEOME_DOI))
    frame=pd.DataFrame(cross)
    if not frame.empty:
        keys=["source_id","trait_id","foreign_taxon","foreign_gene_id","gene_id_v5",
              "primary_reference","phenotype_as_reported"]
        counts=frame.groupby(keys,dropna=False).size().rename("records_in_duplicate_group").reset_index()
        frame=frame.drop_duplicates(keys).merge(counts,on=keys,validate="one_to_one")
        frame.insert(0,"cross_evidence_id",["X:"+short_hash(*vals) for vals in frame[keys].itertuples(index=False,name=None)])
        frame["cross_species_relation_type"]="foreign_observation_or_keyword_with_optional_orthology"
    return frame,census,orth

