"""Grounded QA extension: read-only Neo4j + stored SQLite rankings.

Legacy QA and prediction modules remain unchanged, including their freeze checks.
"""
from functools import lru_cache
import json
import os
import re
import sqlite3
from urllib.parse import urlparse

from fastapi import Request
from neo4j import READ_ACCESS, unit_of_work

from .scientific_qa_service import ScientificQA, get_qa_service, QAError
from .function_prediction_service import PredictionError
from .prediction_rank_store import RankingStore


GRAPH_QUERY = '''
MATCH (g:Gene {gene_id:$gene_id})-[r]-(n)
WHERE any(label IN labels(n) WHERE label IN ['GO','GOTerm','Domain','ProteinDomain','Gene','PanGene','Trait','Evidence','Function','Ortholog','KnownFunction'])
RETURN type(r) AS relationship, labels(n) AS labels,
       properties(g) AS gene, properties(r) AS link, properties(n) AS target,
       elementId(r) AS relationship_id
ORDER BY relationship,relationship_id LIMIT $limit
'''


@unit_of_work(timeout=5)
def graph_records(tx,gene_id,limit):
    return [r.data() for r in tx.run(GRAPH_QUERY,gene_id=gene_id,limit=limit)]


class IntegratedScientificQA(ScientificQA):
    def __init__(self,predictor=None,store=None,graph_reader=None,base=None):
        self.base=base or ScientificQA(predictor)
        super().__init__(self.base.predictor)
        self.store=store or RankingStore()
        self.graph_reader=graph_reader

    @property
    def freeze(self):return self.base.freeze

    @property
    def genes(self):return self.base.genes

    @property
    def aliases(self):return self.base.aliases

    @property
    def audit_directory(self):return self.base.audit_directory

    @property
    def additional_evidence(self):return self.base.additional_evidence

    def config(self):
        if os.getenv('MAIZE_QA_LLM_PROVIDER','local')=='local':return super().config()
        if os.getenv('MAIZE_QA_LLM_PROVIDER')!='compatible':
            return {'configured':False,'reason':'Unknown MAIZE_QA_LLM_PROVIDER'}
        base=os.getenv('MAIZE_QA_LLM_BASE_URL','').strip().rstrip('/')
        model=os.getenv('MAIZE_QA_LLM_MODEL','').strip()
        key=os.getenv('MAIZE_QA_LLM_API_KEY','').strip()
        allowed={x.strip().lower() for x in os.getenv('MAIZE_QA_LLM_ALLOWED_HOSTS','').split(',') if x.strip()}
        try:u=urlparse(base);port=u.port
        except ValueError:return {'configured':False,'reason':'Invalid generation endpoint'}
        if (not model or not key or u.scheme!='https' or u.hostname not in allowed or port not in (None,443)
            or u.username or u.password or u.query or u.fragment or not base.endswith('/v1')):
            return {'configured':False,'reason':'Remote generation requires HTTPS /v1 endpoint, explicit host allowlist, model and environment API key'}
        return {'configured':True,'base':base,'model':model}

    def capabilities(self):
        result=super().capabilities()
        result.update(precomputed_rankings='SQLite read-only; missing function never triggers scoring',
                      generation_status='BETA',
                      generation_validation_limitation='Numeric prose validation can withhold legitimate answers; show structured rankings and retrieved evidence instead',
                      graph_adapter='existing Neo4j application driver, execute_read only',
                      llm_provider=os.getenv('MAIZE_QA_LLM_PROVIDER','local'),
                      numeric_prediction_policy='authoritative SQLite fields returned separately; generated numeric scores rejected')
        return result

    def retrieve(self,request):
        request=dict(request)
        # Resolve function entities even when the same question also mentions a gene.
        if not request.get('function_ids'):
            try:request['function_ids']=[self.predictor.resolve(query=request['question'])['function_id']]
            except PredictionError as exc:
                if exc.status not in (404,409):raise
        result=super().retrieve(request)
        extra=[];warnings=result['source_warnings'];maximum=request.get('max_evidence',12)
        pinned_release=None
        def add(key,kind,fields,source,locator,scope):
            extra.append({'source_key':key,'evidence_type':kind,'text':json.dumps(fields,ensure_ascii=False,default=str),
                          'source_file':str(source),'source_locator':locator,'source_url':None,'doi':None,'pmid':None,
                          'fields':fields,'interpretation_scope':scope})
        for fid in result['function_ids']:
            try:
                page=self.store.candidates(fid,release_id=pinned_release,limit=min(5,maximum),status='SCORED')
                # Pin all subsequent reads to the same release, including concurrent activation.
                release=page['release']['release_id']
                pinned_release=release
                requested_candidates=[]
                for gene in result['gene_ids'][:5]:
                    requested_candidates.append(self.store.evidence(fid,gene,release,limit=1)['candidate'])
                add('sqlite:function:'+fid,'computational_prediction',
                    {'release_id':release,'function_id':fid,'model_id':page['model_id'],'data_version':page['data_version'],
                     'run_id':page['run_id'],'candidates':page['items'],'requested_gene_candidates':requested_candidates,'supported_count':page['total'],
                     'score_is_probability':False},self.store.path,'release='+release+';run='+page['run_id'],
                    'OFFLINE_COMPUTATIONAL_PREDICTION; existing stored scores only, not probabilities or experimental facts')
            except PredictionError as exc:
                warnings.append({'code':exc.code,'source':'sqlite_rankings','function_id':fid})
            except (OSError,ValueError,KeyError,sqlite3.Error) as exc:
                warnings.append({'code':'SQLITE_RANKING_RETRIEVAL_UNAVAILABLE','error_type':type(exc).__name__})
        graph_genes=list(result['gene_ids'][:5])
        if not graph_genes:
            graph_genes=list(dict.fromkeys(s['gene_id_v5'] for fid in result['function_ids']
                             for s in self.predictor.seeds(fid) if s.get('gene_id_v5')))[:2]
        for gene in graph_genes:
            if not result['function_ids']:
                try:
                    page=self.store.gene_functions(gene,release_id=pinned_release,limit=min(5,maximum))
                    pinned_release=page['release']['release_id']
                    add('sqlite:gene:'+gene,'computational_prediction',page,self.store.path,
                        'release='+page['release']['release_id']+';gene_id='+gene,
                        'OFFLINE_COMPUTATIONAL_PREDICTION; function scores are not cross-function calibrated')
                except PredictionError as exc:warnings.append({'code':exc.code,'source':'sqlite_rankings','gene_id':gene})
                except (OSError,ValueError,KeyError,sqlite3.Error) as exc:
                    warnings.append({'code':'SQLITE_RANKING_RETRIEVAL_UNAVAILABLE','error_type':type(exc).__name__})
            if self.graph_reader is None:
                warnings.append({'code':'NEO4J_NOT_CONFIGURED','gene_id':gene});continue
            try:
                rows=self.graph_reader(gene,min(5,maximum))
                for row in rows:
                    add('neo4j:'+row['relationship_id'],'database_annotation',row,'Neo4j',
                        'Gene.gene_id='+gene+';relationship_element_id='+row['relationship_id'],
                        'DATABASE_ANNOTATION; check relationship source_id/dataset_release_id, experimental status not inferred from graph membership')
                if not rows:warnings.append({'code':'NEO4J_NO_MATCHING_FACTS','gene_id':gene})
            except Exception as exc:
                warnings.append({'code':'NEO4J_READ_UNAVAILABLE','error_type':type(exc).__name__,'gene_id':gene})
        # Round-robin sources so stored rankings, graph facts and local evidence all remain visible.
        groups=[[r for r in extra if r['source_key'].startswith('sqlite:')],
                result['evidence'],[r for r in extra if r['source_key'].startswith('neo4j:')]]
        combined=[]
        while any(groups):
            for group in groups:
                if group:combined.append(group.pop(0))
        selected=combined[:maximum]
        for i,r in enumerate(selected,1):r['citation_id']='S'+str(i)
        result.update(evidence=selected,evidence_total_before_limit=result['evidence_total_before_limit']+len(extra),
                      evidence_truncated=result['evidence_total_before_limit']+len(extra)>maximum,
                      status='NEEDS_CLARIFICATION' if result['clarification_options'] else 'EVIDENCE_FOUND' if selected else 'INSUFFICIENT_EVIDENCE')
        result['authoritative_rankings']=[r['fields'] for r in extra if r['source_key'].startswith('sqlite:')]
        return result

    def answer(self,request):
        result=super().answer(request)
        # Numeric prediction values are delivered as structured database facts. A generator
        # may explain them, but any numeric prose in a ranking answer is withheld to prevent
        # invented scores/ranks passing mere citation-ID validation.
        if result.get('generation_used') and result.get('authoritative_rankings'):
            if _has_unapproved_numeric_prose(result['answer'], result.get('evidence', [])):
                result.update(status='ANSWER_WITHHELD',answer=None,answer_type='generation_rejected',
                              rejection_reason='GENERATED_NUMERIC_RANKING_TEXT_USE_STRUCTURED_DATABASE_VALUES')
        return result



def _has_unapproved_numeric_prose(text, evidence):
    import json
    import re

    allowed = set()
    chromosomes = set()

    fields = (
        "gene_id_v5", "gene_id", "symbol", "aliases",
        "assembly", "chromosome", "function_id",
        "genetic_background", "intervention",
        "evidence_type", "phenotype"
    )

    for e in evidence:
        if e.get("doi"):
            allowed.add(e["doi"])

        try:
            data = json.loads(e.get("text", ""))
        except (ValueError, TypeError):
            continue

        if not isinstance(data, dict):
            continue

        if "candidates" in data or "score" in data:
            continue

        for field in fields:
            value = str(data.get(field) or "")

            tokens = re.findall(
                r"[A-Za-z][A-Za-z0-9_.:-]*(?:/[A-Za-z0-9_.-]+)*",
                value
            )

            allowed.update(
                t for t in tokens if re.search(r"\d", t)
            )

        chrom = str(data.get("chromosome") or "")
        m = re.fullmatch(r"(?:chr)?(\d+)", chrom, re.I)

        if m:
            chromosomes.add(m.group(1))

    cleaned = re.sub(r"\[S\d+\]", "", text)

    cleaned = re.sub(
        r"(?m)^\s*(?:\*\*)?\d+[.)、]\s+",
        "", cleaned
    )

    for token in sorted(allowed, key=len, reverse=True):
        cleaned = re.sub(
            r"(?<![A-Za-z0-9_.-])" +
            re.escape(token) +
            r"(?![A-Za-z0-9_.-])",
            "", cleaned, flags=re.I
        )

    for chrom in chromosomes:
        cleaned = re.sub(
            r"(?<!\d)(?:第)?" +
            re.escape(chrom) +
            r"\s*号染色体",
            "", cleaned
        )

    if re.search(r"\d", cleaned):
        return True

    if re.search(
        r"[零一二两三四五六七八九十百千万]+(?:分|名|位|%)",
        cleaned
    ):
        return True

    if re.search(
        r"(?:排名|名次|评分|得分|概率|准确率|召回率|SD值)"
        r"\s*(?:为|是|达到|等于|约为|[:：=])?\s*"
        r"(?:第)?[零一二两三四五六七八九十百千万点]+",
        cleaned
    ):
        return True

    return False


def integrated_qa_service(request:Request):
    driver=getattr(request.app.state,'neo4j_driver',None)
    reader=None
    if driver is not None:
        def reader(gene_id,limit):
            with driver.session(database=request.app.state.neo4j_database,default_access_mode=READ_ACCESS) as session:
                return session.execute_read(graph_records,gene_id,limit)
    return IntegratedScientificQA(base=get_qa_service(),graph_reader=reader)
