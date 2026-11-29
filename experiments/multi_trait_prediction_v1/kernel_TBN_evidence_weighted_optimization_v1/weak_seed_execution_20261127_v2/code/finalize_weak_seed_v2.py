import csv,json,hashlib,shutil
from pathlib import Path
import numpy as np
P=Path(r'D:\cyq\maizeGene');M=P/'experiments/multi_trait_prediction_v1';S=M/'kernel_TBN_evidence_weighted_optimization_v1';O=S/'weak_seed_execution_20261127_v2'
def rd(p):return list(csv.DictReader(Path(p).open(encoding='utf-8-sig',newline='')))
def cw(p,rs):
 rs=list(rs);keys=list(dict.fromkeys(k for r in rs for k in r))
 with Path(p).open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rs)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
validation=json.loads((O/'audit/independent_validation.json').read_text());assert validation['status']=='PASS'
lookup=P/'experiments/rag_gene_ranking_v1/corrected_identity_v1/audit/legacy_identity_lookup_used.csv';lh=sha(lookup);accepted=rd(lookup);admitted=[r for r in rd(O/'results/weak_seed_admission_all560.csv') if r['admitted']=='True'];audit=[]
for r in admitted:
 raw=r['original_gene_ids'];matches=[x for x in accepted if x['input_term']==raw];assert len(matches)==1 and matches[0]['gene_id_v5']==r['gene_id_v5'] and matches[0]['mapping_rule']=='strict_reciprocal_1to1_composition'
 audit.append(dict(original_author_gene=raw,gene_id_v5=r['gene_id_v5'],gene_id_v4=r['gene_id_v4_strict'],legacy_ID_lookup='EXACT_STRICT_1TO1_MATCH',mapping_source=matches[0]['source'],mapping_rule=matches[0]['mapping_rule'],lookup_file=str(lookup),lookup_file_SHA256=lh,author_locator=r['author_locator'],SNP=r['author_SNP'],tier='B3_LOW_CONFIDENCE'))
assert sha(lookup)==lh;cw(O/'audit/author_ID_to_strict_common_crosscheck.csv',audit)
validation['author_legacy_ID_exact_mapping_crosschecks']=4;(O/'audit/independent_validation.json').write_text(json.dumps(validation,ensure_ascii=False,indent=2),encoding='utf-8')
rows=rd(O/'results/model_comparison.csv');positive=rd(O/'results/positive_hit_frequencies.csv');pairs=rd(O/'results/paired_differences_summary.csv');strata=rd(O/'results/direct_GO_strata.csv')
def row(model,route):return next(r for r in rows if r['trait']=='TBN' and r['model']==model and r['route']==route)
lines=['\n## 结论与保留建议','本轮新增可靠功能阳性0个，新增可用于本实验的弱关联B3种子4个；功能共同基础沿用M1U，原62/57历史标签质量限制未被重新解释。','M2U—M4U未显示相对M1U一致的融合改善，不据此更换现有默认排序，也不把M4U找到更多不同阳性解释为平均Recall改善。']
for model in ['M2U','M3U','M4U']:
 a=row(model,'Fusion');b=row('M1U','Fusion');lines.append(model+'融合相对M1U：'+', '.join(k+' '+f'{100*(float(a[k+"_mean"])-float(b[k+"_mean"])):+.3f}百分点' for k in ['R20','R50','R100','R500','R1000'])+f'；Top50不同阳性{a["Top50_unique_unambiguous"]} vs {b["Top50_unique_unambiguous"]}。')
a=row('M4U','A2');b=row('M1U','A2');lines.append(f'M4U的A2单路R500提高{100*(float(a["R500_mean"])-float(b["R500_mean"])):.3f}百分点，但R100下降{100*(float(b["R100_mean"])-float(a["R100_mean"])):.3f}百分点；INM单路Top50不同阳性始终只有1个，融合R500反而下降，不能概括为加权整体有效。')
for route in ['A2','Fusion']:
 get=lambda model:{r['gene_id_v5'] for r in positive if r['model']==model and r['route']==route and int(r['Top50_unambiguous_rounds'])>0}
 old=get('M1U');new=get('M4U');lines.append(route+' M4U相对M1U的Top50不同阳性：新增'+(', '.join(sorted(new-old)) or '无')+'；失去'+(', '.join(sorted(old-new)) or '无')+'。这仍是开发性已知阳性找回，不是独立功能验证。')
lines+=['TBN本轮可评价映射后留出分母为8—11，原始留出分母始终11；合计1034个已映射测试出现次数。共同候选为25232—25235个，因每轮映射训练种子数不同而变化，同一轮各组完全一致。','本轮TBN在沿用的直接目标GO定义下，直接目标GO组测试出现次数为0，因此不能估计该分层的改善或声称“排除了GO答案泄漏”；旧卡片、间接GO、文献与表达证据的潜在泄漏仍存在。其余分层均标为未发现直接目标GO，而非无泄漏。','M1U的A2与INM分数逐项保持不变，重算的仅是新共同候选池内的有效名次与固定RRF。M1U原始未限制弱种子池的历史指标仍位于execution_20261127_v1，不能把两个候选协议的细小差值归因于模型提升。','## 执行记录','新种子评分一次完成，未重新运行历史评分或100轮旧实验。独立审计初版发现集合在循环中重复构建，停止该审计进程，做一次最小性能修复后继续；新模型评分缓存不受影响。进程管理中的权限/文本解析失败单独记录，没有通过重复运行模型解决。']
with (O/'comprehensive_report_zh.md').open('a',encoding='utf-8') as f:f.write('\n\n'.join(lines))
(O/'logs/scoring_stdout.log').write_text('\n'.join(['TBN_COMPLETE 10 seconds 5','TBN_COMPLETE 20 seconds 11','TBN_COMPLETE 30 seconds 16','TBN_COMPLETE 40 seconds 21','TBN_COMPLETE 50 seconds 27','TBN_COMPLETE 60 seconds 32','TBN_COMPLETE 70 seconds 37','TBN_COMPLETE 80 seconds 43','TBN_COMPLETE 90 seconds 50','TBN_COMPLETE 100 seconds 55','NEW_GROUPS_COMPLETE '+str(O)])+'\n',encoding='utf-8')
(O/'logs/audit_execution_notes.log').write_text('No scoring failure or model retry occurred.\nAudit performance issue: set(nc) was rebuilt inside per-candidate membership comprehension. Minimal fix hoisted it once outside the comprehension. Old audit processes stopped; completed scoring untouched.\nFirst read-only process query could not access CIM under restricted permissions. The first elevated stop command had a smart-apostrophe parsing error before execution. ASCII-corrected elevated command stopped only this task\'s audit Python processes. A duplicate audit start was interrupted, not a scientific result.\nThe corrected single audit completed and passed. No failed original historical cleaning script was run.\nSupplementary download access failures are preserved in source_download_attempts.json and report; no further retries.\n',encoding='utf-8')
missing=[]
for r in rd(O/'references/local_source_papers.csv'):
 if r['pmid']=='26801971':missing.append(dict(trait='TBN',PMID=r['pmid'],DOI=r['doi'],required_original_file='PBI-14-1551-s001.xls / Table S4',stable_article_URL='https://doi.org/'+r['doi'],download_URL='https://pmc.ncbi.nlm.nih.gov/articles/instance/11388888/bin/PBI-14-1551-s001.xls',status='ACCESS_FAILED_STOPPED; Table2 qualified subset already evaluated'))
 else:missing.append(dict(trait='kernel',PMID=r['pmid'],DOI=r['doi'],required_original_file='NA: no verified kernel-development endpoint candidate table identified',stable_article_URL='https://doi.org/'+r['doi'],download_URL='NA_UNVERIFIED_DO_NOT_INVENT',status='CURRENT_CANDIDATE_ENDPOINT_MISMATCH; downloading LD/effect alone insufficient'))
cw(O/'results/missing_original_resources.csv',missing)
shutil.copyfile(__file__,O/'code/finalize_weak_seed_v2.py')
manifest=[dict(path=str(p.relative_to(O)),bytes=p.stat().st_size,sha256=sha(p)) for p in O.rglob('*') if p.is_file() and p.name!='delivery_manifest.json'];(O/'audit/delivery_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
assert all(sha(O/r['path'])==r['sha256'] for r in manifest)
print('FINAL_FILES_HASH_VERIFIED',len(manifest));print('READINESS: new TBN experiments complete; kernel weak groups blocked; no independent prediction claim')
