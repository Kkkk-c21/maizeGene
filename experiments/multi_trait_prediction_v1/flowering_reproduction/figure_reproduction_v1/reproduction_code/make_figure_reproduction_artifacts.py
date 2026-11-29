from pathlib import Path
import json,hashlib,sys,csv,zipfile,shutil,math
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

W=Path(__file__).resolve().parent
OUT=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\flowering_reproduction\figure_reproduction_v1')
STAGE=W/'figure_reproduction_v1/rendered';STAGE.mkdir(parents=True,exist_ok=True)
def save(path,content):
    path.parent.mkdir(parents=True,exist_ok=True)
    raw=content.encode('utf-8') if isinstance(content,str) else content
    if path.exists():
        if path.read_bytes()!=raw:raise RuntimeError('Refuse overwrite '+str(path))
    else:
        with path.open('xb') as f:f.write(raw)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def ed9():
    paper=pd.read_csv(W/'full_prediction_publication/supplementary_table_12.csv')
    assert len(paper)==2651 and paper.Id.is_unique
    partial=pd.read_csv(W/'full_prediction_publication/supplementary_table_14.csv')
    partial=partial[partial.Evidence.fillna('').str.contains('florid',case=False)]
    table=paper.rename(columns={'Id':'gene_id_agpv4','Function':'paper_function'})
    table['in_published_prediction_set']=True
    table['gene_id_system']='B73 AGPv4 (original Zm00001d IDs)'
    table['homolog_support']=None
    table['snp_gwas_support']=None
    table['others']=None
    table['homolog_status']='UNCONFIRMED_complete_author_mapping_missing'
    table['snp_gwas_status']='UNCONFIRMED_author_support_gene_list_and_mapping_rule_missing'
    table['others_status']='NOT_COMPUTABLE_without_both_complete_evidence_sets'
    table['author_background_membership']=None
    table['author_background_status']='UNCONFIRMED_background_ID_set_and_denominator_missing'
    table=table.merge(partial[['Gene','Arabidopsis ortholog','Evidence']].rename(columns={'Gene':'gene_id_agpv4','Arabidopsis ortholog':'partial_table14_arabidopsis_ortholog','Evidence':'partial_table14_FLORID_link'}),on='gene_id_agpv4',how='left',validate='one_to_one')
    table['partial_Table14_is_not_complete_ED9a_support_set']=True
    table['source_paper']='https://doi.org/10.1038/s41588-022-01262-1'
    save(OUT/'Extended_Data_Fig9a_gene_evidence.csv',table.to_csv(index=False))
    values=np.array([[2.39,1.11],[3.84,2.58],[93.96,96.35]])
    categories=['Homolog','SNPs-GWAS','Others']
    counts_ok={cat:any(round(100*k/2651,2)==float(v) for k in range(2652)) for cat,v in zip(categories,values[:,0])}
    rows=[]
    for c,(p,b) in zip(categories,values):
        rows.append({'category':c,'paper_prediction_percent':p,'paper_background_percent':b,'recomputed_prediction_count':None,'recomputed_prediction_denominator':None,'recomputed_prediction_percent':None,'prediction_difference_pp':None,'recomputed_background_count':None,'recomputed_background_denominator':None,'recomputed_background_percent':None,'background_difference_pp':None,'status':'NOT_INDEPENDENTLY_REPRODUCED_reference_redraw_only'})
    save(OUT/'Extended_Data_Fig9a_comparison.csv',pd.DataFrame(rows).to_csv(index=False))
    audit={'status':'NOT_INDEPENDENTLY_REPRODUCED','PNG_status':'REFERENCE_REDRAW_ONLY_not_gene_evidence_computation','published_prediction_ids':2651,'verified_prediction_gene_list':'Supplementary Table12,2651 unique AGPv4 IDs','source_of_reference_percentages':'User-provided values independently checked against official extended_data9_original.jpg','reference_percentages':{cat:{'Prediction':float(v[0]),'Background':float(v[1])} for cat,v in zip(categories,values)},'prediction_reference_sum':float(values[:,0].sum()),'background_reference_sum':float(values[:,1].sum()),'not_mutually_exclusive_under_common_denominator_and_standard_rounding':True,'conditional_overlap_inference_only':'If the denominator is shared and Others is the complement of the union, the displayed totals imply overlapping Homolog and SNPs-GWAS memberships; actual overlap IDs and counts remain unknown.','prediction_percent_has_integer_count_if_denominator_2651_and_round2':counts_ok,'denominator_warning':'2651 is the published candidate list size, not a verified effective denominator for this panel. No alternate denominator was inferred or invented.','partial_table14_floriD_links_in_prediction':int(table.partial_table14_FLORID_link.notna().sum()),'partial_panel_not_used_for_full_classification':True,'gene_evidence_null_semantics':'Blank support/others/background fields mean UNCONFIRMED, never false or negative. All2651 original IDs preserved.','missing_author_inputs':['Historical FLOR-ID Arabidopsis full list/version actually used','Original Arabidopsis-to-maize AGPv4 homolog mapping and thresholds/multiplicity rules','Liu2020 FT support GeneID list and exact SNP/QTL-to-gene rule/version conversion','Author Background gene IDs, denominator, exclusions/sampling','Evidence overlap and Others counting rules / original ED9a data table'],'no_QTL_interval_promoted_to_causal_gene':True,'no_percentage_reverse_engineering':True,'no_B73v5_conversion':True}
    save(OUT/'audit/Extended_Data_Fig9a_status.json',json.dumps(audit,indent=2,ensure_ascii=False))
    # Reproduce the ORIGINAL DISPLAY ONLY, explicitly separated from missing computations.
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False})
    fig,(top,bottom)=plt.subplots(2,1,sharex=True,figsize=(8.8,6.1),gridspec_kw={'height_ratios':[1,2],'hspace':.06})
    x=np.arange(3);width=.28;colors=['#d78be5','#a6a6a6']
    for ax in [top,bottom]:
        for j,label in enumerate(['Prediction','Background']):
            ax.bar(x+(j-.5)*.34,values[:,j],width=width,color=colors[j],label=label,edgecolor='none')
        ax.spines['right'].set_visible(False);ax.spines['top'].set_visible(False)
    top.set_ylim(89,100);bottom.set_ylim(0,5.3)
    top.spines['bottom'].set_visible(False);top.tick_params(axis='x',which='both',bottom=False,labelbottom=False)
    bottom.set_xticks(x,categories);bottom.set_yticks([0,1,2,3,4,5]);top.set_yticks([90,95,100])
    for i in [0,1]:
        for j in [0,1]:bottom.text(x[i]+(j-.5)*.34,values[i,j]+.14,f'{values[i,j]:.2f}',ha='center',fontsize=11)
    for j in [0,1]:top.text(2+(j-.5)*.34,values[2,j]+.7,f'{values[2,j]:.2f}',ha='center',fontsize=11)
    d=.012
    top.plot((-d,+d),(-d,+d),transform=top.transAxes,color='black',clip_on=False,lw=1)
    bottom.plot((-d,+d),(1-d,1+d),transform=bottom.transAxes,color='black',clip_on=False,lw=1)
    top.legend(loc='upper left',ncol=2,frameon=False)
    fig.supylabel('Percentage (published reference values)',x=.04)
    fig.suptitle('Extended Data Fig. 9a — reference redraw ONLY',y=.97,fontweight='bold',fontsize=14)
    fig.text(.5,.905,'NOT independently reproduced from gene-level evidence',ha='center',color='#a52b2b',fontweight='bold',fontsize=11)
    fig.text(.5,.035,'Author homology mapping, FT-GWAS gene list and Background definition are unresolved.\nShown values are the published labels; no counts, memberships or denominator were invented.',ha='center',fontsize=9,color='#7e2727')
    fig.subplots_adjust(left=.13,right=.97,top=.84,bottom=.16)
    dest=STAGE/'Extended_Data_Fig9a.png'
    fig.savefig(dest,dpi=300,facecolor='white',metadata={'Title':'ED9a reference redraw ONLY','Description':'NOT independently reproduced. Author gene evidence/background missing.'})
    plt.close(fig)
    return audit

def figure5():
    data=pd.read_csv(OUT/'Figure5a_AUC_20repeats.csv',float_precision='round_trip')
    summary=pd.read_csv(OUT/'Figure5a_AUC_summary.csv',float_precision='round_trip')
    assert len(data)==80 and all(data.groupby('feature_group').size()==20)
    assert set(data.n_train)=={54} and set(data.n_test)=={14}
    order=['Integrative omics','Co-expression','Co-translation','Interactome']
    fig=plt.figure(figsize=(11,4.6));gs=fig.add_gridspec(1,2,width_ratios=[6.6,4],wspace=.05)
    ax=fig.add_subplot(gs[0,0]);text=fig.add_subplot(gs[0,1],sharey=ax)
    for i,name in enumerate(order):
        row=summary[summary.feature_group==name].iloc[0]
        vals=data.loc[data.feature_group==name].sort_values('repeat').test_roc_auc.to_numpy()
        jitter=np.sin(np.arange(20)*2.399963229728653)*.115
        ax.scatter(vals,np.full(20,i)+jitter,s=15,c='#828282',alpha=.5,zorder=2,linewidths=0)
        ax.errorbar(row.mean_auc,i+.025,xerr=row.sd_ddof1,fmt='none',ecolor='#9aa4ac',elinewidth=3,capsize=5,zorder=3)
        ax.errorbar(row.mean_auc,i-.025,xerr=row.sd_ddof0,fmt='o',mec='#303030',mfc='#f0bf34' if i==0 else '#282828',ms=8,ecolor='#282828',elinewidth=1.3,capsize=4,zorder=4)
        text.text(.01,i,f'{row.mean_auc:.3f}',va='center')
        text.text(.25,i,f'{row.sd_ddof0:.3f}',va='center')
        text.text(.48,i,f'{row.sd_ddof1:.3f}',va='center')
        text.text(.73,i,f'{row.paper_mean:.2f} ± {row.paper_sd:.2f}',va='center',color='#666666')
    ax.set_yticks(range(4),order);ax.set_ylim(3.55,-.65);ax.set_xlim(0,1.18)
    ax.set_xticks(np.arange(0,1.21,.2));ax.set_xlabel('Test ROC-AUC of logistic regression')
    ax.spines['top'].set_visible(False);ax.spines['right'].set_visible(False)
    ax.axvline(1,color='#dddddd',lw=.8,zorder=0)
    text.set_xlim(0,1.15);text.axis('off')
    for x,t in [(.01,'Mean'),(.25,'SD₀'),(.48,'SD₁'),(.73,'Paper')]:text.text(x,-.55,t,weight='bold')
    fig.suptitle('Figure 5a — public author data and LR workflow',y=.98,fontweight='bold',fontsize=14)
    fig.text(.5,.89,'20 holdouts per feature · 54 training / 14 test genes · original AGPv4 IDs',ha='center',fontsize=10,color='#555555')
    legend=[Line2D([0],[0],marker='o',color='none',markerfacecolor='#888888',markersize=4,label='20 individual AUCs'),Line2D([0],[0],color='#282828',marker='o',markersize=5,label='Mean ± population SD₀ (ddof=0)'),Line2D([0],[0],color='#9aa4ac',lw=3,label='Mean ± sample SD₁ (ddof=1)')]
    fig.legend(handles=legend,loc='lower center',bbox_to_anchor=(.5,.064),ncol=3,frameon=False,fontsize=9)
    fig.text(.5,.014,'Original Fig. 5a SD convention and random states are unavailable; both SD definitions are reported, without tuning splits to match the paper.',ha='center',fontsize=8.5,color='#555555')
    fig.subplots_adjust(left=.17,right=.98,top=.79,bottom=.25)
    dest=STAGE/'Figure5a.png'
    fig.savefig(dest,dpi=300,facecolor='white',metadata={'Title':'Figure5a public-data LR workflow reproduction','Description':'20 AUCs per feature; source54/14 splits; bothSD0/SD1 reported. Integrative audited reuse, other three exact sourceLR branches.'})
    plt.close(fig)
    return summary,data

if __name__=='__main__':
    audit=ed9()
    if '--ed9-only' not in sys.argv:figure5()
    print(json.dumps({'rendered_dir':str(STAGE),'ed9_status':audit['status']},indent=2))
