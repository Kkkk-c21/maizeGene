"""Draw saved diagnostic results in the existing plotting environment only."""
import os
from pathlib import Path
O=Path(__file__).resolve().parents[1]
os.environ['MPLCONFIGDIR']=str(O/'cache/matplotlib')
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'savefig.dpi':180})

raw=pd.read_csv(O.parent/'multi_trait_prediction_v1/tassel_branch_number_INM_v1/inputs/tbnresult_57pos_weight_1_0.01.txt',sep='\t',header=None,names=['gene','score','label'])
raw=raw[raw.score>0]
fig,ax=plt.subplots(figsize=(7.2,4.2))
for label,name,color in [('1','Positive (52)','#c74244'),('0','Weak control (62)','#3f6ca3'),('Background','Unlabelled background (26,044)','#777777')]:
 x=np.sort(raw.loc[raw.label==label,'score'].to_numpy());ax.step(x,np.arange(1,len(x)+1)/len(x),where='post',label=name,color=color)
ax.set_xscale('log');ax.set(xlabel='Original SD score (positive scores only, log scale)',ylabel='Cumulative fraction',title='Fig. 2c group-count reconstruction')
ax.legend();ax.text(0,-.26,'Uniform Score > 0 reproduces counts; original Fig. 2c source values unavailable.',transform=ax.transAxes,fontsize=8)
fig.tight_layout();fig.savefig(O/'figures/Fig2c_score_positive_reconstruction.png',bbox_inches='tight');plt.close(fig)

d=pd.read_csv(O/'positive_gene_failure_diagnosis.csv');d=d[d.evaluation_status=='COMPUTED121']
traits=['kernel_development','tassel_branch_number','days_to_anthesis'];names=['Kernel','TBN','DTA']
cats=['F1_MAPPING','F2_OUTSIDE_NETWORK','F3_NO_EFFECTIVE_REFERENCE','F4_DISTANCE_GT2_OR_UNREACHABLE','F5_ONLY_SECOND_HOP_SUPPORT','F6_FIRST_HOP_BUT_OUTRANKED','F7_BOUNDARY_TIE','H0_DEFINITE_TOP500']
fig,ax=plt.subplots(figsize=(9,4.5));bottom=np.zeros(3)
colors=['#6f4c9b','#b193cf','#b8b8b8','#da8a3e','#e6b550','#c95555','#529797','#559658']
for reason,c in zip(cats,colors):
 n=np.array([int(((d.trait==t)&(d.main_reason==reason)).sum()) for t in traits]);ax.bar(names,n,bottom=bottom,label=reason.split('_')[0],color=c)
 for i,k in enumerate(n):
  if k:ax.text(i,bottom[i]+k/2,str(k),ha='center',va='center',fontsize=9)
 bottom+=n
ax.set(ylabel='Fold-test-gene records',title='Exclusive primary diagnosis at Top500 (not independent genes)')
ax.legend(ncol=4,loc='upper center',bbox_to_anchor=(.5,-.13));fig.tight_layout();fig.savefig(O/'figures/failure_reason_distribution.png',bbox_inches='tight');plt.close(fig)

n=pd.read_csv(O/'network_confidence_comparison.csv');n=n[(n.record_type=='fold')&(n.space=='full_v5')&(n.cohort=='v03_source_grouped_exploratory')]
fig,axs=plt.subplots(1,3,figsize=(10.5,3.8),sharey=True)
for ax,trait,name in zip(axs,traits,names):
 for off,layer,color in [(-.18,'low','#507e9f'),(.18,'high','#c5844a')]:
  v=n[(n.trait==trait)&(n.layer==layer)];ax.bar(np.arange(3)+off,[v['Recall@'+str(k)].mean()*100 for k in [50,500,1000]],width=.36,label=layer,color=color)
 ax.set_xticks(np.arange(3),['50','500','1000']);ax.set(title=name,xlabel='TopK');ax.grid(axis='y',alpha=.2)
axs[0].set_ylabel('Mean expected Recall (%)');axs[-1].legend(title='Confidence');fig.suptitle('Same seeds and tests: network confidence trade-off');fig.tight_layout();fig.savefig(O/'figures/network_confidence_comparison.png',bbox_inches='tight');plt.close(fig)

q=pd.read_csv(O/'candidate_space_comparison.csv');q=q[q.record_type=='published_QTL_fixed7']
cases=q.case.drop_duplicates().tolist();fig,ax=plt.subplots(figsize=(9,4))
for off,scope,color,name in [(-.18,'A_AGPv4_annotation','#507e9f','AGPv4 annotation'),(.18,'D_real_published_QTL','#c5844a','True published QTL')]:
 v=q[q.scope==scope].set_index('case').loc[cases];mid=(v.rank_percentile_min+v.rank_percentile_max)/2*100;ax.bar(np.arange(7)+off,mid,width=.36,color=color,label=name)
ax.set_xticks(np.arange(7),cases,rotation=20);ax.set(ylabel='Rank percentile midpoint (%) - lower is better',title='Same seven genes / same 57 seeds: candidate-scope effect')
ax.legend();fig.tight_layout();fig.savefig(O/'figures/real_QTL_candidate_scope.png',bbox_inches='tight');plt.close(fig)
print('SAVED_FIGURES',*[str(p) for p in sorted((O/'figures').glob('*.png'))],sep='\n')
