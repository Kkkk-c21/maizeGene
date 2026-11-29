from pathlib import Path
import pandas as pd,numpy as np,json
r=Path(__file__).resolve().parents[1]; a=pd.read_csv(r/'results/cellulose_candidates.csv'); b=pd.read_csv(r/'sources/official_cellulose_top50_observed.csv'); z=b.merge(a,left_on='gene_v3',right_on='gene_id_original',validate='one_to_one'); assert len(z)==50; assert (z['rank']==z['candidate_rank']).all(); assert np.max(abs(z.score-z.raw_score_lls_sum))<.00005
z.to_csv(r/'results/cellulose_website_comparison.csv',index=False)
obj=dict(status='PASS',compared_rows=len(z),competition_ranks_all_match=True,scores_all_match_at_4_decimal_display_precision=True,max_abs_score_difference=float(np.max(abs(z.score-z.raw_score_lls_sum))),website='https://www.inetbio.org/maizenet/gp.php',input='official built-in 20 RefGen_v3 cellulose synthase genes',scope='current live website, not 2019 TableS2',website_auc='blank_not_returned')
(r/'audit/website_comparison.json').write_text(json.dumps(obj,indent=2),encoding='utf-8');print(obj)
