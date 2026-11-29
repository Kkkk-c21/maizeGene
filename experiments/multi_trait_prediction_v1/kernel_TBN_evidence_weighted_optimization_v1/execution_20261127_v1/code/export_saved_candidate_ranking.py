import csv,sys
from pathlib import Path
import numpy as np
from scipy.stats import rankdata
root=Path(__file__).resolve().parents[1]
z=np.load(sys.argv[1]);column=sys.argv[2];dest=Path(sys.argv[3]);assert not dest.exists()
identity=list(csv.DictReader((root/'rankings/common_gene_identity_order.csv').open(encoding='utf-8-sig')));identity.sort(key=lambda r:r['gene_id_v5'])
ids=np.array([identity[i]['gene_id_v5'] for i in z['candidate_common_indices']]);v=z[column];rank=rankdata(-v,method='average');order=np.lexsort((ids,-v))
with dest.open('x',encoding='utf-8-sig',newline='') as f:
 w=csv.writer(f);w.writerow(['gene_id_v5','score','rank_tied','display_order_only'])
 for j,i in enumerate(order):w.writerow([ids[i],v[i],rank[i],j+1])
