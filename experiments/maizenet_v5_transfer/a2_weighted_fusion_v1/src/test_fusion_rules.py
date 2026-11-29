"""Small adversarial checks: missingness, constant scores and exact ties."""
import numpy as np
from run_fusion import normalize,weighted,measure,complement

def main():
    a,_=normalize([10,20,np.nan,30]);m,_=normalize([np.nan,4,8,np.nan])
    np.testing.assert_allclose(a,[0,.5,np.nan,1],equal_nan=True)
    np.testing.assert_allclose(m,[np.nan,0,1,np.nan],equal_nan=True)
    aware,s=weighted(a,m,70,'missing_aware')
    zero,z=weighted(a,m,70,'missing_zero')
    np.testing.assert_allclose(aware,[0,.35,1,1]);np.testing.assert_allclose(zero,[0,.35,.3,.7])
    np.testing.assert_allclose(weighted(a,m,100,'missing_aware')[0],a,equal_nan=True)
    np.testing.assert_allclose(weighted(a,m,100,'missing_zero')[0],a,equal_nan=True)
    # The missing-aware 0:100 endpoint explicitly retains A for unavailable M.
    np.testing.assert_allclose(weighted(a,m,0,'missing_aware')[0],[0,0,1,1])
    absent=np.full(4,np.nan)
    assert not np.isfinite(weighted(a,absent,0,'missing_zero')[0]).any()
    np.testing.assert_allclose(weighted(a,absent,70,'missing_aware')[0],a,equal_nan=True)
    c,meta=normalize([7,np.nan,7]);assert meta['constant']
    np.testing.assert_allclose(c,[0,np.nan,0],equal_nan=True)
    x,details,order=measure(np.array([3.,2.,2.,np.nan]),np.array(['a','b','c','d']),['b','d','e'],3)
    assert abs(x['MRR_original']-((1/2+1/3)/2)/3)<1e-15
    assert x['actual_hits@50']==1 and x['original_positive_count']==3 and x['in_space_positive_count']==2
    y,_,_=measure(np.array([3.,2.,2.,np.nan]),np.array(['a','b','c','d']),['b'],1)
    assert details[0]['rank_min']==2 and details[0]['rank_max']==3
    overlap=complement(np.array([4.,3.,2.,1.]),np.array([np.nan,2.,3.,np.nan]),np.array(['a','b','c','d']),['a','c'])
    assert overlap[0]['candidate_intersection']==2 and overlap[0]['A_only_positive_hits']==1
    print('PASS: finite-only Min-Max, missing policies, endpoints, no valid seed, constant branch, exact-tie MRR and integer hits')

if __name__=='__main__': main()
