import unittest

import numpy as np
from scipy import sparse

from build_features import family_components,fold_assignment
from train_models import neighbors,mid_percentile,fuse,mix_species

class TestModel(unittest.TestCase):
    def test_weighted_jaccard_and_self_exclusion(self):
        mat=sparse.csr_matrix([[3.,0],[3.,1.],[0,1.]])
        mass=np.asarray(mat.sum(axis=1)).ravel()
        votes=neighbors((mat,mass,np.ones(2)),np.arange(3),np.array([0,1]),"domain",{"batch":2,"k":25})
        np.testing.assert_array_equal(votes.toarray(),[[0,1],[1,0],[0,1]])
        q=neighbors((mat,mass,np.ones(2)),np.array([1]),np.array([0,2]),"domain",{"batch":1,"k":25})
        np.testing.assert_allclose(q.toarray(),[[.75,.25]])

    def test_calibration_exact_coverage_and_missing_votes(self):
        raw={"domain":sparse.csr_matrix([[1.,0],[0,0],[0,0]]),
             "ortholog":sparse.csr_matrix([[0,2.],[0,0],[1,0]]),
             "pan":sparse.csr_matrix([[0,0],[0,0],[0,0]])}
        ref={"domain":np.array([.1,1.]),"ortholog":np.array([1.,2.]),"pan":np.array([])}
        out,group,_=fuse(raw,ref)
        np.testing.assert_array_equal(group,[3,0,2])
        np.testing.assert_allclose(out.toarray(),[[.375,.375],[0,0],[.25,0]])
        np.testing.assert_allclose(mid_percentile(np.array([1.]),np.array([0.,1.,1.,4.])),[.5])

    def test_species_scales_only_available_species(self):
        a=sparse.csr_matrix([[1.,0],[.8,0],[0,0]])
        b=sparse.csr_matrix([[0,0],[0,.4],[0,1.]])
        np.testing.assert_allclose(mix_species(a,b).toarray(),[[1.,0],[.4,.2],[0,1.]])

    def test_family_links_through_non_development_gene(self):
        mat=sparse.csr_matrix([[1,0],[1,1],[0,1],[0,0],[0,0],[0,0]])
        groups=family_components([mat],6)
        self.assertEqual(groups[0],groups[2])
        split,_,_=fold_assignment(groups,np.array([0,2,3,4,5]),2,5)
        self.assertEqual(split[0],split[2])

    def test_pan_large_family_shrinks_absolute_vote(self):
        mat=sparse.csr_matrix([[.2,0],[.2,0],[0,.6],[0,.6]])
        vote=neighbors((mat,None,np.ones(2)),np.array([0,2]),np.array([1,3]),"pan",{"batch":2,"k":5})
        np.testing.assert_allclose(vote.toarray(),[[.2,0],[0,.6]])

if __name__=="__main__":
    unittest.main()

