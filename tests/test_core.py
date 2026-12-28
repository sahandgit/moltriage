import numpy as np
import pytest
from moltriage.chem import featurize,nearest_similarity
from moltriage.data import grouped_split
from moltriage.calibration import quantile,scale,calibrate,intervals,evaluate

def test_canonical_and_fingerprint_equivalence():
    a=featurize("CCO"); b=featurize("OCC")
    assert a[0]==b[0]
    np.testing.assert_array_equal(a[3],b[3])
    assert a[2].shape==(8,) and a[3].shape==(512,)

def test_scaffold_variants_and_acyclic():
    assert featurize("Cc1ccccc1")[1]==featurize("Oc1ccccc1")[1]
    assert featurize("CCO")[1]==featurize("CCC")[1]
    assert featurize("CC(C)C")[1]!=featurize("CCCC")[1]

@pytest.mark.parametrize("smiles",["","invalid","CC.O","[Na+]"])
def test_input_validation(smiles):
    with pytest.raises(ValueError): featurize(smiles)

def test_tanimoto_known():
    q=np.array([[1,0,1],[0,1,0]])
    b=np.array([[1,1,0]])
    np.testing.assert_allclose(nearest_similarity(q,b),[1/3,1/2],rtol=1e-6)

def test_similarity_validation():
    with pytest.raises(ValueError): nearest_similarity([[2]],[[1]])

def test_no_group_leakage_and_reproducibility():
    groups=np.repeat([str(i) for i in range(30)], 3)
    a=grouped_split(groups,5); b=grouped_split(groups,5)
    np.testing.assert_array_equal(a,b)
    for g in set(groups): assert len(set(a[groups==g]))==1
    assert set(a)=={"train","validation","calibration","test"}

def test_finite_sample_rank_and_insufficient():
    assert quantile(np.arange(1,11),.2)==9
    assert np.isinf(quantile([1,2],.1))
    with pytest.raises(ValueError): quantile([-1],.2)

def test_scale_widens_with_distance():
    np.testing.assert_allclose(scale([0,.5,1]),[3,2,1])

def test_group_calibration_matches_manual_max():
    y=np.arange(1,9); p=np.zeros(8); sim=np.ones(8)
    g=np.repeat(["a","b","c","d"],2)
    q=calibrate(y,p,sim,g,alpha=.4)
    assert q["group_max"]==6
    assert q["adaptive"]==6

def test_intervals_and_group_metrics():
    q={"global":1.,"adaptive":1.,"group_max":2.}
    res=intervals(np.array([0.,0.]),[1,0],q)
    np.testing.assert_allclose(res["adaptive"][1],[1,3])
    m=evaluate([0.,2.,2.],[0.,0.,0.],["a","a","b"],[-1,-1,-1],[1,1,3])
    assert m["coverage"]==pytest.approx(2/3)
    assert m["macro_scaffold_coverage"]==.75
    assert m["all_members_scaffold_coverage"]==.5
    assert evaluate([1],[1],["a"],[0],[2],np.array([False]))=={"n":0}
