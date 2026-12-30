from kessler_sim.study_provenance import OLD, CORRECTED, compatible


def test_reuse_only_nonimpact_exact_known_correction():
    current=dict(CORRECTED, other='same')
    old=dict(OLD, other='same')
    assert compatible(current,current,impact=True)
    assert compatible(old,current,impact=False)
    assert not compatible(old,current,impact=True)
    assert not compatible(dict(old,other='changed'),current,impact=False)
    assert not compatible(old,dict(current,**{'study.py':'another revision'}),impact=False)
