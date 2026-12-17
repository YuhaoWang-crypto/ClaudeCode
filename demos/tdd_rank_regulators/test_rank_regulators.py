from rank_regulators import rank_regulators


def test_single_edge_gives_its_regulator_one_target():
    assert rank_regulators([("TP53", "MDM2")]) == [("TP53", 1)]


def test_regulators_are_ranked_by_number_of_targets():
    edges = [("MYC", "CDK4"), ("TP53", "MDM2"), ("MYC", "NPM1"), ("MYC", "ODC1"), ("TP53", "CDKN1A")]
    assert rank_regulators(edges) == [("MYC", 3), ("TP53", 2)]


def test_duplicate_edges_count_as_one_target():
    edges = [("TP53", "MDM2"), ("TP53", "MDM2"), ("MYC", "CDK4"), ("MYC", "NPM1")]
    assert rank_regulators(edges) == [("MYC", 2), ("TP53", 1)]


def test_ties_are_broken_alphabetically():
    edges = [("SOX2", "NANOG"), ("OCT4", "NANOG"), ("KLF4", "NANOG")]
    assert rank_regulators(edges) == [("KLF4", 1), ("OCT4", 1), ("SOX2", 1)]
