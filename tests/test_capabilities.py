from stab_pred.capabilities import classify, DEFERRED_REGIMES, NOBLE_GASES


def test_supported_and_invalid():
    assert classify(["H", "Cl"]) == "supported_graph_screening"
    assert classify(["H"] * 8) == "supported_graph_screening"
    for atoms in ([], ["H"], ["H"] * 9, "H Cl", ["H", 8], ["H", []]):
        assert classify(atoms) == "invalid_input"
    for atom in ("H", "C", "N", "O", "F", "Cl", "Br", "I"):
        assert classify(["H", atom]) == "supported_graph_screening"


def test_excluded_and_deferred():
    assert NOBLE_GASES == frozenset(("He", "Ne", "Ar", "Kr", "Xe", "Rn", "Og"))
    for atom in NOBLE_GASES:
        assert classify(["H", atom]) == "excluded_noble_gas"
    assert set(DEFERRED_REGIMES) == {"ions", "radicals", "hypervalent", "coordination", "metals", "crystals"}
    for regime in DEFERRED_REGIMES:
        assert classify(["H", "Cl"], regime) == "deferred_regime"
    for atom in ("Sc", "P", "Xx"):
        assert classify(["H", atom]) == "deferred_or_unknown_element"