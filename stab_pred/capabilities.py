"""Declared screening boundary; this is not a chemical validator."""

SUPPORTED_ELEMENTS = frozenset(("H", "C", "N", "O", "F", "Cl", "Br", "I"))
NOBLE_GASES = frozenset(("He", "Ne", "Ar", "Kr", "Xe", "Rn", "Og"))
GRAPH_REGIME = "neutral_2d_graph"
DEFERRED_REGIMES = ("ions", "radicals", "hypervalent", "coordination", "metals", "crystals")


def classify(atoms, regime=GRAPH_REGIME):
    """Classify declared scope, not molecular stability or existence."""
    if not isinstance(atoms, (list, tuple)) or not 2 <= len(atoms) <= 8:
        return "invalid_input"
    if any(not isinstance(atom, str) or not atom for atom in atoms):
        return "invalid_input"
    if any(atom in NOBLE_GASES for atom in atoms):
        return "excluded_noble_gas"
    if regime != GRAPH_REGIME:
        return "deferred_regime"
    if any(atom not in SUPPORTED_ELEMENTS for atom in atoms):
        return "deferred_or_unknown_element"
    return "supported_graph_screening"