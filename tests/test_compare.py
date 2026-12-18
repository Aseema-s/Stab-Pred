import pytest

from stab_pred.compare import C2H4O, compare_panels, correlations, mmff_energy


def test_c2h4o_reference_panel():
    smiles = ("CC=O", "C=CO", "C1CO1")
    references = {name: mmff_energy(name) for name in smiles}
    assert mmff_energy(smiles[0]) == pytest.approx(references[smiles[0]], abs=1e-10)
    report = compare_panels([{"formula": "C2H4O", "atoms": C2H4O, "references": references,
                              "method": "MMFF94", "unit": "kcal/mol"},
                             {"formula": "H2O", "atoms": ["H", "H", "O"],
                              "references": {"O": 0.0}, "method": "MMFF94", "unit": "kcal/mol"}])
    panel = report["panels"][0]
    assert {row["smiles"] for row in panel["rows"]} == set(smiles)
    assert min(row["relative_energy"] for row in panel["rows"]) == 0
    for score in ("ising_score", "bond_score"):
        for metric in ("spearman", "kendall_tau_b"):
            average = report["macro_average"][score][metric]
            assert average["formulas_used"] == 1
            assert average["mean"] == panel["correlations"][score][metric]


def test_ties_are_preserved():
    assert correlations([1, 1, 2], [1, 1, 2]) == pytest.approx(
        {"spearman": 1, "kendall_tau_b": 1}
    )
    assert correlations([1, 1, 1], [1, 2, 3]) == {"spearman": None, "kendall_tau_b": None}


def test_incomplete_panel_is_rejected():
    with pytest.raises(ValueError, match="one finite energy"):
        compare_panels([{"formula": "C2H4O", "atoms": C2H4O, "references": {"CC=O": 0.0},
                         "method": "example", "unit": "kcal/mol"}])


def test_two_nontrivial_formulas_contribute_to_aggregate():
    from stab_pred.cli import rank

    panels = []
    for formula, atoms in (("C2H4O", C2H4O), ("C2H2O", list("CCHHO"))):
        # Synthetic references exercise aggregation. They are not physical data.
        names = sorted(dict(rank(atoms)))
        assert len(names) >= 2
        panels.append({"formula": formula, "atoms": atoms, "unit": "arbitrary",
                       "method": "synthetic fixture", "references": dict(zip(names, range(len(names))))})
    result = compare_panels(panels)
    for score in ("ising_score", "bond_score"):
        for metric in ("spearman", "kendall_tau_b"):
            values = [panel["correlations"][score][metric] for panel in result["panels"]]
            assert all(value is not None for value in values)
            assert result["macro_average"][score][metric] == {
                "formulas_used": 2, "mean": pytest.approx(sum(values) / 2),
            }
