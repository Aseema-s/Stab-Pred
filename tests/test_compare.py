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


@pytest.fixture
def external_panel():
    return {"formula": "C2H4O", "atoms": C2H4O, "method": "DFT example",
            "unit": "Ha", "source": "Synthetic test values",
            "references": {"CC=O": -153.2, "C=CO": -153.18, "C1CO1": -153.15}}


def test_external_reference_units_and_source(external_panel):
    from stab_pred.compare import validate_reference_panel

    panel = validate_reference_panel(external_panel)
    result = compare_panels([panel])["panels"][0]
    assert result["unit"] == "hartree"
    assert result["source"] == "Synthetic test values"
    assert set(row["smiles"] for row in result["rows"]) == set(external_panel["references"])


@pytest.mark.parametrize("changes, message", [
    ({"unit": "kelvin"}, "unit must be"),
    ({"unit": {"CC=O": "Ha"}}, "nonempty string"),
    ({"formula": "C2H6O"}, "Hill notation"),
    ({"atoms": ["Cl", "H"]}, "explicit"),
    ({"method": " "}, "nonempty string"),
    ({"references": {"CC=O": "-153 Ha"}}, "finite numbers"),
    ({"references": {"CC=O": True}}, "finite numbers"),
    ({"references": {"CC=O": float("nan")}}, "finite"),
    ({"energy_units": "hartree"}, "optional source"),
])
def test_invalid_reference_schema(external_panel, changes, message):
    from stab_pred.compare import validate_reference_panel

    with pytest.raises(ValueError, match=message):
        validate_reference_panel({**external_panel, **changes})


def test_reference_import_rejects_duplicate_smiles_keys(tmp_path):
    from stab_pred.compare import load_reference_panels

    path = tmp_path / "duplicates.json"
    path.write_text('[{"references":{"CC=O":1,"CC=O":2}}]', encoding="utf-8")
    with pytest.raises(ValueError, match="duplicate JSON key"):
        load_reference_panels([path])


def test_validate_only_checks_cli_candidate_coverage(tmp_path, external_panel, monkeypatch, capsys):
    import json
    import sys

    from stab_pred.compare import main

    path = tmp_path / "references.json"
    path.write_text(json.dumps([external_panel]), encoding="utf-8")
    monkeypatch.setattr(sys, "argv", ["compare", "--references", str(path), "--validate-only"])
    main()
    assert json.loads(capsys.readouterr().out) == {"status": "valid", "formulas": ["C2H4O"]}
    del external_panel["references"]["C=CO"]
    path.write_text(json.dumps([external_panel]), encoding="utf-8")
    with pytest.raises(SystemExit) as error:
        main()
    assert error.value.code == 2
    assert "one finite energy per canonical SMILES" in capsys.readouterr().err
