import builtins
import json
import sys

import pytest

from stab_pred.figures import load_results, main, summary_markdown, write_plots


@pytest.fixture(params=[1, 2])
def report(request):
    return {
        "schema_version": request.param,
        "track1": {"panels": [{"formula": "C2H4O", "method": "CCSD(T) synthetic fixture",
                               "correlations": {"ising_score": {"spearman": 0.5, "kendall_tau_b": 0.33},
                                                "bond_score": {"spearman": None, "kendall_tau_b": None}}}],
                   "macro_average": {}},
        "h2": [{"bond_length_angstrom": 0.74, "method": method, "total_energy_hartree": -1.1,
                "energy_error_hartree": error, "circuit_depth": depth, "estimator_evaluations": depth,
                "converged": True} for method, error, depth in
               (("exact", 0.0, 0), ("VQE", 1e-7, 9), ("ADAPT-VQE", 1e-8, 5))],
        "scn_solver": {"status": "prototype", "review_override": True,
                       "points": [{"bond_length_angstrom": 1.8, "spin_multiplicity": 1,
                                   "scf_converged": True, "cas_accounting_passed": True,
                                   "review": ["Low orbital overlap"], "gate_reasons": []},
                                  {"bond_length_angstrom": 2.0, "spin_multiplicity": 3,
                                   "scf_converged": True, "cas_accounting_passed": False,
                                   "review": [], "gate_reasons": ["CAS accounting failed"]}],
                       "spin_ordering": [{"bond_length_angstrom": 1.8, "method": "CASCI exact",
                                          "triplet_minus_singlet_hartree": 0.02,
                                          "lower_multiplicity": 1, "both_converged": True}]},
    }


def test_summary_preserves_metrics_review_and_gates(report):
    summary = summary_markdown(report)
    for text in ("C2H4O", "Spearman", "Kendall tau-b", "bond_score", "ADAPT-VQE", "Depth",
                 "Triplet − singlet", "Low orbital overlap", "CAS accounting failed", "**provisional**"):
        assert text in summary


def test_standalone_records_override_unified_sections(report, tmp_path):
    paths = [tmp_path / name for name in ("report.json", "h2.json", "scn.json")]
    for path, value in zip(paths, (report, [], {"status": "skipped", "reason": "Optional solver absent."}), strict=True):
        path.write_text(json.dumps(value), encoding="utf-8")
    loaded = load_results(*paths)
    assert loaded["h2"] == []
    assert "Optional solver absent." in summary_markdown(loaded)


def test_cli_writes_tables_when_matplotlib_is_missing(report, tmp_path, monkeypatch, capsys):
    path = tmp_path / "report.json"
    path.write_text(json.dumps(report), encoding="utf-8")
    original_import = builtins.__import__

    def hide_matplotlib(name, *args, **kwargs):
        if name.startswith("matplotlib"):
            raise ModuleNotFoundError("Matplotlib unavailable", name="matplotlib")
        return original_import(name, *args, **kwargs)

    out = tmp_path / "summary"
    monkeypatch.setattr(builtins, "__import__", hide_matplotlib)
    monkeypatch.setattr(sys, "argv", ["figures", str(path), "--out-dir", str(out), "--plots"])
    main()
    assert "skipped plots" in capsys.readouterr().err
    assert (out / "benchmark-summary.md").is_file()
    assert not list(out.glob("*.png"))


def test_optional_matplotlib_figures(report, tmp_path):
    pytest.importorskip("matplotlib")
    paths = write_plots(report, tmp_path)
    assert {path.name for path in paths} == {"track1-correlations.png", "h2-error-depth.png", "scn-gap-review.png"}
    assert all(path.read_bytes().startswith(b"\x89PNG\r\n\x1a\n") for path in paths)
