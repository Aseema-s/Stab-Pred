import json
import subprocess
import sys


def test_report_cli_merges_sections_and_preserves_skip_status(tmp_path):
    track1 = {"panels": [{"formula": "C2H4O", "method": "MMFF94",
                         "correlations": {"ising_score": {"spearman": None, "kendall_tau_b": None}}}],
              "macro_average": {}}
    h2 = [{"bond_length_angstrom": 0.74, "method": "exact", "total_energy_hartree": -1.1,
           "energy_error_hartree": 0, "circuit_depth": 0, "estimator_evaluations": 0,
           "converged": True}]
    point = {"bond_length_angstrom": 1.8, "spin_multiplicity": 1,
             "scf_converged": True, "review": ["review orbital"], "methods": []}
    preflight = {"status": "review_required", "points": [point]}
    solver = {"status": "skipped", "reason": "Optional PySCF dependency is missing.", "points": []}
    command = [sys.executable, "-m", "stab_pred.report"]
    for name, data in (("track1", track1), ("h2", h2),
                       ("scn-preflight", preflight), ("scn-solver", solver)):
        path = tmp_path / f"{name}.json"
        path.write_text(json.dumps(data), encoding="utf-8")
        command.extend((f"--{name}", str(path)))
    subprocess.run([*command, "--out", str(tmp_path / "combined")], check=True)
    output = json.loads((tmp_path / "combined.json").read_text(encoding="utf-8"))
    notice = output.pop("interpretation")
    assert "heuristic proxies" in notice
    assert "ScN spin-state ordering remains provisional" in notice
    assert output == {"schema_version": 2, "track1": track1, "h2": h2,
                      "scn_preflight": preflight, "scn_solver": solver}
    markdown = (tmp_path / "combined.md").read_text(encoding="utf-8")
    assert notice in markdown
    for text in ("C2H4O", "0.74", "review orbital", "Optional PySCF"):
        assert text in markdown
