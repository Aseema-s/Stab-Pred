"""Merge generated Track 1, H2 and ScN JSON into JSON and Markdown."""

import argparse
import json
from pathlib import Path


def _cell(value):
    if value is None:
        return "—"
    if isinstance(value, float):
        return f"{value:.8g}"
    return str(value).replace("|", r"\|").replace("\n", " ")


def _table(lines, headers, rows):
    lines.append("| " + " | ".join(headers) + " |")
    lines.append("| " + " | ".join("---" for _ in headers) + " |")
    for row in rows:
        lines.append("| " + " | ".join(_cell(value) for value in row) + " |")
    lines.append("")


def build_report(track1, h2, scn_preflight=None, scn_solver=None):
    """Preserve the inputs verbatim and derive a human-readable projection."""
    combined = {"schema_version": 2, "track1": track1, "h2": h2,
                "scn_preflight": scn_preflight, "scn_solver": scn_solver}
    lines = ["# Stab-Pred benchmark report", "", "## Track 1 reference correlations", ""]
    notice = ("Graph, force-field and Ising scores are heuristic proxies, not validated physical or thermodynamic stability. "
              "ScN spin-state ordering remains provisional.")
    combined["interpretation"] = notice
    lines.insert(2, notice)
    _table(lines, ("Formula", "Method", "Score", "Spearman", "Kendall tau-b"), (
        (panel["formula"], panel["method"], score, values["spearman"], values["kendall_tau_b"])
        for panel in track1["panels"] for score, values in panel["correlations"].items()
    ))
    _table(lines, ("Score", "Metric", "Macro mean", "Formulas used"), (
        (score, metric, stats["mean"], stats["formulas_used"])
        for score, metrics in track1["macro_average"].items() for metric, stats in metrics.items()
    ))
    lines.extend(["## H₂ benchmark", ""])
    headers = ("Length (Å)", "Method", "Total (Ha)", "Absolute error (Ha)", "Depth", "Evaluations", "Converged")

    def method_cells(row):
        return (row["bond_length_angstrom"], row["method"], row["total_energy_hartree"],
                row["energy_error_hartree"], row["circuit_depth"], row["estimator_evaluations"],
                row["converged"])

    _table(lines, headers, (method_cells(row) for row in h2))
    for title, section in (("ScN orbital preflight", scn_preflight), ("ScN solver", scn_solver)):
        if section is None:
            continue
        lines.extend([f"## {title}", "", f"Status: {_cell(section['status'])}", ""])
        if section.get("reason"):
            lines.extend([_cell(section["reason"]), ""])
        points = section.get("points", [])
        if not points:
            continue
        _table(lines, ("Length (Å)", "Multiplicity", "SCF converged", "CAS accounting", "Review and gates"), (
            (row["bond_length_angstrom"], row["spin_multiplicity"], row["scf_converged"],
             row.get("cas_accounting_passed"), "; ".join(dict.fromkeys(
                 row.get("review", []) + row.get("gate_reasons", [])))) for row in points
        ))
        methods = [(point["spin_multiplicity"], *method_cells(row))
                   for point in points for row in point.get("methods", [])]
        if methods:
            _table(lines, ("Multiplicity", *headers), methods)
        ordering = section.get("spin_ordering", [])
        if ordering:
            _table(lines, ("Length (Å)", "Method", "Triplet − singlet (Ha)", "Lower multiplicity", "Both converged"), (
                (row["bond_length_angstrom"], row["method"], row["triplet_minus_singlet_hartree"],
                 row["lower_multiplicity"], row["both_converged"]) for row in ordering
            ))
    return combined, "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("track1", "h2", "scn-preflight", "scn-solver"):
        parser.add_argument(f"--{flag}", type=Path, required=flag in ("track1", "h2"))
    parser.add_argument("--out", type=Path, required=True, help="output stem for .json and .md")
    args = parser.parse_args()
    if args.scn_preflight is None and args.scn_solver is None:
        parser.error("provide --scn-preflight or --scn-solver")

    def load(path):
        return json.loads(path.read_text(encoding="utf-8")) if path else None

    paths = [args.track1, args.h2, args.scn_preflight, args.scn_solver]
    outputs = [Path(str(args.out) + extension) for extension in (".json", ".md")]
    if any(output.resolve() == path.resolve() for output in outputs for path in paths if path):
        parser.error("output files must differ from input files")
    try:
        combined, markdown = build_report(*(load(path) for path in paths))
        serialized = json.dumps(combined, indent=2, allow_nan=False) + "\n"
    except (OSError, TypeError, KeyError, ValueError) as error:
        parser.error(f"invalid benchmark input: {error}")
    outputs[0].write_text(serialized, encoding="utf-8")
    outputs[1].write_text(markdown, encoding="utf-8")


if __name__ == "__main__":
    main()
