"""Make benchmark Markdown tables and optional headless Matplotlib figures."""

import argparse
import json
from pathlib import Path
import sys

from .report import build_report

SCORES = {"ising_score": "Ising", "bond_score": "Bond count"}


def load_results(report_path, h2_path=None, scn_path=None):
    """Read a version 1 or 2 unified report with optional standalone overrides."""
    report = json.loads(report_path.read_text(encoding="utf-8"))
    if not isinstance(report, dict) or report.get("schema_version") not in (1, 2):
        raise ValueError("expected a version 1 or 2 unified benchmark report")
    if h2_path is not None:
        report["h2"] = json.loads(h2_path.read_text(encoding="utf-8"))
    if scn_path is not None:
        report["scn_solver"] = json.loads(scn_path.read_text(encoding="utf-8"))
    if not isinstance(report.get("track1"), dict) or not isinstance(report.get("h2"), list):
        raise ValueError("expected Track 1 panels and a list of H₂ method records")
    for key in ("scn_preflight", "scn_solver"):
        section = report.get(key)
        if section is not None and not isinstance(section, dict):
            raise ValueError(f"{key} must be an object or null")
    return report


def summary_markdown(report):
    """Reuse the report tables and make the interpretation status explicit."""
    solver = report.get("scn_solver")
    _, markdown = build_report(report["track1"], report["h2"], report.get("scn_preflight"), solver)
    note = "ScN spin-state ordering is **provisional**. Review orbital flags and gates alongside the gaps."
    if solver and solver.get("review_override"):
        note += " The solver run used the exploratory review override."
    return markdown.replace("# Stab-Pred benchmark report\n", "# Stab-Pred benchmark summary\n\n" + note + "\n", 1)


def _correlation_plot(figure, panels):
    axis = figure.subplots()
    axis.axhline(0, color="0.75", linewidth=1)
    series = [(score, metric, label) for score in SCORES for metric, label in
              (("spearman", "Spearman"), ("kendall_tau_b", "Kendall τ-b"))]
    for index, (score, metric, label) in enumerate(series):
        points = [(i + 0.16 * (index - 1.5), panel["correlations"][score][metric])
                  for i, panel in enumerate(panels) if panel["correlations"][score][metric] is not None]
        if points:
            axis.scatter(*zip(*points), marker=("o", "s")[index % 2], label=f"{SCORES[score]} · {label}")
    axis.set(ylim=(-1.08, 1.08), ylabel="Rank correlation", title="Track 1 vs. reference energies")
    axis.set_xticks(range(len(panels)), [panel["formula"] for panel in panels], rotation=25, ha="right")
    if axis.collections:
        axis.legend(fontsize="small")
    else:
        axis.text(0.5, 0.5, "No defined correlations", ha="center", transform=axis.transAxes)


def _h2_plot(figure, rows):
    error, depth = figure.subplots(2, 1, sharex=True)
    for method in dict.fromkeys(row["method"] for row in rows):
        group = sorted((row for row in rows if row["method"] == method),
                       key=lambda row: row["bond_length_angstrom"])
        lengths = [row["bond_length_angstrom"] for row in group]
        error.plot(lengths, [row["energy_error_hartree"] for row in group], ".-", label=method)
        depth.plot(lengths, [row["circuit_depth"] for row in group], ".-")
    error.set(title="H₂ vs. exact diagonalization", ylabel="Absolute error (Ha)")
    error.set_yscale("symlog", linthresh=1e-10)
    error.legend(fontsize="small")
    depth.set(xlabel="Bond length (Å)", ylabel="Circuit depth")


def _scn_plot(figure, solver, preflight):
    gap, status = figure.subplots(2, 1, sharex=True)
    ordering = solver.get("spin_ordering", [])
    points = solver.get("points") or preflight.get("points", [])
    gap.axhline(0, color="0.75", linewidth=1)
    for method in dict.fromkeys(row["method"] for row in ordering):
        group = [row for row in ordering if row["method"] == method]
        gap.scatter([row["bond_length_angstrom"] for row in group],
                    [row["triplet_minus_singlet_hartree"] for row in group], label=method, s=24)
    if ordering:
        gap.legend(fontsize="small")
    else:
        gap.text(0.5, 0.5, "No paired energies", ha="center", transform=gap.transAxes)
    gap.set(title="ScN CAS(6,6) · provisional spin ordering", ylabel="Triplet − singlet (Ha)")
    groups = {"Gated": [], "Review": [], "Clear": []}
    for point in points:
        label = "Gated" if point.get("gate_reasons") or not point["scf_converged"] else (
            "Review" if point.get("review") or not point.get("cas_accounting_passed") else "Clear"
        )
        groups[label].append((point["bond_length_angstrom"], point["spin_multiplicity"]))
    for (label, locations), marker in zip(groups.items(), ("x", "^", "o"), strict=True):
        if locations:
            status.scatter(*zip(*locations), marker=marker, label=label)
    if points:
        status.legend(fontsize="small")
    status.set_yticks([1, 3], ["Singlet", "Triplet"])
    status.set(xlabel="Bond length (Å)", ylabel="Orbital status")


def write_plots(report, output):
    """Write available figures. Return None if Matplotlib is absent."""
    try:
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from matplotlib.figure import Figure
    except ModuleNotFoundError as error:
        if error.name != "matplotlib":
            raise
        return None

    paths = []

    def draw(filename, plot, *data):
        figure = Figure(figsize=(7.4, 4.8), layout="constrained")
        FigureCanvasAgg(figure)
        plot(figure, *data)
        figure.suptitle("Track 1 scores: proxies, not validated stability; ScN ordering provisional", fontsize=9)
        path = output / filename
        figure.savefig(path, dpi=160)
        paths.append(path)

    panels = report["track1"]["panels"]
    if panels:
        draw("track1-correlations.png", _correlation_plot, panels)
    if report["h2"]:
        draw("h2-error-depth.png", _h2_plot, report["h2"])
    solver = report.get("scn_solver") or {}
    preflight = report.get("scn_preflight") or {}
    if solver.get("points") or solver.get("spin_ordering") or preflight.get("points"):
        draw("scn-gap-review.png", _scn_plot, solver, preflight)
    return paths


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    parser.add_argument("--h2", type=Path, help="standalone H₂ JSON override")
    parser.add_argument("--scn-solver", type=Path, help="standalone ScN JSON override")
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--plots", action="store_true")
    args = parser.parse_args()
    try:
        report = load_results(args.report, args.h2, args.scn_solver)
        markdown = summary_markdown(report)
        args.out_dir.mkdir(parents=True, exist_ok=True)
        (args.out_dir / "benchmark-summary.md").write_text(markdown, encoding="utf-8")
        if args.plots and write_plots(report, args.out_dir) is None:
            print("Matplotlib is unavailable. Wrote Markdown tables and skipped plots.", file=sys.stderr)
    except (OSError, TypeError, ValueError, KeyError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
