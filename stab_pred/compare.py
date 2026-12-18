"""Compare Track 1 scores to same-formula classical energy references."""

import argparse
import json
from math import isfinite
from pathlib import Path
from statistics import mean

from rdkit import Chem, rdBase
from rdkit.Chem import AllChem
from scipy.stats import kendalltau, spearmanr

from .cli import rank

C2H4O = ["C", "C", "H", "H", "H", "H", "O"]
SEED = 20261218
CONFORMERS = 20


def mmff_energy(smiles):
    """Return the lowest converged MMFF94 energy in kcal/mol."""
    molecule = Chem.AddHs(Chem.MolFromSmiles(smiles))
    if not AllChem.MMFFHasAllMoleculeParams(molecule):
        raise ValueError(f"MMFF94 does not cover {smiles}.")
    params = AllChem.ETKDGv3()
    params.randomSeed = SEED
    params.numThreads = 1
    conformers = AllChem.EmbedMultipleConfs(molecule, numConfs=CONFORMERS, params=params)
    if not conformers:
        raise ValueError(f"Could not embed {smiles}.")
    energies = AllChem.MMFFOptimizeMoleculeConfs(
        molecule, numThreads=1, maxIters=1000, mmffVariant="MMFF94"
    )
    converged = [energy for status, energy in energies if status == 0 and isfinite(energy)]
    if not converged:
        raise ValueError(f"No converged MMFF94 conformer for {smiles}.")
    return min(converged)


def correlations(scores, energies):
    """Use average ranks and Kendall tau-b. Constant ranks are undefined."""
    if len(set(scores)) < 2 or len(set(energies)) < 2:
        return {"spearman": None, "kendall_tau_b": None}
    return {"spearman": float(spearmanr(scores, energies).statistic),
            "kendall_tau_b": float(kendalltau(scores, energies, variant="b").statistic)}


def compare_panel(formula, atoms, references, method, unit):
    scores = dict(rank(atoms))
    if not scores or set(references) != set(scores) or not all(
        isinstance(value, (int, float)) and not isinstance(value, bool) and isfinite(value)
        for value in references.values()
    ):
        raise ValueError(f"{formula}: provide one finite energy per canonical SMILES.")
    minimum = min(references.values())
    rows = []
    for smiles, score in scores.items():
        graph = Chem.AddHs(Chem.MolFromSmiles(smiles))
        bonds = graph.GetNumBonds()
        rows.append({"smiles": smiles, "ising_score": round(score, 12),
                     "bond_count": bonds, "bond_score": -bonds,
                     "reference_energy": references[smiles],
                     "relative_energy": references[smiles] - minimum})
    energies = [row["reference_energy"] for row in rows]
    return {"formula": formula, "method": method, "unit": unit, "rows": rows,
            "correlations": {key: correlations([row[key] for row in rows], energies)
                             for key in ("ising_score", "bond_score")}}


def compare_panels(panels):
    if not panels or len({panel["formula"] for panel in panels}) != len(panels):
        raise ValueError("Provide at least one panel and one panel per formula.")
    results = [compare_panel(**panel) for panel in panels]
    summary = {}
    for score in ("ising_score", "bond_score"):
        summary[score] = {}
        for metric in ("spearman", "kendall_tau_b"):
            values = [panel["correlations"][score][metric] for panel in results]
            defined = [value for value in values if value is not None]
            summary[score][metric] = {"mean": mean(defined) if defined else None,
                                      "formulas_used": len(defined)}
    return {"panels": results, "macro_average": summary}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--references", type=Path, action="append",
                        help="JSON array of reference-energy panels (repeatable)")
    args = parser.parse_args()
    if args.references:
        panels = []
        for path in args.references:
            entries = json.loads(path.read_text(encoding="utf-8"))
            if not isinstance(entries, list):
                parser.error(f"{path}: expected an array of formula panels")
            panels.extend(entries)
    else:
        panels = [{"formula": "C2H4O", "atoms": C2H4O, "method": "ETKDGv3/MMFF94",
                   "unit": "kcal/mol", "references": {
                       smiles: mmff_energy(smiles) for smiles, _ in rank(C2H4O)
                   }}]
    report = compare_panels(panels)
    if not args.references:
        report["reference_settings"] = {"rdkit": rdBase.rdkitVersion, "seed": SEED,
                                        "conformers_requested": CONFORMERS}
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
