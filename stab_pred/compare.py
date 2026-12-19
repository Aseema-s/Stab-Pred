"""Compare Track 1 scores to same-formula classical energy references."""

import argparse
from collections import Counter
import json
from math import isfinite
from pathlib import Path
from statistics import mean

from rdkit import Chem, rdBase
from rdkit.Chem import AllChem
from scipy.stats import kendalltau, spearmanr

from .cli import rank
from .graphs import VALENCE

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


def compare_panel(formula, atoms, references, method, unit, source=None):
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
    provenance = {"source": source} if source else {}
    return {"formula": formula, "method": method, "unit": unit, "rows": rows, **provenance,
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


ENERGY_UNITS = {
    "ha": "hartree", "hartree": "hartree", "eh": "hartree",
    "ev": "eV", "kcal/mol": "kcal/mol", "kj/mol": "kJ/mol",
}


def validate_reference_panel(panel):
    """Validate the external schema and normalize its energy unit label."""
    required = {"formula", "atoms", "method", "unit", "references"}
    if not isinstance(panel, dict) or not required <= panel.keys() or panel.keys() - required - {"source"}:
        raise ValueError("expected formula, atoms, method, unit, references and optional source")
    atoms = panel["atoms"]
    if not isinstance(atoms, list) or not 2 <= len(atoms) <= 8 or any(
        not isinstance(atom, str) or atom not in VALENCE for atom in atoms
    ):
        raise ValueError("atoms must contain 2–8 explicit H, C, N, O symbols")
    counts = Counter(atoms)
    order = (["C", "H"] + sorted(counts.keys() - {"C", "H"}) if "C" in counts else sorted(counts))
    formula = "".join(atom + (str(counts[atom]) if counts[atom] > 1 else "")
                      for atom in order if counts[atom])
    if panel["formula"] != formula:
        raise ValueError(f"formula must match the atom list in Hill notation ({formula})")
    for key in ("method", "unit", "source"):
        if key in panel and (not isinstance(panel[key], str) or not panel[key].strip()):
            raise ValueError(f"{key} must be a nonempty string")
    unit = ENERGY_UNITS.get(panel["unit"].strip().casefold())
    if unit is None:
        raise ValueError("unit must be hartree (Ha or Eh), eV, kcal/mol or kJ/mol")
    references = panel["references"]
    if not isinstance(references, dict) or not references:
        raise ValueError("references must map canonical SMILES to energies")
    energies = {}
    for smiles, value in references.items():
        if not isinstance(smiles, str) or not smiles or type(value) not in (int, float):
            raise ValueError("references must map canonical SMILES to finite numbers")
        number = float(value)
        if not isfinite(number):
            raise ValueError(f"{smiles}: energy must be finite")
        energies[smiles] = number
    if not isfinite(max(energies.values()) - min(energies.values())):
        raise ValueError("relative energy differences must be finite")
    return {**panel, "unit": unit, "method": panel["method"].strip(), "references": energies}


def _unique_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key {key!r}")
        result[key] = value
    return result


def load_reference_panels(paths):
    """Read and validate one or more external reference files."""
    panels = []
    for path in paths:
        try:
            entries = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=_unique_object)
        except (OSError, ValueError) as error:
            raise ValueError(f"{path}: {error}") from error
        if not isinstance(entries, list) or not entries:
            raise ValueError(f"{path}: expected a nonempty array of formula panels")
        for position, entry in enumerate(entries, start=1):
            try:
                panels.append(validate_reference_panel(entry))
            except (ValueError, OverflowError) as error:
                raise ValueError(f"{path}, panel {position}: {error}") from error
    return panels


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--references", type=Path, action="append",
                        help="JSON array of reference-energy panels (repeatable)")
    parser.add_argument("--validate-only", action="store_true",
                        help="Check external schema, units and candidate coverage")
    args = parser.parse_args()
    if args.validate_only and not args.references:
        parser.error("--validate-only requires --references")
    try:
        if args.references:
            panels = load_reference_panels(args.references)
        else:
            panels = [{"formula": "C2H4O", "atoms": C2H4O,
                       "method": "ETKDGv3/MMFF94 force-field baseline", "unit": "kcal/mol",
                       "references": {smiles: mmff_energy(smiles) for smiles, _ in rank(C2H4O)}}]
        report = compare_panels(panels)
    except ValueError as error:
        parser.error(str(error))
    if args.validate_only:
        report = {"status": "valid", "formulas": [panel["formula"] for panel in panels]}
    elif not args.references:
        report["reference_settings"] = {"rdkit": rdBase.rdkitVersion, "seed": SEED,
                                        "conformers_requested": CONFORMERS}
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
