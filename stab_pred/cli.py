"""Rank candidate graphs and expose the Track 1 command line."""

from __future__ import annotations

import argparse
from collections.abc import Sequence

from qiskit.primitives import StatevectorEstimator

from .graphs import VALENCE, bond_graphs, structure
from .ising import ising_score


def rank(atoms: Sequence[str]) -> list[tuple[str, float]]:
    """Return unique candidates ordered by score and then canonical SMILES."""
    if isinstance(atoms, str) or not 2 <= len(atoms) <= 8 or any(
        atom not in VALENCE for atom in atoms
    ):
        raise ValueError("Supply 2 to 8 explicit atoms drawn from H, C, N, O, F, Cl, Br and I.")
    atoms = tuple(sorted(atoms))
    estimator = StatevectorEstimator()
    scores: dict[str, float] = {}
    for edges in bond_graphs(atoms):
        smiles = structure(atoms, edges)
        if smiles is not None and smiles not in scores:
            scores[smiles] = ising_score(len(atoms), edges, estimator)
    return sorted(scores.items(), key=lambda row: (row[1], row[0]))


def main() -> None:
    """Run the graph-ranking CLI."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("atoms", nargs="+")
    args = parser.parse_args()
    try:
        rows = rank(args.atoms)
    except ValueError as error:
        parser.error(str(error))

    print("Graph, force-field and Ising scores are heuristic proxies, not validated physical or thermodynamic stability. "
          "ScN spin-state ordering remains provisional.")
    if not rows:
        print("No candidate in the supported valence model.")
    for smiles, score in rows:
        print(f"{smiles:16} {score: .6f}")


if __name__ == "__main__":
    main()
