"""Rank candidate graphs and expose the Track 1 command line."""

from __future__ import annotations

import argparse
from collections.abc import Sequence

from qiskit.primitives import StatevectorEstimator

from .graphs import VALENCE, bond_graphs, structure
from .ising import ising_score


def rank_graphs(atoms: Sequence[str]) -> list[dict]:
    """Return ranked canonical SMILES with the exact explicit-atom scored graph."""
    if isinstance(atoms, str) or not 2 <= len(atoms) <= 8 or any(
        atom not in VALENCE for atom in atoms
    ):
        raise ValueError("Supply 2 to 8 explicit atoms drawn from H, C, N, O, F, Cl, Br and I.")
    atoms = tuple(sorted(atoms))
    estimator = StatevectorEstimator()
    scores: dict[str, dict] = {}
    for edges in bond_graphs(atoms):
        smiles = structure(atoms, edges)
        if smiles is not None and smiles not in scores:
            scores[smiles] = {"smiles": smiles, "score": ising_score(len(atoms), edges, estimator),
                              "atoms": list(atoms), "edges": [list(edge) for edge in edges]}
    return sorted(scores.values(), key=lambda row: (row["score"], row["smiles"]))


def rank(atoms: Sequence[str]) -> list[tuple[str, float]]:
    """Backwards-compatible ranked (SMILES, score) pairs."""
    return [(row["smiles"], row["score"]) for row in rank_graphs(atoms)]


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
