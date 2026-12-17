"""Enumerate small molecular graphs and rank them by a toy Ising score."""

from __future__ import annotations

import argparse
from collections.abc import Iterator, Sequence
from itertools import combinations
from math import pi

from qiskit import QuantumCircuit
from qiskit.primitives import StatevectorEstimator
from qiskit.quantum_info import SparsePauliOp
from rdkit import Chem

VALENCE = {"H": 1, "C": 4, "N": 3, "O": 2}
BONDS = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE}
Edge = tuple[int, int, int]


def bond_graphs(atoms: Sequence[str]) -> Iterator[tuple[Edge, ...]]:
    """Yield labeled graphs whose bond-order sums match every valence."""
    remaining = [VALENCE[atom] for atom in atoms]
    pairs = list(combinations(range(len(atoms)), 2))
    edges: list[Edge] = []

    def visit(index: int) -> Iterator[tuple[Edge, ...]]:
        if index == len(pairs):
            if not any(remaining):
                yield tuple(edges)
            return

        i, j = pairs[index]
        max_order = min(3, remaining[i], remaining[j])
        for order in range(max_order + 1):
            remaining[i] -= order
            remaining[j] -= order
            if order:
                edges.append((i, j, order))
            yield from visit(index + 1)
            if order:
                edges.pop()
            remaining[i] += order
            remaining[j] += order

    if atoms and sum(remaining) % 2 == 0:
        yield from visit(0)


def structure(atoms: Sequence[str], edges: Sequence[Edge]) -> str | None:
    """Return a canonical SMILES key for a connected, sanitized graph."""
    if not atoms:
        return None
    neighbors: list[list[int]] = [[] for _ in atoms]
    for i, j, _ in edges:
        neighbors[i].append(j)
        neighbors[j].append(i)

    seen = {0}
    stack = [0]
    while stack:
        for neighbor in neighbors[stack.pop()]:
            if neighbor not in seen:
                seen.add(neighbor)
                stack.append(neighbor)
    if len(seen) != len(atoms):
        return None

    builder = Chem.RWMol()
    for symbol in atoms:
        atom = Chem.Atom(symbol)
        atom.SetNoImplicit(True)
        builder.AddAtom(atom)
    for i, j, order in edges:
        builder.AddBond(i, j, BONDS[order])

    molecule = builder.GetMol()
    status = Chem.SanitizeMol(molecule, catchErrors=True)
    if status != Chem.SanitizeFlags.SANITIZE_NONE:
        return None
    if any(atom.GetNumRadicalElectrons() for atom in molecule.GetAtoms()):
        return None
    return Chem.MolToSmiles(Chem.RemoveHs(molecule), canonical=True)


def ising_score(
    qubits: int, edges: Sequence[Edge], estimator: StatevectorEstimator
) -> float:
    """Evaluate the dimensionless, bond-weighted ZZ expectation."""
    if not edges:
        raise ValueError("The Ising score requires at least one bond.")
    circuit = QuantumCircuit(qubits)
    total_order = sum(order for _, _, order in edges)
    terms = []
    for i, j, order in edges:
        circuit.rxx(pi * order / 8, i, j)
        terms.append(("ZZ", [i, j], -order / total_order))

    observable = SparsePauliOp.from_sparse_list(terms, num_qubits=qubits)
    result = estimator.run([(circuit, observable)]).result()
    return float(result[0].data.evs.item())


def rank(atoms: Sequence[str]) -> list[tuple[str, float]]:
    """Return unique candidates ordered by score and then canonical SMILES."""
    if isinstance(atoms, str) or not 2 <= len(atoms) <= 8 or any(
        atom not in VALENCE for atom in atoms
    ):
        raise ValueError("Supply 2 to 8 explicit atoms drawn from H, C, N and O.")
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

    if not rows:
        print("No candidate in the supported valence model.")
    for smiles, score in rows:
        print(f"{smiles:16} {score: .6f}")


if __name__ == "__main__":
    main()
