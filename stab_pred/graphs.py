"""Enumerate and validate explicit-atom molecular graphs."""

from __future__ import annotations

from collections.abc import Iterator, Sequence
from itertools import combinations

from rdkit import Chem

VALENCE = {"H": 1, "C": 4, "N": 3, "O": 2, "F": 1, "Cl": 1, "Br": 1, "I": 1}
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
