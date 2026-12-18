"""Track 2 records for planned electronic-structure experiments."""

from dataclasses import dataclass

Geometry = tuple[tuple[str, float, float, float], ...]
BondGraph = tuple[tuple[int, int, int], ...]


@dataclass(frozen=True, slots=True)
class Candidate:
    """Geometry uses angstroms. Explicit orbital indices are zero-based."""

    formula: str
    charge: int
    spin_multiplicity: int | None
    basis: str
    bond_graph: BondGraph | None = None
    geometry: Geometry | None = None
    ecp: str | None = None
    active_space: tuple[int, int] | None = None
    active_orbitals: tuple[int, ...] | None = None
