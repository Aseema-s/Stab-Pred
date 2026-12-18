"""Electronic-structure candidate and benchmark records."""

from collections import Counter
from dataclasses import dataclass
from math import isfinite
import re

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

    def __post_init__(self) -> None:
        tokens = re.findall(r"([A-Z][a-z]?)([1-9][0-9]*)?", self.formula)
        if not tokens or "".join(symbol + count for symbol, count in tokens) != self.formula:
            raise ValueError("Use a molecular formula with explicit element symbols.")
        if type(self.charge) is not int or not self.basis.strip():
            raise ValueError("An integer charge and a basis are required.")
        spin = self.spin_multiplicity
        if spin is not None and (type(spin) is not int or spin < 1):
            raise ValueError("Spin multiplicity must be a positive integer.")

        composition = Counter()
        for symbol, count in tokens:
            composition[symbol] += int(count or 1)
        if self.geometry is not None:
            actual = Counter(symbol for symbol, *_ in self.geometry)
            if actual != composition or any(
                not all(isfinite(x) for x in xyz) or len(xyz) != 3
                for _, *xyz in self.geometry
            ):
                raise ValueError("Geometry must match the formula and contain finite XYZ coordinates.")
        if self.bond_graph is not None:
            atoms = sum(composition.values())
            pairs = set()
            for i, j, order in self.bond_graph:
                pair = frozenset((i, j))
                if not (0 <= i < atoms and 0 <= j < atoms and i != j and order in (1, 2, 3)) or pair in pairs:
                    raise ValueError("Invalid or repeated bond in candidate graph.")
                pairs.add(pair)

        if self.active_space is not None:
            electrons, orbitals = self.active_space
            if (type(electrons) is not int or type(orbitals) is not int or
                    orbitals < 1 or not 1 <= electrons <= 2 * orbitals):
                raise ValueError("Invalid active-space electron or orbital count.")
            if spin is not None:
                unpaired = spin - 1
                if (electrons - unpaired) % 2 or not 0 <= unpaired <= min(electrons, 2 * orbitals - electrons):
                    raise ValueError("Active space is incompatible with spin multiplicity.")
        if self.active_orbitals is not None:
            indices = self.active_orbitals
            if (self.active_space is None or len(indices) != self.active_space[1] or
                    len(set(indices)) != len(indices) or
                    any(type(i) is not int or i < 0 for i in indices)):
                raise ValueError("Active orbital indices must be unique, nonnegative and match the CAS size.")


@dataclass(frozen=True, slots=True)
class BenchmarkRecord:
    candidate: Candidate
    bond_length_angstrom: float
    method: str
    total_energy_hartree: float
    energy_error_hartree: float
    circuit_depth: int
    estimator_evaluations: int
    converged: bool
