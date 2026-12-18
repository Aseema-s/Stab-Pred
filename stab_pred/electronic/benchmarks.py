"""Benchmark inputs and the ScN active-space preflight."""

from dataclasses import replace
from math import isclose

from . import Candidate

H2_BOND_LENGTHS_ANGSTROM = (0.4, 0.6, 0.74, 1.0, 1.5, 2.0, 3.0)
H2_SCAN = tuple(
    Candidate(
        formula="H2", charge=0, spin_multiplicity=1, basis="STO-3G",
        bond_graph=((0, 1, 1),),
        geometry=(("H", 0.0, 0.0, 0.0), ("H", 0.0, 0.0, distance)),
        active_space=(2, 2), active_orbitals=(0, 1),
    )
    for distance in H2_BOND_LENGTHS_ANGSTROM
)

SCN_BOND_LENGTHS_ANGSTROM = (1.5, 1.65, 1.8, 2.0, 2.3, 2.8)
SCN_ATOMIC_ELECTRONS = (21, 7)
SCN_ECP_CORE_ELECTRONS = (10, 0)
SCN_EXPLICIT_ELECTRONS = sum(SCN_ATOMIC_ELECTRONS) - sum(SCN_ECP_CORE_ELECTRONS)
SCN_GAS_PHASE = Candidate(
    formula="ScN", charge=0, spin_multiplicity=1, basis="LANL2DZ",
    ecp="LANL2DZ", active_space=(6, 6),
    geometry=(("Sc", 0.0, 0.0, 0.0), ("N", 0.0, 0.0, 1.8)),
)
# Multiplicities are screening targets. Neither is assumed to be the ground state.
SCN_SCAN = tuple(
    replace(SCN_GAS_PHASE, spin_multiplicity=multiplicity,
            geometry=(("Sc", 0.0, 0.0, 0.0), ("N", 0.0, 0.0, distance)))
    for multiplicity in (1, 3)
    for distance in SCN_BOND_LENGTHS_ANGSTROM
)


def validate_scn_active_space(candidate: Candidate, occupations: tuple[float, ...],
                              core_electrons: tuple[int, int]) -> None:
    """Audit ECP counts and an explicit CAS against reference MO occupations."""
    if candidate not in SCN_SCAN and replace(candidate, active_orbitals=None) not in SCN_SCAN:
        raise ValueError("Use a candidate from the ScN scan.")
    if core_electrons != SCN_ECP_CORE_ELECTRONS:
        raise ValueError("Expected a ten-electron Sc ECP and all-electron N.")
    if (any(not 0 <= occ <= 2 for occ in occupations) or
            not isclose(sum(occupations), SCN_EXPLICIT_ELECTRONS, abs_tol=1e-8)):
        raise ValueError("Reference occupations must account for 18 explicit electrons.")
    active = candidate.active_orbitals
    if active is None or max(active) >= len(occupations):
        raise ValueError("Choose six active orbitals within the reference MO space.")
    if not isclose(sum(occupations[i] for i in active), 6.0, abs_tol=1e-8):
        raise ValueError("Selected orbitals must contain six reference electrons.")
    inactive = [occ for i, occ in enumerate(occupations) if i not in active]
    if any(not (isclose(occ, 0.0, abs_tol=1e-8) or isclose(occ, 2.0, abs_tol=1e-8))
           for occ in inactive):
        raise ValueError("Singly occupied orbitals must remain active.")
