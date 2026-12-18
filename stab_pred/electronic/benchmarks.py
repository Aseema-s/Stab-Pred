"""Proposed inputs for Track 2, with no solver dependencies or results."""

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

SCN_GAS_PHASE = Candidate(
    formula="ScN", charge=0, spin_multiplicity=None,
    basis="LANL2DZ", ecp="LANL2DZ", active_space=(6, 6),
)
# Supply a geometry, a spin multiplicity, audited element-specific ECP coverage,
# and verified active-orbital indices before passing ScN to a solver.
