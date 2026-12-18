from dataclasses import replace

import pytest

from stab_pred.electronic import Candidate
from stab_pred.electronic.benchmarks import (
    H2_BOND_LENGTHS_ANGSTROM,
    H2_SCAN,
    SCN_ECP_CORE_ELECTRONS,
    SCN_EXPLICIT_ELECTRONS,
    SCN_GAS_PHASE,
    SCN_SCAN,
    validate_scn_active_space,
)


@pytest.mark.parametrize("changes, message", [
    ({"geometry": (("H", 0.0, 0.0, 0.0),)}, "Geometry"),
    ({"spin_multiplicity": 2}, "incompatible"),
    ({"active_orbitals": (0, 0)}, "indices"),
    ({"bond_graph": ((0, 2, 1),)}, "bond"),
    ({"formula": "H0"}, "formula"),
    ({"active_space": (5, 2)}, "active-space"),
])
def test_candidate_rejects_invalid_metadata(changes, message):
    with pytest.raises(ValueError, match=message):
        replace(H2_SCAN[0], **changes)


def test_h2_metadata():
    assert all(isinstance(candidate, Candidate) for candidate in H2_SCAN)
    assert tuple(candidate.geometry[1][3] for candidate in H2_SCAN) == H2_BOND_LENGTHS_ANGSTROM
    assert all((candidate.charge, candidate.spin_multiplicity, candidate.active_space)
               == (0, 1, (2, 2)) for candidate in H2_SCAN)


def test_scn_metadata():
    assert len(SCN_SCAN) == 12
    assert {candidate.spin_multiplicity for candidate in SCN_SCAN} == {1, 3}
    assert SCN_ECP_CORE_ELECTRONS == (10, 0)
    assert SCN_EXPLICIT_ELECTRONS == 18
    assert SCN_GAS_PHASE.basis == SCN_GAS_PHASE.ecp == "LANL2DZ"
    assert SCN_GAS_PHASE.active_space == (6, 6)
    assert SCN_GAS_PHASE.active_orbitals is None


def test_scn_active_selection_preflight():
    occupations = (2.0,) * 9 + (0.0,) * 3
    selected = replace(SCN_GAS_PHASE, active_orbitals=(6, 7, 8, 9, 10, 11))
    validate_scn_active_space(selected, occupations, (10, 0))
    with pytest.raises(ValueError, match="ten-electron"):
        validate_scn_active_space(selected, occupations, (0, 0))
    with pytest.raises(ValueError, match="within"):
        validate_scn_active_space(SCN_GAS_PHASE, occupations, (10, 0))
    bad = replace(selected, active_orbitals=(7, 8, 9, 10, 11, 12))
    with pytest.raises(ValueError, match="within"):
        validate_scn_active_space(bad, occupations, (10, 0))


def test_scn_ecp_metadata_matches_pyscf():
    pytest.importorskip("pyscf")
    from pyscf import gto

    candidate = SCN_GAS_PHASE
    molecule = gto.M(atom=candidate.geometry, unit="Angstrom", basis=candidate.basis,
                     ecp={"Sc": candidate.ecp}, charge=candidate.charge,
                     spin=candidate.spin_multiplicity - 1, verbose=0)
    assert tuple(molecule.atom_nelec_core(i) for i in range(2)) == SCN_ECP_CORE_ELECTRONS
    assert molecule.nelectron == SCN_EXPLICIT_ELECTRONS


def test_h2_solver_scan():
    pytest.importorskip("pyscf")
    pytest.importorskip("qiskit")
    pytest.importorskip("scipy")
    from pyscf import fci, gto, scf

    from stab_pred.electronic.h2 import run_h2_scan

    rows = run_h2_scan()
    assert len(rows) == 3 * len(H2_SCAN)
    for index, candidate in enumerate(H2_SCAN):
        exact, fixed, adaptive = rows[3 * index:3 * index + 3]
        assert [item.method for item in (exact, fixed, adaptive)] == ["exact", "VQE", "ADAPT-VQE"]
        assert exact.candidate == fixed.candidate == adaptive.candidate == candidate
        assert exact.estimator_evaluations == exact.circuit_depth == 0
        for item in (fixed, adaptive):
            assert item.converged
            assert item.energy_error_hartree < 1e-7
            assert item.circuit_depth > 0 and item.estimator_evaluations > 0
            assert item.total_energy_hartree >= exact.total_energy_hartree - 1e-10

    molecule = gto.M(atom=H2_SCAN[2].geometry, unit="Angstrom", basis="STO-3G", verbose=0)
    independent, _ = fci.FCI(scf.RHF(molecule).run(), singlet=True).kernel()
    assert rows[6].total_energy_hartree == pytest.approx(independent, abs=1e-9)


def test_scn_frontier_and_overlap_matching():
    from stab_pred.electronic.scn import frontier_orbitals, match_orbitals

    occupations = (2,) * 8 + (1, 1) + (0,) * 3
    assert frontier_orbitals(occupations, tuple(range(13))) == (6, 7, 8, 9, 10, 11)
    indices, scores = match_orbitals([[0.1, -0.9, 0.0], [0.8, 0.2, 0.1]])
    assert indices == (1, 0)
    assert scores == pytest.approx((0.9, 0.8))


def test_scn_reference_orbital_scan():
    pytest.importorskip("pyscf")
    from stab_pred.electronic.scn import inspect_scn_scan

    records = inspect_scn_scan()
    assert len(records) == 12
    for spin in (1, 3):
        branch = [row for row in records if row["spin_multiplicity"] == spin]
        assert len(branch) == 6
        converged = [row for row in branch if row["scf_converged"]]
        assert len(converged) == 6
        assert converged[0]["min_subspace_overlap"] is None
        for row in converged:
            assert row["explicit_electrons"] == 18 and len(row["orbitals"]) == 6
            for orbital in row["orbitals"]:
                assert sum(orbital["lowdin_weights"].values()) == pytest.approx(1.0, abs=1e-6)


def test_scn_review_gates():
    from stab_pred.electronic.scn_solver import gate_reasons

    point = {"scf_converged": True, "cas_accounting_passed": True,
             "review": ["Dominant AO shell changed."]}
    assert gate_reasons(point) == point["review"]
    assert gate_reasons(point, allow_review=True) == []
    point["cas_accounting_passed"] = False
    assert gate_reasons(point, allow_review=True)


def test_scn_encoded_rotation_matches_qiskit():
    import numpy as np
    from qiskit.quantum_info import Statevector
    from stab_pred.electronic.scn_solver import _circuit, _state

    operators, angles = (5, 2, 7), (0.4, -0.8, 0.23)
    circuit = _circuit(3, operators, angles)
    assert np.allclose(Statevector.from_instruction(circuit).data, _state(8, operators, angles))


def test_scn_guarded_cas_solver_scan():
    pytest.importorskip("pyscf")
    from stab_pred.electronic.scn_solver import run_scan

    report = run_scan(allow_review=True, max_operators=2)
    assert len(report["points"]) == 12
    solved = [point for point in report["points"] if point["methods"]]
    assert {point["spin_multiplicity"] for point in solved} == {1, 3}
    assert all(point["gate_reasons"] for point in report["points"] if not point["methods"])
    for point in solved:
        assert point["spin_sector_dimension"] == {1: 175, 3: 189}[point["spin_multiplicity"]]
        exact, fixed, adaptive = point["methods"]
        assert exact["method"] == "CASCI exact" and exact["estimator_evaluations"] == 0
        for variational in (fixed, adaptive):
            assert variational["total_energy_hartree"] >= exact["total_energy_hartree"] - 1e-9
            assert variational["estimator_evaluations"] > 0
    assert any(row["method"] == "CASCI exact" for row in report["spin_ordering"])
