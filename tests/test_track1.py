import json
from math import pi
from pathlib import Path

import pytest
from qiskit import QuantumCircuit
from qiskit.primitives import StatevectorEstimator
from qiskit.quantum_info import SparsePauliOp

from stab_pred import starter
from stab_pred.cli import rank
from stab_pred.ising import expected_zz_product, ising_score

FIXTURES = Path(__file__).resolve().parents[1] / "benchmarks" / "inputs.json"
CASES = json.loads(FIXTURES.read_text(encoding="utf-8"))


@pytest.mark.parametrize("case", CASES, ids=[case["id"] for case in CASES])
def test_benchmark_candidates(case):
    rows = rank(case["atoms"])
    smiles = [name for name, _ in rows]
    assert sorted(smiles) == sorted(case["expected_smiles"])
    assert rows == sorted(rows, key=lambda row: (row[1], row[0]))


@pytest.mark.parametrize("case", CASES, ids=[case["id"] for case in CASES])
def test_input_order_invariance(case):
    atoms = case["atoms"]
    assert rank(atoms) == rank(atoms[::-1])


@pytest.mark.parametrize("atoms", [[], ["H"], ["H"] * 9, ["H", "Cl"], "HH"])
def test_invalid_atoms(atoms):
    with pytest.raises(ValueError, match="Supply 2 to 8 explicit atoms"):
        rank(atoms)


def test_legacy_exports():
    assert starter.rank is rank
    assert starter.ising_score is ising_score


def test_estimator_matches_analytical_zz():
    edges = ((0, 1, 1), (1, 2, 2), (2, 3, 3))
    circuit = QuantumCircuit(4)
    for i, j, order in edges:
        circuit.rxx(pi * order / 8, i, j)

    estimator = StatevectorEstimator()
    observables = [
        SparsePauliOp.from_sparse_list([("ZZ", [i, j], 1.0)], num_qubits=4)
        for i, j, _ in edges
    ]
    measured = estimator.run([(circuit, observables)]).result()[0].data.evs
    expected = [expected_zz_product(edges, i, j) for i, j, _ in edges]
    assert measured.tolist() == pytest.approx(expected, abs=1e-12)

    total_order = sum(order for _, _, order in edges)
    weighted = sum(-order * zz / total_order for (_, _, order), zz in zip(edges, expected))
    assert ising_score(4, edges, estimator) == pytest.approx(weighted, abs=1e-12)
