"""Evaluate bond-weighted Ising expectations for molecular graphs."""

from __future__ import annotations

from collections.abc import Sequence
from math import cos, pi, prod

from qiskit import QuantumCircuit
from qiskit.primitives import StatevectorEstimator
from qiskit.quantum_info import SparsePauliOp

from .graphs import Edge


def expected_zz_product(edges: Sequence[Edge], i: int, j: int) -> float:
    """Return the analytical expectation of Z_i Z_j after the RXX gates."""
    pair = {i, j}
    # RXX(phi) = exp(-i * phi * XX / 2), so theta = phi / 2.
    return prod(
        cos(2 * (pi * order / 16))
        for u, v, order in edges
        if (u in pair) != (v in pair)
    )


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
