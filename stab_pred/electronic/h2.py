"""Run exact, fixed VQE, and ADAPT-VQE for singlet H2 in STO-3G."""

from dataclasses import asdict
import json
from math import cos, sin, sqrt

from . import BenchmarkRecord, Candidate
from .benchmarks import H2_SCAN

POOL = ((0, 1), (0, 2), (1, 2))
DEPTH_BASIS = ("rz", "sx", "x", "cx")


def _singlet_hamiltonian(candidate: Candidate):
    import numpy as np
    from pyscf import ao2mo, fci, gto, scf

    molecule = gto.M(atom=candidate.geometry, unit="Angstrom",
                     basis=candidate.basis, charge=candidate.charge,
                     spin=candidate.spin_multiplicity - 1, verbose=0)
    reference = scf.RHF(molecule).run()
    if not reference.converged:
        raise RuntimeError("H2 RHF did not converge.")
    coefficients = reference.mo_coeff
    one_body = coefficients.T @ reference.get_hcore() @ coefficients
    two_body = ao2mo.kernel(molecule, coefficients)
    # CI matrices are indexed by the alpha and beta orbital in the (1, 1)
    # sector. Symmetric matrices span its three spin-singlet configurations.
    configs = np.array([[[1, 0], [0, 0]], [[0, 0], [0, 1]],
                        [[0, 1 / sqrt(2)], [1 / sqrt(2), 0]]])
    integrals = fci.direct_spin1.absorb_h1e(one_body, two_body, 2, (1, 1), 0.5)
    applied = np.array([fci.direct_spin1.contract_2e(integrals, config, 2, (1, 1))
                        for config in configs])
    matrix = configs.reshape(3, 4) @ applied.reshape(3, 4).T
    if not np.allclose(matrix, matrix.T) or not np.allclose(applied, applied.transpose(0, 2, 1)):
        raise RuntimeError("The Hamiltonian does not preserve the singlet sector.")
    return matrix + np.eye(3) * molecule.energy_nuc()


def _circuit(operators, parameters):
    import numpy as np
    from qiskit import QuantumCircuit

    circuit = QuantumCircuit(2)
    for (i, j), angle in zip(operators, parameters, strict=True):
        gate = np.eye(4)
        gate[i, i] = gate[j, j] = cos(angle)
        gate[i, j], gate[j, i] = -sin(angle), sin(angle)
        circuit.unitary(gate, [0, 1])
    return circuit


def run_h2_point(candidate: Candidate) -> tuple[BenchmarkRecord, ...]:
    """Compare all methods on one identical two-electron singlet Hamiltonian."""
    import numpy as np
    from qiskit import transpile
    from qiskit.primitives import StatevectorEstimator
    from qiskit.quantum_info import Operator, SparsePauliOp
    from scipy.optimize import minimize

    if candidate not in H2_SCAN:
        raise ValueError("Choose a predefined H2 scan candidate.")
    matrix = _singlet_hamiltonian(candidate)
    eigenvalues = np.linalg.eigvalsh(matrix)
    exact = float(eigenvalues[0])
    distance = candidate.geometry[1][3]
    # The fourth two-qubit basis state is unused by every ansatz rotation.
    encoded = np.zeros((4, 4))
    encoded[:3, :3] = matrix
    encoded[3, 3] = eigenvalues[-1] + 1.0
    observable = SparsePauliOp.from_operator(Operator(encoded))
    estimator = StatevectorEstimator()
    evaluations = 0

    def energy(operators, parameters):
        nonlocal evaluations
        evaluations += 1
        circuit = _circuit(operators, parameters)
        return estimator.run([(circuit, observable)]).result()[0].data.evs.item()

    def optimize(operators, initial):
        return minimize(lambda params: energy(operators, params), initial,
                        method="Powell", options={"ftol": 1e-12, "xtol": 1e-10})

    def record(method, value, operators, parameters, converged):
        compiled = transpile(_circuit(operators, parameters), basis_gates=list(DEPTH_BASIS),
                             optimization_level=0, seed_transpiler=0)
        return BenchmarkRecord(candidate, distance, method, float(value),
                               abs(float(value) - exact), compiled.depth(), evaluations, converged)

    exact_record = BenchmarkRecord(candidate, distance, "exact", exact, 0.0, 0, 0, True)
    fixed = POOL[:2]
    vqe = optimize(fixed, [0.0, 0.0])
    vqe_record = record("VQE", vqe.fun, fixed, vqe.x, bool(vqe.success))

    evaluations = 0
    active = []
    parameters = []
    value = energy(active, parameters)
    converged = False
    step = 1e-5
    for iteration in range(9):
        gradients = [
            (energy([*active, operator], [*parameters, step]) -
             energy([*active, operator], [*parameters, -step])) / (2 * step)
            for operator in POOL
        ]
        index = max(range(len(POOL)), key=lambda i: abs(gradients[i]))
        if max(abs(gradient) for gradient in gradients) < 1e-7:
            converged = True
            break
        if iteration == 8:
            break
        active.append(POOL[index])
        adapt = optimize(active, [*parameters, 0.0])
        parameters = adapt.x.tolist()
        value = adapt.fun
        if not adapt.success:
            break
    adapt_record = record("ADAPT-VQE", value, active, parameters, converged)
    return exact_record, vqe_record, adapt_record


def run_h2_scan() -> tuple[BenchmarkRecord, ...]:
    """Return method records for every predefined H2 bond length."""
    return tuple(record for candidate in H2_SCAN for record in run_h2_point(candidate))


def main() -> None:
    print(json.dumps([asdict(record) for record in run_h2_scan()], indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
