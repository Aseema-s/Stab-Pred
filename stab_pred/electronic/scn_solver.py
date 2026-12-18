"""Guarded exact and variational ScN CAS(6,6) prototype."""

import argparse
from dataclasses import asdict
import json
from math import ceil, comb, cos, log2, sin

from . import BenchmarkRecord
from .scn import inspect_scn_scan

GRADIENT_TOLERANCE = 1e-6
ORDER_TOLERANCE = 1e-6


def gate_reasons(point, allow_review=False):
    if not point["scf_converged"]:
        return ["SCF did not converge."]
    if not point.get("cas_accounting_passed"):
        return ["CAS(6,6) electron/orbital accounting failed."]
    return [] if allow_review else list(point["review"])


def _spin_hamiltonian(candidate, reference):
    import numpy as np
    from pyscf import fci, mcscf

    active = candidate.active_orbitals
    occupations = reference.mo_occ
    core = [i for i, occ in enumerate(occupations) if i not in active and occ == 2]
    external = [i for i, occ in enumerate(occupations) if i not in active and occ == 0]
    cas = mcscf.CASCI(reference, 6, 6)
    if len(core) != cas.ncore or len(core) + len(active) + len(external) != len(occupations):
        raise ValueError("The selected MOs do not define a closed-shell frozen core.")
    mo = reference.mo_coeff[:, [*core, *active, *external]]
    h1, constant = cas.get_h1eff(mo)
    h2 = cas.get_h2eff(mo)
    nelec = cas.nelecas
    shape = tuple(comb(6, n) for n in nelec)
    determinant_count = shape[0] * shape[1]
    identity = np.eye(determinant_count)
    spin_squared = np.column_stack([
        fci.spin_op.contract_ss(column.reshape(shape), 6, nelec).ravel()
        for column in identity
    ])
    eigenvalues, eigenvectors = np.linalg.eigh(spin_squared)
    spin = (candidate.spin_multiplicity - 1) / 2
    basis = eigenvectors[:, np.isclose(eigenvalues, spin * (spin + 1), atol=1e-8)]
    if not basis.shape[1]:
        raise ValueError("The requested total-spin sector is empty.")

    # Orient basis state zero along the projected SCF reference determinant.
    alpha = sum(1 << j for j, i in enumerate(active) if occupations[i] >= 1)
    beta = sum(1 << j for j, i in enumerate(active) if occupations[i] == 2)
    ia = fci.cistring.str2addr(6, nelec[0], alpha)
    ib = fci.cistring.str2addr(6, nelec[1], beta)
    projected = basis[ia * shape[1] + ib].copy()
    norm = np.linalg.norm(projected)
    if norm < 1e-10:
        raise ValueError("The SCF reference has no component in the target spin sector.")
    direction = projected / norm
    direction[0] -= 1
    if direction @ direction > 1e-16:
        basis = basis - 2 * np.outer(basis @ direction, direction) / (direction @ direction)

    integrals = fci.direct_spin1.absorb_h1e(h1, h2, 6, nelec, 0.5)
    applied = np.column_stack([
        fci.direct_spin1.contract_2e(integrals, column.reshape(shape), 6, nelec).ravel()
        for column in basis.T
    ])
    matrix = basis.T @ applied
    if (not np.allclose(matrix, matrix.T, atol=1e-8) or
            not np.allclose(applied, basis @ matrix, atol=1e-8)):
        raise ValueError("The spin-projected Hamiltonian failed symmetry or closure checks.")
    return (matrix + matrix.T) / 2 + np.eye(len(matrix)) * constant


def _state(dimension, operators, angles):
    import numpy as np

    state = np.zeros(dimension)
    state[0] = 1
    for index, angle in zip(operators, angles, strict=True):
        c, s = cos(angle), sin(angle)
        x, y = state[0], state[index]
        state[0], state[index] = c * x - s * y, s * x + c * y
    return state


def _circuit(qubits, operators, angles):
    from qiskit import QuantumCircuit
    from qiskit.circuit.library import RYGate

    circuit = QuantumCircuit(qubits)
    for index, angle in zip(operators, angles, strict=True):
        bits = [bit for bit in range(qubits) if index & (1 << bit)]
        target, *others = bits
        for bit in others:
            circuit.cx(target, bit)
        controls = [i for i in range(qubits) if i != target]
        rotation = RYGate(2 * angle)
        if controls:
            rotation = rotation.control(len(controls), ctrl_state=0)
        circuit.append(rotation, [*controls, target])
        for bit in reversed(others):
            circuit.cx(target, bit)
    return circuit


def solve_matrix(matrix, candidate, max_operators):
    """Use bounded two-level VQE and gradient-selected ADAPT-VQE in a spin basis."""
    import numpy as np
    from scipy.optimize import minimize

    size = len(matrix)
    qubits = max(1, ceil(log2(size)))
    exact = float(np.linalg.eigvalsh(matrix)[0])
    length = candidate.geometry[1][3]
    calls = 0

    def expectation(operators, angles):
        nonlocal calls
        calls += 1
        state = _state(size, operators, angles)
        return float(state @ (matrix @ state))

    def fit(operators, initial):
        return minimize(lambda angles: expectation(operators, angles), initial,
                        method="Powell", options={"maxfev": 1200, "ftol": 1e-10})

    def result(method, energy, operators, angles, converged):
        depth = _circuit(qubits, operators, angles).depth()
        return BenchmarkRecord(candidate, length, method, float(energy),
                               abs(float(energy) - exact), depth, calls, bool(converged))

    exact_record = BenchmarkRecord(candidate, length, "CASCI exact", exact, 0.0, 0, 0, True)
    # Select the fixed ansatz once from reference couplings. ADAPT re-ranks
    # the same pool after every fit from the exact statevector commutator.
    pool = range(1, size)
    fixed = sorted(pool, key=lambda i: (-abs(matrix[i, 0]), i))[:max_operators]
    fitted = fit(fixed, np.zeros(len(fixed))) if fixed else None
    fixed_record = result("VQE", fitted.fun if fitted else exact, fixed,
                          fitted.x if fitted else [], fitted.success if fitted else True)

    calls = 0
    active, angles = [], []
    energy = expectation(active, angles)
    converged = False
    for step in range(max_operators + 1):
        state = _state(size, active, angles)
        applied = matrix @ state
        gradients = 2 * (state[0] * applied[1:] - state[1:] * applied[0])
        if not gradients.size or max(abs(gradients)) < GRADIENT_TOLERANCE:
            converged = True
            break
        if step == max_operators:
            break
        active.append(1 + int(np.argmax(abs(gradients))))
        fitted = fit(active, [*angles, 0.0])
        angles, energy = fitted.x.tolist(), fitted.fun
        if not fitted.success:
            break
    adaptive = result("ADAPT-VQE", energy, active, angles, converged)
    return exact_record, fixed_record, adaptive


def spin_ordering(points):
    energies = {}
    for point in points:
        for record in point["methods"]:
            key = (record["bond_length_angstrom"], record["method"])
            energies.setdefault(key, {})[point["spin_multiplicity"]] = record
    rows = []
    for (length, method), pair in sorted(energies.items()):
        if set(pair) != {1, 3}:
            continue
        difference = pair[3]["total_energy_hartree"] - pair[1]["total_energy_hartree"]
        lower = None if abs(difference) <= ORDER_TOLERANCE else (1 if difference > 0 else 3)
        rows.append({"bond_length_angstrom": length, "method": method,
                     "triplet_minus_singlet_hartree": difference, "lower_multiplicity": lower,
                     "both_converged": all(record["converged"] for record in pair.values())})
    return rows


def run_scan(allow_review=False, max_operators=4):
    if not 1 <= max_operators <= 12:
        raise ValueError("Choose an operator budget from 1 to 12.")

    def solve(candidate, reference, point):
        if not gate_reasons(point, allow_review):
            matrix = _spin_hamiltonian(candidate, reference)
            point["spin_sector_dimension"] = len(matrix)
            point["methods"] = [asdict(record) for record in solve_matrix(matrix, candidate, max_operators)]

    points = inspect_scn_scan(visit=solve)
    for point in points:
        point["gate_reasons"] = gate_reasons(point, allow_review)
        point.setdefault("methods", [])
    return {"status": "prototype", "review_override": allow_review,
            "max_operators": max_operators, "points": points,
            "spin_ordering": spin_ordering(points)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--allow-review", action="store_true", help="Accept orbital review flags for exploration")
    parser.add_argument("--max-operators", type=int, choices=range(1, 13), default=4)
    args = parser.parse_args()
    try:
        output = run_scan(args.allow_review, args.max_operators)
    except ModuleNotFoundError as error:
        if error.name != "pyscf":
            raise
        output = {"status": "skipped", "reason": "Optional PySCF dependency is missing.", "points": []}
    print(json.dumps(output, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
