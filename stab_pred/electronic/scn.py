"""Inspect ScN reference orbitals before choosing a production CAS(6,6)."""

from collections import defaultdict
from dataclasses import replace
import json

from .benchmarks import SCN_SCAN, validate_scn_active_space

OVERLAP_REVIEW_THRESHOLD = 0.70


def frontier_orbitals(occupations, energies):
    """Seed a six-orbital, six-electron window including open shells."""
    occupied = sorted((i for i, n in enumerate(occupations) if n == 2), key=energies.__getitem__)
    singly = [i for i, n in enumerate(occupations) if n == 1]
    virtual = sorted((i for i, n in enumerate(occupations) if n == 0), key=energies.__getitem__)
    if len(singly) not in (0, 2):
        raise ValueError("The frontier seed expects singlet RHF or triplet ROHF occupations.")
    pairs = (6 - len(singly)) // 2
    vacancies = 6 - pairs - len(singly)
    if len(occupied) < pairs or len(virtual) < vacancies:
        raise ValueError("Too few reference orbitals for CAS(6,6).")
    return tuple(occupied[-pairs:] + singly + virtual[:vacancies])


def match_orbitals(overlap):
    """Choose distinct current MOs by maximizing absolute cross-geometry overlap."""
    import numpy as np
    from scipy.optimize import linear_sum_assignment

    magnitude = np.abs(overlap)
    rows, columns = linear_sum_assignment(-magnitude)
    if len(rows) != magnitude.shape[0]:
        raise ValueError("Too few current orbitals to match the previous active space.")
    return tuple(map(int, columns)), tuple(map(float, magnitude[rows, columns]))


def _orbital_populations(molecule, coefficients):
    import numpy as np

    values, vectors = np.linalg.eigh(molecule.intor_symmetric("int1e_ovlp"))
    if values.min() <= 0:
        raise ValueError("AO overlap matrix is not positive definite.")
    orthogonal = ((vectors * np.sqrt(values)) @ vectors.T) @ coefficients
    groups = defaultdict(list)
    for i, (atom, symbol, shell, _) in enumerate(molecule.ao_labels(fmt=False)):
        groups[f"{atom}:{symbol}:{shell}"].append(i)
    return {name: np.sum(orthogonal[indices] ** 2, axis=0)
            for name, indices in groups.items()}


def inspect_scn_scan(visit=None):
    """Screen all inputs and optionally visit each converged SCF/diagnostic pair."""
    import numpy as np
    from pyscf import gto, scf

    records = []
    previous = {}
    for candidate in SCN_SCAN:
        multiplicity = candidate.spin_multiplicity
        molecule = gto.M(atom=candidate.geometry, unit="Angstrom", basis=candidate.basis,
                         ecp={"Sc": candidate.ecp}, charge=candidate.charge,
                         spin=multiplicity - 1, verbose=0)
        reference = (scf.RHF(molecule) if multiplicity == 1 else scf.ROHF(molecule))
        reference.chkfile = None
        reference.max_cycle = 100
        reference.kernel()
        if not reference.converged:
            reference = reference.newton().run()
        core = tuple(molecule.atom_nelec_core(i) for i in range(molecule.natm))
        item = {"bond_length_angstrom": candidate.geometry[1][3],
                "spin_multiplicity": multiplicity, "scf_converged": bool(reference.converged),
                "core_electrons": core, "explicit_electrons": molecule.nelectron,
                "review": [], "orbitals": []}
        records.append(item)
        if not reference.converged:
            item["review"].append("SCF did not converge. Orbital tracking is interrupted.")
            previous.pop(multiplicity, None)
            continue

        coefficients = reference.mo_coeff
        occupations = tuple(map(float, reference.mo_occ))
        populations = _orbital_populations(molecule, coefficients)
        if multiplicity in previous:
            prior_molecule, prior_coefficients, prior_characters = previous[multiplicity]
            cross = gto.intor_cross("int1e_ovlp", prior_molecule, molecule)
            overlap = prior_coefficients.T @ cross @ coefficients
            indices, matched = match_orbitals(overlap)
            subspace = np.linalg.svd(overlap[:, indices], compute_uv=False)
            item["min_subspace_overlap"] = float(subspace.min())
            if min(matched) < OVERLAP_REVIEW_THRESHOLD:
                item["review"].append("Low individual MO overlap. Inspect rotations or crossings.")
            if subspace.min() < OVERLAP_REVIEW_THRESHOLD:
                item["review"].append("Low active-subspace overlap. Recheck the CAS selection.")
        else:
            indices = frontier_orbitals(occupations, reference.mo_energy)
            matched = (None,) * len(indices)
            prior_characters = None
            item["min_subspace_overlap"] = None
            item["review"].append("Frontier seed. Confirm metal and ligand orbital character.")

        characters = []
        for index, similarity in zip(indices, matched, strict=True):
            weights = {shell: float(values[index]) for shell, values in populations.items()}
            dominant = max(weights, key=weights.get)
            characters.append(dominant)
            item["orbitals"].append({"index": index, "occupation": occupations[index],
                                     "energy_hartree": float(reference.mo_energy[index]),
                                     "overlap": similarity, "dominant_shell": dominant,
                                     "lowdin_weights": weights})
        if prior_characters is not None and characters != prior_characters:
            item["review"].append("Dominant AO shell changed along this spin branch.")
        selected = replace(candidate, active_orbitals=indices)
        try:
            validate_scn_active_space(selected, occupations, core)
        except ValueError as error:
            item["review"].append(str(error))
            item["cas_accounting_passed"] = False
        else:
            item["cas_accounting_passed"] = True
        previous[multiplicity] = (molecule, coefficients[:, indices], characters)
        if visit is not None:
            visit(selected, reference, item)
    return records


def main():
    try:
        rows = inspect_scn_scan()
    except ModuleNotFoundError as error:
        if error.name != "pyscf":
            raise
        print(json.dumps({"status": "skipped", "reason": "Optional PySCF dependency is missing."}))
        return
    print(json.dumps({"status": "review_required", "points": rows}, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
