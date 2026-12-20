"""Bounded atom-inventory screening, never a reaction or safety predictor."""
from __future__ import annotations

from itertools import combinations
import re

from .capabilities import NOBLE_GASES, SUPPORTED_ELEMENTS

MAX_ATOMS = 8
MAX_HEAVY = 5
NOTICE = (
    "Dimensionless graph/Ising screening proxy, not thermodynamic stability, "
    "reaction feasibility or compatibility. No result clears a mixture for laboratory use. "
    "Consult SDS, qualified chemical-safety review and independently validated data."
)


def validate_elements(atoms: list[str]) -> None:
    for symbol in atoms:
        if symbol in NOBLE_GASES:
            raise ValueError(f"Noble gas {symbol} is excluded.")
        if symbol not in SUPPORTED_ELEMENTS:
            raise ValueError(f"Unsupported element {symbol}; use H, C, N, O, F, Cl, Br, I.")


def parse_inventory(mode: str, value: str) -> list[str]:
    """Expand an explicit atom list, simple formula, or neutral molecular SMILES."""
    if not isinstance(value, str) or not 1 <= len(value.strip()) <= 80:
        raise ValueError("Each input must contain 1–80 characters.")
    value = value.strip()
    if mode == "atoms":
        atoms = re.split(r"[\s,]+", value)
        if any(not re.fullmatch(r"[A-Z][a-z]?", s) for s in atoms):
            raise ValueError("Atom lists must use space-separated element symbols.")
    elif mode == "formula":
        tokens = list(re.finditer(r"([A-Z][a-z]?)([1-9][0-9]*)?", value))
        if not tokens or "".join(m.group() for m in tokens) != value:
            raise ValueError("Enter a simple formula such as H2O (no parentheses, charges or hydrates).")
        atoms = []
        for token in tokens:
            symbol, count = token.groups()
            validate_elements([symbol])
            count = int(count or 1)
            if count > MAX_ATOMS or len(atoms) + count > MAX_ATOMS:
                raise ValueError("At most 8 explicit atoms are allowed across all inputs.")
            atoms.extend([symbol] * count)
    elif mode == "smiles":
        from rdkit import Chem
        params = Chem.SmilesParserParams()
        params.parseName = False
        params.allowCXSMILES = False
        mol = Chem.MolFromSmiles(value, params)
        if mol is None or not mol.GetNumAtoms():
            raise ValueError("Invalid molecular SMILES.")
        validate_elements([a.GetSymbol() for a in mol.GetAtoms()])
        if len(Chem.GetMolFrags(mol)) != 1 or any(
            a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetIsotope() or a.GetAtomMapNum()
            for a in mol.GetAtoms()
        ):
            raise ValueError("SMILES must be one neutral, closed-shell, unlabelled molecule.")
        mol = Chem.AddHs(mol)
        atoms = [a.GetSymbol() for a in mol.GetAtoms()]
        from .graphs import VALENCE
        if any(abs(a.GetTotalValence() - VALENCE[a.GetSymbol()]) > 0 for a in mol.GetAtoms()):
            raise ValueError("SMILES uses a valence outside the fixed-valence model.")
    else:
        raise ValueError("Input type must be formula, atoms or smiles.")
    validate_elements(atoms)
    if not 1 <= len(atoms) <= MAX_ATOMS:
        raise ValueError("At most 8 explicit atoms are allowed across all inputs.")
    return atoms


def parse_inputs(payload: object) -> list[list[str]]:
    """Validate the entire payload before enumerating any inventory."""
    if not isinstance(payload, dict) or set(payload) != {"inputs"}:
        raise ValueError("Supply an inputs array.")
    records = payload["inputs"]
    if not isinstance(records, list) or not 1 <= len(records) <= 3:
        raise ValueError("Supply between one and three inputs.")
    inventories = []
    for record in records:
        if not isinstance(record, dict) or set(record) != {"type", "value"}:
            raise ValueError("Each input requires type and value.")
        inventories.append(parse_inventory(record["type"], record["value"]))
    atoms = [a for inventory in inventories for a in inventory]
    if not 2 <= len(atoms) <= MAX_ATOMS:
        raise ValueError("Supply 2–8 explicit atoms across all inputs.")
    if sum(a != "H" for a in atoms) > MAX_HEAVY:
        raise ValueError("The combination workbench supports at most 5 non-hydrogen atoms.")
    return inventories


def formula(atoms: list[str]) -> str:
    symbols = sorted(set(atoms), key=lambda a: (a != "C", a != "H", a)) if "C" in atoms else sorted(set(atoms))
    return "".join(a + (str(atoms.count(a)) if atoms.count(a) > 1 else "") for a in symbols)


def inventory_groups(inventories: list[list[str]]) -> dict[tuple[str, ...], list[list[int]]]:
    groups: dict[tuple[str, ...], list[list[int]]] = {}
    for size in range(1, len(inventories) + 1):
        for indices in combinations(range(len(inventories)), size):
            atoms = tuple(sorted(a for i in indices for a in inventories[i]))
            if len(atoms) >= 2:
                groups.setdefault(atoms, []).append([i + 1 for i in indices])
    return groups


def screen(payload: object) -> dict:
    """Rank each distinct subset inventory independently, with graph provenance."""
    inventories = parse_inputs(payload)
    from .cli import rank_graphs
    groups = []
    for atoms, sources in inventory_groups(inventories).items():
        rows = rank_graphs(atoms)
        groups.append({"formula": formula(list(atoms)), "atoms": list(atoms), "sources": sources,
                       "candidates": rows})
    return {"groups": groups, "notice": NOTICE, "method": "RDKit + Qiskit StatevectorEstimator",
            "safety_status": "not_assessed"}
