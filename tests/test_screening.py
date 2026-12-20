"""Combination screens and the API boundary (chemistry integration on Linux CI)."""
import json
import subprocess

import pytest

import app as service
from stab_pred.screening import inventory_groups, parse_inputs, parse_inventory, formula


def payload(*items):
    return {"inputs": [{"type": kind, "value": value} for kind, value in items]}


def test_inventory_parsing_and_subset_deduplication():
    inventories = parse_inputs(payload(("formula", "H2"), ("atoms", "H,H"), ("formula", "O")))
    groups = inventory_groups(inventories)
    assert groups[("H", "H")] == [[1], [2]]
    assert groups[("H", "H", "O")] == [[1, 3], [2, 3]]
    assert groups[("H", "H", "H", "H", "O")] == [[1, 2, 3]]
    assert formula(["O", "C", "H", "H", "C", "H", "H"]) == "C2H4O"


@pytest.mark.parametrize("mode,value,message", [
    ("formula", "He2", "Noble gas"), ("atoms", "H Xe", "Noble gas"),
    ("formula", "Og", "Noble gas"), ("formula", "PH3", "Unsupported"),
    ("formula", "H2S", "Unsupported"), ("formula", "NaCl", "Unsupported"),
    ("formula", "H99999", "At most"), ("formula", "H02", "simple formula"),
    ("formula", "H2O+", "simple formula"), ("atoms", "H O!", "symbols"),
])
def test_invalid_input(mode, value, message):
    with pytest.raises(ValueError, match=message):
        parse_inventory(mode, value)


@pytest.mark.parametrize("symbol", ["He", "Ne", "Ar", "Kr", "Xe", "Rn", "Og"])
def test_every_noble_gas_rejected(symbol):
    with pytest.raises(ValueError, match="Noble gas"):
        parse_inventory("formula", symbol)


@pytest.mark.parametrize("body", [payload(("formula", "H")), payload(("formula", "C6")),
    payload(("formula", "H4"), ("formula", "H4"), ("formula", "O")), {"inputs": []},
    {"inputs": [{"type": "atoms", "value": []}]}, {"inputs": [{}]}, {"inputs": [1]},
    {"inputs": [{}] * 4}, {"inputs": [{"type": [], "value": "H2"}]}])
def test_invalid_payload(body):
    with pytest.raises(ValueError):
        parse_inputs(body)


def test_screen_api_water_and_combination():
    from stab_pred.graphs import VALENCE
    client = service.app.test_client()
    response = client.post('/api/screen', json=payload(("formula", "H2"), ("atoms", "O")))
    assert response.status_code == 200, response.get_json()
    data = response.get_json()
    assert data["safety_status"] == "not_assessed"
    assert "not thermodynamic" in data["notice"]
    groups = {g['formula']: g for g in data['groups']}
    assert groups['H2O']['sources'] == [[1, 2]]
    row = groups['H2O']['candidates'][0]
    assert row['smiles'] == 'O'
    assert len(row['edges']) == 2
    for i, a in enumerate(row['atoms']):
        assert sum(w for u, v, w in row['edges'] if i in (u, v)) == VALENCE[a]
    assert row['score'] == pytest.approx(-0.9238795325)


def test_smiles_and_multiple_bond_graphs():
    from stab_pred.screening import screen
    assert sorted(parse_inventory('smiles', 'O')) == ['H', 'H', 'O']
    for invalid in ('[NH4+]', 'O.O', '[CH3]', '[He]', '[13CH4]'):
        with pytest.raises(ValueError):
            parse_inventory('smiles', invalid)
    for f, order in [('O2', 2), ('N2', 3)]:
        rows = screen(payload(('formula', f)))['groups'][0]['candidates']
        assert len(rows) == 1 and rows[0]['edges'] == [[0, 1, order]]
        assert rows[0]['score'] == pytest.approx(-1)
    groups = screen(payload(('formula', 'C2H4O')))['groups']
    assert {r['smiles'] for r in groups[0]['candidates']} == {'CC=O', 'C=CO', 'C1CO1'}


def test_api_invalid_worker_validation():
    client = service.app.test_client()
    for invalid in (payload(('formula','Ar')), payload(('formula','H9')), payload(('formula','P'))):
        assert client.post('/api/screen', json=invalid).status_code == 400
    assert client.post('/api/screen', json={}).status_code == 400
    assert client.post('/api/screen', json=payload(('formula','H'*600))).status_code == 413


def test_screen_timeout_and_shared_busy_slot(monkeypatch):
    client = service.app.test_client()
    body = payload(('formula','H2O'))
    def timed_out(command, **kwargs):
        assert kwargs['timeout'] == service.RANK_TIMEOUT
        raise subprocess.TimeoutExpired(command, kwargs['timeout'])
    monkeypatch.setattr(service.subprocess, 'run', timed_out)
    assert client.post('/api/screen', json=body).get_json()['code'] == 'timeout'
    assert not service.rank_slot.locked()
    with service.rank_slot:
        assert client.post('/api/screen', json=body).get_json()['code'] == 'busy'
