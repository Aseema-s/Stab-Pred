import json
import subprocess
from pathlib import Path

import pytest

import app as service

FIXTURES = Path(__file__).resolve().parents[1] / "benchmarks" / "inputs.json"
CASES = json.loads(FIXTURES.read_text(encoding="utf-8"))


def test_health():
    with service.app.test_client() as client:
        response = client.get("/healthz")
    assert response.status_code == 200
    assert response.get_json() == {"status": "ok"}


@pytest.mark.parametrize("case", [CASES[0], CASES[2]], ids=["water", "c2h4o"])
def test_rank_api(case):
    with service.app.test_client() as client:
        response = client.post("/api/rank", json={"atoms": case["atoms"]})
    assert response.status_code == 200, response.get_json()
    rows = response.get_json()["candidates"]
    assert sorted(row["smiles"] for row in rows) == sorted(case["expected_smiles"])
    assert all(-1.000000001 <= row["score"] <= 1.000000001 for row in rows)


@pytest.mark.parametrize("payload", [{}, {"atoms": "H H O"}, {"atoms": ["H"]},
                                     {"atoms": ["H", "He"]}, {"atoms": ["H"] * 9},
                                     {"atoms": ["H", 8]}])
def test_invalid_api_inputs(payload):
    with service.app.test_client() as client:
        response = client.post("/api/rank", json=payload)
    assert response.status_code == 400
    assert "error" in response.get_json()


def test_worker_timeout_releases_slot(monkeypatch):
    original = service.subprocess.run
    calls = []

    def timeout_once(command, **kwargs):
        calls.append(kwargs["timeout"])
        if len(calls) == 1:
            raise subprocess.TimeoutExpired(command, kwargs["timeout"])
        return original(command, **kwargs)

    monkeypatch.setattr(service.subprocess, "run", timeout_once)
    with service.app.test_client() as client:
        payload = {"atoms": ["H", "H", "O"]}
        slow = client.post("/api/rank", json=payload)
        assert slow.status_code == 503
        assert "time limit" in slow.get_json()["error"]
        retry = client.post("/api/rank", json=payload)
        assert retry.status_code == 200
    assert calls == [service.RANK_TIMEOUT, service.RANK_TIMEOUT]

def test_hcl_api_integration():
    with service.app.test_client() as client:
        response = client.post("/api/rank", json={"atoms": ["H", "Cl"]})
    assert response.status_code == 200
    assert response.get_json()["candidates"]
    assert "heuristic" in response.get_json()["notice"]


def test_mock_timeout_and_retries(monkeypatch):
    calls = []
    def run(command, **kwargs):
        calls.append(kwargs["timeout"])
        if len(calls) == 1:
            raise subprocess.TimeoutExpired(command, kwargs["timeout"])
        return subprocess.CompletedProcess(command, 0, stdout='[["Cl", 0.0]]')

    monkeypatch.setattr(service.subprocess, "run", run)
    with service.app.test_client() as client:
        payload = {"atoms": ["H", "Cl"]}
        first = client.post("/api/rank", json=payload)
        second = client.post("/api/rank", json=payload)
        third = client.post("/api/rank", json=payload)
    assert first.status_code == 503
    assert first.get_json()["code"] == "timeout"
    assert first.headers["Retry-After"] == "3"
    assert second.status_code == third.status_code == 200
    assert "ScN spin-state ordering remains provisional" in second.get_json()["notice"]
    assert calls == [service.RANK_TIMEOUT] * 3
    assert not service.rank_slot.locked()

def test_busy_returns_503():
    assert service.rank_slot.acquire(blocking=False)
    try:
        with service.app.test_client() as client:
            response = client.post("/api/rank", json={"atoms": ["H", "Cl"]})
        assert response.status_code == 503
        assert response.get_json()["code"] == "busy"
        assert response.headers["Retry-After"] == "3"
    finally:
        service.rank_slot.release()

def test_non_graph_metadata_rejected():
    with service.app.test_client() as client:
        for payload in ({"atoms": ["H", "Cl"], "charge": 1}, ["H", "Cl"]):
            assert client.post("/api/rank", json=payload).status_code == 400