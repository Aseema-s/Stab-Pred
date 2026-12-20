import pytest

from stab_pred.cli import rank
import app as service

@pytest.mark.parametrize("symbol", ["F", "Cl", "Br", "I"])
def test_hydrogen_halide_graph(symbol):
	rows = rank(["H", symbol])
	assert len(rows) == 1
	assert symbol in rows[0][0]

def test_api_accepts_hcl():
    response = service.app.test_client().post("/api/rank", json={"atoms": ["H", "Cl"]})
    assert response.status_code == 200, response.get_json()
    assert len(response.get_json()["candidates"]) == 1
