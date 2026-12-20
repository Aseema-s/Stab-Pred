"""Serve the workbench and a bounded Track 1 ranking endpoint."""

import json
from pathlib import Path
import subprocess
import sys
import time
from threading import Lock

from flask import Flask, jsonify, request, send_from_directory
from stab_pred.capabilities import classify

ROOT = Path(__file__).resolve().parent
app = Flask(__name__, static_folder=None)
app.config["MAX_CONTENT_LENGTH"] = 512
rank_slot = Lock()
RANK_TIMEOUT = 30
WORKER = (
    "import json, sys; from stab_pred.cli import rank; "
    "print(json.dumps(rank(json.load(sys.stdin))))"
)


@app.get("/")
@app.get("/index.html")
def index():
    return send_from_directory(ROOT, "index.html")


@app.get("/healthz")
def health():
    return jsonify(status="ok")


@app.errorhandler(413)
def too_large(_error):
    return jsonify(error="Request exceeds 512 bytes."), 413


@app.post("/api/rank")
def rank_api():
    payload = request.get_json(silent=True)
    if not isinstance(payload, dict) or set(payload) != {"atoms"}:
        return jsonify(error="Only an atoms list is accepted; charged or other regimes are deferred."), 400
    atoms = payload["atoms"]
    if not isinstance(atoms, list) or classify(atoms) != "supported_graph_screening":
        return jsonify(error="Supply 2 to 8 explicit H, C, N, O, F, Cl, Br or I atoms."), 400

    started = time.monotonic()
    if not rank_slot.acquire(blocking=False):
        return jsonify(error="Ranking is busy. Try again shortly.", code="busy"), 503, {"Retry-After": "3"}
    try:
        result = subprocess.run(
            [sys.executable, "-c", WORKER],
            input=json.dumps(atoms), capture_output=True, text=True,
            cwd=ROOT, timeout=RANK_TIMEOUT, check=True,
        )
        rows = json.loads(result.stdout)
        if not isinstance(rows, list) or any(not isinstance(row, list) or len(row) != 2 for row in rows):
            raise ValueError("Invalid worker output")
    except subprocess.TimeoutExpired:
        app.logger.warning("Track 1 timeout after %.2fs", time.monotonic() - started)
        return jsonify(error="Ranking exceeded the server time limit.", code="timeout"), 503, {"Retry-After": "3"}
    except (OSError, subprocess.CalledProcessError, ValueError):
        app.logger.exception("Track 1 worker failed")
        return jsonify(error="Python ranking is temporarily unavailable."), 503
    finally:
        rank_slot.release()

    return jsonify(candidates=[{"smiles": smiles, "score": score} for smiles, score in rows], notice="Scores are heuristic proxies, not validated physical or thermodynamic stability. Graph, force-field and Ising scores are proxies. ScN spin-state ordering remains provisional.")


SCREEN_WORKER = """
import json, sys
from stab_pred.screening import screen
try:
    print(json.dumps(screen(json.load(sys.stdin)), allow_nan=False))
except ValueError as exc:
    print(json.dumps({"error": str(exc)}))
"""


@app.post("/api/screen")
def screen_api():
    """Run the bounded combination screen in the shared isolated ranking slot."""
    payload = request.get_json(silent=True)
    if not isinstance(payload, dict) or set(payload) != {"inputs"}:
        return jsonify(error="Supply an inputs array."), 400
    if not rank_slot.acquire(blocking=False):
        return jsonify(error="Ranking is busy. Try again shortly.", code="busy"), 503, {"Retry-After": "3"}
    try:
        result = subprocess.run(
            [sys.executable, "-c", SCREEN_WORKER], input=json.dumps(payload),
            capture_output=True, text=True, cwd=ROOT, timeout=RANK_TIMEOUT, check=True,
        )
        report = json.loads(result.stdout)
        if not isinstance(report, dict):
            raise ValueError("Invalid screen worker output")
        if "error" in report:
            return jsonify(error=report["error"]), 400
        if not isinstance(report.get("groups"), list):
            raise ValueError("Invalid screen worker output")
        return jsonify(report)
    except subprocess.TimeoutExpired:
        return jsonify(error="Screening exceeded the server time limit.", code="timeout"), 503, {"Retry-After": "3"}
    except (OSError, subprocess.CalledProcessError, ValueError):
        app.logger.exception("Combination screen worker failed")
        return jsonify(error="Python screening is temporarily unavailable."), 503
    finally:
        rank_slot.release()
