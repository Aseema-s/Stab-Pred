"""Serve the workbench and a bounded Track 1 ranking endpoint."""

import json
from pathlib import Path
import subprocess
import sys
from threading import Lock

from flask import Flask, jsonify, request, send_from_directory

ROOT = Path(__file__).resolve().parent
app = Flask(__name__, static_folder=None)
app.config["MAX_CONTENT_LENGTH"] = 512
rank_slot = Lock()
RANK_TIMEOUT = 8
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
    atoms = payload.get("atoms") if isinstance(payload, dict) else None
    if not isinstance(atoms, list) or not 2 <= len(atoms) <= 8 or any(
        not isinstance(atom, str) or atom not in {"H", "C", "N", "O", "F", "Cl", "Br", "I"}
        for atom in atoms
    ):
        return jsonify(error="Supply 2 to 8 explicit H, C, N, O, F, Cl, Br or I atoms."), 400

    if not rank_slot.acquire(blocking=False):
        return jsonify(error="Ranking is busy. Try again shortly."), 429
    try:
        result = subprocess.run(
            [sys.executable, "-c", WORKER],
            input=json.dumps(atoms), capture_output=True, text=True,
            cwd=ROOT, timeout=RANK_TIMEOUT, check=True,
        )
        rows = json.loads(result.stdout)
    except subprocess.TimeoutExpired:
        app.logger.warning("Track 1 worker exceeded the %s-second time limit", RANK_TIMEOUT)
        return jsonify(error="Ranking exceeded the server time limit."), 503
    except (OSError, subprocess.CalledProcessError, ValueError):
        app.logger.exception("Track 1 worker failed")
        return jsonify(error="Python ranking is temporarily unavailable."), 503
    finally:
        rank_slot.release()

    return jsonify(candidates=[{"smiles": smiles, "score": score} for smiles, score in rows])
