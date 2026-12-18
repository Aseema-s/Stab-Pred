# Stab-Pred

## Deploy to Render

1. In the [Render Dashboard](https://dashboard.render.com/), select **New → Blueprint**.
2. Connect GitHub, grant Render access to `Aseema-s/Stab-Pred`, and select the repository.
3. Select branch `main` and the root `render.yaml`. Review the Free Python web service named `stab-pred` and select **Deploy Blueprint**.
4. Wait for **Live**, then open the assigned `onrender.com` URL.

For manual setup, select **New → Web Service**, choose the same repository and branch, leave Root Directory empty, choose Python and the Free instance type, and enter these settings.

| Setting | Value |
| --- | --- |
| Build Command | `python -m pip install -r requirements.txt` |
| Start Command | `gunicorn --workers 1 --threads 2 --bind 0.0.0.0:$PORT app:app` |
| Health Check Path | `/healthz` |
| Environment variable | `PYTHON_VERSION=3.12.12` |

Free web services spin down after 15 minutes without inbound traffic. The first visit after idle may take longer. The API accepts 2–8 explicit H/C/N/O atom symbols and request bodies up to 512 bytes. It allows one ranking at a time and stops a ranking worker after eight seconds. The browser automatically falls back to local scoring when the API is unavailable. Browser ranking supports at most five non-hydrogen atoms within the same eight-atom limit.

### Verify the live service

Set the URL to the one Render assigns.

```sh
BASE=https://YOUR-SERVICE.onrender.com
curl -fsS "$BASE/healthz"
curl -fsS -H 'Content-Type: application/json' -d '{"atoms":["H","H","O"]}' "$BASE/api/rank"
curl -sS -o /dev/null -w '%{http_code}\n' -H 'Content-Type: application/json' -d '{"atoms":["H","Cl"]}' "$BASE/api/rank"
```

Expect health status `ok`, a candidate with SMILES `O`, and HTTP 400 for the invalid sample. In the deployed workbench, select **Water** and check that the page reports Python ranking. To exercise fallback, run `python -m http.server 8000`, open [localhost](http://localhost:8000/), and select **Water**. The page should report browser ranking and draw the bond diagram.

## Track 2 starter

`stab_pred.electronic.benchmarks` provides H₂ scan inputs and a gas-phase ScN record. ScN still needs an audited geometry, spin, ECP coverage, and active-orbital selection before a solver run. These records import without optional electronic-structure packages.
