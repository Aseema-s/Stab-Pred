# Stab-Pred

## Research status and remaining validation

Stab-Pred is a screening and benchmarking prototype, not a validated stability predictor. The graph screen is limited to 2-8 explicit atoms and connected neutral fixed-valence graphs, with F, Cl, Br and I treated as monovalent. It excludes noble gases but also many other elements, ions, radicals, coordination complexes and solids. It does not cover all combinations or establish physical stability. The deployed H/C/N/O/F/Cl/Br/I graph ranking uses a dimensionless Ising-based score, not a physical formation or dissociation energy; it does not run a trained generative GNN or heavy-element quantum calculations. Track 1 MMFF94 energies are a force-field baseline.

The H2 exact/VQE/ADAPT-VQE benchmark and guarded ScN CAS(6,6) solver are research prototypes. ScN spin ordering and gaps remain provisional; this repository does not establish chemical accuracy for ScN, YO, or Os3N3.

To pursue the reference vision, reproducibly train and evaluate a generative model with documented data, splits, leakage checks, and out-of-distribution tests; then independently validate candidate structures and energies.

For ScN, review orbital tracking and compare matched molecular and fragment calculations. YO and Os3N3 require defined geometries, charges and spins, basis/ECP choices, convergence studies, and independent references before stability claims.

Compare the same observable, phase, units, state, and corrections, with source and uncertainty recorded. A bond dissociation energy is not an ionization threshold. The commonly used 1.6 mHa target is about 0.0435 eV; calculate the absolute error against a matched reference before claiming chemical accuracy.


## Interactive combination workbench

The workbench accepts one to three inputs with a per-input type: simple molecular formula (`H2O`), explicit atom symbols (`H H O`), or connected neutral molecular SMILES (`O`). SMILES is converted to its explicit atom inventory by RDKit; the input connectivity is **not** treated as a reaction constraint. Every distinct nonempty subset of inputs with at least two atoms is enumerated separately (up to seven subsets; repeated inventories are grouped with their original input indices). The entire request is limited to eight explicit atoms and five non-hydrogen atoms. The supported elements are H, C, N, O, F, Cl, Br and I; all noble gases (He, Ne, Ar, Kr, Xe, Rn, Og) are rejected, as are other unsupported elements, including P/S. Their chemistry needs independently validated models; this release does not merge the separate P/S work.

For each inventory, enumerate connected graphs with exact fixed valence budgets and single/double/triple bonds. RDKit sanitizes and canonicalizes the structures and rejects radicals. The Qiskit statevector proxy is

```text
W = sum of bond orders
E_proxy = -sum over bonds (i,j) [w_ij / W * product cos(pi*w_kl/8)]
```

The product includes edges `(k,l)` with exactly one endpoint in `{i,j}`. Lower scores are ordered within one inventory only. They are dimensionless, not formation or dissociation energies. The browser-only fallback computes the same analytical expression with graph-isomorphism deduplication but **does not** perform RDKit sanitization or generate canonical SMILES. Formula and explicit atom input are available offline; SMILES needs the API.

Hover, click, or keyboard-focus a graph node, bond, or candidate to inspect fixed target valence, occupied bond-order sum, and remaining capacity. The study lab provides side-by-side same-formula candidate comparison, interactive missing-valence challenges, electron bookkeeping, and explanations of rejected cases. These are educational models, not electronic structure calculations.

**Safety boundary:** No score, graph, or absence of a candidate establishes reaction feasibility, mixture compatibility, toxicity, kinetic stability, or laboratory safety. The screen cannot account for conditions, intermediates or hazardous products. It does not produce reaction instructions or safety clearance. Review safety data sheets (SDS) and obtain qualified chemical-safety review before experimental work.

### Run and verify

```sh
python -m pip install -r requirements.txt pytest
python -m flask --app app run --port 8000
# In another terminal:
python -m pytest -q
node tests/test_browser.cjs
python -m stab_pred.cli H H O
```

Open `http://localhost:8000/`. Choose Water, then C2H4O isomers, or add up to three inputs. The API response includes independent groups, formula and input indices, exact explicit scored atoms and edges, canonical SMILES and score, `method`, and `safety_status: not_assessed`. `/api/rank` retains its prior contract.

```sh
curl -fsS -H 'Content-Type: application/json' -d '{"inputs":[{"type":"formula","value":"H2"},{"type":"atoms","value":"O"}]}' "$BASE/api/screen"
curl -sS -o /dev/null -w '%{http_code}\n' -H 'Content-Type: application/json' -d '{"inputs":[{"type":"formula","value":"He"}]}' "$BASE/api/screen"
```

The first example should return an H2 inventory and an H2O inventory; the second should return HTTP 400. `503` means the shared ranking worker is unavailable, occupied or timed out. These are expected checks, not recorded deployment results.

## Deploy to Render

1. In the [Render Dashboard](https://dashboard.render.com/), select **New → Blueprint**.
2. Connect GitHub, grant Render access to `Aseema-s/Stab-Pred`, and select the repository.
3. Select branch `main` and the root `render.yaml`. Review the Free Python web service named `stab-pred` and select **Deploy Blueprint**.
4. Wait for **Live**, then open the assigned `onrender.com` URL.

For manual setup, select **New → Web Service**, choose the same repository and branch, leave Root Directory empty, choose Python and the Free instance type, and enter these settings.

| Setting | Value |
| --- | --- |
| Build Command | `python -m pip install -r requirements.txt` |
| Start Command | `gunicorn --workers 1 --threads 2 --timeout 45 --bind 0.0.0.0:$PORT app:app` |
| Health Check Path | `/healthz` |
| Environment variable | `PYTHON_VERSION=3.12.12` |

Free web services spin down after 15 minutes without inbound traffic. The first visit after idle may take longer. The API accepts 2–8 explicit H/C/N/O/F/Cl/Br/I atom symbols and request bodies up to 512 bytes. It allows one ranking at a time and stops a ranking worker after 30 seconds. The browser automatically falls back to local scoring when the API is unavailable. Browser ranking supports at most five non-hydrogen atoms within the same eight-atom limit.

### Verify the live service

Set the URL to the one Render assigns.

```sh
BASE=https://YOUR-SERVICE.onrender.com
curl -fsS "$BASE/healthz"
curl -fsS -H 'Content-Type: application/json' -d '{"atoms":["H","H","O"]}' "$BASE/api/rank"
curl -sS -o /dev/null -w '%{http_code}\n' -H 'Content-Type: application/json' -d '{"atoms":["H","He"]}' "$BASE/api/rank"
```

Expect health status `ok`, a candidate with SMILES `O`, and HTTP 400 for the invalid sample. In the deployed workbench, select **Water** and check for the Python · RDKit + Qiskit badge and an interactive graph. To exercise fallback, copy only `index.html` into an otherwise empty temporary directory, serve that directory with `python -m http.server 8000 --bind 127.0.0.1`, open [localhost](http://localhost:8000/), and select **Water**. Expect the Browser · graph only badge, an O/H/H graph with two single bonds, and a zero remaining valence inspector.

**Previously recorded Render URL:** https://stab-pred.onrender.com (historical smoke test recorded for `9fafc84`). The current workbench deployment SHA and live smoke tests must be confirmed in Render after deploying this commit.

## Track 2 electronic benchmarks

Install the optional solver in an environment with PySCF wheels. CI uses Linux and Python 3.12.

```sh
python -m pip install -r requirements.txt pytest "pyscf>=2.8,<3"
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -m pytest -q
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -m stab_pred.electronic.h2
```

The H₂ scan uses neutral singlet STO-3G/CAS(2,2) at seven bond lengths. Exact diagonalization, fixed VQE, and gradient-selected ADAPT-VQE use the same three-dimensional two-electron singlet Hamiltonian, including nuclear repulsion. The two-qubit encoding has one unused basis state. JSON records provide total energy and absolute error in hartree, circuit depth decomposed to RZ/SX/X/CX at optimization level 0, and estimator evaluations including ADAPT operator selection and optimization. Exact diagonalization records zero circuit depth and evaluations.

### Gas-phase ScN preflight

Neutral singlet and triplet inputs span 1.50, 1.65, 1.80, 2.00, 2.30, and 2.80 Å. Use LANL2DZ basis functions on both atoms and its ten-electron ECP on Sc only. This leaves 18 explicit electrons. CAS(6,6) retains six electrons in six orbitals and leaves six doubly occupied inactive orbitals. Inspect reference orbital character and occupations before choosing six zero-based indices. Call `validate_scn_active_space` with the selected indices, occupations, and PySCF's per-atom core counts. Track orbital character across the scan. ScN currently has setup and preflight checks.

Run the optional orbital preflight after installing PySCF as above:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -m stab_pred.electronic.scn > scn-orbitals.json
```

The report uses RHF for singlet and ROHF for triplet. It matches six MOs by absolute AO cross-geometry overlap within each spin branch and records per-MO Löwdin shell populations, occupations, and the smallest active-subspace singular value. Inspect every review flag before selecting orbitals for a production CAS. This is an SCF preflight and does not run VQE or ADAPT-VQE. Without PySCF the command returns a JSON skip record.

### Compare Track 1 with classical reference energies

```sh
python -m stab_pred.compare > c2h4o-ranking.json
python -m stab_pred.compare --references reference-panels.json
```

The default run ranks acetaldehyde (`CC=O`), vinyl alcohol (`C=CO`), and oxirane (`C1CO1`). It uses the lowest converged MMFF94 energy per isomer from up to 20 seeded ETKDGv3 starts. The output includes the RDKit version and seed. These are force-field screening energies in kcal/mol. Electronic-structure comparisons should supply energies at a consistent level and geometry protocol within each formula panel.

The baseline orders by descending count of bonded atom pairs, including explicit H. Both ranking scores are oriented lower-is-better. The report gives Spearman and Kendall tau-b within each formula and an unweighted mean over formulas with defined coefficients. Tied ranks are preserved, and constant or single-candidate rankings have JSON `null` coefficients.

The optional reference JSON is an array of objects with `formula`, `atoms`, `method`, `unit`, and `references`. The latter maps canonical SMILES to finite energies and must cover every candidate returned by Track 1 for the formula. Supply several formula panels to benchmark cross-formula agreement. Raw energies are compared only within a panel.

### Run the guarded ScN CAS(6,6) prototype

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -m stab_pred.electronic.scn_solver > scn-solver.json
```

Review the orbital preflight before enabling an exploratory override. By default, seed warnings, low overlap, and changes in dominant Löwdin shell gate the point. Add `--allow-review --max-operators 4` to accept review flags explicitly. Failed SCF or CAS accounting always gates the point and leaves its method list empty. Missing PySCF yields a skip record. Qiskit Nature is unnecessary for this implementation.

PySCF frozen-core CASCI integrals are projected onto fixed six-electron total-spin sectors before exact diagonalization. Both variational methods use the same matrix and spin basis. VQE selects a fixed pool from initial couplings. ADAPT-VQE reselects operators by the current commutator gradient. The operator budget caps the ansatz. Estimator evaluations count noiseless matrix energy objective calls and exclude analytic gradient checks. Depth is logical Qiskit circuit depth, counting a controlled rotation as one instruction. The reported singlet/triplet gaps compare independently tracked active spaces and are exploratory estimates, especially when the orbital review is overridden. A gated point has no energy or gap estimate.

### Export the combined report

```sh
python -m stab_pred.compare > track1.json
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -m stab_pred.electronic.h2 > h2.json
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -m stab_pred.electronic.scn > scn-orbitals.json
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -m stab_pred.electronic.scn_solver > scn-solver.json
python -m stab_pred.report --track1 track1.json --h2 h2.json --scn-preflight scn-orbitals.json --scn-solver scn-solver.json --out benchmark-report
```

The exporter writes `benchmark-report.json` and `benchmark-report.md`. Either ScN input may be omitted if the other is supplied. The exporter preserves review and skip records. To aggregate reference panels stored separately, repeat the input flag, for example `python -m stab_pred.compare --references panel-a.json --references panel-b.json`.

### Validate and import external energies

Each reference file is a nonempty JSON array. The example values below are synthetic placeholders. Replace the method, source and energies with values from your own calculation or reference.

```json
[
  {
    "formula": "C2H4O",
    "atoms": ["C", "C", "H", "H", "H", "H", "O"],
    "method": "Synthetic electronic-energy example",
    "unit": "Ha",
    "source": "Illustrative values for validating the input format",
    "references": {"CC=O": -153.2, "C=CO": -153.18, "C1CO1": -153.15}
  }
]
```

Use one finite numeric energy per canonical Track 1 SMILES, with a single unit and a consistent electronic method, basis and energy convention per formula. Use Hill notation for the formula and 2–8 explicit H/C/N/O atoms. Unit labels accepted are hartree (`Ha` or `Eh`), `eV`, `kcal/mol` and `kJ/mol`. Units are normalized as labels. Rank statistics use energies only within each formula and require no cross-panel conversion. `source` is optional. Use the `method` field for information such as a DFT functional and basis or a CCSD basis. The default ETKDGv3/MMFF94 run is a force-field baseline.

```sh
python -m stab_pred.compare --references reference-panels.json --validate-only
python -m stab_pred.compare --references reference-panels.json > track1.json
```

### Figures and CI artifacts

Open the latest successful **Track 1 CI** run in GitHub Actions and download the **stab-pred-benchmark-report** artifact. Attach its `benchmark-report.md` and `benchmark-report.json` to the paper or release notes and record the run URL or commit. The archive also contains the Markdown summary and figures. Review ScN orbital warnings, exploratory override, and gated or skipped points. Keep spin-state ordering **provisional** in the paper and notes.

```sh
python -m stab_pred.figures benchmark-report.json --out-dir figures
python -m pip install matplotlib
python -m stab_pred.figures benchmark-report.json --out-dir figures --plots
```

Markdown output is available without Matplotlib. Use `--h2 h2.json` or `--scn-solver scn-solver.json` to override those sections with standalone records. A missing plotting dependency skips PNG generation and preserves the Markdown tables.

Keep the verified Render URL pending until live HTTPS and browser-fallback checks pass.


## Render deployment and smoke verification
Verified Render URL: pending live checks.
1. In Render choose New -> Blueprint, select this repository and main, and wait for Live. Use the actual HTTPS origin below.
2. On Windows, macOS or Linux, start `python` and enter the following, replacing the placeholder with that origin:
```python
import json, urllib.request
base = "https://REPLACE-WITH-RENDER-ORIGIN".rstrip("/")
print(urllib.request.urlopen(base + "/healthz").status)
post = lambda atoms: urllib.request.urlopen(urllib.request.Request(base + "/api/rank", json.dumps({"atoms": atoms}).encode(), {"Content-Type": "application/json"}))
r = post(["H", "H", "O"]); print(r.status, r.read().decode())
post(["H", "He"])
```
Expect health 200, valid rank 200 with a water candidate (SMILES O), and HTTPError 400 for the invalid pair. An error or different response is not a pass.
3. Open the live UI, select Water and confirm Python ranking is used.
4. From the repository root run `python -m http.server 8000`, open http://localhost:8000, select Water and check browser fallback and the bond diagram. Record the verified URL above only after live checks pass.

## v1 release verification
The classifier describes declared scope; atom symbols alone cannot establish charge, spin, valence, geometry or physical stability.  Outside-scope species are deferred research, not predictions.
The H/C/N/O reference-panel contract is unchanged; eight-element graph records and Track 2 electronic-structure records are separate. Combined reports use schema 2.
Linux CI must run the RDKit and Qiskit suites. On Windows with blocked RDKit DLL, run:
`python -m pytest tests/test_capabilities.py tests/test_api.py -k "not rank_api and not worker_timeout and not hcl" -q`
`python -m pytest tests/test_report.py tests/test_figures.py -q`
After deploy, record the revision and cold-start time. Time the first H/Cl request and two sequential retries.
Expect 200 for each and 400 for H/He. Inspect access and worker logs for timeouts, restarts and 503 codes.
Busy and timeout 503 responses include Retry-After. A longer timeout alone is not proof of a fix.
The slot lock is per process; retain the single Gunicorn worker configuration.
In a POSIX shell set BASE to the actual Render origin, then run:
`curl -i -w '\n%{time_total}\n' -H 'Content-Type: application/json' -d '{"atoms":["H","Cl"]}' "$BASE/api/rank`
`curl -i -H 'Content-Type: application/json' d '{"atoms":["H","He"]}' "$BASE/api/rank"`
Open Actions, select the successful run for the release commit, and download the benchmark artifact.
Unzip it. Attach benchmark-report.json, benchmark-report.md and the PNG plots to the release or paper.
Record the run and commit; use only observed results.
## Git release commands
Review the base and remote first. In the v1-hardening worktree:
`git status --short`
`git add README.md RELEASE_NOTES.md app.py index.html stab_pred/capabilities.py stab_pred/cli.py stab_pred/figures.py stab_pred/report.py tests/test_api.py tests/test_capabilities.py tests/test_figures.py tests/test_report.py`
`git commit -m "Harden v1 screening boundaries"`
`git push origin v1-hardening`
Open a PR to main; merge only after Linux CI passes. Check Render after deploy before release.
For a direct update, fast-forward main to the verified commit, then `git push origin main`.