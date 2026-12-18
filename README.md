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

**Live Render URL.** Pending a verified deployment. Use the assigned URL from the Render service overview in the HTTPS checklist above. The local static-server check exercises browser fallback separately.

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

### Compare Ising rankings with electronic references

Run `python -m stab_pred.cli C C H H H H O` for the Track 1 scores of acetaldehyde (`CC=O`), vinyl alcohol (`C=CO`), and oxirane (`C1CO1`). For each SMILES, optimize plausible conformers at the same electronic-structure level and record charge, multiplicity, basis, and geometry. Use the lowest converged electronic energy per isomer, subtract the lowest energy across the three, and compare the two rank orders, including ties. Across larger same-formula panels, report rank agreement or Spearman correlation. The Ising score is dimensionless. The H₂ scan calibrates the solver and supplies no C₂H₄O reference energies.
