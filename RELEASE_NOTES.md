# Release notes (draft)

Base: aca8326. Draft: CI for these changes and live deployment sign-off are pending.

## Track 1: molecular ranking
MMFF94 is a force-field baseline, not an electronic-structure reference. External panels validate schema, formula, canonical SMILES, finite energies and one accepted unit per panel.

The C2H4O example in benchmarks/reference-panels.example.json is synthetic and only tests input format. Replace it with independently sourced energies before scientific use. Validate with `python -m stab_pred.compare --references benchmarks/reference-panels.example.json --validate-only`.

## Track 2: electronic structure
H2 compares exact diagonalization with VQE and ADAPT-VQE on the same Hamiltonian. ScN uses LANL2DZ and CAS(6,6). Review orbital flags, overrides, gated and skipped points. ScN spin-state ordering is provisional; exploratory gaps are not definitive.

## Release and paper artifacts
Download the stab-pred-benchmark-report artifact from the latest successful Track 1 GitHub Actions run. Attach benchmark-report.json, benchmark-report.md and all three PNG plots to the release or paper package. Record the actual run URL and commit, and review the ScN warnings and skipped points.

## v1 scope and interpretation
Neutral 2D graph screening covers H, C, N, O, F, Cl, Br and I, with 2-8 explicit atoms.
Noble gases are excluded. Other elements, ions, radicals, hypervalent species, complexes, metals and crystals are deferred.
Graph, force-field and Ising scores are heuristic proxies, not validated physical or thermodynamic stability.
ScN spin-state ordering remains provisional. The H/C/N/O reference-panel schema is unchanged.
API busy and timeout responses use 503 and Retry-After; invalid input uses 400. The lock is per process.
Windows-safe tests passed locally; Linux RDKit/Qiskit, live Render and browser sign-off remain pending.
