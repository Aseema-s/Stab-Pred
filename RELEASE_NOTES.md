# Release notes (draft)

Base: main at 0c7aaf0. This is a draft, not a claim that live deployment or artifact checks have passed.

## Track 1: molecular ranking
MMFF94 is a force-field baseline, not an electronic-structure reference. External panels validate schema, formula, canonical SMILES, finite energies and one accepted unit per panel.

The C2H4O example in benchmarks/reference-panels.example.json is synthetic and only tests input format. Replace it with independently sourced energies before scientific use. Validate with `python -m stab_pred.compare --references benchmarks/reference-panels.example.json --validate-only`.

## Track 2: electronic structure
H2 compares exact diagonalization with VQE and ADAPT-VQE on the same Hamiltonian. ScN uses LANL2DZ and CAS(6,6). Review orbital flags, overrides, gated and skipped points. ScN spin-state ordering is provisional; exploratory gaps are not definitive.

## Release and paper artifacts
Download the stab-pred-benchmark-report artifact from the latest successful Track 1 GitHub Actions run. Attach benchmark-report.json, benchmark-report.md and all three PNG plots to the release or paper package. Record the actual run URL and commit, and review the ScN warnings and skipped points.
