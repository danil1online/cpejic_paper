# CPEJIC — Flux-Linkage Winding-Resistance Drift Compensation (Paper 1)

Reproducible numerical study of **causal parametric exponential compensation**
of winding-resistance thermal drift in sensorless flux-linkage
(weber-ampere characteristic) measurement.

Official method names and the full bilingual terminology are frozen in
[`docs/naming.md`](docs/naming.md) and in `src/instance.py`.

## Roadmap (three-paper research program)

| Sub-step | Content | Status |
|---|---|---|
| 1.1.1 | Repository skeleton + naming/terminology document (this milestone, M1) | done |
| 1.1.2 | Theory: exact exponential Joule-integrator update and flux-linkage error analysis | planned |
| 1.1.3 | Experiments: PySpice/ngspice-39 circuit models + NGSolve/Netgen 6.2 FEM weber-ampere characteristics | planned |
| 1.1.4 | IMRAD paper (this folder becomes the open repo `cpejic-flux-compensation`) | planned |

## Toolchain

- Python 3.11 (isolated `.venv`; stdlib only for M1)
- PySpice / ngspice-39 (sub-step 1.1.3)
- NGSolve / Netgen 6.2 (sub-step 1.1.3)

## Reproducibility

- Frozen problem constants: `src/instance.py` (STRICTLY READ-ONLY after M1).
- Validation manifest: `results/manifest.json` (strict RFC 8259 JSON, < 15 KB),
  produced by `scripts/make_manifest.py`.
- Report: `REPORT.md`, generated solely from `results/manifest.json`
  via `scripts/make_report.py`.
- Tests: `.venv/bin/python -m unittest discover tests`.
- Milestone log: `STATUS.log` (final line `STATUS=PASS` / `STATUS=FAIL`).

## License

Code: MIT, see [`LICENSE`](LICENSE). Datasets: will be released under CC-BY-4.0.
