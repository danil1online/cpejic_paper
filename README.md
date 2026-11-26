# CPEJIC — Causal Parametric Exponential Compensation of Winding-Resistance Thermal Drift in Sensorless Flux-Linkage Measurement

![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)
![Status: PASS](https://img.shields.io/badge/status-PASS-brightgreen.svg)

**Authors:** Konstantin Shirokov & Danil Shaykhutdinov
(Platov South-Russian State Polytechnic University (NPI), Novocherkassk, Russia)

Reproducible numerical study of **causal parametric exponential compensation**
of winding-resistance thermal drift in sensorless flux-linkage
(weber-ampere characteristic) measurement — Paper 1 of the CPEJIC research
program. Official method names and bilingual terminology are frozen in
[`docs/naming.md`](docs/naming.md) and `src/instance.py`.

## Method in one paragraph

CPEJIC (RU: ЭДжИ — экспоненциальный джоулев интегратор) tracks the heating
winding resistance with the exact update `R_k = R_{k-1} exp(beta * i_k^2 * dt)`
of the adiabatic thermal ODE `dR/dt = beta * i^2 * R`, `beta = alpha*R_I/(c*m)`.
The update is causal (data up to `t` only), parametric (requires nameplate
`beta`), and costs O(1) per sample. The paper proves five theorems — sign
self-consistency of the legacy formula, cross-term dominance
(`t_x = 2I/(omega*b)`), the closed form `R_I * exp(beta*J)`, pole-free exactness
of the exponential update, and the pathology of the legacy rational
(backward-Euler) iteration (pole at `x = 1`, negative resistance, log-bias
`(beta^2*dt/2)*int i^4 dt`) — and validates them with five numerical series on
ngspice-39 and NGSolve/Netgen 6.2.

## Key results (from `results/manifest.json`)

| Series | Result |
|---|---|
| (a) drift sweep 0.03–5% | naive ψ_r error −0.00172…−0.26491%, closed-form agreement ~1.0×; oracle at chain floor 1.32e-4% |
| a6 blind, 30 s | R tracked to 2.7e-11 relative; flux error reduced by **97.37%** (≥ 90%) |
| (b) pole grid N_R ∈ {0.5…1.5} | rational None at N_R ≥ 1, log-bias up to 602.7 below the pole; exp bias ≤ 2.6e-14 |
| (c) miniaturization s ∈ {1…0.03} | dev 2.068 → **4.643%** vs hard cap 4.762%; Ad 1.26 → 42.07; rational pole at s = 0.03 (x = 1.807) |
| (d) radial gradient, h = 10 | dev 3.680%: **99.996%** cooling vs 0.0006% gradient; γ_pr = **0.283**; ΔT_radial = 0.0252 K |
| (e) skin effect | FEM vs Bessel ≤ 5.2e-11; boundary f_0.3 = **1568.5 Hz** (wire) / 9397 Hz (toroid wire) |

## Figures

| ![](results/figs/fig_psi_i_loop.png) | ![](results/figs/fig_R_t_schemes.png) |
|---:|---:|
| ψ–i loops at 1% drift: naive vs oracle vs true | series d: R(t) FEM vs lumped adiabatic vs with cooling |

| ![](results/figs/fig_gamma_pr_vs_drift.png) | ![](results/figs/fig_NR_pole.png) |
|---:|---:|
| \|naive ψ_r error\| vs drift + oracle floor | series b: rational log bias vs N_R, pole at N_R = 1 |

| ![](results/figs/fig_mini_scaling.png) | ![](results/figs/fig_skin_ratio.png) |
|---:|---:|
| series c: dev % and Ad vs mass scale s | series e: R_ac/R_dc − 1 vs f, FEM + Bessel + boundary |

## Repository structure

```
├── src/                  # frozen constants (instance.py), methods, FEM, spice drivers
│   ├── instance.py       # STRICTLY READ-ONLY after M1
│   ├── methods/          # exponential/rational integrators
│   ├── fem/              # geometry, B-H curve, thermal/skin NGSolve models
│   └── spice/            # ngspice netlist generation + raw reader
├── scripts/              # pipeline: make_manifest.py, make_report.py, verify_*.py
├── tests/                # 48 unit tests (unittest discover)
├── docs/                 # theory.md, naming.md, experiment.md, github_upload.md
├── paper/                # Paper 1: paper_en.md, paper_ru.md, refs.bib, LaTeX mirrors
├── results/              # manifest.json (source of truth), sidecars, figs/, trajectories
├── reproduce.sh          # one-command reproduction
├── CITATION.cff
└── requirements.txt      # fully pinned environment
```

## Quickstart

```bash
python3 -m venv .venv                                   # or: bash reproduce.sh does all of this
.venv/bin/pip install --no-index --find-links=/opt/wheelhouse -r requirements.txt
# (fallback without wheelhouse: .venv/bin/pip install -r requirements.txt)
bash reproduce.sh                                       # regenerates manifest, report, figures
.venv/bin/python -m unittest discover tests             # 48 tests
```

## Reproducibility notes

- Thread-pinning is mandatory for bitwise reproducibility of the numpy side:
  `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1` (set by `reproduce.sh` and at
  the top of every script before importing numpy).
- ngspice-39 build quirks (dead V/B sources, zero-DC-only excitations,
  `pwl()` extrapolation) force the flux-domain current-drive protocol — full
  list in [`docs/experiment.md`](docs/experiment.md).
- NGSolve sparse-solve scalars fluctuate in trailing digits between runs
  (~1e-9…1e-7 relative; near-zero differences wobble more relatively) — solver
  noise far below every pass threshold and below the 1e-6 cross-validation
  tolerance.
- `results/manifest.json` (strict RFC 8259 JSON, < 15 KB) is the single source
  of truth; `scripts/make_manifest.py` re-runs the full pipeline on every
  invocation and appends state to `STATUS.log`.

## Papers

- English: [`paper/paper_en.md`](paper/paper_en.md) — compiled PDF: [`paper/main_en.pdf`](paper/main_en.pdf)
- Russian: [`paper/paper_ru.md`](paper/paper_ru.md) — compiled PDF: [`paper/main_ru.pdf`](paper/main_ru.pdf)
- Bibliography: [`paper/refs.bib`](paper/refs.bib) (resolved verification log in
  [`paper/references_pending.md`](paper/references_pending.md))

## Citation

See [`CITATION.cff`](CITATION.cff): Konstantin Shirokov, Danil Shaykhutdinov,
"Causal Parametric Exponential Compensation of Winding Resistance Thermal Drift
in Sensorless Flux-Linkage Measurement: Theory and Reproducible Numerical
Validation", 2026.

## Companion papers (roadmap)

| Paper | Method | Status |
|---|---|---|
| 1 (this repo) | CPEJIC / ЭДжИ — causal parametric exponential Joule-integral compensation | done (M4) |
| 2 | RRLC — Retrospective Regularized Loop-Closure Compensation | in preparation |
| 3 | SCETO — Self-Calibrating Exponential Thermal Observer (hybrid) | in preparation |

## License

MIT — see [`LICENSE`](LICENSE). Copyright (c) 2026 Konstantin Shirokov &
Danil Shaykhutdinov.
