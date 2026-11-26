# Uploading to GitHub (sub-step 1.1.4)

This repository is prepared to be pushed as the open `cpejic-flux-compensation`
repository. The push itself is intentionally NOT performed from this
environment (no network access). Do it manually:

## 1. Create the remote repository

Create an empty repository on GitHub named `cpejic-flux-compensation`
(public, no README — the local history already contains one).

## 2. Add the remote and push

```bash
git remote add origin https://github.com/<owner>/cpejic-flux-compensation.git
git push -u origin main
```

If the local default branch is still `master`, rename it first:

```bash
git branch -m master main
git push -u origin main
```

## 3. Housekeeping after the push

- Replace the `<owner>` placeholder in `CITATION.cff`
  (`repository-code:`) with the real owner and re-commit.
- Enable GitHub Actions: `.github/workflows/ci.yml` runs the unit suite on
  every push/PR (FEM tests skip gracefully when ngsolve is not installed).
- The wheelhouse install in `reproduce.sh` assumes `/opt/wheelhouse`; for a
  fresh machine without it, the script falls back to online pip.

## What is tracked / ignored

- Tracked: all of `src/`, `scripts/`, `tests/`, `docs/`, `paper/`,
  `results/manifest.json`, `results/*.json` sidecars, `results/figs/*.png`,
  `results/trajectories_*.npz`.
- Ignored (see `.gitignore`): `.venv/`, `results/work/`, `.mplconfig/`,
  `__pycache__/`, `*.pyc`, `results/m3a_payload.json`.
