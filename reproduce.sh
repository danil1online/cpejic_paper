#!/usr/bin/env bash
# Reproduce the CPEJIC validation pipeline end to end (sub-step 1.1.4).
# Regenerates results/manifest.json (single source of truth), REPORT.md,
# trajectories and figures; appends milestone state to STATUS.log.
set -euo pipefail

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"
export MPLCONFIGDIR="$ROOT/.mplconfig"

PY="${PYTHON:-python3}"

if [ ! -x ".venv/bin/python" ]; then
  "$PY" -m venv .venv
fi

# Offline-first install from the local wheelhouse; fall back to online pip.
if ! .venv/bin/pip install --no-index --find-links=/opt/wheelhouse -r requirements.txt; then
  echo "NOTE: offline wheelhouse install failed (missing /opt/wheelhouse or unpinned deps)." >&2
  echo "Retrying with network access: .venv/bin/pip install -r requirements.txt" >&2
  .venv/bin/pip install -r requirements.txt
fi

.venv/bin/python scripts/make_manifest.py
.venv/bin/python scripts/make_report.py

echo "Reproduction complete."
echo "Final status (last lines of STATUS.log):"
tail -n 3 STATUS.log
