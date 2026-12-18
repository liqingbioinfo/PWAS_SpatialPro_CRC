#!/usr/bin/env bash
# Create the Python environment for the QTL tutorial: a .venv/ in this folder.
#   bash setup_env.sh
# Python: $PYTHON_BIN if set, else pyenv if installed (3.13.18; writes .python-version), else python3 on
# PATH (e.g. `module load python/3.12.4`). Python >= 3.10.
# Packages, two modes (ENV_MODE=lock|flex; chosen automatically):
#   lock  exact tested versions from requirements.lock (+ torch 2.15.0 CPU build). Default on machines
#         that install from PyPI. Tested with Python 3.13.18 and 3.12.4.
#   flex  minimum versions from requirements.txt, so a cluster wheelhouse supplies its own builds. Default
#         when pip is configured for the Compute Canada / Alliance wheelhouse (as on ACCRE's new stack).
#         There, load pyarrow as a module BEFORE running this script:
#             module load python/3.12.4 arrow
#   TORCH_CUDA=1  lock mode: install the CUDA build of torch instead of the CPU build.
# Run on a login node. In every new shell: load the same modules, then `source .venv/bin/activate`.
# The real check is the toy example: bash tests/run_test.sh "$PWD/work" (needs plink2 on PATH).
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
PYVER="${PYENV_VERSION_WANTED:-3.13.18}"

# ---- Python ---------------------------------------------------------------
if [[ -n "${PYTHON_BIN:-}" ]]; then
  py="$PYTHON_BIN"; how="PYTHON_BIN"
elif command -v pyenv >/dev/null 2>&1; then
  pyenv install --skip-existing "$PYVER"; pyenv local "$PYVER"
  py="$(pyenv which python)"; how="pyenv $PYVER"
elif command -v python3 >/dev/null 2>&1; then
  py="$(command -v python3)"; how="python3 on PATH"
else
  echo "No Python found: load a Python module (e.g. module load python/3.12.4), install pyenv," >&2
  echo "or set PYTHON_BIN=/path/to/python3." >&2
  exit 1
fi
"$py" -c 'import sys; sys.exit(0 if sys.version_info >= (3, 10) else 1)' || {
  echo "$("$py" --version 2>&1) at $py is too old; Python >= 3.10 is required." >&2; exit 1; }
echo "Using $("$py" --version) at $py ($how)"

# ---- mode -----------------------------------------------------------------
wheelhouse=no
if [[ -d /cvmfs/soft.computecanada.ca ]] && "$py" -m pip config list 2>/dev/null | grep -qi computecanada; then
  wheelhouse=yes
elif [[ -n "${CC_CLUSTER:-}" || "${PIP_CONFIG_FILE:-}" == *computecanada* ]]; then
  wheelhouse=yes
fi
mode="${ENV_MODE:-$([[ $wheelhouse == yes ]] && echo flex || echo lock)}"
echo "Package mode: $mode (cluster wheelhouse detected: $wheelhouse)"

# ---- venv -----------------------------------------------------------------
if [[ -d .venv ]]; then echo "Reusing existing .venv/ (delete it to start fresh)"; else "$py" -m venv .venv; fi
source .venv/bin/activate
python -m pip install --quiet --upgrade pip

if [[ "$mode" == lock ]]; then
  if [[ -z "${TORCH_CUDA:-}" ]]; then
    pip install "torch==2.15.0" --index-url https://download.pytorch.org/whl/cpu
  else
    pip install "torch==2.15.0"
  fi
  pip install --no-deps -r requirements.lock      # exact tested versions; see the note at its top
elif [[ "$mode" == flex ]]; then
  pip install -r requirements.txt                 # the wheelhouse/PyPI picks compatible builds
  if ! python -c "import pyarrow" 2>/dev/null; then
    if [[ $wheelhouse == yes ]]; then
      echo "pyarrow is not available. On this cluster it comes from a module: run" >&2
      echo "    module load arrow" >&2
      echo "then rerun: bash setup_env.sh   (the existing .venv/ is reused)" >&2
      exit 1
    fi
    pip install "pyarrow>=14"
  fi
  pip freeze > requirements.cluster.lock          # record what this cluster installed
  echo "Recorded the installed versions in requirements.cluster.lock"
else
  echo "ENV_MODE must be lock or flex" >&2; exit 1
fi

python - <<'PY'
import sys
import numpy, pandas, scipy, yaml, pyarrow, pgenlib, torch, tensorqtl
print("OK: Python", sys.version.split()[0], "| numpy", numpy.__version__, "| torch", torch.__version__,
      "| tensorqtl", getattr(tensorqtl, "__version__", "1.0.10"), "| CUDA available:", torch.cuda.is_available())
PY
echo "Environment ready. Next:  bash tests/run_test.sh \"\$PWD/work\"   (needs plink2 on PATH)"
