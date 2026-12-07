#!/usr/bin/env bash
# Create the project-local Python venv beside src/renv, with everything the
# pipeline needs (stages 1b, 2, 3 and the pQTL stages 8-9). Idempotent.
#
#   bash 0_setup_python_env.sh [SRC_DIR]
#
# Two knobs, both only needed when the defaults are wrong:
#   PYTHON=/usr/bin/python3.11 bash 0_setup_python_env.sh     # pick the base python
#   TORCH_INDEX=https://download.pytorch.org/whl/cu121 ...    # GPU node
# (module-based cluster: module load python/3.11 && bash 0_setup_python_env.sh)
#
# torch is most of the download. A machine that will only ever run stages 1-7
# can install just the first block of requirements.txt by hand instead.
set -euo pipefail

SRC="${1:-/data/l2_bioinfo1/liq17/CRC_proteins_2026/src}"
PREFIX="$SRC/pyenv"
PYTHON="${PYTHON:-python3}"
TORCH_INDEX="${TORCH_INDEX:-https://download.pytorch.org/whl/cpu}"

command -v "$PYTHON" >/dev/null || { echo "ERROR: $PYTHON not found"; exit 1; }

# 3.10 is the floor: pandas 2.x needs 3.9, but pgenlib (tensorQTL's pgen reader,
# stage 9) publishes wheels only for cp310 and up, and the sdist needs a C
# toolchain. Refusing here beats discovering it mid-install.
"$PYTHON" - <<'EOF'
import sys
if sys.version_info < (3, 10):
    sys.exit(f"ERROR: need Python >= 3.10, got {sys.version.split()[0]}. "
             "Set PYTHON=/path/to/python3.11 or module load a newer one.")
print(f"interpreter: {sys.executable} ({sys.version.split()[0]})")
EOF

# Record where peertool lives now, as a safety net. Unlike a conda env, a venv
# only PREPENDS its bin to PATH, so a peertool already on PATH stays reachable
# after activation - but if you activate the venv in a fresh shell it will not be.
PEERTOOL="$(command -v peertool || true)"
if [ -n "$PEERTOOL" ]; then
  echo "peertool found at: $PEERTOOL"
  printf '%s\n' "$PEERTOOL" > "$SRC/peertool.path"
  echo "  recorded in $SRC/peertool.path"
else
  echo "WARNING: peertool not on PATH right now. Either activate the env that"
  echo "         provides it before running, or pass --peertool /path/to/peertool."
fi

if [ -d "$PREFIX" ]; then
  echo "venv already exists: $PREFIX  (upgrading packages)"
else
  "$PYTHON" -m venv "$PREFIX"
  echo "created venv: $PREFIX"
fi

# shellcheck disable=SC1091
source "$PREFIX/bin/activate"

# This cluster exports a pip config pointing at a local wheelhouse
# (/cvmfs/soft.computecanada.ca/custom/python/wheelhouse). If that config also
# disables the package index, say so now rather than partway through torch.
echo "--- pip config ---"
python -m pip config list || true
echo "------------------"
if ! python -m pip download --no-deps --dest "$(mktemp -d)" tensorqtl >/dev/null 2>&1; then
  echo "ERROR: pip cannot fetch tensorqtl. Either the index is disabled by the pip"
  echo "       config above, or this node has no outbound network. Retry on a login"
  echo "       node, or add --index-url / --find-links for a reachable mirror."
  exit 1
fi

python -m pip install --upgrade pip setuptools wheel
# torch first, from the index that matches the node, so pip cannot settle on a
# CPU-only wheel while resolving tensorqtl on a GPU machine.
python -m pip install torch --index-url "$TORCH_INDEX"
python -m pip install -r "$SRC/requirements.txt"

# Exact lock - the renv.lock equivalent.
python -m pip freeze --local > "$SRC/requirements.lock.txt"
echo "wrote $SRC/requirements.lock.txt"

echo
python - <<'EOF'
import numpy, pandas, yaml
print("numpy", numpy.__version__, "| pandas", pandas.__version__,
      "| pyyaml", yaml.__version__)
import pyarrow, tensorqtl, torch
print("tensorqtl", tensorqtl.__version__, "| torch", torch.__version__,
      "| cuda available:", torch.cuda.is_available(), "| pyarrow", pyarrow.__version__)
try:
    import pysam
    print("pysam", pysam.__version__, "- stage 8 writes real BGZF")
except ImportError:
    print("pysam absent - stage 8 falls back to plain gzip, which tensorQTL reads")
EOF
echo
echo "Activate with:"
echo "  source $PREFIX/bin/activate"
echo "Stage 9 needs the full path - this cluster's PATH puts"
echo "/cvmfs/.../usr/bin/python ahead of an activated environment:"
echo "  $PREFIX/bin/python 9_qtl_map.py --config \$CFG --mode cis --dry-run"
echo "Rebuild exactly elsewhere with:"
echo "  python3 -m venv $PREFIX && source $PREFIX/bin/activate && pip install -r $SRC/requirements.lock.txt"
