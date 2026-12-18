
#!/bin/bash
set -e

# Navigate to project directory
cd "$(dirname "${BASH_SOURCE[0]}")"

# Load HPC modules
module load python/3.13.2
module load arrow/25.0.0

# Create and activate Python environment
python -m venv .venv
source .venv/bin/activate

# Restore Python packages
python -m pip install -r requirements.txt

# Validate environment
python -m pip check
python --version
module list

echo "Python environment successfully configured."
