set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python3 -B identity.py
python3 -B bounds.py
python3 -B direct.py
