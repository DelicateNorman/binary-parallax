set -eu
cd "$(dirname "$0")"
python3 -B series.py
python3 -B plateau.py
python3 -B compare.py
python3 -B independent.py
