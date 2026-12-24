#!/bin/bash
# Run the four water MD replicas (gauche seeds 1, 2 and anti seeds 3, 4) in parallel.
# Usage: bash run_all_water.sh [--resume] [--prod-ps 200]
cd "$(dirname "$0")"
EXTRA=("$@")
run() {
  python run_md_water.py --start "$1" --seed "$2" "${EXTRA[@]}" > "log_$1_seed$2.txt" 2>&1 &
}
run gauche 1
run gauche 2
run anti 3
run anti 4
wait
echo ALL_DONE
