#!/bin/bash
# Vacuum MD with Langevin friction 0.002 and 0.05 fs^-1 (same seeds as the main runs) to separate thermostat and solvent effects.
# Usage: bash run_friction_test.sh [--resume]
cd "$(dirname "$0")"
EXTRA=("$@")

run() {
  local f="$1" start="$2" seed="$3"
  mkdir -p "f$f"
  ( cd "f$f" && python ../../run_md_vacuum.py --start "$start" --seed "$seed" --friction "$f" \
      --startdir ../.. --vacf-ps 0 --threads 2 "${EXTRA[@]}" > "log_${start}_seed${seed}.txt" 2>&1 ) &
}

for f in 0.002 0.05; do
  run "$f" gauche 1
  run "$f" gauche 2
  run "$f" anti 3
  run "$f" anti 4
done
wait
echo ALL_DONE
