#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
base=$PWD
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
cp -R src "$work/"
cd "$work"
mkdir data
cp -R src/reference .
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
if [[ ${1:-} != --bench-only ]]; then
for name in storage frontier pareto families demo placement envelope palette general workload nonlinear packing dualpack width masks check_switch greedy_switch read_gate universal distributed; do
  echo "+ python3 src/$name.py"
  python3 "src/$name.py"
done
fi
python3 src/switch_plans.py
cmp data/switch_plans.txt "$base/measurements/switch_plans.txt"
python3 -c 'from pathlib import Path; import sys; sys.path.insert(0,"src"); from switch_stats import stats; stats(Path(sys.argv[1]))' "$base/measurements"
g++ -O3 -mavx2 -std=c++17 src/switch_bench.cpp -o switch_bench
./switch_bench
python3 src/switch_stats.py
cat data/switch_summary.csv
