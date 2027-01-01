#!/usr/bin/env bash
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
LOGM="${1:-34}"; R0="${2:-150}"; NMC="${3:-4000000}"
cd "$ROOT"
mkdir -p build
(cd code && g++ -O3 -std=c++17 -pthread -o ../build/longsurv longsurv.cpp) || { echo "compilation of longsurv failed"; exit 1; }
./build/longsurv "$LOGM" "$R0" > "build/longsurv_${LOGM}_${R0}.csv"
python3 -I code/n8_boundary.py --list "build/longsurv_${LOGM}_${R0}.csv" --r0 "$R0" --nmc "$NMC" --out "build/n8_boundary_report_${LOGM}_${R0}.txt"
python3 -I code/n9_diagnose.py --list "build/longsurv_${LOGM}_${R0}.csv" --r0 "$R0" --nmc 2000000 --logm "$LOGM" --out "build/n9_diagnose_${LOGM}_${R0}.txt"
python3 -I code/n10_families.py "build/longsurv_${LOGM}_${R0}.csv" "build/n10_families_${LOGM}_${R0}.txt"
(cd code && g++ -O3 -std=c++17 -o ../build/treelaw treelaw.cpp) || { echo "compilation of treelaw failed"; exit 1; }
./build/treelaw 20 20000000 3000000 7 > "build/treelaw_20.txt"
python3 -I code/n11_treelaw_compare.py "build/longsurv_${LOGM}_${R0}.csv" build/treelaw_20.txt "build/n10_families_${LOGM}_${R0}.txt" "$R0" > "build/n11_treelaw_${LOGM}_${R0}.txt"
cat "build/n11_treelaw_${LOGM}_${R0}.txt"
(cd code && g++ -O3 -std=c++17 -o ../build/leafcover leafcover.cpp && g++ -O3 -std=c++17 -o ../build/leafcheck leafcheck.cpp) || { echo "compilation of the leaf programs failed"; exit 1; }
./build/leafcover 13 > build/leaves_cover.txt
./build/leafcheck 31 > build/leaves_check.txt
cat build/leaves_cover.txt build/leaves_check.txt
mkdir -p results
cp "build/n8_boundary_report_${LOGM}_${R0}.txt" "build/n9_diagnose_${LOGM}_${R0}.txt" "build/n10_families_${LOGM}_${R0}.txt" "build/n11_treelaw_${LOGM}_${R0}.txt" build/treelaw_20.txt build/leaves_cover.txt build/leaves_check.txt results/
echo "reports copied to results/"
