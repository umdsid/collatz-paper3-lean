#!/usr/bin/env bash
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
mkdir -p build
cd paper
for pass in 1 2; do
  pdflatex -interaction=nonstopmode -output-directory ../build draft_families.tex > ../build/draft_pass$pass.log 2>&1 || { echo "pdflatex failed; see build/draft_pass$pass.log"; exit 1; }
done
cp ../build/draft_families.pdf ../build/Collatz_Paper3_families_draft.pdf
echo "draft written to build/Collatz_Paper3_families_draft.pdf"
echo "(references to sections and tables of Part II print as ?? until the section is merged into the full paper)"
