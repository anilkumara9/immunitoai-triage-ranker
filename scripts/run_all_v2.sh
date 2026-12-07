#!/bin/bash
# One command that reruns everything: tests, benchmark, unified CLI.
# Run from the project root: bash scripts/run_all_v2.sh
set -e
cd "$(dirname "$0")/.."
echo "== tests =="
python3 -m unittest discover -s tests
echo "== benchmark =="
python3 -m src.cli benchmark
echo "== unified CLI rank on the 10 KEGG examples =="
python3 -m src.cli rank examples/therapeutics.fasta -o results/ranked_v2.csv --cards results/cards
echo "== unified CLI rank with DeepSP descriptors =="
python3 -m src.cli rank examples/therapeutics.fasta -o results/ranked_deepsp.csv --deepsp results/deepsp_therapeutics.csv
echo "== done =="
