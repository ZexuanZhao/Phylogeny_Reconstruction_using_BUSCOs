#!/usr/bin/env bash
## End-to-end run on 14 genes in the busco-phylogeny environment.
## Usage: bash tests/run_test.sh [directory]   (default: results_test in this workflow)
set -euo pipefail

WF="$(cd "$(dirname "$0")/.." && pwd)"
T="${1:-$WF/results_test}"
cd "$WF"
rm -rf "$T"
mkdir -p "$T"
python tests/make_test_data.py --marker-dir "$(awk -F'"' '/^gene_marker_dir/ {print $2}' configuration/config.yaml)" \
    --samples configuration/samples.txt --out "$T/input"

snakemake --profile profiles/local --config samples="$T/input/samples.txt" gene_marker_dir="$T/input/markers" outdir="$T/out"

python - "$T/out" "$T/input/samples.txt" <<'EOF'
import csv
import sys
from pathlib import Path

out, samples = Path(sys.argv[1]), Path(sys.argv[2]).read_text().split()
rows = {row["gene"]: row for row in csv.DictReader(open(out / "gene_summary.tsv"), delimiter="\t")}
assert len(rows) == 14, len(rows)
assert rows["999999at7399"]["trimmed_sites"] == "0" and rows["999999at7399"]["gene_tree"] == "skipped"
used = [row for row in rows.values() if row["gene_tree"] == "yes"]
assert len(used) >= 8, len(used)
assert any(float(row["gap_percent_after_filter"]) > 0 for row in used), "no gaps survived trimming"
trees = (out / "species_tree" / "gene_trees.nwk").read_text().strip().splitlines()
assert len(trees) == len(used), (len(trees), len(used))
species_tree = (out / "species_tree" / "species_tree.nwk").read_text()
missing = [sample for sample in samples if sample not in species_tree]
assert not missing, missing
print(f"OK: {len(used)} gene trees, {len(rows) - len(used)} skipped, {len(samples)} taxa in the species tree")
EOF
