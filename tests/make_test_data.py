#!/usr/bin/env python3
"""Make a small test data set from the real gene markers, with one gene that trims to nothing."""
import argparse
import random
import statistics
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from busco_io import read_fasta, write_fasta
from merge_gene_markers import gene_of

## These five genes had no sites left after Gblocks -b5=n in the March 2026 run
EMPTY_IN_MARCH = ["172702at7399", "159047at7399", "165983at7399", "130636at7399", "157823at7399"]
UNRELATED_GENE = "999999at7399"
N_SMALL_GENES = 8


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("--marker-dir", "--samples", "--out"):
        parser.add_argument(name, required=True)
    args = parser.parse_args()
    samples = [line.strip() for line in Path(args.samples).read_text().splitlines() if line.strip()]
    markers = {sample: read_fasta(Path(args.marker_dir) / f"{sample}.gene_marker.fasta") for sample in samples}
    lengths = defaultdict(list)
    for proteins in markers.values():
        for name, protein in proteins.items():
            lengths[gene_of(name)].append(len(protein))
    common = [gene for gene, values in lengths.items() if len(values) >= 55 and gene not in EMPTY_IN_MARCH]
    small = sorted(common, key=lambda gene: (statistics.median(lengths[gene]), gene))[:N_SMALL_GENES]
    chosen = set(EMPTY_IN_MARCH) | set(small)
    out = Path(args.out)
    (out / "markers").mkdir(parents=True, exist_ok=True)
    rng = random.Random(7)
    for index, sample in enumerate(samples):
        kept = {name: protein for name, protein in markers[sample].items() if gene_of(name) in chosen}
        if index < 12:
            kept[f"{UNRELATED_GENE}_1_0:a"] = "".join(rng.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(300))
        write_fasta(kept, out / "markers" / f"{sample}.gene_marker.fasta")
    (out / "samples.txt").write_text("\n".join(samples) + "\n")


if __name__ == "__main__":
    main()
