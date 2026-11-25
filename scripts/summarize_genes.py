#!/usr/bin/env python3
"""Write alignment, trimming, filtering and gene-tree statistics for every BUSCO gene."""
import argparse
from pathlib import Path

from busco_io import read_fasta


def alignment_length(sequences):
    return len(next(iter(sequences.values()))) if sequences else 0


def gap_percent(sequences):
    residues = sum(len(seq) for seq in sequences.values())
    return 100 * sum(seq.count("-") for seq in sequences.values()) / residues if residues else 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("--results", "--genes", "--out"):
        parser.add_argument(name, required=True)
    args = parser.parse_args()
    results = Path(args.results)
    genes = [line.strip() for line in Path(args.genes).read_text().splitlines() if line.strip()]
    with open(args.out, "w") as handle:
        handle.write("gene\tn_sequences\taligned_sites\ttrimmed_sites\tn_after_filter\tgap_percent_after_filter\tgene_tree\n")
        for gene in genes:
            aligned = read_fasta(results / "aligned" / f"{gene}.fasta")
            trimmed = read_fasta(results / "trimmed" / f"{gene}.fasta")
            filtered = read_fasta(results / "filtered" / f"{gene}.fasta")
            has_tree = (results / "gene_trees" / f"{gene}.treefile").read_text().strip() != ""
            handle.write(f"{gene}\t{len(aligned)}\t{alignment_length(aligned)}\t{alignment_length(trimmed)}\t"
                         f"{len(filtered)}\t{gap_percent(filtered):.2f}\t{'yes' if has_tree else 'skipped'}\n")


if __name__ == "__main__":
    main()
