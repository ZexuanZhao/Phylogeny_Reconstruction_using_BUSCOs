#!/usr/bin/env python3
"""Infer one gene tree; alignments that are empty or too small get an empty tree file."""
import argparse
import subprocess
from pathlib import Path

from busco_io import read_fasta

DISCARD = (".bionj", ".ckp.gz", ".mldist", ".model.gz", ".uniqueseq.phy", ".contree", ".splits.nex", ".log")


def is_usable(sequences, min_taxa):
    length = len(next(iter(sequences.values()))) if sequences else 0
    return len(sequences) >= min_taxa and length > 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("--input", "--prefix", "--model", "--log"):
        parser.add_argument(name, required=True)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--min-taxa", type=int, required=True)
    args = parser.parse_args()
    sequences = read_fasta(args.input)
    tree = Path(f"{args.prefix}.treefile")
    if not is_usable(sequences, args.min_taxa):
        tree.write_text("")
        Path(args.log).write_text(f"skipped: {len(sequences)} sequences after trimming and filtering\n")
        return
    command = ["iqtree3", "-s", args.input, "-m", args.model, "-T", "1", "--seed", str(args.seed),
               "--prefix", args.prefix, "-redo"]
    with open(args.log, "w") as log:
        subprocess.run(command, check=True, stdout=log, stderr=subprocess.STDOUT)
    for suffix in DISCARD:
        Path(f"{args.prefix}{suffix}").unlink(missing_ok=True)


if __name__ == "__main__":
    main()
