#!/usr/bin/env python3
"""Remove sequences with too many gaps from a trimmed protein alignment."""
import argparse

from busco_io import read_fasta, write_fasta


def keep_sequences(sequences, max_missing):
    return {name: seq for name, seq in sequences.items() if seq and seq.count("-") / len(seq) <= max_missing}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--max-missing", type=float, required=True)
    args = parser.parse_args()
    write_fasta(keep_sequences(read_fasta(args.input), args.max_missing), args.out)


if __name__ == "__main__":
    main()
