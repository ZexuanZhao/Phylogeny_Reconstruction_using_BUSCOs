#!/usr/bin/env python3
"""Trim one protein alignment with Gblocks. Gblocks runs in a short temporary path."""
import argparse
import math
import shutil
import subprocess
import tempfile
from pathlib import Path

from busco_io import read_fasta, write_fasta


def block_sizes(n_sequences, b1_fraction, b2_fraction):
    """Return the -b1 and -b2 sequence counts, within the limits Gblocks accepts."""
    b1 = max(n_sequences // 2 + 1, math.ceil(b1_fraction * n_sequences))
    b2 = max(b1, round(b2_fraction * n_sequences))
    return b1, b2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("--input", "--out", "--log", "--b5", "--b6"):
        parser.add_argument(name, required=True)
    parser.add_argument("--b1-fraction", type=float, required=True)
    parser.add_argument("--b2-fraction", type=float, required=True)
    parser.add_argument("--b3", type=int, required=True)
    parser.add_argument("--b4", type=int, required=True)
    args = parser.parse_args()
    n_sequences = len(read_fasta(args.input))
    b1, b2 = block_sizes(n_sequences, args.b1_fraction, args.b2_fraction)
    command = ["Gblocks", "a.fa", "-t=p", f"-b1={b1}", f"-b2={b2}", f"-b3={args.b3}", f"-b4={args.b4}",
               f"-b5={args.b5}", f"-b6={args.b6}", "-e=.gb", "-p=n"]
    with tempfile.TemporaryDirectory(prefix="gb.") as tmp:
        shutil.copy(args.input, Path(tmp) / "a.fa")
        result = subprocess.run(command, cwd=tmp, stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=1800)
        Path(args.log).write_text(" ".join(command) + "\n" + result.stdout + result.stderr)
        outputs = [path for path in (Path(tmp) / "a.fa.gb", Path(tmp) / "a.fa.gb.fa") if path.exists()]
        if not outputs:
            raise RuntimeError(f"Gblocks wrote no output for {args.input}; see {args.log}")
        write_fasta(read_fasta(outputs[0]), args.out)


if __name__ == "__main__":
    main()
