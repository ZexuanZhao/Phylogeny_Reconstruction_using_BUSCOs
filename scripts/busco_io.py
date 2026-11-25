#!/usr/bin/env python3
"""Read and write the FASTA files used by this workflow."""


def read_fasta(path):
    """Return {name: sequence}; spaces inside sequence lines are removed."""
    sequences, name, parts = {}, None, []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    sequences[name] = "".join(parts)
                name, parts = line[1:].split()[0], []
                if name in sequences:
                    raise ValueError(f"{path}: duplicated sequence {name}")
            elif line:
                parts.append(line.replace(" ", "").upper())
    if name is not None:
        sequences[name] = "".join(parts)
    return sequences


def write_fasta(sequences, path):
    with open(path, "w") as handle:
        for name, sequence in sequences.items():
            handle.write(f">{name}\n{sequence}\n")
