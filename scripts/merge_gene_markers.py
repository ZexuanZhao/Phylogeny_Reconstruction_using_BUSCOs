#!/usr/bin/env python3
"""Collect the compleasm gene_marker.fasta proteins of every sample into one FASTA per BUSCO gene."""
import argparse
from collections import defaultdict
from pathlib import Path

from busco_io import read_fasta, write_fasta


def gene_of(marker_name):
    """Return the BUSCO gene of a marker such as 179655at7399_30213_0:001d8a."""
    return marker_name.split("_")[0]


def collect_genes(markers_by_sample):
    """Return {gene: {sample: protein}} from {sample: {marker name: protein}}."""
    genes = defaultdict(dict)
    for sample, markers in markers_by_sample.items():
        for name, protein in markers.items():
            gene = gene_of(name)
            if sample in genes[gene]:
                raise ValueError(f"{sample}: more than one marker for {gene}")
            genes[gene][sample] = protein
    return genes


def select_genes(genes, min_samples, max_genes):
    """Return the genes found in enough samples, in numeric order; max_genes 0 keeps all of them."""
    kept = sorted((gene for gene, proteins in genes.items() if len(proteins) >= min_samples),
                  key=lambda gene: int(gene.split("at")[0]))
    return kept[:max_genes] if max_genes else kept


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("--samples", "--marker-dir", "--outdir", "--presence"):
        parser.add_argument(name, required=True)
    parser.add_argument("--min-samples", type=int, required=True)
    parser.add_argument("--max-genes", type=int, required=True)
    args = parser.parse_args()
    samples = [line.strip() for line in Path(args.samples).read_text().splitlines() if line.strip()]
    markers = {sample: read_fasta(Path(args.marker_dir) / f"{sample}.gene_marker.fasta") for sample in samples}
    genes = collect_genes(markers)
    kept = select_genes(genes, args.min_samples, args.max_genes)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    for gene in kept:
        write_fasta(genes[gene], outdir / f"{gene}.faa")
    with open(args.presence, "w") as handle:
        handle.write("gene\tn_samples\tused\n")
        for gene in sorted(genes, key=lambda name: int(name.split("at")[0])):
            handle.write(f"{gene}\t{len(genes[gene])}\t{'yes' if gene in set(kept) else 'no'}\n")


if __name__ == "__main__":
    main()
