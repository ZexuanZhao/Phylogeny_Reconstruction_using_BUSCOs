#!/usr/bin/env python3
## Species tree from single-copy BUSCO proteins found by compleasm on the kremer server.
## See README.md for the input files and the steps.

import re
from pathlib import Path


configfile: "configuration/config.yaml"


OUT = str(config["outdir"]).rstrip("/")
SCRIPTS = str(Path(workflow.basedir) / "scripts")
SAMPLES = [line.strip() for line in Path(config["samples"]).read_text().splitlines() if line.strip()]
BUSCO_PATTERN = r"\d+at\d+"


def marker_file(sample):
    return f"{config['gene_marker_dir']}/{sample}.gene_marker.fasta"


def merged_genes(wildcards):
    """Return the genes written by merge_gene_markers; macOS ._ files on exFAT do not match."""
    directory = Path(checkpoints.merge_gene_markers.get().output.genes)
    return sorted(path.stem for path in directory.glob("*.faa") if re.fullmatch(BUSCO_PATTERN, path.stem))


wildcard_constraints:
    gene=BUSCO_PATTERN,


include: "rules/alignments.smk"
include: "rules/trees.smk"


rule all:
    input:
        f"{OUT}/species_tree/species_tree.nwk",
        f"{OUT}/gene_summary.tsv",
