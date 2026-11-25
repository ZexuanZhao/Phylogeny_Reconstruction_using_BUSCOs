checkpoint merge_gene_markers:
    input:
        samples=config["samples"],
        markers=[marker_file(sample) for sample in SAMPLES],
    output:
        genes=directory(f"{OUT}/unaligned"),
        presence=f"{OUT}/gene_presence.tsv",
    params:
        marker_dir=config["gene_marker_dir"],
        min_samples=config["minimum_sample_n"],
        max_genes=config["max_genes"],
    shell:
        "PYTHONPATH={SCRIPTS} python {SCRIPTS}/merge_gene_markers.py --samples {input.samples:q} "
        "--marker-dir {params.marker_dir:q} --outdir {output.genes:q} --presence {output.presence:q} "
        "--min-samples {params.min_samples} --max-genes {params.max_genes}"


rule mafft:
    input:
        f"{OUT}/unaligned/{{gene}}.faa",
    output:
        f"{OUT}/aligned/{{gene}}.fasta",
    log:
        f"{OUT}/logs/mafft/{{gene}}.log",
    shell:
        "mafft --auto --thread 1 {input:q} > {output:q} 2> {log:q}"


rule gblocks:
    input:
        f"{OUT}/aligned/{{gene}}.fasta",
    output:
        f"{OUT}/trimmed/{{gene}}.fasta",
    log:
        f"{OUT}/logs/gblocks/{{gene}}.log",
    params:
        g=config["gblocks"],
    shell:
        "PYTHONPATH={SCRIPTS} python {SCRIPTS}/run_gblocks.py --input {input:q} --out {output:q} --log {log:q} "
        "--b1-fraction {params.g[b1_fraction]} --b2-fraction {params.g[b2_fraction]} --b3 {params.g[b3]} "
        "--b4 {params.g[b4]} --b5 {params.g[b5]} --b6 {params.g[b6]}"


rule filter_missing:
    input:
        f"{OUT}/trimmed/{{gene}}.fasta",
    output:
        f"{OUT}/filtered/{{gene}}.fasta",
    params:
        max_missing=config["max_missing"],
    shell:
        "PYTHONPATH={SCRIPTS} python {SCRIPTS}/filter_missing.py --input {input:q} --out {output:q} "
        "--max-missing {params.max_missing}"
