rule iqtree:
    input:
        f"{OUT}/filtered/{{gene}}.fasta",
    output:
        f"{OUT}/gene_trees/{{gene}}.treefile",
    log:
        f"{OUT}/logs/iqtree/{{gene}}.log",
    params:
        prefix=f"{OUT}/gene_trees/{{gene}}",
        model=config["iqtree"]["model"],
        seed=config["iqtree"]["seed"],
        min_taxa=config["minimum_sample_n"],
    shell:
        "PYTHONPATH={SCRIPTS} python {SCRIPTS}/run_iqtree.py --input {input:q} --prefix {params.prefix:q} "
        "--model {params.model} --seed {params.seed} --min-taxa {params.min_taxa} --log {log:q}"


rule merge_gene_trees:
    input:
        lambda wildcards: expand(f"{OUT}/gene_trees/{{gene}}.treefile", gene=merged_genes(wildcards)),
    output:
        f"{OUT}/species_tree/gene_trees.nwk",
    run:
        with open(output[0], "w") as merged:
            for path in input:
                merged.write(Path(path).read_text())


rule astral:
    input:
        f"{OUT}/species_tree/gene_trees.nwk",
    output:
        f"{OUT}/species_tree/species_tree.nwk",
    log:
        f"{OUT}/logs/astral.log",
    threads: int(config["astral"]["threads"])
    params:
        seed=config["astral"]["seed"],
    shell:
        "astral4 -t {threads} --seed {params.seed} -o {output:q} {input:q} > {log:q} 2>&1"


rule summarize_genes:
    input:
        trees=lambda wildcards: expand(f"{OUT}/gene_trees/{{gene}}.treefile", gene=merged_genes(wildcards)),
    output:
        f"{OUT}/gene_summary.tsv",
    params:
        genes=lambda wildcards: merged_genes(wildcards),
    run:
        Path(f"{OUT}/gene_list.txt").write_text("\n".join(params.genes) + "\n")
        shell(
            "PYTHONPATH={SCRIPTS} python {SCRIPTS}/summarize_genes.py --results {OUT:q} "
            "--genes {OUT:q}/gene_list.txt --out {output:q}"
        )
