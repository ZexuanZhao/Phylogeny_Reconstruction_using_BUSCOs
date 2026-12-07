# BUSCO phylogeny

Species tree of fig wasps and other Hymenoptera from single-copy BUSCO proteins. compleasm runs on the kremer server; this workflow starts from its results.

## Input data

Paths are set in `configuration/config.yaml`.

- `data/BUSCO/gene_markers/<sample>.gene_marker.fasta`: the `gene_marker.fasta` written by compleasm (compleasm 0.2.10, `hymenoptera_odb12.2`). It holds one protein for each BUSCO with status Single, taken from the locus in `full_table.tsv`.
- `configuration/samples.txt`: tip labels of the species tree, one per line.
- `configuration/kremer_2026-03/`: sample sheets of the March 2026 run on kremer, with the assembly used for each tip.

To add a genome, run compleasm on kremer, copy its `gene_marker.fasta` to `data/BUSCO/gene_markers/<sample>.gene_marker.fasta` and add the sample to `configuration/samples.txt`.

## Steps

1. Collect the proteins of each BUSCO found in at least 4 samples.
2. Align with MAFFT `--auto`.
3. Trim with Gblocks (`-t=p`, b1 51%, b2 85%, `-b3=8 -b4=10 -b5=h -b6=y`).
4. Remove sequences with more than 50% gaps in the trimmed alignment.
5. Infer gene trees with IQ-TREE (`-m MFP`). Alignments with no sites or fewer than 4 sequences are skipped.
6. Infer the species tree with ASTRAL-IV.

## Run

```bash
conda env create -f environment.yaml
conda activate busco-phylogeny
snakemake --profile profiles/local
```

`/Users/Shared/Drive1` is exFAT, which has no symbolic links, so the workflow uses one named conda environment instead of `--use-conda`.

## Test

```bash
python -m pytest tests
bash tests/run_test.sh
```

## Output

- `results/species_tree/species_tree.nwk`: unrooted species tree with local posterior probabilities.
- `results/species_tree/gene_trees.nwk`: gene trees given to ASTRAL.
- `results/gene_summary.tsv`: alignment, trimming, filtering and gene-tree statistics per gene.
- `results/gene_presence.tsv`: number of samples with each BUSCO.

## Dating

The MCMCTree dating of this tree moved on 2026-12-04 to `Results/0.Genome_assembly/Dated_phylogeny/BUSCO_tree/` in the Figwasp_PCH_paper repo (see `dating.MOVED.md`).
