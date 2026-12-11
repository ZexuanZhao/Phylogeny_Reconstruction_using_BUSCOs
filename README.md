# BUSCO phylogeny

Species tree of fig wasps and other Hymenoptera from single-copy BUSCO proteins. compleasm runs on the kremer server; this workflow starts from its results.

## Input data

Paths are set in `configuration/config.yaml`.

- `data/BUSCO/gene_markers_full/<sample>.gene_marker.fasta`: the `gene_marker.fasta` written by compleasm (compleasm 0.2.10, `hymenoptera_odb12.2`) on the full assembly (all scaffolds). It holds one protein for each BUSCO with status Single, taken from the locus in `full_table.tsv`.
- `configuration/samples.txt`: tip labels of the species tree, one per line.
- `configuration/kremer_2026-03/`: sample sheets of the March 2026 run on kremer, with the assembly used for each tip.

### Assembly versions in the tree

Since 2026-12-08 the 67-tip tree is the only BUSCO tree (user decision in the Dated phylogeny
chat). The 80-tip tree of 2026-11-23, its tip list and chromosome-only markers, and the 72- and
71-tip datings were moved to the Trash that day (`~/.Trash/BUSCO_old_trees_2026-12-08/`).

The 67-tip tree (run started 2026-12-07 17:43 on the Mac) uses these study assemblies; methods
that use the tree must name them:

| Species | Version in the tree |
|---|---|
| Pegoscapus mexicanus | CAM_UMD v1.2 |
| Pegoscapus franki sp.A | CAM_UMD v1.3 |
| Pegoscapus franki sp.B | CAM_UMD v1.1 |
| Pegoscapus gemellus sp.B | CAM_UMD v1.6 |
| Pegoscapus hoffmeyeri sp.A | CAM_UMD v2.7 |
| Pegoscapus lopesi | CAM_UMD v1.3 |
| Tetrapus sp.2 | CAM_UMD v1.3 |
| Eupristina mansoni | CAM_UMD v1.3 |
| Idarnes carme | CAM_UMD v1.1 |
| Eupristina verticillata | GAO v1.0 |
| Valisia javana | Rong v1.2 |
| Wiebesia pumilae | Rong v1.0 |

All other tips are NCBI assemblies; the accession and version are in the tip label.

Tip rules: BUSCO Single >= 50% (all 67 pass); one assembly per species, but P. franki sp.A and
sp.B are separate tips (sp.A `assembly2` left out); outside the pollinators one species per genus
(user, 2026-12-07; 13 tips of the 80-tip tree dropped, incl. Encarsia sophia).

Tip groups (user decision 2026-12-07): non-pollinating fig wasps (NPFW) are Idarnes carme,
Sycophaga agraensis, Philotrypesis tridentata, Apocrypta bakeri and Sycobia sp. Sy11. Sycophila
texana is a chalcid outgroup, not an NPFW.

Markers: the `gene_marker.fasta` of the full-assembly compleasm runs (kremer
`~/data/compleasm/results/hymenoptera/<tip>/hymenoptera_odb12.2/`), copied with md5 check to
`data/BUSCO/gene_markers_full/` (`gene_marker_dir` in `configuration/config.yaml`). Run dirs
`results/run_mac/` and `results/run_mac2/` (mac_launch).

Run (2026-12-07 17:43 to 2026-12-09 15:13, Mac, 12 cores): 5651 genes, 5650 gene trees (one
alignment too small), 67-tip ASTRAL tree. The first run stopped at `merge_gene_trees` because
`gene_trees/59692at7399.treefile` held garbage bytes (written to Drive1 2026-12-07 22:17; its
`.iqtree` report was intact); that gene was rerun and ASTRAL finished in `run_mac2/`. All other
tree files were checked as valid Newick.

Result: pruned to the same 67 species, the topology equals the 80-tip tree of 2026-11-23
(RF = 0; pollinator backbone unchanged). The same 4 nodes have local PP < 0.95: the 32-tip clade
of Agaonidae + NPFW + Pteromalidae relatives (0.59), E. mansoni + E. koningsbergeri (0.88, was
0.55), Cecidostiba + Muscidifurax (0.47) and Chalcis + Sycophila + Torymus (0.73).

compleasm paths since 2026-12-07: kremer `~/data/compleasm/results/<lineage>/<tip>/` is the
full-assembly run (`<tip>_full` is a symlink to it); the chromosome-only runs are in kremer
`~/_to_review_2026-12-07/compleasm_chr_only/<lineage>/<tip>/`. On the Mac the only results folder is
`/Users/Shared/Drive1/data/BUSCO/compleasm_odb12.2` (full tables only, no markers). Neither this
workflow nor `1.BUSCO_tree_dating` hard-codes a compleasm path.

To add a genome, run compleasm on kremer, copy its `gene_marker.fasta` to `data/BUSCO/gene_markers_full/<sample>.gene_marker.fasta` and add the sample to `configuration/samples.txt`.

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

The MCMCTree dating of this tree moved on 2026-12-04 to the Figwasp_PCH_paper repo (see `dating.MOVED.md`); since 2026-12-07 it is in `Results/0.Genome_assembly/Dated_phylogeny/1.BUSCO_tree_dating/` (`scripts/`, `inputs/`, `mcmctree/`, `results/`), rerun on the 67-tip tree pruned to 59 tips (main setting: all genes, 16 partitions, clock 3; user, 2026-12-10). The 71-tip dating was moved to the Trash on 2026-12-08.
