# dating/ moved

- New path: `Results/0.Genome_assembly/Dated_phylogeny/1.BUSCO_tree_dating/` in the Figwasp_PCH_paper repo
  (from this folder: `../../Results/0.Genome_assembly/Dated_phylogeny/1.BUSCO_tree_dating/`).
- Dates:
  - 2026-12-04: moved from here to `Dated_phylogeny/BUSCO_tree/`.
  - 2026-12-07: renamed to `1.BUSCO_tree_dating/` and split into `scripts/` (numbered in run order), `inputs/`, `mcmctree/` (run folders) and `results/`.
- Reason: the dated phylogeny is a core analysis for a main figure, so the MCMCTree dating lives with the paper's analyses. The tree-building pipeline and `results/` stay here.
- Since 2026-12-08 only the 67-tip tree is used; the 72- and 71-tip datings were moved to the Trash (`~/.Trash/BUSCO_old_trees_2026-12-08/`), user decision.
- kremer runs of the 72-tip dating stay in `~/projects/Figwasp_PCH_paper/experiments/busco_tree_dating/`.
- The deletion of `dating/` was committed here in a168dfa (2026-12-07).
