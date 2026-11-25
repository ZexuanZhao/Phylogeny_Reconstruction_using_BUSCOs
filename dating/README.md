# Fossil calibrations for dating the BUSCO species tree

Dating of `../results/species_tree/species_tree.nwk` with MCMCTree (approximate likelihood) on two fixed topologies of a 72-tip, chalcid-focused tree. Runs: kremer `~/projects/Figwasp_PCH_paper/experiments/busco_tree_dating/mcmctree/`; summaries in `mcmctree/results/`.

## Files

- `calibrations.tsv`: one fossil minimum age per row, defined by a clade of tips (`clade_regex`, Perl regex on tip labels). `use = crown` puts the minimum on the MRCA of the clade, `use = stem` on its parent. When our tips may not span the crown of the fossil's group, the minimum is moved to the stem, which is always valid.
- `check_calibrations.R`: roots the tree on Tribolium + Urophora, checks that each clade is monophyletic, and reports the node, its local posterior, its two children and calibrations made redundant by an older minimum below them.
- `calibration_check.tsv`: output of the check on the 2026-11-23 ASTRAL tree.
- `species_tree.rooted.nwk`, `species_tree.rooted.png`: the ASTRAL tree rooted on Tribolium + Urophora (nodes with local PP < 0.95 in red).
- `root_test.R`: counts, across gene trees with an outgroup, which Hymenoptera group is sister to all others.

## Chalcid-focused dating tree

In the ASTRAL tree, sawflies are sister to Ichneumonoidea and the outgroups attach on the Proctotrupomorpha branch, which conflicts with Peters et al. 2017 (https://doi.org/10.1016/j.cub.2017.01.027). These nodes lie outside Chalcidoidea, so the dating tree drops them instead of re-estimating them.

- `prune_tree.R`: roots the ASTRAL tree on Tribolium + Urophora, drops the 2 outgroups, the 2 sawflies and the 4 Ichneumonoidea, and keeps Gasteruption + Aculeata as the outgroup of Proctotrupomorpha (72 tips). The tree is pruned, not re-inferred: MCMCTree uses only the topology, and pruning adds the substitution-unit (CASTLES-2) branch lengths of merged edges.
- `species_tree.chalcid_focus.nwk`: the pruned tree. The root has no support value.
- `calibrations.chalcid_focus.tsv`: `calibrations.tsv` without C01 (crown Hymenoptera) and C02 (crown Ichneumonoidea), plus R01 for the root (Proctotrupomorpha vs Gasteruption + Aculeata): minimum 142.85 Ma implied by C05, soft maximum 276 Ma, the upper CI of the split between Parasitoida and the remaining Apocrita in Peters et al. 2017 (a secondary calibration). Cruaud et al. 2024 (https://doi.org/10.1111/cla.12561) use 174.1 Ma as the maximum only for nodes inside Proctotrupomorpha, so it is not used for this root.
- `calibration_check.chalcid_focus.tsv`: the check on the pruned tree.

## MCMCTree inputs (`mcmctree/`)

Made by `make_mcmctree_inputs.R ../results mcmctree`; runs on kremer in `~/projects/Figwasp_PCH_paper/experiments/busco_tree_dating/mcmctree/`.

- `topology.astral.nwk`, `topology.cruaud.nwk`: the two fixed topologies. `cruaud` rearranges the Chalcidoidea backbone as in Fig. 4a of Cruaud et al. 2024: Tiny wasps, Gall clade, Torymus, Theocolax, Pteromalidae s.s., then (Megastigmus, (Agaonidae, (Chalcis + Sycophila))). Theocolax (Cerocephalidae) is not placed in that figure and keeps its ASTRAL position. RF distance between the two is 10.
- `tree.<topology>.tre`: the same trees with PAML tip names (`name_map.tsv`) and priors in units of 100 Myr (`calibrations_used.tsv`): R01 `B(1.4285,2.76)` on the root, `L(min)` for the others. C03 and C04 are left out because C05 below them has an older minimum.
- `alignment.aa.phy`: 34 genes, 4 partitions by gene tree length (rate), 53,169 amino-acid sites. Genes have >= 65 of the 72 tips, a monophyletic outgroup, normalized RF to the species tree <= 0.3 (198 genes), and are then taken in order of lowest root-to-tip coefficient of variation until 50,000 sites (`gene_stats.tsv`, `genes_selected.tsv`).
- `run_hessian.sh`: gradient and Hessian per partition with codeml (LG+G4) for the approximate likelihood. Too slow here (one partition unfinished after 4.6 h, single-threaded); only its `prepare` step is used, to get mcmctree's own branch order (`<topology>/hessian/p1/tmp0001.trees`).
- `run_hessian_iqtree.sh`: the same with IQ-TREE 3.1.3 `--dating mcmctree` (1-2 min per partition), written to `<topology>/hessian_iqtree/in.BV`.
- `reorder_bv.R`: MCMCTree reads in.BV by position, in the preorder branch order of its own unrooted tree, and does not check it. IQ-TREE writes the tree from the first sequence of the alignment, so for `cruaud` all 141 branches were out of order (the first cruaud posterior chains of 2026-11-24 were invalid and were rerun). The script matches branches by bipartition and permutes MLEs, gradient and Hessian; for `astral` it moves nothing. Run it on every IQ-TREE in.BV.
- `run_mcmc.sh`: prior run (usedata 0) and posterior chains (`usedata = 2 in.BV`; PAML 4.10 needs the file name), independent-rates clock, 50,000 burn-in + 20,000 samples every 50 iterations (~4.8 h per posterior chain on kremer, ~8 min for the prior).
- `run_all.sh`: Hessians for both topologies, then prior + post1 + post2 per topology, in parallel.
- `run_mcmc.sh` environment variables, used by the sensitivity runs: `SET` (write to `<topology>/<SET>/<run>`), `CLOCK` (default 2), `RGENE` (`rgene_gamma`, default `2 15 1`), `TREE` (default `tree.<topology>.tre`).
- `tree.astral.c05.tre`: `tree.astral.tre` with the fossil minima as `L(min, 0.1, 0.5)` (tighter Cauchy tail; the default is c = 1). The root prior is unchanged.
- `run_sensitivity.sh`: on `astral` only, each run changes one baseline setting: `sens_clock3` (autocorrelated rates), `sens_rgene_half` (`rgene_gamma 2 30 1`), `sens_rgene_dbl` (`2 7.5 1`) and `sens_cauchy05` (`tree.astral.c05.tre`, with its own prior run, since it changes the time prior). Two posterior chains each, all in parallel (~4.5 h on kremer).
- `summarize_sensitivity.R`: on the Mac, from `results/astral/sens_*/`: convergence and posterior ages per setting against the baseline (`results/sensitivity_node_ages.tsv`, `sensitivity_table.tsv`, `sensitivity_priors.tsv`).
- `make_beta_gl.R`, `beta_gl16.tsv`: 16 Gauss-Legendre points (beta, weight) for thermodynamic integration of the marginal likelihood.
- `run_ml.sh`: on `astral`, one power-posterior chain (`BayesFactorBeta`) per point for clock 2 and clock 3, 20,000 burn-in + 10,000 samples every 20 iterations, 32 chains in parallel (~1.1 h on kremer), in `astral/ml_clock<c>/b<point>`.
- `summarize_ml.R`: on the Mac, log marginal likelihood per clock model, `sum(w / 2 * mean lnL)` with a Monte Carlo SE (`results/marginal_likelihood.tsv`, `marginal_likelihood_points.tsv`). 2026-11-25: clock 2 -1198.8 (SE 0.5), clock 3 -1211.4 (SE 0.8), log Bayes factor 12.6 for the independent-rates clock, so clock 2 stays the main model. The SE leaves out the quadrature error.
- `summarize_dating.R`: on the Mac, from `results/<topology>/<run>/` (copied from kremer): convergence of the two posterior chains (`convergence.tsv`, `convergence.<topology>.png`), prior and posterior ages in Ma for all nodes (`node_ages.tsv`) and clades shared by both topologies (`topology_comparison.tsv`).

## Run

```bash
Rscript check_calibrations.R ../results/species_tree/species_tree.nwk calibrations.tsv calibration_check.tsv
Rscript root_test.R ../results/species_tree/gene_trees.nwk
Rscript prune_tree.R ../results/species_tree/species_tree.nwk species_tree.chalcid_focus.nwk
Rscript check_calibrations.R species_tree.chalcid_focus.nwk calibrations.chalcid_focus.tsv calibration_check.chalcid_focus.tsv "^(Gasteruption|Chrysis|Tiphia|Vespula|Ooceraea|Myrmica|Linepithema|Ampulex|Megachile|Apis|Bombus)_"
```
