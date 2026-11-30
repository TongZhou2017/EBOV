# Input tables

This package ships methods, not result tables. Put your own files under
`data/<figure>/` using the names below. Column names must match. Values are
yours; the scripts do not embed study results.

Override the tree with `--data-dir` or `EBOV_FIG_DATA_DIR`.

icSHAPE `.out` format: one tab-separated line,
`name<TAB>length<TAB>*<TAB>value...` (NULL for missing). `.gTab` files use
`@` header lines, then position in field 3 and N_BD in field 6.

## Figure S1 — `data/FigS1/`

| File | Role |
| --- | --- |
| `huh7_rRNA_invivo_w20_18S.out` | Huh7 18S in-vivo SHAPE |
| `huh7_rRNA_invivo_w20_28S.out` | Huh7 28S in-vivo SHAPE |
| `vero_rRNA_invivo_w20_18S.out` | Vero 18S in-vivo SHAPE |
| `vero_rRNA_invivo_w20_28S.out` | Vero 28S in-vivo SHAPE |
| `human_small.dot` | Human 18S dot-bracket (header, sequence, structure) |
| `human_large.dot` | Human 28S dot-bracket |
| `human_18S_acc.tsv` | columns `position`, `acc` |
| `human_28S_acc.tsv` | columns `position`, `acc` |

## Figure 2 / Figure S2 — `data/Fig2/`

SHAPE profiles under `shape_out/`:

- `huh7_ebola_invivo_plus_w20.out`, `huh7_ebola_invivo_minus_w20.out`
- `huh7_ebola_invitro_plus_w20.out`, `huh7_ebola_invitro_minus_w20.out`
- `vero_ebola_invivo_plus_w20.out`, `vero_ebola_invivo_minus_w20.out`
- `vero_ebola_invitro_plus_w20.out`, `vero_ebola_invitro_minus_w20.out`

| File | Columns |
| --- | --- |
| `tables/deltaSHAPE_abs_long.tsv` | `cell`, `strand`, `abs_delta` |
| `tables/deltaSHAPE_remodeling_summary_top5.tsv` | `strand`, `condition`, `regions`, `covered_nt`, `coverage` |
| `tables/strand_gene_expression_decay_biorep.tsv` | `gene_start`, `gene_end`, `length_bp`, `sum_depth`, `mean_depth`, `RPKM_depth`, `cell_line`, `condition`, `replicate`, `strand`, `gene_label`, `pct_vs_NP`, … |
| `tables/mrna_crna_fraction_by_dataset.tsv` | `dataset`, `strand`, `n_bams`, `n_reads`, `n_single_gene`, `n_cross_gene`, `n_true_gap`, … |
| `tables_rnaforester/vero_vivo_rnaforester_by_scale.tsv` | `plus_start`, `plus_end`, `minus_start`, `minus_end`, `ok`, `score`, `n_pairs_plus`, `n_pairs_minus`, `n_windows`, `id`, `group`, `gene` |
| `tables_rnaforester/vero_vivo_rnaforester_pairwise_wilcox.tsv` | `group1`, `group2`, `n1`, `n2`, `statistic`, `p`, `alternative`, `test`, `p.signif` |
| `tables_rnaforester/vero_tss_tts_shape_vs_noshape.tsv` | window scores, SHAPE-constrained vs sequence-only |
| `tables_rnaforester/vero_tss_tts_shape_vs_noshape_wilcox.tsv` | paired-test summary |

## Figure 3 — `data/Fig3/`

| File | Columns |
| --- | --- |
| `tables/vero_vivo_stem_colinear_scan.tsv` | `pos`, `flank_10` … `flank_150` |
| `tables/vero_vivo_genome_conserved_modules.tsv` | `module`, `left`, `right`, `mid`, `span`, `n_pairs`, `sim`, `dmid`, `gene`, `feat`, `plus_id`, `minus_id`, `n_nested`, `condition` |
| `tables/fig3c_threedice_flank100.tsv` | `module`, `gene`, `win_start`, `win_end`, `dice_ic_mean_exclusive`, `dice_seq_mean_exclusive` |
| `tables/fig3c_threedice_flank100_ttest.tsv` | paired-test summary for the Dice table |
| `tables/selected_windows.tsv` | `region`, `gene`, `start`, `end` |
| `tables/selected_helices.tsv` | `helix_id`, `strand`, `left`, `right`, `n_pairs`, `mid`, `span`, `gene`, `win_start`, `win_end`, `module`, `region`, … |
| `tables/selected_arcs.tsv` | arc coordinates for cartoons |
| `tables/fig_ebov_sx_four_match.tsv` | `cluster`, `condition`, `module`, `left`, `right`, `mid`, `span`, `sim`, `feat`, `n_cond` |
| `tables/venn_callout.tsv` | `condition`, `pct`, `core_pct` |
| `tables/fig_supp_representative_loci_arcs.tsv` | representative-locus arcs |
| `tables/vero_vivo_tss_windows.tsv` | TSS windows |
| `tables/vero_vivo_tss_plus_minus_arcs.tsv` / `…_helices.tsv` | TSS cartoons |
| `tables/vero_vivo_vp35_plus_minus_arcs.tsv` / `…_helices.tsv` | gene-scale cartoons |

Optional VARNA SVG / locus PNG under `figs/selected/` and `figs/locus_zoom/`.
Cartoons are not generated from sequence inside this package.

## Figure S3 — `data/FigS3/`

| File | Columns |
| --- | --- |
| `tables/fig_ebov_sx_four_match.tsv` | same schema as Figure 3 |
| `tables/supp_threedice_flank100.tsv` | `condition`, `module`, `cluster`, `win_start`, `win_end`, `nonoverlap`, `dice_ic_mean_exclusive`, `dice_seq_mean_exclusive` |
| `tables/supp_threedice_flank100_ttest.tsv` | paired-test summary |
| `tables/genome_coverage.tsv` | coverage by condition (used in overlap panels) |

## Figure 4 — `data/Fig4/`

| File | Columns |
| --- | --- |
| `huh7_plus_utr_cds_gene_means.tsv` | `cond`, `gene`, `region`, `n`, `n_shape`, `mean_shape`, `paired_frac`, `decoder` |
| `huh7_plus_utr_cds_region_summary.tsv` | `cond`, `metric`, `region`, `n_genes`, `mean`, `median`, `sd`, `decoder` |
| `huh7_plus_utr_cds_tests.tsv` | `family`, `contrast`, `metric`, `cond`, `stat`, `p`, `p_adj`, `mean_a`, `mean_b`, `note` |
| `huh7_transcript_vivo_vitro_paired.tsv` | per-transcript in-vivo vs in-vitro paired fraction |

Optional per-gene stitch SVG under `stitch/`. Panel a rasters those drawings;
it does not fold transcripts.

## Figure 5 — `data/Fig5/`

| File | Columns |
| --- | --- |
| `boxplot_dS.tsv` | `ssds` (`ss` or `ds`), `dS`, `gene` |
| `boxplot_dN.tsv` | `ssds`, `dN`, `gene` |
| `plus_region_class_long.tsv` | `pos`, `class`, `shape`, `shannon`, `gini` |
| `plus_region_class_summary.tsv` | includes `genome_shape_median`, `genome_gini_median` |
| `matched_random.tsv` | `set`, `n_intervals`, `n_nt`, `obs_median_shape`, `null_median_shape`, `p_shape_emp`, `obs_median_gini`, `null_median_gini`, `p_gini_emp`, … |
| `stems/labels.tsv` | `title`, `subtitle` (optional stem drawings under `stems/`) |

`ss` = unpaired codon; `ds` = paired codon (≥2 of 3 nucleotides paired).

## Figure S4 — `data/FigS4/`

| File | Role |
| --- | --- |
| `FigS4_display.nwk` | display Newick tree |
| `FigS4_display_tips.tsv` | `id`, `kind`, `label`, `n`, `taxon`, `outbreak`, `is_query`, … |

## Figure S5 — `data/FigS5/`

| File | Role |
| --- | --- |
| `FigS5_tree.treefile` | tree for tip order |
| `FigS5_window_identity.tsv` | window identity vs related genomes |
| `FigS5_cluster_lift.tsv` | lifted clusters |
| `FigS5_pair_lift.tsv` | lifted base pairs |
| `FigS5_retention_boxplot.tsv` | pair-retention values by set |
| `FigS5_retention_enrichment_tests.tsv` | tests vs matched-random / low-structure |
| `FigS5_element_identity_retention.tsv` | per-element identity and retention |
| `FigS5_element_aln.tsv` | alignment for the element cartoon |
| `FigS5_element_arcs.tsv` | pair arcs for the element cartoon |

## Figure 6 — `data/Fig6/`

| File | Columns |
| --- | --- |
| `Fig6_aso_mst_gfp_wells.csv` | `panel`, `sample_id`, `replicate`, `gfp_positive_cells`, `x_label`, `class`, `is_ref`, `is_star_ref` |
| `Fig6d_abbrev.tsv` | `sample_id`, `label` |
| `*dose_response.csv` | replicate-level inhibition and viability |
| `ss_fig6b/fig6b_windows.tsv` | windows for structure-cartoon export |
| `ss_fig6b/*.svg` | supplied drawings (exported, not folded here) |

Percent infection is relative to rows with `is_ref`. Stars are one-sided
equal-variance Student *t* versus `is_star_ref`.

## Figure S6 — `data/FigS6/`

| File | Columns |
| --- | --- |
| `mst_data.tsv` | `compound_cas`, `compound_title`, `kd`, `target_conc`, `dose`, `response` |
| `structures.tsv` | `key`, `display_name`, `cas`, `cid`, `smiles`, `svg`, `png`, `px_w`, `px_h`, `mm_per_px` |
| `FigS6_fluorescence_wells.csv` | well fluorescence; first sample in file order is the negative control |
| `struct/**/*.png` | optional 2D drawings referenced by `structures.tsv` |
