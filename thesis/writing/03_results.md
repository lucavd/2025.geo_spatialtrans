# 3. Results

<!--
Draft v0.1 (2026-12-14). Section 3.1 (Aim 1): gene-by-gene fidelity and top-100 marker overlap written from the Fig 1 tables (plots/source_data/fig1_points.csv, fig1_ceiling.csv; scripts/10_figures.R from derived/aim1/<tissue>_main_aim1_{summary,ceiling}.csv, scripts/07_aim1.R). Values = mean over the held-out donors in which a type has ≥ 50 cells (E′ = mean over donor pairs), then median and range over types. 2026-12-14 later: Spearman, Jaccard curve over k, silhouette, arm P (Table 3.1), MCSE of C− and the H1/§9.2 counts written from `scripts/11_results_numbers.R` and the Aim 1 logs (server output pasted in chat). Between-type correlation of E and C− profiles (§3.1.3) from `11_results_numbers.R` (commit ce715af, all types with ≥ 50 training cells: colon 18, lymph node 30, brain 27). Figures 2 and 3 still to draw (10_figures.R) and their legends to write. Section 3.2 (Aim 2) after cell2location.
Style: paper Results, past tense, numbers with their figure; interpretation kept for the Discussion.
-->

## 3.1 Fidelity of the expression sources to held-out donors

Fidelity was evaluated for every cell type with at least 50 cells in at least one of the four held-out donors, that is 20 types in the brain, 15 in the colon and 16 in the lymph node. For each type, the values reported below are the mean over the held-out donors in which the type was evaluated, and for arm E′ the mean over the pairs of donors in which both had at least 50 cells of the type (17, 9 and 12 types). Medians and ranges are taken over cell types.

### 3.1.1 Gene-by-gene agreement with the held-out profiles

The empirical profiles agreed closely with the profiles of the held-out donors in all three tissues (Figure 1a). The Pearson correlation of the log-profiles of arm E had a median of 0.989 in the brain (range 0.972–0.992), 0.978 in the colon (0.955–0.985) and 0.965 in the lymph node (0.947–0.977). The lowest values were observed for microglia (0.972) and astrocytes (0.977) in the brain, γδ T cells (0.955) and fibroblasts (0.960) in the colon, and plasmablasts (0.947), CD56dim NK cells (0.949) and germinal-centre B cells (0.950) in the lymph node.

The noise ceiling, the highest correlation attainable given the number of held-out cells of each type, had a median of 0.998 in the brain (0.996–1.000), 0.995 in the colon (0.981–1.000) and 0.994 in the lymph node (0.981–0.999). Arm E remained below the ceiling in every type, by a median of 0.009 in the brain, 0.018 in the colon and 0.027 in the lymph node, and no correlation of E or E′ exceeded the ceiling by more than twice its Monte Carlo standard error, in any held-out donor and type of the three tissues.

The profiles of a single independent donor agreed less well with the held-out donors than the profiles of the training donors. The correlation of arm E′ had a median of 0.980 in the brain (0.948–0.986), 0.960 in the colon (0.933–0.976) and 0.946 in the lymph node (0.920–0.961). In every type evaluated for both arms, E′ was below E, by a median of 0.009 in the brain, 0.017 in the colon and 0.021 in the lymph node, which is about the distance of E from the noise ceiling.

The Spearman correlation, used as a sensitivity analysis, was lower than the Pearson correlation but gave the same order of the arms. Its median was 0.951 for E and 0.935 for E′ in the brain, 0.931 and 0.895 in the colon, and 0.947 and 0.941 in the lymph node. The lowest value was again in the colon, 0.829 for arm E and 0.813 for arm E′.

The negative control behaved as expected. With the gene labels permuted, the correlation of arm C− with the held-out profiles was between −0.001 and 0.001 in every type of the three tissues, with a Monte Carlo standard error of at most 0.0003, and its Spearman correlation was also zero to the third decimal place. C− had the lowest fidelity of all arms with real genes in every combination of held-out donor and cell type, 35 of 35 in the colon, 45 of 45 in the lymph node and 61 of 61 in the brain, as stated by the first part of H1. Arm P is not shown in Figure 1, because its genes have no real counterpart and its gene-by-gene correlation is close to zero by construction (Section 2.7.1).

### 3.1.2 Overlap of marker genes

The overlap of the 100 top markers of each type between the source and the held-out donor followed the same order as the correlation (Figure 1b). The Jaccard index of arm E had a median of 0.73 in the brain (0.61–0.79), 0.58 in the colon (0.42–0.71) and 0.50 in the lymph node (0.34–0.62), and that of arm E′ a median of 0.65 (0.49–0.73), 0.45 (0.34–0.65) and 0.39 (0.19–0.55). In the brain, microglia again had the lowest overlap (0.61 for E and 0.49 for E′). The Jaccard index of arm C− was between 0.001 and 0.003 in every type. Because the two sets have the same size, these medians correspond to about 85, 73 and 66 markers shared out of 100 for arm E, and 79, 62 and 57 for arm E′. The marker overlap therefore separated the sources more than the correlations, which were all above 0.92 for the real arms.

The ordering of the arms did not depend on the number of markers compared (Figure 2). For every k between 10 and 200, the median Jaccard index of arm E was above that of arm E′ in all three tissues, and that of arm C− stayed at or below 0.006. In the brain, the overlap of E rose with the number of markers, from 0.62 at k = 10 to 0.73 at k = 200, and that of E′ from 0.56 to 0.68. In the colon the overlap of E was nearly constant, between 0.58 and 0.63, whereas that of E′ decreased from 0.54 to 0.45. In the lymph node, E varied between 0.43 and 0.51 without a monotonic trend, and E′ rose from 0.34 at k = 10 to 0.41 at k = 200, after a minimum of 0.31 at k = 20.

### 3.1.3 Separability of cell types and distributional properties of arm P

The separability of the cell types was measured on cells generated from each source with the common noise model and compared with the real cells of the held-out donor (Figure 3a). The real cells were well separated in the brain, with a median silhouette width of 0.43 (range 0.23–0.63), less in the colon, 0.21 (0.03–0.47), and hardly at all in the lymph node, 0.06 (−0.09–0.34). Cells simulated from the real arms reproduced this pattern. The median silhouette width of arm E was 0.42 in the brain, 0.26 in the colon and 0.03 in the lymph node, and that of arm E′ 0.40, 0.24 and 0.03. Cells simulated from arm C− were far more separated than real cells, with medians of 0.74, 0.65 and 0.71. The profiles from which they were drawn show why. In arm E, the log-profiles of two different types had a median Pearson correlation of 0.80 in the colon, 0.86 in the lymph node and 0.72 in the brain. Every type also had a close neighbour, whose profile reached a typical correlation of 0.93, 0.98 and 0.95 with it. After the permutation of arm C−, all these values lay between −0.03 and 0.03, so the structure shared between types was lost. Arm P gave less separated types than the real cells in every tissue, with medians of 0.10 in the brain (0.01–0.33), 0.09 in the colon (−0.02–0.47) and −0.01 in the lymph node (−0.02–0.11).

The distribution of the gene means of arm P was close to that of the real profiles in its upper part but not at low expression (Figure 3b). On the scale log(1 + 10⁴ μ), averaged over cell types and repetitions, the median gene of arm P had a value of 0.11 in the colon, 0.12 in the lymph node and 0.08 in the brain, against 0.05, 0.11 and 0.02 in the held-out donor. The 90th percentiles were similar in all tissues (0.49, 0.55 and 0.52 for P against 0.46, 0.60 and 0.47). The 99th percentile was similar in the colon and the lymph node (2.33 and 2.29 against 2.11 and 2.19), but lower in the brain (1.10 against 1.64). The mean Kolmogorov–Smirnov distance between the gene means of P and those of the held-out donor was 0.32 in the colon, 0.16 in the lymph node and 0.23 in the brain, and that between P and arm E was 0.18, 0.09 and 0.18.

The fold-changes of the top 100 markers of each type differed much more (Figure 3c). Expressed as log2 fold-changes against the mean of the other types, on the same scale, the median top-100 marker of arm P had a fold-change of 0.28 in the colon, 0.01 in the lymph node and 0.83 in the brain, against 1.66, 1.11 and 1.76 in the held-out donor and 1.57, 1.07 and 1.77 in arm E. The mean Kolmogorov–Smirnov distance from the held-out donor was 0.87 in the colon, 0.97 in the lymph node and 0.81 in the brain, and nearly the same from arm E. In the lymph node, where every type had fewer than 100 calibrated markers (3 to 74, Table 2.5), at least 26 of the top 100 genes of each type in P were not markers of that type.

The percentiles of the gene means and of the fold-changes of the real profiles, held-out donor and arm E, are given for each tissue in Table 3.1.

**Table 3.1.** Percentiles of the gene means, log(1 + 10⁴ μ), and of the log2 fold-changes of the top 100 markers per type, averaged over cell types, held-out donors and, for arm P, repetitions.

| Tissue | Quantity | Source | 10th | 50th | 90th | 99th | 99.9th |
|---|---|---|---|---|---|---|---|
| Colon | Gene mean | P | 0.01 | 0.11 | 0.49 | 2.33 | 4.15 |
| | | Held-out | 0.00 | 0.05 | 0.46 | 2.11 | 4.11 |
| | | E | 0.00 | 0.06 | 0.47 | 2.13 | 4.13 |
| | Marker fold-change | P | 0.10 | 0.28 | 1.51 | 3.43 | 4.01 |
| | | Held-out | 1.26 | 1.66 | 3.19 | 4.82 | 5.22 |
| | | E | 1.20 | 1.57 | 3.06 | 4.51 | 4.79 |
| Lymph node | Gene mean | P | 0.01 | 0.12 | 0.55 | 2.29 | 4.25 |
| | | Held-out | 0.00 | 0.11 | 0.60 | 2.19 | 4.09 |
| | | E | 0.00 | 0.10 | 0.57 | 2.25 | 4.14 |
| | Marker fold-change | P | 0.00 | 0.01 | 0.24 | 1.22 | 1.77 |
| | | Held-out | 0.87 | 1.11 | 1.93 | 2.95 | 3.22 |
| | | E | 0.82 | 1.07 | 1.84 | 2.83 | 3.04 |
| Brain | Gene mean | P | 0.00 | 0.08 | 0.52 | 1.10 | 3.30 |
| | | Held-out | 0.00 | 0.02 | 0.47 | 1.64 | 3.04 |
| | | E | 0.00 | 0.02 | 0.46 | 1.64 | 3.07 |
| | Marker fold-change | P | 0.47 | 0.83 | 1.83 | 3.09 | 3.61 |
| | | Held-out | 1.45 | 1.76 | 2.55 | 3.48 | 3.82 |
| | | E | 1.46 | 1.77 | 2.55 | 3.53 | 3.92 |

Source: `scripts/11_results_numbers.R`, from the outputs of `scripts/07_aim1.R`.

**Figure 1. Fidelity of the expression sources to the held-out donors.** (a) Pearson correlation of the log-profiles, log(1 + 10⁴ μ), of each cell type with the profile of the same type in the held-out donors, for the empirical arm (E), the independent donor (E′) and the negative control (C−), against the noise ceiling of the held-out profile. (b) Jaccard index of the top 100 marker genes of each type. Points show the mean over the held-out donors in which the type had at least 50 cells (E′, over the donor pairs), and lines the range. Arm P is not shown, because its genes have no real counterpart.
