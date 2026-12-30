# Appendix B. Calibration, verification and design of the simulation

<!-- Reorganized 2026-12-30 into four thematic sections with tables, after the appendices of Spotless (Sang-aram et al. 2024). Every item moved out of Methods on 29–30/12 is kept here verbatim or as a table row. All placeholders filled on 2026-12-30 (dispersion check, brain checks, pilot list as Table B.6, deviations in B.5). -->

This appendix reports the checks and the values obtained from our data that support the choices described in the Methods, as recommended for simulation studies (*Morris et al. 2019*). Section B.1 concerns the calibration of the generator, Section B.2 the verification of the simulated data, Section B.3 the setup of the deconvolution methods and Section B.4 the pilot study that fixed the design values. Section B.5 lists the deviations from the approved protocol, which is reported in Appendix A.

## B.1 Calibration of the generator

The brain training split (897,347 nuclei) does not fit in memory, so marker detection and the dispersion fit used samples of training cells in every tissue. The size of each sample was set by a check specified in advance in a tissue that fits in memory. Table B.1 summarizes these checks together with the other checks behind the calibration of arm P and of the parameters shared by all arms.

**Table B.1.** Checks of the calibration of the generator.

| Item | Check | Outcome |
|---|---|---|
| Marker criterion of arm P | Number of colon types without markers when up-regulation is required against every other type | Seven of the 18 colon types had no markers, four of them present in the pilot pseudo-spots, and these types would have had identical profiles in P. Up-regulation was therefore required against at least half of the other types. |
| Cell cap for marker detection | Jaccard index between the marker sets obtained with and without the cap in the lymph node, which has four types above 10,000 cells and fits in memory, required in advance to be at least 0.9 for every type | With 10,000 cells, the default number of cells per type retained in the reference of RCTD (Cable et al. 2022), the check failed in six of 30 types, with 0.60 for central memory CD4 T cells, which had four markers in both runs, and 0.75 to 0.86 in five other types, while the number of markers per type changed by at most eight. As specified in advance, the cap was doubled to 20,000 in every tissue. At 20,000 the index was at least 0.9 in 28 of 30 types, 0.75 for central memory CD4 T cells (three markers with the cap, four without) and 0.86 for MAIT cells. |
| Baseline estimation of arm P | Comparison with the Splatter functions `splatEstMean` and `splatEstOutlier` (splatter 1.36.0) on the same input | Same parameters |
| Markers at a stricter false discovery rate | Markers retained at a Benjamini–Hochberg FDR below 0.01 | 95.0 to 98.9% retained, no type without markers (Table B.2) |
| Cell sample for the dispersion fit | A sample of 20,000 cells compared with all training cells in the colon, where all cells can be fitted, required in advance to give a Pearson correlation of log φ_g across genes of at least 0.99 and a median ratio of the two estimates between 0.95 and 1.05, failing which the sample was to be raised to 50,000 cells in every tissue | The median ratio was 1.025, so the sample was unbiased, but the correlation was 0.88, because the dispersions of single genes were imprecise, and 1,060 of 16,602 genes differed by more than a factor of two. As specified in advance, 50,000 cells were used in every tissue. Fitting the genes in parallel blocks gave the same estimates as a single fit. |
| Concentration c | Median over regions of the Visium HD neighborhoods | Robust to a single brain region with c = 110 at 10 nuclei. The values of c are in Table 4.1. |
| Depth per cell | Mean UMI count per 8 µm bin under tissue, averaged over samples and divided by two cells | Colon 207.4 (`Visium_HD_Human_Colon_Cancer_P1`) and 488.4 (`Visium_HD_Human_Colon_Cancer`), giving 174. Lymph node 74.5 (`Visium_HD_Human_Lymph_Node_FFPE`) and 175.2 (`Visium_HD_3prime_Human_Lymph_Node`), giving 62. Brain 241.9 (`Visium_HD_6p5mm_Human_Brain_Cancer`), giving 121. |

At the cap of 20,000 cells, MAIT cells were below the cap and entered whole, so the remaining differences arise from the cells of the other types against which each type is tested.

The markers retained at a false discovery rate below 0.01 are a subset of those used by the generator, since only the cutoff changes. The largest relative losses occurred in types with few markers, such as granulocytes in the colon (from 16 to 11) and progenitors in the lymph node (from 3 to 1). The calibration of arm P therefore depends little on the choice of threshold.

**Table B.2.** Markers of arm P per cell type at two false discovery rates (FDR). Markers are counted per type, so a gene that marks two types is counted twice.

| Tissue | Types | Markers, FDR < 0.05 | Markers, FDR < 0.01 | Retained | Range per type at 0.01 | Types without markers at 0.01 |
|---|---|---|---|---|---|---|
| Colon | 18 | 1,095 | 1,053 | 96.2% | 11–142 | 0 |
| Lymph node | 30 | 720 | 684 | 95.0% | 1–68 | 0 |
| Brain | 27 | 7,569 | 7,488 | 98.9% | 127–418 | 0 |

<!-- Source: n_markers in <tissue>_p_calibration.rds written by scripts/04p_calibrate_p.R (main run, at most 20,000 cells per type), read on the server on 2026-12-29. -->

## B.2 Verification of the simulated data

Before the main run, four checks specified in advance were applied to the first two replicates of each tissue, and further checks covered the depth of the spots, the anchor and the random number generator (Table B.3). The held-out donor contained 2,433 cells in the lymph node (583B) and 2,886 in the colon (C104). The colon donor contributed two aliquots of one tumor specimen, one unsorted (2,241 cells) and one labeled 'Live' in the metadata (645 cells), which were treated as a single sample, so that anchor spots combined cells from both.

**Table B.3.** Checks of the simulated data.

| Check | Criterion | Outcome |
|---|---|---|
| Reproducibility | The first replicate generated twice is identical | Passed in all three tissues |
| Independence between arms | The datasets of the anchor and of arms E, C− and O are unchanged when arms P and E′ are omitted | Passed in all three tissues |
| Regeneration of the reference of arm P | The reference regenerated twice from the saved information is identical, contains the same cells, types and donors as the real reference, and has a mean ratio of total counts to assigned library size within 1% of one | Passed in all three tissues |
| Variation between replicates | The first two replicates differ in μ^P, in the counts of arm C− and in the compositions | Passed in all three tissues |
| Depth of the pseudo-spots | Every spot reaches its target depth | Every spot reached its target |
| Reuse of held-out cells in the anchor | Mean number of uses of a held-out cell in a dataset of 500 spots, at two and ten cells per spot | Colon 0.69 and 3.39, lymph node 0.53 and 2.64, brain 0.14 and 0.70. The most reused cell type reached 7.8 uses per cell (colon, ten cells). |
| Random number generator | State of the generator compared after the runs of each method in the pilots of the three tissues | No method reset it |

As a positive and negative control, the mean correlation between corresponding spots of each arm and the anchor was computed on log-normalized counts in the first replicate at 10 cells per spot (Table B.4). The expected order was O above E above C−, and O above E′ above C−. Arm P was excluded because its genes have no real counterpart.

**Table B.4.** Mean correlation between the spots of each arm and those of the anchor, first replicate, ten cells per spot.

| Tissue | O | E | E′ | C− | Expected order |
|---|---|---|---|---|---|
| Colon | 0.478 | 0.475 | 0.478 | 0.000 | No, O did not exceed E′ |
| Lymph node | 0.375 | 0.367 | 0.339 | 0.004 | Yes |
| Brain | 0.247 | 0.245 | 0.235 | 0.003 | Yes |

In 20 further colon replicates, run after this result, O and E′ were indistinguishable at the target depth (mean difference 0.00002, Monte Carlo standard error 0.00014), whereas without thinning O exceeded E and E′ in every replicate (means 0.877, 0.865 and 0.864). At this depth the correlation between two anchors built with different cells was 0.481. The difference between O and E′ increased with sequencing depth (0.0003 at the target depth, 0.0053 at 5,000 UMI per spot and 0.0131 without thinning, 20 further replicates), indicating that the control has little power to separate profiles of real donors at the depth of the study. These 20 replicates were an exploratory analysis added after the result of the check, and they used dispersions estimated on 20,000 cells, before the final estimate on 50,000.

## B.3 Deconvolution setup

Table B.5 reports the checks of the reference supplied to the methods and of our implementation choices.

**Table B.5.** Checks of the deconvolution setup.

| Item | Check | Outcome |
|---|---|---|
| Cap of the method reference | Pearson correlation between the profile of each type capped at 1,000 cells and the profile of all its training cells, with the cap to be raised to 10,000 if any type fell below 0.99 | Lowest coefficient 0.998 in the colon pilot, 0.9989 in the lymph node and 0.9990 in the brain, so the cap of 1,000 was kept |
| RNA content of the cell types | Median library size in the colon training cells of the pilot | 12,453 UMI in tumor epithelial cells and 2,146–2,298 UMI in CD8 and CD4 T cells, so that shares of UMI and shares of cells differ for these types |
| Precomputed MuSiC basis | Proportions compared with those of `music_prop()` on the 24 datasets of one colon pilot replicate, arm P included | Identical proportions, in 60% of the time |
| Selection of highly variable genes | Reimplemented variance-stabilizing selection compared with Seurat 6.0.0 on the colon training cells | Same 2,000 genes, with standardized variances differing by less than 10⁻¹² |

The tolerance for numerical residues was first set at 10⁻⁵, above the residues observed in the colon pilot, where RCTD returned two negative values out of about 1.08 million, none below −7 × 10⁻⁷, and above the rounding error expected from single-precision arithmetic, used by cell2location, over 30 cell types (about 3.6 × 10⁻⁶). The residues were then measured in the lymph node and brain pilots, as pre-registered. In the lymph node, RCTD returned four negative values under the negative control arm, the smallest −1.37 × 10⁻⁵, so the tolerance was raised, before any result, to the smallest power of ten above the largest residue observed in all pilots, 10⁻⁴.

## B.4 Pilot study and design values

The pilot study was run in four successive steps, before the protocol was approved, and each step changed some settings of the study (Table B.6). The design values were taken from the last pilot in each tissue, run at its Visium HD depth with dispersions estimated on 50,000 cells (Table B.7).

**Table B.6.** Successive pilots and the settings they changed.

| Pilot | Tissues | Settings changed |
|---|---|---|
| 1. Compositions with concentration c equal to the number of cell types | Colon | Exact thinning of the spots to their depth target. A method that failed on every spot of a replicate was left out of the common set of spots. `n_cell` of SpatialDWLS set to the true number of cells, failed spots filled with the null baseline and no exclusion threshold. The share of cells as the truth for every method. Smallest relevant difference δ = 0.02 |
| 2. Concentration c from real Visium HD neighbourhoods, at 175 and 4,900 UMI per cell | Colon, lymph node, brain | Number of replicates and computing cost at two depth levels, which led to a single Visium HD depth per tissue. Types of failure of each method. Check of the seeds. Tolerance for numerical residues raised from 10⁻⁵ to 10⁻⁴ after the lymph node pilot |
| 3. Dispersions estimated on 50,000 cells, at 175 UMI per cell | Colon | Number of replicates at the Visium HD depth |
| 4. Visium HD depth of each tissue, 62 and 121 UMI per cell | Lymph node, brain | RCTD `UMI_min_sigma` set to 100, after which the pilots were repeated. Number of replicates recomputed |

**Table B.7.** Design values obtained from the pilot study.

| Design value | Rule (Methods) | Colon | Lymph node | Brain |
|---|---|---|---|---|
| SD_upper(D) and replicates | n = (4 SD_upper(D)/δ)², δ = 0.02 (Section 3.8.3) | 0.054 (SpatialDWLS − NNLS, arm C−, ten cells), 118 replicates | 0.040, 65 replicates | 0.043, 73 replicates |
| Pairs of methods differing by at least δ | Arm E and anchor, 24 pairs per tissue | 71% | 67% | 79% |
| CPU-hours per pilot replicate | Four methods that run on a CPU | 1.2 | 2.5 | 11.0 |
| CPU-hours per replicate at the Visium HD depth | Four methods that run on a CPU | 0.7 | 1.0 | 5.2 |
| GPU-hours per complete replicate of cell2location | First replicate, budget of 240 hours, at least 20 replicates (Section 3.8.3) | 4.51 | 4.47 | 4.92 |
| Repetitions of arm C− in Aim 1 | ⌈(SD_upper/0.005)²⌉, minimum of ten (Section 3.8.3) | 913 | 697 | 360 |
| Repetitions of arm P in Aim 1 | ⌈(SD_upper/0.005)²⌉, minimum of ten (Section 3.8.3) | 1,600 | 404 | 1,773 |
| Splits B for the noise ceiling | ⌈(SD_upper/0.005)²⌉, minimum of ten (Section 3.7.1) | 10 | 10 | 10 |
| Expected RMSE of the null baseline, two and ten cells | Expression of Section 3.8.5 | 0.182 and 0.149 | 0.137 and 0.105 | 0.134 and 0.066 |

The largest number of replicates was applied to every tissue, so n_sim = 118, above the minimum of 72 replicates. MuSiC accounted for 68% of the CPU time, and memory limited the brain to five parallel processes, so that the 118 replicates of the brain were estimated to take 5.1 days. The number of replicates of cell2location was the GPU budget divided by the time of one complete replicate, which comprises all datasets of the replicate and the training of the reference of arm P in each tissue, with at most n_sim and at least 20 replicates. One complete replicate of cell2location took 13.90 GPU-hours in all, so the budget allowed 17 replicates, below the minimum of 20. The expected error of the null baseline agreed with its observed error in every arm and condition.

## B.5 Deviations from the protocol

The approved protocol is reported in Appendix A. After approval, the protocol changed only in wording, and the single deviation of the analysis from it is listed in Table B.8.

**Table B.8.** Deviations from the pre-specified protocol.

| Item | Protocol | Study |
|---|---|---|
| Ratio to the null baseline | Ratio of the two mean values over replicates | Mean of the ratios per replicate, which differs from the ratio of means by at most 0.001 |
