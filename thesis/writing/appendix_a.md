# Appendix A. Pre-registered protocol

<!-- Written 2026-12-30 from protocol/ADEMP.md v1.5, approved by Luca on 2026-11-18. Rules and design values unchanged. Removed: arm G (her decision 2026-12-30, G left out of the whole thesis), arm M (removed before approval), internal pointers to DECISIONS/PROTOCOLLO, file paths, version history, outcomes of checks and pilots (reported in Appendix B). The original stays in protocol/ADEMP.md. -->

This appendix reports the protocol of the simulation study, structured according to the ADEMP framework (*Morris et al. 2019*). The protocol was approved on 18 November 2026, before the main simulation was run, and every later change was to be recorded as a dated amendment written before the results it could affect. Changes made before approval arose from the pilot study and from checks specified in advance, and are part of the text below. The outcomes of these checks and the values measured in the pilots are reported in Appendix B, and the deviations of the analysis from this protocol are listed in Appendix B.5.

The protocol also planned a sixth arm, with profiles from the generative model GEM-1 (*Koytiger et al. 2025*), on condition that its provider gave written permission to publish the results. This permission was requested on 15 October 2026 and solicited on 27 October 2026, but no response was received. The arm was therefore excluded before any of its results were examined, and it is omitted from the text below.

## A.1 Aims and hypotheses

**Aim 1, fidelity.** How close are the mean profiles μ of the cell types (genes × cell types) of each expression source to real held-out profiles of the same tissue and cell type?

**Aim 2, sensitivity of the benchmark.** Do the error and the ranking of deconvolution methods change with the expression source? Which source gives the ranking closest to that obtained on pseudo-spots built from real held-out cells, the real anchor?

**H1, negative control.** Among the arms whose genes are real genes (E, E′ and C−), C− has the lowest fidelity in every tissue, and its ranking of methods differs from that of the anchor. Arm P is left out of the gene-by-gene comparison, because its genes do not correspond to real genes and its correlation with the held-out profiles is about zero by construction. In Aim 1, P is evaluated only on distributional properties (Section A.5.1).

**H2, variability between donors.** Arm E′ shows how close a second real donor gets to the held-out donor, in fidelity and in agreement with the anchor ranking. It gives the scale on which the other arms are read, so that a source close to E′ is as good as another real donor. It is not a ceiling, and a synthetic arm that reaches or exceeds E′ is not evidence of leakage. The ceiling of Aim 1 is the split-half noise ceiling of the held-out donor (Section A.5.1), and leakage is checked on the provenance of the data (Section A.9).

**H3, main question.** The ranking of methods obtained with arm P differs from the anchor ranking more than the rankings of the reference arms O and E′ do. Arm O separates the two causes of a difference from the anchor. The difference between the anchor and O is the effect of the noise model, and the difference between O and the other arms is the effect of the source of μ. "Differs" and "closest" are turned into decisions in Section A.5.4.

## A.2 Data-generating mechanisms

### A.2.1 Main factor, the source of μ

| Arm | Source of μ | Role |
|---|---|---|
| E | Empirical means from the training split of real scRNA-seq data | Empirical source |
| P | De novo parametric profiles, with gene means from a gamma distribution and markers with controlled fold-changes | Parametric source, a coherent de novo world in which the method reference is also simulated from μ^P. Maximum control, minimum realism |
| C− | Profiles of E with gene labels permuted within each cell type, with a new permutation in each replicate | Negative control, expected to fail |
| E′ | Means from a second, independent real donor, on which nothing is tuned | Reference for the variability between donors, not a ceiling. In Aim 2 its means generate the spots like every arm, and the method reference is always the training split |
| O | Oracle, the pooled means of the held-out donor itself, restricted to the spot types, with the common noise model and the training reference | Reference arm in Aim 2 only. The difference between the anchor and O is the effect of the noise model. Its cells and library sizes are those of every arm, sampled from training cells, so this difference also includes that between the library sizes of the held-out donor and those of the training cells |

**Markers of arm P.** The markers of each type are identified on the training cells with `scran::findMarkers` (Welch t-test, `direction = "up"`, `lfc = 1`, `pval.type = "some"`, `block = donor`, FDR < 0.05). At most 20,000 cells per type are used for marker detection, sampled at random within the type with seed 42, and smaller types are used whole. The gene filter, the baseline profile and the fold-changes use all training cells. The number of markers per type at FDR 0.01 and at FDR 0.05 is reported with the calibration.

**Baseline gene means of arm P.** On the pooled training profile of the genes that are markers of no type, the means are estimated as in Splatter (*Zappia et al. 2017*). A gamma distribution is fitted by the Cramér–von Mises distance to the means winsorized at 10%, and expression outliers (log mean above the median plus two median absolute deviations) receive log-normal factors.

**Profiles of arm P in each replicate.** A new μ^P is generated in each replicate. Base means are sampled from the gamma distribution with outliers, as in Splatter. Each type receives as many markers as were found for it in training, sampled at random among the genes. Each marker is multiplied by a fold-change sampled with replacement from the empirical fold-changes of the training markers of the same type, where the fold-change of a marker is μ_E of its type divided by the mean μ_E of the other types. A gene sampled for two types receives both fold-changes. Columns are normalized to one.

**Reference of arm P.** The method reference of P is simulated from μ^P in each replicate. Each cell of the real reference of Section A.4 has a simulated counterpart with its cell type, its donor label and its library size, with counts from the common noise model with mean μ^P_gk × L. The library size of a simulated reference cell is the total count of its real counterpart over the filtered genes. The NNLS profiles of P are the mean counts per simulated reference cell of each type.

**Dispersion of the genes of arm P.** Each gene of P takes the dispersion φ of the real gene with the same rank of mean expression. Genes of P are ranked by their mean over the types of μ^P before the markers are added, real genes by their pooled training mean, and ties are broken at random. Matching by rank keeps both the relation between mean and dispersion and the real scatter of φ between genes of similar mean.

### A.2.2 Secondary factors

The secondary factors are fully crossed in a fixed grid.

| Factor | Levels |
|---|---|
| Tissue | Colorectal cancer (colon), lymph node, brain |
| Cells per spot | 2 and 10, the bounds of the synthspot simulator used by Spotless (*Sang-aram et al. 2024*). Two cells represent a Visium HD bin of 8 µm, where bins mix two cell types (*Oliveira et al. 2025*), and ten cells represent a Visium HD bin aggregated at a larger scale, with the UMI density per cell of Visium HD. The number of cells is fixed within each level, so the methods that accept it receive the true value |
| Sequencing depth | One Visium HD level per tissue, 174 UMI per cell in the colon, 62 in the lymph node and 121 in the brain. Each value is the mean UMI per 8 µm bin under tissue in public 10x Genomics Visium HD datasets, divided by two cells. Spot targets are 348 and 1,740 UMI in the colon, 124 and 620 in the lymph node, and 242 and 1,210 in the brain, at two and ten cells |

The full design comprises five arms (E, P, C−, E′, O), three tissues and two levels of cells per spot, that is 30 data-generating mechanisms. The real anchor is added for each tissue and level, so each replicate contains 36 pseudo-datasets. Each pseudo-dataset contains 500 spots. A spot above its target depth is thinned at random to exactly the target, with UMIs sampled without replacement, in every arm and in the anchor alike. A spot below its target is kept as it is. The number of spots that reach the target and that stay below it is reported for each arm and for the anchor.

**Composition.** The composition of each spot is sampled from a Dirichlet distribution over the K spot types with α_k = c p_k, where p_k is the share of type k among the training cells of the spot types and c is the concentration. The cells of the spot are then sampled multinomially, and the truth is the share of cells of each type. Shares are taken from the training split and not from the held-out donor, which must not shape its own test.

**Concentration.** The concentration c is set for each tissue and level of cells per spot with one rule, as the median over regions of interest of c estimated from groups of 2 or 10 neighboring real Visium HD nuclei. In each region, c is the value at which the Dirichlet-multinomial variance of the compositions of neighborhoods equals their observed variance. Nuclei without a type are excluded. The median is used instead of the mean because single regions can have very large values. The values are 0.68 and 1.05 in the colon, 1.79 and 2.05 in the lymph node, and 3.37 and 21.8 in the brain, at two and ten cells. The pilot checks the consequences of c but is not used to choose it.

### A.2.3 Generation of a replicate

For each spot, a composition is sampled from the Dirichlet distribution and the cells are sampled. For each cell of type k, the count of gene g follows a negative binomial distribution with mean μ_gk × L and dispersion φ_g, and the counts of the cells are summed. The noise model is the same for all arms, and only μ changes, together with the method reference in arm P.

**Mean profile.** μ_gk is the pooled relative mean profile of type k on the training split, the sum of the counts of gene g over the cells of type k divided by the sum of all their counts.

**Library size.** The library size L of a simulated cell is sampled at random from the library sizes of training cells of the same type, as in muscat (*Crowell et al. 2020*).

**Dispersion.** One dispersion φ_g per gene is fitted on the training split with glmGamPoi (*Ahlmann-Eltze & Huber 2020*), with design `~ cell_type + donor` and L as offset, so that variability between donors is kept out of φ. The fit uses raw maximum-likelihood estimates per gene (`overdispersion_shrinkage = FALSE`) on a sample of training cells stratified by cell type. The sample comprised 50,000 cells in every tissue, after the check specified in advance on a first sample of 20,000 cells (Appendix B.1).

**Real anchor.** The anchor pseudo-spots are built by summing real cells of the held-out donor with the same Dirichlet compositions, so that the truth is known. Every anchor spot is built within a single sample, because a real spot never mixes cells from two samples. Anchor spots are thinned to the same target depth as the simulated arms.

### A.2.4 Common random numbers

Within each replicate, all arms and the anchor use the same compositions and the same cell types for every spot, and only μ, and therefore the counts, differs. All methods are run on the same datasets. One μ^P, one reference of P and one permutation of C− are generated for each replicate and tissue and are shared by the two levels of cells per spot. Every random step has its own sub-stream of the random number stream of the replicate, and tissues use disjoint streams, so that adding or removing an arm leaves every other dataset unchanged.

### A.2.5 Partition of the data

The data are partitioned by donor, never by cell, and one dataset is used per tissue. The training split provides E, φ_g, the calibration of P and the reference given to every method except in arm P. The held-out donor provides the target of Aim 1, the noise ceiling, the anchor and arm O, and a second independent donor provides E′. In the colon, only tumor samples with proficient mismatch repair are used, and all samples of a donor go to the same split. In the lymph node, only thoracic lymph nodes are used.

| Tissue | Dataset | Chemistry | Training donors | Held-out group |
|---|---|---|---|---|
| Brain | PsychAD, dorsolateral prefrontal cortex of healthy adults (*Fullard et al. 2025*) | 10x 3′ v3, single nucleus | All others after quality control | 4 |
| Colon | Pelka et al. 2021, 3′ v2 subset, tumors with proficient mismatch repair | 10x 3′ v2 | 16 | 4 |
| Lymph node | Wells et al. 2025, thoracic lymph node | 10x 5′ v2 | 17 | 4 |

**Donor quality control.** A donor is excluded from the whole dataset when its number of cells is below the median minus three median absolute deviations on the log scale.

**Selection of the held-out group.** Among the donors left after quality control, four donors are sampled at random with a fixed seed. The first is the held-out donor and the second the independent donor of E′. Aim 1 is computed on each of the four donors, and E′ on all pairs of donors of the group. Aim 2 uses the first donor as held-out donor and the second as E′. All other eligible donors go to training, and no donor is dropped at random.

**Computing fallback.** If a step cannot handle the full training split of the brain, cells, not donors, are subsampled within the training split with a fixed seed, and this is written as a dated amendment before any result.

### A.2.6 Filtering of the real data

The same minimal filter is applied to every real dataset before μ, φ_g, the method reference and the anchor are computed (*Crowell et al. 2023*).

**Cell types.** A cell type is removed from a split (training, held-out donor, independent donor) if it has fewer than 50 cells there. The arms and the method reference use every type with at least 50 training cells. Aim 1 evaluates only the types with at least 50 held-out cells. The pseudo-spots of every arm and of the anchor use the types with at least 50 cells in training, in the held-out donor and in the independent donor, so that every arm has the same compositions. The method reference keeps all training types, and the proportion assigned to reference types absent from the spots counts as error.

**Genes.** Genes with a count greater than one in at least ten cells are kept. The list is decided on the training split only and is used for every split and arm.

**Cells.** Cells with at least 100 detected genes are kept.

## A.3 Estimands

**Aim 2, primary.** The proportion π_sk of each cell type k in each spot s, as a share of cells, the same truth for every method. It is a vector per spot and is scored with the RMSE and the Jensen–Shannon divergence (Section A.5.2).

**Scale of the method outputs.** RCTD and SpatialDWLS estimate the share of UMIs of each type, and MuSiC and NNLS the share of cells. The difference between the two shares depends only on the library sizes of the cells, which are the same in every arm, so it does not bias the comparison between sources of μ.

**Truth on the scale of UMIs.** For the sensitivity analysis, the share of the UMIs of a spot that comes from each type, the sum of the library sizes of its cells divided by the sum over all cells of the spot.

**Ranking.** The ordering of the methods by mean error within each arm and condition, compared with the ordering on the anchor.

**Aim 1.** The profiles μ of the cell types and their markers, compared with the held-out profiles.

## A.4 Methods

| Method | Implementation | Settings |
|---|---|---|
| RCTD | spacexr 2.2.1 | Full mode, because pseudo-spots mix several cell types. `UMI_min_sigma` = 100 instead of 300, because spots with two cells in the lymph node and brain are thinned below 300 UMI and the platform effect could not be estimated. No coordinates (`use_fake_coords = TRUE`) |
| cell2location | 0.1.5, Python, GPU | `N_cells_per_location` = true number of cells per spot. `detection_alpha` = 200, and 20 as sensitivity analysis. In arm P the reference model is retrained in every replicate |
| SpatialDWLS | standalone R package spatialDWLS 0.1.1 | Signature from the training split with the top 100 markers per type by log2 fold-change. One cluster per spot from a shared nearest neighbor graph (k = 4) on the first 10 principal components of the log-normalized spots over the marker genes, Leiden clustering with resolution 0.4 and 1,000 iterations, as in Spotless. `n_cell` = true number of cells per spot |
| MuSiC | 1.0.0 | Donor labels from the training split. Basis computed once per tissue, and in every replicate for arm P, with proportions identical to those of `music_prop()` |
| NNLS | R package nnls 1.6 | Profiles = mean counts per cell of each type |

All five methods are ranked, so that the baselines NNLS and MuSiC show whether the dedicated methods improve on a simple approach. Default parameters are used unless stated in the table, and no parameter is tuned on the simulated data. The built-in filters of each method are kept at their defaults, and spots dropped by them are failures (Section A.7). The true number of cells per spot is given to every method that accepts it, which is oracle information not available in real data. CARD is not included, because it exploits spatial structure that pseudo-spots do not have.

**Method reference.** Every method receives the same reference in every arm except P, the training split capped at 1,000 cells per cell type sampled at random with a fixed seed. Types with fewer cells keep all of them. The cap is checked in each tissue by the Pearson correlation between the log-normalized profile of the capped reference and that of all training cells, and it rises to 10,000 cells in every tissue if any type falls below 0.99.

## A.5 Performance measures

### A.5.1 Aim 1, fidelity

The following measures are computed for each arm, tissue and cell type, on each of the four donors of the held-out group, and for E′ on all pairs of donors of the group.

**Correlation.** Pearson correlation of the log-profiles, log(1 + 10⁴ μ), over the filtered genes, with Spearman correlation as sensitivity analysis.

**Noise ceiling.** For each cell type, the cells of the held-out donor are split at random into two halves of equal size. The correlation r between the two half-profiles is corrected with the Spearman–Brown formula, 2r / (1 + r), and its square root is the highest correlation any source can reach. The ceiling is averaged over B random splits. B is the smallest number for which the Monte Carlo standard error of the averaged ceiling is below 0.005 for every cell type, computed in each tissue from a pilot of ten splits as ⌈(SD_upper / 0.005)²⌉, with at least ten splits.

**Overlap of the markers.** For each type, the k genes with the highest log2 fold-change against the mean of the other types, on the scale of the correlation, are selected in the source and in the held-out profiles, and their overlap is measured by the Jaccard index. The main analysis uses k = 100, and the curve for k = 10, 20, 50, 100 and 200 is a sensitivity analysis.

**Separability of the cell types.** Silhouette width with cell type as label, on Euclidean distances in the space of principal components (*Rousseeuw 1987*; *Crowell et al. 2023*). Cells are generated from each source with the common noise model, as many per type as in the held-out donor, and compared with the real held-out cells. Counts are log-normalized, 2,000 highly variable genes are selected by variance stabilization on the raw training counts, and the first 50 principal components are used.

**Arm P.** Arm P is evaluated only on distributional properties, each against the held-out donor and against E. These are the separability of the cell types, the distribution of the gene means (percentiles 10, 50, 90, 99 and 99.9 of log(1 + 10⁴ μ) and the two-sample Kolmogorov–Smirnov distance), and the distribution of the fold-changes of the top 100 markers per type, with the same percentiles and distance.

**Repetitions.** Monte Carlo standard errors are computed only where μ is random, in arms P and C−. The number of repetitions follows the rule of the noise ceiling, with a pilot of ten repetitions per tissue and the largest value of ⌈(SD_upper / 0.005)²⌉ over types and measures, with at least ten.

### A.5.2 Aim 2, error

Within replicate i, RMSE_i is the square root of the mean of (π̂_sk − π_sk)² over spots and cell types, and JSD_i is the mean over spots of the Jensen–Shannon divergence between π̂_s and π_s. Across replicates, the mean RMSE is reported with its Monte Carlo standard error, SD(RMSE_i) / √n_sim, and likewise for the JSD, for every method, arm and condition and on the anchor.

**Relation to the null baseline.** The mean RMSE of each method is divided by that of the null baseline (Section A.7) in the same arm and condition, so that a ratio below one indicates that the method adds information beyond the expected composition. The paired difference between the two RMSEs within each replicate is reported with its Monte Carlo standard error.

**Failure rate.** The failure rate of each method, arm and condition is a secondary measure, averaged over replicates with its Monte Carlo standard error and compared with that on the anchor.

### A.5.3 Aim 2, rankings

The methods are ranked by mean RMSE, and by mean JSD as a secondary analysis, within each arm and condition. Kendall's τ measures the agreement of each ranking with the anchor ranking, and Kendall's W the agreement among all arms. Their Monte Carlo standard errors are estimated by a bootstrap over replicates with 1,000 resamples and seed 42 (*Efron & Tibshirani 1993*). With five methods τ takes only eleven values, so the paired differences in RMSE between methods are also reported with their Monte Carlo standard errors.

### A.5.4 Decision rules

**Sign change.** A pair of methods changes sign when the difference in RMSE between the two methods has opposite signs in the arm and in the anchor, and both differences exceed twice their Monte Carlo standard error. A ranking differs from the anchor when at least one pair changes sign in that condition.

**H3.** The sign changes against the anchor are counted for each arm over method pairs, conditions and tissues. H3 holds if the count of P exceeds the counts of both O and E′. Some sign changes are expected by chance, and the counts of O and E′ give this background.

**Closest arm.** Between the source arms E and P, the arm closest to the anchor has the highest Kendall's τ with the anchor, and ties are broken by the mean absolute difference in RMSE from the anchor.

## A.6 Number of replicates

The key measure is the paired difference in RMSE between two methods within the same replicate, D_i = RMSE_i(m_1) − RMSE_i(m_2). The number of replicates satisfies 2 × MCSE(D) ≤ δ/2, so that n_sim = (4 × SD_upper / δ)², where SD_upper is the upper 95% confidence limit of SD(D_i) estimated in the pilot and δ = 0.02 is the smallest relevant difference between two methods. The largest SD_upper over the conditions of the design and over the three tissues gives n_sim = 118 in every tissue. The total cost, n_sim × data-generating mechanisms × methods × time per run, is checked with the times measured in the pilots.

**cell2location.** A budget of 240 GPU hours is available. The number of replicates of cell2location is this budget divided by the time of one complete replicate, which comprises all datasets of the replicate and the training of the reference of P in each tissue, with at most n_sim and at least 20 replicates. Below 20, cell2location runs only at ten cells per spot. Paired differences involving cell2location use its first replicates. The time and the number of replicates are written as a dated amendment before the run.

## A.7 Failures

No quality filter is added to the pseudo-spots, and each method applies only its built-in filters.

**Definition.** A failure is a spot that a method discards or cannot process, a run that does not converge, or an estimated composition with missing values, with a proportion below −10⁻⁴ or with proportions whose sum differs from one by more than 10⁻⁴. Values between −10⁻⁴ and zero are numerical zeros, are set to zero, and the proportions are rescaled to one. The tolerance is the smallest power of ten above the largest numerical residue observed in the pilots, and the failure rate with the original tolerance of 10⁻⁵ is reported as a sensitivity analysis. Failures are counted for every method, arm and condition and are never dropped silently.

**No exclusion threshold.** The failure rate depends on the arm, so it is an outcome and not a filter. A threshold would give rankings with different methods in different arms, which τ could not compare, and all five methods always stay in the ranking (*Pawel et al. 2026*).

**Main analysis.** Every failed spot receives the null baseline, the share of each reference cell type among all training cells, so that failures count in the RMSE and spots and methods are the same in every arm. Under the composition model, the expected composition of every spot equals the training shares, and the expected squared error of the null baseline for type k is p_k(1 − p_k)[1/(c + 1) + c/((c + 1) n)] with n cells per spot. The null baseline is therefore always reported, and the failure rate is read next to the RMSE.

**Sensitivity analyses.** In the first, methods are compared on the spots returned by all methods in the replicate, and a method that fails on every spot of a replicate is left out of this set. In the second, SpatialDWLS is run with `n_cell` = 50, the default of Giotto. In the third, each method is scored against the truth its output represents, RCTD and SpatialDWLS against the share of UMIs and the other methods against the share of cells. The RMSE, τ and W are recomputed in each analysis.

## A.8 Reproducibility and seeds

The study seed 42 is used for every step run after the protocol was written, namely the main simulation, the calibration of P, the noise ceiling and the bootstrap. Seeds already used for the partition, the pilot and the sampling of the reference and of the cells for φ remain unchanged. The state of the random number generator is stored at the start of each replicate. The state is compared before and after the runs of each method, to check that no method resets the seed internally. Parallel runs use one stream per process, derived from the study seed, with the number of workers fixed. Simulated datasets, or their seeds and generator states, are saved so that any replicate can be regenerated.

## A.9 Control analyses

**Negative control.** C− must give low fidelity and rankings different from the anchor. If rankings do not change even with profiles without biological content, the benchmark is insensitive to expression, and this is reported as a result.

**Independent donor.** E′ is the reference for the variability between donors, not a ceiling. A synthetic source above E′ is not evidence of leakage, but a result of P above E′ is examined further, because P is built de novo. A source above the noise ceiling beyond Monte Carlo error points to an error or leakage and is investigated before the analysis continues.

**Leakage.** An automatic test checks that no donor appears in two splits.

**Oracle arm.** If the ranking of O already differs from the anchor, part of the difference between the arms and the anchor comes from the noise model and not from the source of μ, and the differences of P are read against those of O and E′.

## A.10 Pilot study

The pilot provides the values that the rules need (the SD for n_sim, the computing time per run, the types of failure, the check of the seeds and the depth of the spots), not results. It is run in the three tissues with arms E and C−, the real anchor, the four methods that run on a CPU and ten replicates for each arm and condition. The pilot never uses the donors of the held-out group. In each tissue, a pilot held-out donor and a pilot independent donor are sampled from the training split with a separate seed, and the pilot references are built from the remaining training donors. Pilot results do not enter the results of the study.

## A.11 Declared limits

**Held-out donors.** Aim 1 uses four held-out donors per tissue, whereas Aim 2 uses one, so its rankings are conditional on that donor. Full internal-external cross-validation, with each donor left out in turn, is not done because of its computing cost.

**Oracle information.** The true number of cells per spot is given to the methods that accept it, and real data do not provide it.

**Differences between tissues.** Training sizes, chemistries and sequencing depths differ between tissues, so patterns compared between tissues confound tissue with training size, technology and depth. Each depth comes from one or two public samples, and conclusions on standard Visium spots are outside the study.

**SpatialDWLS.** The method is run through a standalone reimplementation, not the Giotto version evaluated in earlier benchmarks.

**Geometry.** Pseudo-spots have no spatial structure, which is why CARD is not included.

**Estimands.** RCTD and SpatialDWLS estimate shares of UMIs, while the main truth is the share of cells, so part of their error reflects a difference of definition.

**Concentration.** The concentration c comes from Visium HD neighborhoods typed with three to six coarse cell types per tissue, the brain value comes from mouse cortex, and in the lymph node about half of the nuclei have no type.

**Noise model.** The noise model is the same in every arm, so the study does not test generators with their own noise. Its effect is bounded by arm O.

**Arm P.** Arm P changes the method reference as well as μ, so its ranking answers whether a fully de novo benchmark agrees with the real one, not the effect of μ alone.

**Null baseline.** Under the composition model the null baseline is close to an oracle, so the RMSE is always read next to the RMSE relative to the null baseline.
