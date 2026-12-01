# 2. Methods

<!--
Draft v2.5 (2026-11-30): changes since v2.4 (last versioned commit e255f64, 2026-11-17). R6 datasets named and approval date (2026-11-18); RCTD and MuSiC wording approved by Luca (2026-11-18); Section 2.5 rewritten in the style of Spotless ("we", past tense) on 2026-11-27; Sections 2.1–2.4 rewritten in the same style on 2026-11-30. Marker-cap check moved to Appendix B and CD4 T-cell states of P to the Discussion (end comment). Sections 2.6–2.9 still in v2.4 form.
Draft v2.4 (2026-11-12): aligned with ADEMP v1.5 and DECISIONS of 2026-11-12. One Visium HD depth level per tissue (174, 62 and 121 UMI per cell), 30 data-generating mechanisms, ten cells read as an aggregated HD bin (Sections 2.1, 2.5.3, Tables 2.1, 2.5, 2.6); n_sim = 118 (Section 2.8.3); MuSiC basis computed once (Section 2.6). Sources of the lymph node and brain depths added on 2026-11-13. Still open: run time with 118 replicates.
Draft v2.3 (2026-11-11): aligned with ADEMP v1.4 and DECISIONS of 2026-11-11. Brain pilot values (n_sim 33, final n_sim 169, null-baseline formula, CPU cost per tissue); marker cap of P (10,000 cells per type failed the lymph node check, so 20,000; P values of the three tissues at 20,000 in Table 2.6); streamed VST checked against Seurat, HVGs of P from its simulated reference; rule for the number of repetitions of P and C− and for B per tissue; reference cap checked in lymph node and brain; scripts, functions and tests listed in Section 2.9. Dispersion sample check failed in colon (r = 0.88), so φ on 50,000 cells. Still open: depth design (question to Luca), B and repetitions per tissue, cell2location timing, colon pilot rerun with the new φ and n_sim, source of the null-baseline values, numerical residues and seed check in the lymph node, 10x dataset pages.
Draft v2.2 (2026-11-10): review pass against DECISIONS up to 2026-11-06 and ADEMP v1.3. Brain cell count; cell filters before the partition; "lymph node" throughout; per-type fold-changes of P; Open Problems source; pilot numbers with the c rule (colon, lymph node: depth below target, n_sim, null-baseline formula with c); RMSE relative to the null baseline in Section 2.7.2; noise ceiling cited for the concept only (Nili et al. 2014), Spearman–Brown, Seurat (Stuart et al. 2019), Leiden settings, Benjamini–Hochberg and Pullin references checked; lymph node P calibration in Table 2.6; package versions from renv.lock; colons inside sentences removed. Still open: brain values, final n_sim (169 with the c rule vs 217 with c = 1), rule for the high depth level, 10x dataset pages.
Draft v2.1 (2026-11-03): aligned with DECISIONS of 2026-11-02 and 2026-11-03 (arm M with scDesign3 cells as a secondary analysis, exact thinning, failed spots filled with the null baseline, n_sim on paired differences with δ = 0.02, cell-share estimand with the UMI-share sensitivity) and with Pierangela's rules of 2026-11-03 from the literature and the colon pilot (parameters of P after OSCA, scDesign3 defaults, S = 500, pseudocount, top-100 markers with Jaccard, silhouette width, noise-ceiling B by MCSE, bootstrap B = 1,000, closest-arm rule, tolerance 1e-5 for numerical residues, uv environment, study seed 42); 2026-11-04: source check (P markers, spatialDWLS Leiden clustering, reference cap) and silhouette and Jaccard settings; 2026-11-04 later: aligned with ADEMP v1.1 and PROTOCOLLO 1.4 (P as a de novo world with a simulated reference, oracle arm O, arm M removed, H1 and H3 rewritten, cell2location replicates from a GPU budget, RMSE relative to the null baseline, P markers with `pval.type = "some"`, φ of P genes by rank). Values that depend on the lymphoid and brain pilots stay marked.
Draft v2.0 (2026-11-01, for review). Same content as v1.0 (2026-10-31, from ADEMP v0.5 and DECISIONS up to 2026-10-30), reorganised and rewritten in the style of the Methods of a scientific paper, with thesis-level detail: standard section titles, factual reporting, short justifications with citations, equations and parameter tables. Internal references (DECISIONS rows, PROTOCOLLO sections, approval dates) are removed from the text; they go to the appendix on the protocol and its deviations (PROTOCOLLO §8 item 5). Hypotheses are in Section 2.8.1. Longer rationales from v1.0 are kept in the comment at the end of the file, for the Discussion.
Tense: "we" and the past tense for what was done, present for what the design is and for tables (Pierangela, 2026-11-27; Spotless-style rewrite of §2.5 on 2026-11-27, §2.4 and §2.1–2.3 on 2026-11-30).
Placeholders: *[from the pilot]* or *[values per tissue]* = values still to be computed by a fixed rule (Aim 1 plans, server timing of cell2location, remaining pilot checks); no rule is left open. [REF] marks a statement that still needs a checked source.
-->

## 2.1 Study design

We designed and report the study following the ADEMP structure for simulation studies (Morris et al. 2019), which specifies aims, data-generating mechanisms, estimands, methods and performance measures. The protocol, including the hypotheses, the decision rules and the number of replicates, was fixed before any result was examined, and deviations from it are listed in Appendix B.

The principal factor is the source of the matrix μ of mean expression, with one row per gene and one column per cell type. We compared six sources, or arms (Section 2.4). All other components of the data-generating process are shared by the arms, namely the generator, the noise model, the spot compositions and, except in arm P, the reference supplied to the methods (Section 2.4.2). Three secondary factors are crossed with the principal factor in a fixed grid (Table 2.1). Five arms (E, P, C−, E′ and O), three tissues and two numbers of cells per spot give 30 data-generating mechanisms, or 36 if the generative arm enters the study (Section 2.4.4). Sequencing depth is not a separate factor, because each tissue was simulated at the depth of Visium HD for that tissue. Each of the six combinations of tissue and cells per spot is matched by a real anchor, made of pseudo-spots built from real cells of a held-out donor (Section 2.5.4). The hypotheses are stated in Section 2.8.1.

**Table 2.1.** Factors of the simulation study.

| Factor | Levels | Section |
|---|---|---|
| Expression source (μ) | E (empirical), P (parametric), G (generative), C− (negative control), E′ (independent comparator donor), O (oracle) | 2.4 |
| Tissue | Colorectal cancer (MMRp), thoracic lymph node, dorsolateral prefrontal cortex | 2.2 |
| Cells per spot | 2, 10 | 2.5.3 |
| Sequencing depth per cell | One Visium HD level per tissue, 174 (colon), 62 (lymph node), 121 (brain) UMI | 2.5.3 |
| Deconvolution method | RCTD, cell2location, SpatialDWLS, MuSiC, NNLS | 2.6 |

## 2.2 Single-cell datasets

We used one single-cell RNA sequencing dataset per tissue. Within a tissue, the training, held-out and comparator donors are different donors of the same dataset. They therefore share chemistry, processing pipeline and annotation, no integration across studies is required, and platform effects, which can otherwise dominate the biological signal in reference-based deconvolution (Cable et al. 2022), do not enter the comparisons. We searched CZ CELLxGENE Discover, the Broad Single Cell Portal and the Gene Expression Omnibus. A dataset was eligible if it included at least ten donors and provided, for every cell, a cell-type label and a donor label assigned by the original authors, a requirement also adopted by Spotless for its single-cell references (Sang-aram et al. 2024). For colon, only healthy tissue or colorectal cancer was eligible. We used the authors' cell-type annotation rather than the harmonised Cell Ontology term, and no cell was re-annotated. The three datasets are summarised in Table 2.2.

**Table 2.2.** Single-cell datasets.

| Tissue | Dataset | Technology | Subset used | Donors | Cells | Cell-type field |
|---|---|---|---|---|---|---|
| Brain | PsychAD (Fullard et al. 2025) | 10x Genomics 3′ v3, single-nucleus | Dorsolateral prefrontal cortex; disease status "normal"; age ≥ 18 years; donors of unknown age excluded | 208 | 920,515 | `subclass` |
| Colon | Pelka et al. 2021 | 10x Genomics 3′ v2 | Tumours with proficient mismatch repair (MMRp) | 20 | 89,242 | `ClusterMidway` |
| Lymph node | Wells et al. 2025 | 10x Genomics 5′ v2 | Thoracic lymph nodes | 21 | 185,437 | `author_cell_type` |

Donor and cell counts after the subsetting and the cell filters (Section 2.3.3), before donor quality control (Section 2.3.1), from the CELLxGENE cell metadata (accessed 27 October 2026) and the partition script (Section 2.9).

For brain, PsychAD provides single-nucleus profiles of healthy adult cortex. Single-nucleus data capture only part of the cellular mRNA but still resolve closely related cell types (Bakken et al. 2018). For colon, we restricted the dataset of Pelka et al. (2021) to MMRp tumours, because MMRp and mismatch-repair-deficient tumours differ both in composition and in the expression of the same cell types, and the original authors analysed them separately "to better capture differences between the two immunologically disparate tumor types" (Pelka et al. 2021). For the lymph node, we restricted the atlas of Wells et al. (2025) to one anatomical site, the thoracic lymph node. This dataset contains immune cells only, so lymph node pseudo-spots are mixtures of immune populations without stromal or endothelial cells. Because the three datasets differ in chemistry (3′ cells, 3′ nuclei and 5′ cells), all comparisons were made within tissue.

## 2.3 Data preprocessing

### 2.3.1 Donor quality control and partition

Donors with an outlying low number of cells were removed from each dataset before the partition. A donor was removed if its number of cells, on the logarithmic scale, was below the median minus three median absolute deviations, the threshold that `scater::isOutlier` applies to cells (Amezquita et al. 2020), here applied to donors. The rule removed seven brain donors, with 61 to 770 nuclei each and 3,335 nuclei in total, and no donor in colon or lymph node.

The data were partitioned by donor, never by cell. Among the donors that passed quality control, four were sampled at random (seed 20261029) to form the held-out group. The first donor sampled is the held-out donor of Aim 2, whose cells build the real anchor, and the second is the comparator donor of arm E′. All remaining donors form the training split (Table 2.3). In colon, all samples of a donor were assigned to the same split. The training split supplies arm E, the calibration of arm P, the library sizes and dispersions of the noise model and the reference given to the methods in every arm except P (Section 2.4.2). An automated test verified that no donor identifier occurs in more than one split. Where a step could not process the full brain training split of about 900,000 nuclei, cells, never donors, were subsampled within that split with a fixed seed.

**Table 2.3.** Donor partition and cell-type sets per tissue.

| | Brain | Colon | Lymph node |
|---|---|---|---|
| Donors removed by quality control | 7 | 0 | 0 |
| Training donors | 197 | 16 | 17 |
| Held-out group (in order of selection) | Donor_207, Donor_680, Donor_307, Donor_957 | C104, C105, C134, C162 | 583B, 591C, D543, D512 |
| Cell types with ≥ 50 training cells (sources and reference) | 27 | 18 | 30 |
| Cell types with ≥ 50 cells in the first held-out donor (Aim 1) | 20 | 8 | 9 |
| Cell types with ≥ 50 cells in training, held-out and comparator donor (spots) | 11 | 6 | 7 |

Source: partition script (Section 2.9). The first donor of the held-out group is the held-out donor of Aim 2; the second is the comparator donor of arm E′.

### 2.3.2 Cell-type sets

A cell type was used in a role only if it had at least 50 cells there, the threshold used by Crowell et al. (2023) to filter groups of their real references, because too few cells interfere with the estimation of simulation parameters. Three sets of cell types follow in each tissue (Table 2.3). The expression sources and the reference of the methods use all types with at least 50 training cells. Aim 1 evaluates the types with at least 50 cells in the target held-out donor, and the remaining types are reported as not evaluated. The pseudo-spots of every arm and of the anchor contain only the types with at least 50 cells in the training split, in the held-out donor and in the comparator donor, so that all arms, E′ included, share the same compositions.

The reference therefore contains more types than the spots, as a real atlas usually contains more types than a tissue section. Reference types absent from the spots have a true proportion of zero, and any proportion assigned to them counts as error. Types present in the spots but absent from the reference do not occur by construction. The omission of a cell type from the reference is known to increase deconvolution error substantially (Avila Cobos et al. 2020).

### 2.3.3 Gene and cell filters

Before the partition, we removed cells with fewer than 100 detected genes and cells without an author cell-type label. After the partition, genes were retained if they had a count greater than one in at least ten training cells. The gene list was determined on the training split only and applied unchanged to all splits and arms, so that all matrices μ share the same genes. Both thresholds follow Crowell et al. (2023), who filtered their real references before estimating simulation parameters. Downloaded files were never modified, and all filtered data were written to separate files.

## 2.4 Expression sources

Each arm supplies a profile matrix μ of dimension G × K, where G is the number of retained genes and K the number of cell types. A column of μ is the relative expression profile of one cell type, that is the expected share of the transcriptome of a cell of that type taken by each gene. The arms differ only in the information from which μ is derived (Table 2.4). The real anchor is not an arm. Its pseudo-spots sum the real cells of the held-out donor (Section 2.5.4), and the ranking of the methods on the anchor is the reference against which the rankings of all arms are compared.

**Table 2.4.** Expression sources compared in the study.

| Arm | How μ is obtained | Data used | Random across replicates | Role in the study |
|---|---|---|---|---|
| E, empirical | Mean profile of the real training cells of each type | Training donors | No | Practice of using a real reference as source of profiles |
| P, parametric | Gene means sampled from a gamma distribution; marker genes multiplied by a fold-change | Training donors, only to calibrate the distributions | Yes | Fully synthetic world, with a method reference simulated from μ^P; maximal control, minimal realism |
| G, generative | Mean profile predicted by GEM-1 from cell-type and tissue terms | Public archives used to train the model | Yes | Generative model trained on public data |
| C−, negative control | Profiles of arm E with gene labels permuted within each type | Training donors | Yes | Profiles without biological content; expected to fail |
| E′, comparator donor | Mean profile of the real cells of one other donor | One donor outside training | No | Reference for donor-to-donor variability |
| O, oracle | Mean profile of the real cells of the held-out donor itself | Held-out donor | No | Reference for the effect of the noise model (Aim 2 only) |

### 2.4.1 Empirical arm (E)

For cell type k, with C_k the set of its training cells and y_gc the count of gene g in cell c, we estimated

$$\mu^{E}_{gk} = \frac{\sum_{c \in C_k} y_{gc}}{\sum_{c \in C_k} L_c}, \qquad L_c = \sum_{g'} y_{g'c},$$

where the library size L_c is summed over all genes before filtering. The columns of μ^E restricted to the retained genes therefore sum to slightly less than one, and the expected count μ_gk L_c reproduces the real counts of the retained genes. This pooled estimate is the maximum-likelihood rate of a Poisson model with log L_c as offset, and it has the "profile times library size" structure used by RCTD (Cable et al. 2022) and muscat (Crowell et al. 2020). We applied the same estimator to the cells of the comparator donor (arm E′), of the held-out donor of Aim 2 (arm O) and of each held-out donor of Aim 1, whose profiles are the targets of the fidelity measures.

### 2.4.2 Parametric arm (P)

We generated μ^P de novo, following Splatter (Zappia et al. 2017). Baseline gene means were sampled from a gamma distribution, a set of marker genes of each type was multiplied by a fold-change, and the columns were normalised to sum to one. No real profile enters μ^P. The training split was used only to calibrate the distributions of baseline means and fold-changes and the number of markers of each type, so that the profiles of P span the same range of expression as those of arm E. The calibrated values are listed in Table 2.5, and a new μ^P was generated in every replicate.

The markers of each type were identified on the training cells with `scran::findMarkers` (Amezquita et al. 2020). This function applies Welch t-tests between each pair of types, blocked on donor, and tests up-regulation against a log2 fold-change threshold of one, as in TREAT (McCarthy & Smyth 2009). A gene was a marker of a type if it was up-regulated against at least half of the other types (`pval.type = "some"`) at a Benjamini–Hochberg false discovery rate (Benjamini & Hochberg 1995) below 0.05. Requiring up-regulation against every other type misses genes shared by related types (Amezquita et al. 2020). In the colon it left seven of the 18 types without markers, four of them present in the pilot pseudo-spots, and these types would have had identical profiles in P. Because the cell-type labels were derived from the same data, the p-values rank genes rather than support strict inference (Amezquita et al. 2020), and we also report the number of markers at a false discovery rate of 0.01. Marker detection used at most 20,000 cells per type in every tissue, sampled at random within each type with a fixed seed, because the brain training split (897,347 nuclei) does not fit in memory. Types with fewer cells entered whole. The size of the cap was set by a check specified in advance in the lymph node (Appendix B). The gene filter, the baseline profile and the fold-changes were computed on all training cells.

The baseline distribution was estimated with the procedure of Splatter on the pooled training profile of the genes that are not markers of any type. The gamma distribution was fitted by minimising the Cramér–von Mises distance to the means winsorized at their 10th and 90th percentiles. Genes whose log mean exceeds the median by more than two median absolute deviations were treated as expression outliers, and their share and the log-normal distribution of their factor relative to the median mean were estimated separately (Zappia et al. 2017). Splatter estimates these parameters from normalised cells, whereas we used the pooled profile on which our generator is defined. On the same input, our implementation returns the same parameters as the Splatter functions. In each replicate, baseline means were sampled from the gamma distribution, and outlier genes were set to the median mean multiplied by a log-normal factor.

The fold-change of a training marker is the mean profile of its type divided by the average profile of the other types. In each replicate, every type received as many markers as were found for it in the training data, sampled at random among the genes, and each marker was multiplied by a fold-change sampled with replacement from the fold-changes of the training markers of the same type. Each type therefore keeps the number and the strength of its own markers. A gene sampled as a marker of two types received both fold-changes, so that markers are shared between related types only by chance. Arm P thus reproduces cell types defined by a few strong markers, but not the many small shifts in expression that separate closely related states. How well the types of P are separated is measured by the per-type silhouette width of Aim 1 (Section 2.7.1).

Because the genes of P do not correspond to real genes, pseudo-spots generated from μ^P would resemble none of the cell types of a real reference, and arm P would reduce to a second negative control. We therefore built arm P as a coherent synthetic world. In every replicate, the reference supplied to the methods was simulated from the same μ^P, with one simulated cell for each cell of the real reference (Section 2.6). Each simulated cell carries the cell type, donor label and library size of its real counterpart, and its counts were generated with the common noise model (Section 2.5.1). Arm P thus asks whether a benchmark built entirely de novo ranks the methods as a benchmark on real cells does.

A gene of P has no real counterpart, and its dispersion was taken from the real gene with the same rank of mean expression. Genes of P were ranked by their mean baseline value across types and real genes by their pooled training mean. Overdispersion depends on the mean, as in the biological coefficient of variation of Splatter (Zappia et al. 2017), and matching by rank preserves both this relation and the real scatter of the dispersions among genes of similar mean.

**Table 2.5.** Calibrated parameters of arm P.

| Parameter | Value | Source |
|---|---|---|
| Gamma shape and rate | Splatter procedure (Cramér–von Mises on winsorized means) on the pooled training profile of non-marker genes; counts per 10,000; shape 0.588 and rate 4.07 in colon, 0.546 and 2.48 in lymph node, 0.376 and 4.07 in brain | Zappia et al. 2017 |
| Expression outliers | Share and log-normal factor of genes with log mean > median + 2 MAD; share 1.7%, location 4.65, scale 1.05 in colon, 1.25%, 5.05 and 0.90 in lymph node, 0.23%, 5.69 and 0.62 in brain | Zappia et al. 2017 |
| Dispersion of a gene | φ of the real gene with the same rank of mean expression | Zappia et al. 2017 (mean-dependent dispersion) |
| Markers per type and fold-changes | As found in training by `findMarkers` (`lfc = 1`, `pval.type = "some"`, FDR < 0.05) on at most 20,000 cells per type; 638 marker genes in colon (16–144 per type), 341 in lymph node (3–74) and 2,665 in brain (133–423), fold-change median 5.5, 5.0 and 3.1 | Amezquita et al. 2020 |


### 2.4.3 Oracle arm (O)

Arm O applies the estimator of Section 2.4.1 to the cells of the held-out donor, from which the real anchor is built, and generates pseudo-spots with the common noise model. It is a reference arm rather than a competing source. Its μ is the true mean profile of the anchor donor, so the difference between the anchor and O measures the effect of the simulated noise model, and the difference between O and the other arms measures the effect of the source of μ. Arm O was used in Aim 2 only, since in Aim 1 its profile coincides with the held-out profile by construction.

### 2.4.4 Generative arm (G)

Arm G uses the mean profiles returned by the single-cell model of GEM-1 (gem-1-sc, Synthesize Bio) in its mean-estimation mode, queried with public metadata only, namely Cell Ontology terms for cell types and UBERON terms for tissues. The single-cell model was trained on CZ CELLxGENE Discover as of July 2024 (Koytiger et al. 2025). A dataset was therefore eligible for arm G if it was absent from the CELLxGENE Census of 1 July 2024, a condition met by all three datasets. The version of CELLxGENE underlying the model currently served by the provider's API is not known. Arm G enters the study only if written permission to publish, access to the API within the available quota and coverage of the tissues and cell types by the vocabulary of the model are all obtained, and this decision is recorded before any result of the arm is examined *[status of arm G]*. Every query was logged with its date, model identifier, full query and the MD5 checksum of the response.

### 2.4.5 Negative control (C−)

Arm C− takes μ^E and permutes the gene labels independently within each cell type, with a new permutation in every replicate. The distribution of expression values of each type is preserved, while its biological content is removed.

### 2.4.6 Independent comparator donor (E′)

Arm E′ applies the estimator of Section 2.4.1 to the cells of the comparator donor, on which no parameter was tuned. It provides a reference for donor-to-donor variability against which the other arms are read, and it is not an upper bound on fidelity. The attainable maximum of fidelity is estimated separately by a noise ceiling (Section 2.7.1).

## 2.5 Simulation of pseudo-spots

We built each pseudo-spot by summing the counts of a small number of simulated cells whose cell types follow a known composition. The scheme follows synthspot (Sang-aram et al. 2024), itself derived from SPOTlight (Elosua-Bayes et al. 2021), in which cells are assigned to a spot, their counts are summed gene by gene, and the sum is downsampled to a target depth. Unlike synthspot, which samples real cells, we generated the cells from a profile matrix μ, so that the source of μ is the only quantity that differs between arms.

### 2.5.1 Noise model

The count of gene g in a simulated cell c of type k was drawn as

$$y_{gc} \sim \mathrm{NB}\left(\mu_{gk} L_c,\; \phi_g\right), \qquad \mathrm{Var}(y_{gc}) = \mu_{gk} L_c + \phi_g \left(\mu_{gk} L_c\right)^2,$$

where μ_gk is the relative expression of gene g in type k given by the arm (each column of μ sums to one), L_c is the library size of the cell and φ_g is the dispersion of gene g. The dispersion measures how much more a gene varies between cells of the same type than a Poisson count with the same mean; with φ_g = 0 the model reduces to a Poisson distribution. The negative binomial without zero inflation describes droplet data with unique molecular identifiers (Svensson 2020), and a gene-specific dispersion is also assumed by muscat (Crowell et al. 2020) and by cell2location (Kleshchevnikov et al. 2022). The same noise model was used in every arm.

The library size L_c was sampled at random from the library sizes of the training cells of type k, as in muscat (Crowell et al. 2020). The dispersions were estimated on the training split with glmGamPoi (Ahlmann-Eltze & Huber 2020), with design `~ cell_type + donor`, log L_c as offset, per-gene maximum-likelihood estimates without shrinkage (`overdispersion_shrinkage = FALSE`) and the default Cox–Reid adjustment. The donor term removes between-donor differences from φ_g. Without it, the simulated cells would vary more than the cells of the single donor from which the anchor is built. Because the brain training split does not fit in memory, the fit used 50,000 training cells in every tissue, sampled with a fixed seed and stratified by cell type in proportion to the share of each type. The size of this sample was set by a check specified in advance in the colon (Appendix B).

### 2.5.2 Spot composition

Each dataset contained S = 500 spots, the default of synthspot. The composition of spot s over the K_s cell types of the spots (Section 2.3.2) was drawn as

$$\boldsymbol{\pi}_s \sim \mathrm{Dirichlet}(\boldsymbol{\alpha}), \qquad \alpha_k = c \, p_k,$$

where p_k is the share of type k among the training cells of the spot types and c is a concentration parameter. The Dirichlet distribution generates vectors of proportions that sum to one. Because α_k is proportional to p_k, the expected proportion of type k in a spot equals its share in the tissue whatever the value of c, and c sets only how mixed the spots are. A small c gives spots dominated by one type, and a large c gives spots close to the tissue average. Rare types therefore appear in few spots. The shares were taken from the training split, so that the held-out donor does not shape its own test.

We estimated c from real tissue, separately for each tissue and number of cells per spot. In the public Visium HD sections `Visium_HD_Human_Colon_Cancer`, `Visium_HD_Human_Lymph_Node_FFPE` and `Visium_HD_6p5mm_Mouse_Brain` (10x Genomics; References), nuclei typed by marker enrichment were grouped into sets of 2 and 10 neighbours within regions of 1 mm². In each region, c was the value at which the variance of the compositions of these sets under a Dirichlet-multinomial model equals the observed variance. We used the median over regions, five per tissue and ten in the colon, where tumour and stromal regions are pooled because a tumour sample contains both. The median is robust to a single brain region with c = 110 at 10 nuclei. The values at 2 and 10 cells were 0.68 and 1.05 in colon, 1.79 and 2.05 in lymph node, and 3.37 and 21.8 in brain. They are lower at 2 cells because two neighbouring nuclei are more often of the same type than ten.

The n cells of each spot were then assigned to types by multinomial sampling with probabilities π_s, and the true composition is the fraction of cells of each type, π_sk = n_sk / n.

### 2.5.3 Cells per spot and sequencing depth

Each spot contained n = 2 or n = 10 cells, the bounds of synthspot. Two cells represent an 8 µm bin of Visium HD, which typically mixes two cell types (Oliveira et al. 2025). Ten cells represent Visium HD bins aggregated at a larger scale, with the same density of UMIs per cell, and not a standard Visium spot.

The target depth of a spot was n times a depth per cell set to that of Visium HD in each tissue. We took the mean UMI count per 8 µm bin under tissue from the Space Ranger metrics of public 10x Genomics samples (References) and divided it by two cells. In the colon the bins held 207 and 488 UMIs (`Visium_HD_Human_Colon_Cancer_P1`, `Visium_HD_Human_Colon_Cancer`), giving 174 UMIs per cell. In the lymph node they held 74.5 and 175.2 UMIs (`Visium_HD_Human_Lymph_Node_FFPE`, `Visium_HD_3prime_Human_Lymph_Node`), giving 62, and in the brain 241.9 UMIs (`Visium_HD_6p5mm_Human_Brain_Cancer`), giving 121. The targets are listed in Table 2.6.

A spot above its target was downsampled to exactly the target, keeping UMIs sampled at random without replacement from all UMIs of the spot. Because every UMI has the same probability of being kept, the expected count of every gene in every cell is reduced by the same factor. The relative contributions of cells and genes are therefore preserved in expectation, and a cell rich in RNA still dominates the spot as it does in tissue. This step represents the loss of transcripts between whole cells and the part of them that a spot captures. A spot below its target was left unchanged, as in synthspot, but at these depths every spot reached its target. Thinning was applied identically to the simulated arms and to the anchor.

**Table 2.6.** Target depth per spot (UMI).

| Cells per spot | Colon (174 UMI per cell) | Lymph node (62 UMI per cell) | Brain (121 UMI per cell) |
|---|---|---|---|
| 2 | 348 | 124 | 242 |
| 10 | 1,740 | 620 | 1,210 |

### 2.5.4 Real anchor

The anchor consists of pseudo-spots built from real cells of the held-out donor of Aim 2, with the same compositions as the simulated arms. For each spot, the n_sk cells of type k were sampled with replacement from the held-out cells of that type, and their counts were summed and thinned to the target depth. The true composition is therefore known while the expression is entirely real. Each anchor spot was built within a single sample. The colon held-out donor (C104) contributed two aliquots of one tumour specimen, one unsorted (2,241 cells) and one labelled 'Live' in the metadata (645 cells), and anchor spots combine cells from both. Because a held-out donor contains a few thousand cells, for example 2,433 in lymph node donor 583B and 2,886 in colon donor C104, cells are reused across spots and replicates, as in other pseudo-spot simulators. The expected reuse per cell is reported *[value]*.

### 2.5.5 Generation of a replicate

A replicate contains, for each tissue, the anchor and arms E, P, O, E′ and C− at 2 and 10 cells per spot, that is 12 datasets of 500 spots, or 1,416 datasets per tissue over 118 replicates. The profiles of arms E, E′ and O are fixed. A new profile matrix with its dispersions for arm P, and a new permutation of gene labels for arm C−, were generated at each replicate and shared by the two levels of cells per spot.

Within a replicate, all arms and the anchor share the same compositions, and the simulated arms also share the cell type and library size of every cell. Only μ, and hence the counts, differs between them. These common random numbers make the results of different arms positively correlated within a replicate and thus reduce the Monte Carlo variance of between-arm comparisons (Morris et al. 2019). The anchor uses the same compositions but takes counts and library sizes from the held-out cells. Each dataset was stored with the true proportions of cells and the true proportions of UMIs before thinning.

Every random step of a replicate used its own sub-stream of the random number stream of that replicate, and tissues used disjoint streams. Adding or removing an arm therefore leaves the datasets of the other arms unchanged. The reference of arm P was not stored as a count matrix. Its profiles, its dispersions and the state of the random number generator were saved, and the same reference was regenerated when the methods were run.

**Table 2.7.** Parameters of the generator.

| Parameter | Value | Source |
|---|---|---|
| μ_gk | Arm-specific (Section 2.4; arm P in Table 2.5) | — |
| Library size L_c | Sampled from the training cells of type k | Crowell et al. 2020 |
| Dispersion φ_g | glmGamPoi, `~ cell_type + donor`, 50,000 training cells | Ahlmann-Eltze & Huber 2020 |
| Dirichlet α_k | c p_k, p_k = training share of type k | Open Problems `task_spatial_decomposition`; synthspot |
| Concentration c (2 / 10 cells) | colon 0.68 / 1.05, lymph node 1.79 / 2.05, brain 3.37 / 21.8; median over regions of Visium HD neighbourhoods of real nuclei | 10x Genomics public Visium HD datasets (References) |
| Cells per spot n | 2, 10 | synthspot; Oliveira et al. 2025; Elosua-Bayes et al. 2021 |
| Depth per cell | colon 174, lymph node 62, brain 121 UMI | 10x Genomics public Visium HD datasets (two colon, two lymph node, one brain sample) |
| Spots per dataset S | 500 | synthspot default (Sang-aram et al. 2024) |

### 2.5.6 Verification of the generator

Automatic checks stopped the run if any of them failed. Before generation, they confirmed that the donors of the training, held-out and E′ sets are disjoint. For every replicate, they confirmed that true proportions sum to one and are zero for reference types absent from the spots, that all datasets of a condition contain the same spots and genes, that no spot exceeds its target depth, that the permutation of arm C− preserves the column sums of μ, and that μ^P is normalised with the calibrated number of markers per type. Before the main run, four further checks were applied to the first two replicates of each tissue, covering reproducibility, independence between arms, regeneration of the reference of arm P and variation between replicates. A positive and negative control compared the correlation of the spots of each arm with those of the anchor, with the expected order O above E above C− and O above E′ above C−. The checks and their results are reported in Appendix B.

## 2.6 Deconvolution methods

Five methods are compared (Table 2.8). They were selected for their formulations and for their performance in independent benchmarks rather than for their popularity, which need not reflect performance (Crowell et al. 2023). RCTD and cell2location were the two best methods overall in Spotless (Sang-aram et al. 2024), and SpatialDWLS, cell2location and RCTD the three best in the benchmark of Li et al. (2022). The three dedicated methods represent three formulations, namely a Poisson likelihood with a correction for platform effects (RCTD), a Bayesian negative binomial model of absolute cell abundance (cell2location) and dampened weighted least squares (SpatialDWLS). Two baselines complete the set, non-negative least squares (NNLS) and MuSiC, a method developed for bulk tissue. CARD (Ma & Zhou 2022) is not included because it exploits the spatial correlation of composition between neighbouring spots, which pseudo-spots without positions do not have.

All methods receive, in every arm except P (Section 2.4.2), the same reference, consisting of at most 1,000 training cells per cell type sampled at random with a fixed seed; types with fewer cells keep all of them. RCTD and Spotless allow up to 10,000 cells per type; the smaller cap limits the cost of the methods that work on dense matrices and loses little information, since in the colon pilot the profile of each capped type correlated with the profile of all its training cells with a Pearson coefficient of at least 0.998. The same check was specified in advance for every tissue, with the cap to be raised to 10,000 if any type fell below 0.99; the lowest coefficients were 0.9989 in the lymph node and 0.9990 in the brain, so the cap of 1,000 was kept. Methods are run with default parameters or the authors' recommended settings, and departures from the defaults are listed in Table 2.8. Built-in filters are left at their defaults, since they are part of the pipeline a user runs. No parameter is tuned on the simulated data. The true number of cells per spot is supplied to the methods that accept it, which constitutes oracle information unavailable in real data.

With the normalisation recommended by their authors, the methods do not all estimate the same quantity. RCTD defines its weights as "the proportion of the contribution of cell type k to pixel i" (Cable et al. 2022), that is the share of the transcripts of a spot contributed by each type, and SpatialDWLS builds its signature on expression normalised per cell and rescales its solution to one, so both estimate shares of UMI. MuSiC and NNLS, whose profiles are mean counts per cell, estimate shares of cells. The two quantities differ when cell types differ in RNA content; in the training cells of the colon pilot, the median library size was 12,453 UMI in epithelial tumour cells and 2,146–2,298 UMI in CD8 and CD4 T cells. All methods are scored against the share of cells (Section 2.7.2), and the gap is reported as a property of a method whose output is read as a cell proportion. The gap depends only on the library sizes of the cells, which are the same in every arm, so it does not bias the comparison between sources of μ.

RCTD is run with the R package spacexr in full mode, recommended by Cable et al. (2022) when spots may contain three or more cell types; the package default is doublet mode. Placeholder coordinates are supplied, since positions are not used in full mode. RCTD discards spots with fewer than 100 UMI and requires integer counts and at least 25 reference cells per type. RCTD estimates the variance of its platform effect only on spots with more than a minimum number of UMI (`UMI_min_sigma`, 300 by default). Because the simulated spots are thinned to exactly the same target, no spot with two cells exceeds 300 UMI in the lymph node (124) or the brain (242), and RCTD cannot run. We therefore set `UMI_min_sigma` to 100, the same value as the minimum for a spot to be deconvolved, so that the variance is estimated on the spots that RCTD analyses. The default of 300 is a quality threshold that assumes the depth of Visium spots, and adapting it to the coverage of the technology is analogous to giving SpatialDWLS the true number of cells per spot. The same value was used by Bilous et al. (2026) for low-count Xenium data, a precedent in another low-coverage technology rather than a recommendation of the RCTD authors; only this parameter is taken from that study. The value applies in every condition; where every spot exceeds 300 UMI, as in the colon and with ten cells, the spots used for this estimate are the same as with the default.

cell2location (Kleshchevnikov et al. 2022) is run in Python on a GPU with raw counts. The expected number of cells per location is set to the true n of each condition. The hyperparameter `detection_alpha` is set to 200 in the main analysis, the value recommended by the authors when detection sensitivity varies little across locations and used by Spotless for synthetic spots from the same technology as the reference, and to 20 in a sensitivity analysis.

SpatialDWLS (Dong & Yuan 2021) is run with the standalone R package spatialDWLS, which implements the method without the Giotto framework. Spots are clustered, candidate cell types are selected for each cluster by enrichment of marker genes, and each spot is then solved by dampened weighted least squares restricted to those types. The signature is built from the training reference on normalised, non-logged expression, with the 100 genes of highest log2 fold-change per type, as in Spotless (Sang-aram et al. 2024). Spots are log-normalised and clustered with the settings of the Spotless pipeline (repository of Sang-aram et al. 2024, `subworkflows/deconvolution/spatialdwls/script_nf.R`), in which a shared-nearest-neighbour graph with four neighbours on the first ten principal components of the marker genes is partitioned by the Leiden algorithm with resolution 0.4 and 1,000 iterations (Traag et al. 2019). The graph is built with bluster and the clustering with igraph rather than Giotto, and principal components are computed on the marker genes rather than on highly variable genes. The parameter `n_cell` is set to the true n, the expected number of cells per spot as defined by the authors. The method keeps a cell type for a cluster only if its proportion in some spot reaches 1/`n_cell`; with two cells per spot this threshold equals the true proportion of a type, so whole clusters may return no estimate. This behaviour is the same in the Giotto implementation and in the standalone package, and the resulting failures are reported as a property of the method at Visium HD resolution, where 8 µm bins hold one or two cells. A sensitivity analysis uses `n_cell` = 50, the default of Giotto.

MuSiC (Wang et al. 2019) weights genes by the consistency of their expression across the subjects of a multi-subject reference and receives the donor label of every reference cell. Because the reference is the same in every replicate and arm except P, the MuSiC basis (`music_basis()`) is computed once per tissue and the rest of `music_prop()` is run unchanged; for arm P it is recomputed in every replicate. Before use, the proportions are checked to be identical to those of `music_prop()` on pilot datasets *[outcome of the identity check and time saved]*. NNLS regresses each spot on the mean count per cell of each reference type under a non-negativity constraint, and the estimated coefficients are normalised to proportions.

**Table 2.8.** Deconvolution methods.

| Method | Implementation (version) | Model | Settings that differ from the defaults or depend on the condition | Built-in filter |
|---|---|---|---|---|
| RCTD | spacexr (2.2.1) | Poisson likelihood with platform-effect correction | Full mode; placeholder coordinates; `UMI_min_sigma` = 100 | Spots < 100 UMI; types < 25 cells |
| cell2location | cell2location *[version]* | Bayesian negative binomial | `N_cells_per_location` = n; `detection_alpha` = 200 (20 in sensitivity) | Genes in the reference |
| SpatialDWLS | spatialDWLS (0.1.1) | Dampened weighted least squares | `n_cell` = n (50 in sensitivity); top 100 markers per type; Leiden clustering (k = 4 neighbours, 10 principal components, resolution 0.4) | None on spots; cell types below 1/`n_cell` in a cluster |
| MuSiC | MuSiC (1.0.0) | Weighted non-negative least squares | Donor labels of the reference | Genes with zero mean in the spots |
| NNLS | nnls (1.6) | Non-negative least squares | Coefficients normalised to sum to one | None |

## 2.7 Performance measures

### 2.7.1 Fidelity (Aim 1)

The estimand of Aim 1 is the profile μ_·k of each cell type, compared with the profile of the same type in a held-out donor, μ^H_·k, estimated as in Section 2.4.1. Fidelity is computed for each arm, tissue and cell type rather than over all types jointly, because types differ in size and complexity (Crowell et al. 2023). The primary measure is the Pearson correlation of the log-profiles over the retained genes,

$$r_k = \mathrm{cor}\left(\log\left(1 + 10^4\,\mu_{\cdot k}\right),\; \log\left(1 + 10^4\,\mu^{H}_{\cdot k}\right)\right),$$

that is the correlation of the log-transformed profiles expressed as counts per 10,000 with a pseudocount of one, the default log-normalisation of Seurat (`NormalizeData`, scale factor 10,000; Stuart et al. 2019). The Spearman correlation is used as a sensitivity analysis.

Two secondary measures follow. The first is the overlap between the marker genes of a type in the source and in the held-out donor. For each type, the 100 genes with the highest log2 fold-change against the mean of the other types, computed on the same log-normalised scale as the correlation, are selected in each of the two sets of profiles, and their overlap is measured by the Jaccard index, the size of the intersection divided by the size of the union. One hundred markers per type is the number used for marker-based deconvolution in Spotless (Sang-aram et al. 2024); scDesign3 used 50 (Song et al. 2024), and in a benchmark of marker selection methods the number of genes, between 5 and 40, had little effect on the ranking of the methods (Pullin & McCarthy 2024). Because no single value is established, the Jaccard index is also reported as a function of the number of markers, for 10, 20, 50, 100 and 200 genes, as in the evaluation of GEM-1 (Koytiger et al. 2025). The second is the separability of the cell types, measured as in Crowell et al. (2023) by the silhouette width (Rousseeuw 1987) with cell type as the group label, computed on Euclidean distances in the space of the principal components. Cells are generated from each source with the common noise model (Section 2.5.1); each type receives as many cells as it has in the held-out donor. Their mean silhouette width per type is compared with that of the real cells of the held-out donor. Counts are log-normalised with scuttle, a shifted logarithm that performs as well as or better than more sophisticated transformations (Ahlmann-Eltze & Huber 2023). The 2,000 most highly variable genes are selected once on the raw counts of the training split with the variance-stabilising method of Seurat (`FindVariableFeatures`, `selection.method = "vst"`, with its default of 2,000 genes; Stuart et al. 2019) and used for every arm and for the held-out donor, so that the held-out data do not influence the choice; the first 50 principal components are computed with scater, as in Crowell et al. (2023). In a recent benchmark of feature selection methods, Seurat-VST obtained the highest overall ranking and 2,000 features consistently produced high scores (Zappia et al. 2025); this number lies within the range of 1,000 to 5,000 recommended by Luecken & Theis (2019). Crowell et al. (2023) selected 500 genes with scran, a method that did not rank among the best in that benchmark. Because the brain training split does not fit in memory, the variance-stabilising selection is computed from per-gene sums accumulated over blocks of cells; on the colon training cells this implementation selected the same 2,000 genes as Seurat 6.0.0, with standardised variances differing by less than 10⁻¹². The genes of arm P have no counterpart among these genes, so for P the 2,000 genes are selected with the same method on its simulated reference (Section 2.4.2), in each repetition.

Fidelity is computed against each of the four donors of the held-out group, and arm E′ is computed for all six pairs of donors within the group, which gives a distribution of donor-to-donor fidelity.

Because μ^H is itself estimated from a finite number of cells, a correlation of one cannot be reached even by a perfect source. The attainable maximum is estimated by a noise ceiling, the expected performance of a perfect model given the noise in the data, a concept used in representational similarity analysis (Nili et al. 2014), here computed from split-half reliability. For each tissue and cell type, the cells of the held-out donor are divided at random into two halves of equal size, the extra cell of an odd count being assigned to one half at random, and the correlation r_half between the two half-profiles is computed with the same coefficient and genes. The reliability of the full profile is obtained with the Spearman–Brown formula (Spearman 1910; Brown 1910), and its square root is the noise ceiling:

$$\rho_{\max} = \sqrt{\frac{2\,r_{\mathrm{half}}}{1 + r_{\mathrm{half}}}}.$$

The split is repeated B times and the ceilings are averaged. B is chosen so that the Monte Carlo standard error of the averaged ceiling, SD(ρ_max)/√B, is below 0.005 for every cell type, below the second decimal place at which fidelity is reported. As for the number of replicates (Section 2.8.3), the SD is taken as the upper limit of its 95% confidence interval from a pilot of ten splits, and B = ⌈(SD_upper/0.005)²⌉ with a minimum of ten, computed in each tissue *[B per tissue]*.

The genes of arm P do not correspond to real genes, so its gene-by-gene correlation and marker overlap with the held-out profiles are close to zero by construction. Arm P is therefore evaluated only on distributional properties, each compared with the held-out donor and with arm E, namely the separability of its cell types, measured by the silhouette width as above; the distribution of the gene means, summarised by the 10th, 50th, 90th, 99th and 99.9th percentiles of log(1 + 10⁴ μ) over genes and by the two-sample Kolmogorov–Smirnov distance; and the distribution of the fold-changes of the top 100 markers of each type, summarised in the same way.

### 2.7.2 Deconvolution error (Aim 2)

The estimand of Aim 2 is the proportion π_sk of cell type k in spot s, defined as a share of cells and used as the truth for every method. For method m in replicate i, with S spots and K_r cell types in the reference,

$$\mathrm{RMSE}_i = \sqrt{\frac{1}{S K_r}\sum_{s=1}^{S}\sum_{k=1}^{K_r}\left(\hat\pi_{sk} - \pi_{sk}\right)^2}, \qquad \mathrm{JSD}_i = \frac{1}{S}\sum_{s=1}^{S} \mathrm{JSD}\left(\hat{\boldsymbol{\pi}}_s,\, \boldsymbol{\pi}_s\right),$$

where π_sk = 0 for reference types absent from the spots and JSD is the Jensen–Shannon divergence. Each measure is averaged over the n_sim replicates and reported with its Monte Carlo standard error, MCSE = SD_i / √n_sim (Morris et al. 2019). Errors are computed for every combination of method, arm and condition and for the anchor. RMSE is the primary measure and JSD the secondary measure. Each mean RMSE is also reported relative to that of the null baseline, which assigns to every spot the share of each cell type among all training cells, the best guess without information, in the same arm and condition. A ratio below one indicates that the method adds information beyond the expected composition. The ratio is accompanied by the paired difference between the RMSE of the method and that of the null baseline within each replicate, with its MCSE, so that a ratio close to one is read against its Monte Carlo error. The failure rate of each method is a further secondary measure (Section 2.8.5).

For the sensitivity analysis on the scale of the method outputs (Section 2.6), the share of UMI of type k in spot s is computed from the library sizes of the cells of the spot,

$$\pi^{\mathrm{UMI}}_{sk} = \frac{\sum_{c \in s,\, k(c) = k} L_c}{\sum_{c \in s} L_c},$$

and RCTD and SpatialDWLS are scored against this truth, MuSiC and NNLS against the share of cells.

### 2.7.3 Rankings and their agreement

Within each arm and condition, the five methods are ranked by mean RMSE and, as a secondary analysis, by mean JSD. Agreement between the ranking of an arm and that of the anchor is measured with Kendall's τ, and agreement among the rankings of all arms with Kendall's W. Their MCSEs are estimated by a bootstrap over replicates with B = 1,000 resamples, more than the 200 usually sufficient for a standard error and enough for percentile intervals (Efron & Tibshirani 1993, chapters 6 and 19). With five methods, τ takes eleven values and a single exchange of two adjacent methods lowers it from 1 to 0.8; the pairwise differences in mean RMSE between methods are therefore reported with their MCSEs, so that exchanges within Monte Carlo error can be identified.

## 2.8 Statistical analysis

### 2.8.1 Hypotheses

Three hypotheses were stated before the study. Under H1, among the arms whose genes are real genes, the negative control C− has the lowest fidelity in every tissue, and its ranking of methods differs from that of the anchor. Arm P is excluded from this comparison, because its gene-by-gene agreement with the held-out profiles is null by construction; in Aim 1 it is evaluated on the distributions of gene means and fold-changes and on cell-type separability. Under H2, arm E′ quantifies the fidelity and the agreement with the anchor ranking attained by a second real donor, and provides the scale on which the other arms are interpreted. Under H3, the principal hypothesis, the ranking of methods obtained with arm P or arm G differs from the anchor ranking more than the rankings of the reference arms O and E′ do.

### 2.8.2 Decision rules

A pair of methods changes sign between an arm and the anchor if the difference in mean RMSE between the two methods has opposite signs in the arm and in the anchor and both differences exceed twice their MCSE. A ranking is considered to differ from the anchor ranking if at least one pair changes sign. For H3, sign changes against the anchor are counted per arm over method pairs, conditions and tissues; H3 is supported for P or G if its count exceeds the counts of both O and E′. With ten pairs, two conditions and three tissues, some sign changes are expected by chance, and the counts of the reference arms O and E′ provide this background. Among the source arms E, P and G, the arm closest to the anchor is the arm with the highest τ, ties being broken by the mean absolute difference in RMSE from the anchor.

### 2.8.3 Number of replicates

The number of replicates is chosen to reach a target precision of the key performance measure (Morris et al. 2019). Because rankings are decided by differences between methods, the key measure is the paired difference in RMSE between two methods within the same replicate, D_i = RMSE_i(m_1) − RMSE_i(m_2), which under common random numbers varies less than the RMSE of a single method. The smallest relevant difference between two methods is set to δ = 0.02, and the MCSE of D is required to satisfy 2 × MCSE ≤ δ/2, so that

$$n_{\mathrm{sim}} = \left(\frac{4\,\mathrm{SD}_{\mathrm{upper}}(D)}{\delta}\right)^2.$$

The SD is estimated in a pilot with ten replicates, so its relative standard error is about 1/√(2 × 9), or 24%. The upper limit of its 95% confidence interval, SD_upper, is therefore used, approximately 1.83 times the estimate with nine degrees of freedom, and the largest value across method pairs and cells of the design is taken. The pilots were run at 175 UMI per cell, the Visium HD level then used in every tissue, and at 4,900 UMI per cell; only the conditions at 175 UMI per cell are used. In colon, with the pilot repeated after the dispersions were re-estimated on 50,000 cells, SD_upper(D) was 0.054 (SpatialDWLS − NNLS, arm C−, ten cells), which gives n_sim = 118. In the lymph node and the brain the pilots were repeated at their Visium HD levels, 62 and 121 UMI per cell, with dispersions also estimated on 50,000 cells; SD_upper(D) was 0.040 (n_sim = 65) and 0.043 (n_sim = 73). The rule is applied to the largest SD across the three tissues, which gives n_sim = 118 in every tissue, above the minimum of 72 replicates. *[shares of pairs differing by at least δ at the HD level]* The total computational cost, n_sim × data-generating mechanisms × methods × time per run, is checked against the available resources. For the methods that run on a CPU, one replicate took 1.2, 2.5 and 11.0 CPU-hours in colon, lymph node and brain, with MuSiC accounting for 68% of the time; memory limits the brain to five parallel processes. At the Visium HD depths one replicate takes 0.7, 1.0 and 5.2 CPU-hours, so the 118 replicates of the brain take 5.1 days. For cell2location the time is measured on the server *[cell2location timing]*. cell2location runs on a GPU with a budget of 240 hours. The time of one complete replicate, comprising all pseudo-datasets of the replicate and the training of the reference of arm P in each tissue, is measured first, and cell2location receives n_c2l = 240 h divided by this time replicates, at most the n_sim of the other methods and at least 20; below 20, it is run only at ten cells per spot. Paired differences involving cell2location are computed on its first n_c2l replicates *[n_c2l from the server timing]*. This number is fixed before any result is examined.

Arms E and E′ have no Monte Carlo error in Aim 1 once the partition is fixed, since their μ is not random; MCSEs of fidelity are reported for arms P and C−, and for arm G if repeated queries return different profiles. The number of repetitions of P and C− follows the rule of the noise ceiling (Section 2.7.1). The SD of each fidelity measure, per cell type and held-out donor, is estimated from ten repetitions, the upper limit of its 95% confidence interval is taken, and the number of repetitions is ⌈(SD_upper/0.005)²⌉, the largest value over types and measures, with a minimum of ten; it is computed in each tissue *[number of repetitions per tissue]*.

### 2.8.4 Pilot study

A pilot study, whose results are not part of the findings, provides the SD for n_sim, the computing time per run, the types of failure, the number of spots, the reuse of anchor cells and the check of seed handling (Section 2.9). It is run in colon, lymph node and brain, with arms E and C−, the anchor, the four methods that run on a CPU (RCTD, SpatialDWLS, MuSiC and NNLS) and ten replicates for each arm and condition. The pilot does not use the held-out group. In each tissue, a pilot held-out donor and a pilot comparator donor are sampled from the training donors (seed 20261030), and the pilot reference is built from the remaining training donors, so that all settings fixed by the pilot are chosen within training.

### 2.8.5 Failures

No quality filter is applied to the pseudo-spots, which are built from filtered cells; each method applies only its built-in filters. A failure is defined as a spot that a method discards or cannot process, a run that does not converge, or an estimated composition with missing values, a proportion below −10⁻⁴ or proportions whose sum differs from one by more than 10⁻⁴. Values between −10⁻⁴ and zero are treated as numerical zeros, set to zero, and the proportions are rescaled to one. The tolerance was first set at 10⁻⁵, above the residues observed in the colon pilot, where RCTD returned two negative values out of about 1.08 million, none below −7 × 10⁻⁷, and above the rounding error expected from single-precision arithmetic, used by cell2location, over 30 cell types (about 3.6 × 10⁻⁶). The residues were then measured in the lymph node and brain pilots, as pre-registered. In the lymph node RCTD returned four negative values under the negative control arm, the smallest −1.37 × 10⁻⁵, so the tolerance was raised, before any result, to the smallest power of ten above the largest residue observed in all pilots, 10⁻⁴. Failure rates computed with the original tolerance of 10⁻⁵ are reported as a sensitivity analysis. Failures are not discarded silently (Morris et al. 2019). They are counted for every combination of method, arm and condition and reported as a result.

No method is excluded from a condition because of failures, and no threshold on the failure rate is applied. The failure rate depends on the arm, so it is an outcome rather than a filter, and a threshold would yield rankings with different sets of methods in different arms, which Kendall's τ could not compare. Excluding a method would also conceal poor performance linked to failure (Pawel et al. 2026). In the main analysis, every failed spot receives as its estimate the share of each reference cell type among all training cells, the best prediction available without information on the spot, used as a null baseline in Spotless (Sang-aram et al. 2024). Failures therefore count in the RMSE, and spots and methods are the same in every arm. The fill affects a method's error only to the extent that the method, where it does return an estimate, performs better than the null baseline. For this reason, the error of the null baseline applied to every spot is reported as a reference value, the RMSE of every method is also reported relative to it (the ratio of the two mean RMSEs in the same arm and condition, below one when the method adds information), and the failure rate is always read alongside the RMSE. Under the composition model of Section 2.5.2 the expected composition of every spot equals the training shares, so the null baseline is close to the best constant prediction, and its error is set by the spread of the true compositions around their mean. With concentration c and n cells per spot, the expected squared error for type k is p_k(1 − p_k)[1/(c + 1) + c/((c + 1)n)], which decreases with n and increases as c decreases. In the pilots this expression gave an RMSE of 0.182 at two cells and 0.149 at ten in colon, 0.137 and 0.105 in the lymph node, and 0.134 and 0.066 in the brain, in agreement with the observed error of the null baseline in every arm and condition. The failure rate, the fraction of spots on which a method fails within a replicate, is a secondary performance measure, averaged over replicates with its Monte Carlo standard error and compared with the rate on the anchor, which gives the level of failure expected on real cells.

Three sensitivity analyses are planned, in each of which RMSE, τ and W are recomputed. In the first, methods are compared on the spots returned by all methods within a replicate; a method that fails on every spot of a replicate is left out of this common set rather than emptying it. In the second, SpatialDWLS is run with `n_cell` = 50 (Section 2.6). In the third, each method is scored against the truth that its output represents, the share of UMI for RCTD and SpatialDWLS and the share of cells for MuSiC and NNLS (Section 2.7.2). Because n_sim is set on the main analysis, the third analysis is less precise *[SD_upper(D) against the UMI-share truth from the pilots]*.

### 2.8.6 Control analyses

Three control analyses are planned. First, arm C− is expected to give low fidelity and rankings that differ from the anchor; a ranking unchanged under C− would indicate that the benchmark is insensitive to expression. Second, a synthetic arm whose fidelity exceeds the noise ceiling beyond Monte Carlo error is investigated as a possible error or leakage before the analysis continues; exceeding E′ alone is not taken as evidence of leakage. Third, data provenance is checked in all cases, so that no donor occurs in more than one split and arm G is evaluated only on datasets absent from its training data.

## 2.9 Software, code and data availability

All analyses are performed in R 4.6.1 (4.6.2 on the computing server), except cell2location, which runs in a dedicated Python environment created with uv, whose package versions are fixed in a lock file kept under version control *[cell2location version]*. R package versions are recorded with renv, and the environment is rebuilt from the lock file on the computing server. The main packages are glmGamPoi 1.24.0, scran 1.40.0, scuttle 1.22.0, bluster 1.22.0, igraph 2.3.4, spacexr 2.2.1, spatialDWLS 0.1.1, MuSiC 1.0.0, nnls 1.6, rhdf5 2.56.1 and scater 1.40.2. The variance-stabilising selection of highly variable genes is reimplemented (Section 2.7.1) and was checked against Seurat 6.0.0, which is not part of the pipeline. Data paths are read from an environment variable, so the same scripts run unchanged on a personal computer and on the server.

The pipeline consists of numbered scripts in the `thesis/` folder of the repository `lucavd/2025.geo_spatialtrans`, branch `thesis/expression-sources`. `01_download.R` downloads the data and records them in a manifest with URL, size, MD5 checksum and date, `02_split.R` performs donor quality control and the partition, `03_reference.R` computes μ for arms E and E′, library sizes, dispersions, the method reference and the held-out cells, `04p_calibrate_p.R` calibrates arm P, `04_simulate.R` generates the pseudo-spots of all arms and the anchor, `05_deconvolve.R` runs the methods, `06_pilot.R`, `06b_pilot_nsim.R` and `06c_pilot_cost.R` run the pilot study and compute n_sim and the computational cost, and `07_aim1.R` computes the fidelity measures of Aim 1. Functions are in `R/` (reading of the count files in `read_h5ad.R` and `stream_counts.R`, partition in `assign_split.R`, generator in `simulate_spots.R`, arm P in `arm_p.R`, method wrappers in `deconvolve.R`, performance measures in `pilot_metrics.R`, Aim 1 measures in `aim1.R`), and automated tests in `tests/` cover the partition, the generator, arms P and O, the dispersion sample, the cell cap for the markers of P and the measures of Aim 1. Downloaded data are not under version control and are never modified; on the server they are downloaded again and their checksums compared with the manifest. Queries to GEM-1 and the checksums of the responses are logged in `synthesize_log/`.

All random steps use fixed seeds written in the code. The donor partition (seed 20261029), the pilot (20261030 and 20261101) and the sampling of the method reference and of the cells for φ_g (20261031) use the seeds fixed when those steps were run. All later steps, namely the main simulation, the calibration of arm P, the noise ceiling and the bootstrap, use the study seed 42, and the state of the random number generator is stored at the start of each replicate (Morris et al. 2019). Parallel processes use independent streams of the L'Ecuyer-CMRG generator derived from the study seed, with a fixed number of workers. The state of the generator was compared after the runs of each method in the pilots of the three tissues, and no method reset it. Simulated datasets, or their seeds and generator states, are stored so that any replicate can be regenerated, and every figure and table is produced by a script from the stored data.

## References added in this chapter

Already in the Introduction: Avila Cobos et al. 2020; Bakken et al. 2018; Cable et al. 2022; Crowell et al. 2023; Dong & Yuan 2021; Kleshchevnikov et al. 2022; Koytiger et al. 2025; Li et al. 2022; Ma & Zhou 2022; Morris et al. 2019; Oliveira et al. 2025; Sang-aram et al. 2024; Song et al. 2024; Svensson 2020; Wang et al. 2019; Zappia et al. 2017.

New in this chapter (to be added to a common reference list):

Ahlmann-Eltze C, Huber W. glmGamPoi: fitting Gamma-Poisson generalized linear models on single cell count data. *Bioinformatics* 2020. doi:10.1093/bioinformatics/btaa1009

Amezquita RA, et al. Orchestrating single-cell analysis with Bioconductor. *Nature Methods* 2020. doi:10.1038/s41592-019-0654-x

Crowell HL, et al. muscat detects subpopulation-specific state transitions from multi-sample multi-condition single-cell transcriptomics data. *Nature Communications* 2020. doi:10.1038/s41467-020-19894-4

Elosua-Bayes M, et al. SPOTlight: seeded NMF regression to deconvolute spatial transcriptomics spots with single-cell transcriptomes. *Nucleic Acids Research* 2021;49:e50. doi:10.1093/nar/gkab043

Fullard JF, et al. *Scientific Data* 2025. doi:10.1038/s41597-025-04687-5 (PsychAD data release; full reference to check).

Li et al. 2023. *Nature Communications*. doi:10.1038/s41467-023-37168-7 (full author list to add).

Moreno-Torres JG, et al. A unifying view on dataset shift in classification. *Pattern Recognition* 2012;45:521–530. doi:10.1016/j.patcog.2011.06.019

Nili H, Wingfield C, Walther A, Su L, Marslen-Wilson W, Kriegeskorte N. A toolbox for representational similarity analysis. *PLoS Computational Biology* 2014;10:e1003553. doi:10.1371/journal.pcbi.1003553.

Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society B* 1995;57:289–300. doi:10.1111/j.2517-6161.1995.tb02031.x.

McCarthy DJ, Smyth GK. Testing significance relative to a fold-change threshold is a TREAT. *Bioinformatics* 2009;25:765–771. doi:10.1093/bioinformatics/btp053

Traag VA, Waltman L, van Eck NJ. From Louvain to Leiden: guaranteeing well-connected communities. *Scientific Reports* 2019;9:5233. doi:10.1038/s41598-019-41695-z.

Efron B, Tibshirani RJ. *An Introduction to the Bootstrap*. Chapman & Hall, 1993.

Pullin JM, McCarthy DJ. A comparison of marker gene selection methods for single-cell RNA sequencing data. *Genome Biology* 2024;25:56. doi:10.1186/s13059-024-03183-0.

Ahlmann-Eltze C, Huber W. Comparison of transformations for single-cell RNA-seq data. *Nature Methods* 2023. doi:10.1038/s41592-023-01814-1

Zappia L, Richter S, Ramírez-Suástegui C, et al. Feature selection methods affect the performance of scRNA-seq data integration and querying. *Nature Methods* 2025;22:834. doi:10.1038/s41592-025-02624-3

Luecken MD, Theis FJ. Current best practices in single-cell RNA-seq analysis: a tutorial. *Molecular Systems Biology* 2019;15:e8746. doi:10.15252/msb.20188746

Rousseeuw PJ. Silhouettes: a graphical aid to the interpretation and validation of cluster analysis. *Journal of Computational and Applied Mathematics* 1987;20:53–65.

Pawel S, Bartoš F, Siepe BS, Lohmann A. Handling missingness, failures, and non-convergence in simulation studies: a review of current practices and recommendations. *The American Statistician* 2026;80:31–48. doi:10.1080/00031305.2025.2540002

Pelka K, Hofree M, Chen JH, et al. Spatially organized multicellular immune hubs in human colorectal cancer. *Cell* 2021;184:4734–4752. doi:10.1016/j.cell.2021.08.003

Wells et al. 2025. *Nature Immunology*. doi:10.1038/s41590-025-02241-4 (full reference to add).

Spearman C. Correlation calculated from faulty data. *British Journal of Psychology* 1910;3:271–295.

Brown W. Some experimental results in the correlation of mental abilities. *British Journal of Psychology* 1910;3:296–322.

Stuart T, Butler A, Hoffman P, Hafemeister C, Papalexi E, Mauck WM 3rd, Hao Y, Stoeckius M, Smibert P, Satija R. Comprehensive integration of single-cell data. *Cell* 2019;177:1888–1902. doi:10.1016/j.cell.2019.05.031.

Bilous M, Buszta D, Bac J, et al. Resolving sensitivity, specificity and signal contamination in Xenium spatial transcriptomics. *Nature Methods* 2026;23:1152–1162. doi:10.1038/s41592-026-03089-8.

10x Genomics public Visium HD datasets used for the Dirichlet concentration, Space Ranger outputs at 2 µm: `Visium_HD_Human_Colon_Cancer`, `Visium_HD_Human_Lymph_Node_FFPE`, `Visium_HD_6p5mm_Mouse_Brain`. https://www.10xgenomics.com/datasets.

10x Genomics public Visium HD datasets, Space Ranger `metrics_summary.csv` (field "Mean UMIs Under Tissue per Bin 8 µm"), at `https://cf.10xgenomics.com/samples/spatial-exp/<version>/<id>/<id>_metrics_summary.csv`, accessed 2026-11-10 and checked 2026-11-17: `Visium_HD_Human_Colon_Cancer_P1` (3.0.0, 207.4), `Visium_HD_Human_Colon_Cancer` (3.0.0, 488.4), `Visium_HD_Human_Lymph_Node_FFPE` (4.0.1, 74.5), `Visium_HD_3prime_Human_Lymph_Node` (4.1.0, 175.2), `Visium_HD_6p5mm_Human_Brain_Cancer` (4.1.0, 241.9).

Open Problems in Single-Cell Analysis. Spatial Decomposition task. Software, https://github.com/openproblems-bio/task_spatial_decomposition (accessed 2026-11-17).

Saeys lab. synthspot: package to generate synthetic Visium-like spot data. R package, GPL-3.0, https://github.com/saeyslab/synthspot (accessed 2026-11-17).

<!--
Material moved out of Methods in v2.0 (from v1.0), to reuse in the Discussion or in Appendix B. Not thesis text.
- Why one dataset per tissue: platform effects quote (Cable 2022 p. 517); chemistries of Visium (poly(A) 3′ vs CytAssist probes) do not match any reference exactly → absolute errors transfer only partly to real spatial data (Discussion, limits). Source still needed: 10x product documentation on the chemistries (pages seen 2026-10-23 and 2026-10-31: `Visium_HD_Human_Colon_Cancer`, `Visium_HD_Human_Colon_Cancer_P1`, `CytAssist_11mm_FFPE_Human_Colorectal_Cancer`). Also for the Discussion: capture on the slide recovers fewer transcripts per cell than droplet protocols (source needed; removed from Methods §2.5.3).
- Brain nuclei / lymphoid 5′ acceptable because all comparisons are within tissue; between-tissue patterns confound tissue with chemistry and training size (limits).
- Colon MMRp: MMRp vs MMRd differ in T-cell compartment and in 16 of 43 malignant programmes (Pelka 2021); pooling would average two states; MMRp chosen over MMRd for ≥10 donors and more types with ≥50 cells (CELLxGENE metadata 2026-10-27). Colon results describe MMRp tumours, not CRC in general.
- Lymphoid thoracic only: one homogeneous site, more literature for biological checks; lymph nodes at different sites drain different organs.
- Arm G and chemistry: if the query cannot specify 5′, G may be disadvantaged in the lymph node for technical reasons.
- Partition by donor vs by cell (Spotless): a cell split ignores donor variability and is optimistic; E′ measures that variability.
- Random selection of the held-out donor: typical donor, not the best sampled one. No rotation of the held-out donor (Steyerberg & Harrell 2016) → results hold for the sampled donors (limit, reduced by the held-out group of 4).
- Closed-set rule: unseen test class = dataset shift (Moreno-Torres 2012); Avila Cobos 2020 median RMSE up ≥2-fold in several settings when a type is removed.
- E′ not a ceiling: G averages many donors and can be closer to a new donor than one other donor; P has no such explanation, so P above E′ is examined further.
- Dirichlet α from training: with α = 1 rare types get as many cells as common ones and the anchor reuses rare held-out cells many times; consequence: methods tested less on rare types (Spotless rare-type AUPR not included, BACKLOG).
- Concentration c from Visium HD neighbourhoods: cell types there are coarser than the authors' labels used here (3–6 per tissue); in the lymph node 47% of the nuclei have no type (low UMI per nucleus, similar lymphocyte profiles) and are excluded; the brain sections are mouse, our brain data human. Median, not mean (brain at 10 nuclei, one region c = 110, mean 34).
- Depth: uniform thinning = partial capture of each cell (section, capture area, lower capture than droplets), relative contributions kept in expectation; limit = equal loss for all cells of a spot, no geometry. High level = min(target, summed cell counts), varies with composition; colon pilot 37–38% of 2-cell spots and 8–10% of 10-cell spots below target at 4,900 UMI per cell, equal across arms and anchor (06_pilot.R, depth CSV). Recheck in lymphoid and brain.
- RCTD doublet vs full mode with 2-cell spots: full mode handles them and keeps one setting across conditions.
- cell2location detection_alpha 20 is the authors' recommendation for strong detection gradients in real Visium data, which pseudo-spots lack.
- SpatialDWLS standalone package differs from the Giotto version evaluated in earlier benchmarks.
- MuSiC in Spotless: accurate but among the least stable when the reference changed. NNLS-type regression outperformed almost half of the dedicated methods in Spotless.
- CARD exclusion is not a performance judgement: among the best in Li et al. 2023.
- Earlier benchmarks fixed replicates without a precision target (Spotless 10; CARD 5 per setting; Crowell 2023 one dataset per reference × simulator, repository HelenaLC/simulation-comparison) → Introduction/Discussion.
- No QC on pseudo-spots: adaptive filters target damaged cells and empty droplets, absent from spots built from filtered cells; low-count spots are the designed low-depth level.
- Pilot within training "as a validation split in machine learning": test donors are used once.
- Stage reports (pre-registration, check C, check B, counter-proof, adversarial review) and dated amendments → Appendix B / reproducibility appendix.
Material moved out of §2.5 in the Spotless-style rewrite (2026-11-27). Text kept verbatim where useful.
- φ sample check → Appendix B. Text: "The adequacy of a sample of 20,000 cells was tested in colon, where all training cells can be fitted, with criteria set in advance: a Pearson correlation of log φ_g between the sample and all cells of at least 0.99 across genes, and a median ratio of the two estimates between 0.95 and 1.05, failing which the sample was to be raised to 50,000 cells in all tissues. The median ratio was 1.025, so the sample was unbiased, but the correlation was 0.88, as the dispersions of individual genes were imprecise, and 1,060 of 16,602 genes differed by more than a factor of two." Also: genes fitted in parallel blocks, identical to a single fit (Appendix B or software).
- Open Problems comparison → Discussion or drop: with c = K_s and equal shares the model reduces to the symmetric α = 1 of openproblems-bio/task_spatial_decomposition (accepts a vector α).
- Depth limits → Discussion: lymph node value averages two chemistries (probe-based FFPE, fresh-frozen 3′); brain value from a shallow FFPE brain tumour, not healthy cortex; in the cell-rich regions used for c, counts per bin ~1.5× (colon, lymph node) and ~2.8× (brain) the whole-tissue means, so brain depth most uncertain; division by two cells assumes equal UMI per cell; depth confounded with tissue; one HD level preferred because at a standard-Visium level part of the spots stayed below target differently in anchor and arms (source of μ mixed with depth).
- Thinning limit → Discussion: a spot may contain most of one cell and a small part of another; pseudo-spots have no geometry.
- Exact thinning replaced binomial thinning before the main run (binomial matches the target only in expectation; pre-registered depth check failed by chance in the pilot) → Appendix B. Per arm and anchor: spots at target, below target, median depth before thinning → Appendix B / T4. Pilots at 175 UMI per cell: all spots of the three tissues reached the target.
- RCTD 100 UMI minimum vs 124 UMI lymph node target: already in §2.6.
- Generator checks and K1, verbatim → Appendix B:
  Before the main run, four further checks, specified in advance, are applied to the first two replicates of each tissue. The first replicate generated twice must be identical. Its datasets for the anchor and arms E, C− and O must be unchanged when arms P and E′ are omitted. The reference of arm P regenerated twice from the saved information must be identical, contain the same cells, types and donors as the real reference, and have a mean ratio of total counts to assigned library size within 1% of one. The first two replicates must differ in μ^P, in the counts of arm C− and in the compositions. As a positive and negative control, the mean correlation between corresponding spots of each arm and the anchor is computed on log-normalised counts in the first replicate at 10 cells per spot. The expected order is O above E above C−, and O above E′ above C−; arm P is excluded because its genes have no real counterpart.
  
  The four checks passed in colon and lymph node, and every spot reached the target depth. In the lymph node the control followed the expected order, with mean correlations of 0.375 for O, 0.367 for E, 0.339 for E′ and 0.004 for C−. In the colon it did not. The mean correlations were 0.478 for O, 0.475 for E, 0.478 for E′ and 0.000 for C−, and O did not exceed E′. In 20 further colon replicates, run after this result, O and E′ were indistinguishable at the target depth (mean difference 0.00002, Monte Carlo standard error 0.00014), whereas without thinning O exceeded E and E′ in every replicate (means 0.877, 0.865 and 0.864). At this depth the correlation between two anchors built with different cells was 0.481. The difference between O and E′ increased with sequencing depth (0.0003 at the target depth, 0.0053 at 5,000 UMI per spot and 0.0131 without thinning, 20 further replicates), indicating that the control has little power to separate profiles of real donors at the depth of the study. *[Values of the 20 replicates to be recomputed with the final dispersions by a script of the pipeline; brain results.]*
Material moved out of §2.4 in the Spotless-style rewrite (2026-11-29). Text kept verbatim.
- Marker-detection cap check → Appendix B: "A first cap of 10,000 cells, the default number of cells per type retained in the reference of RCTD (Cable et al. 2022), was checked in the lymph node, which has four types above 10,000 cells and fits in memory, by the Jaccard index between the marker sets obtained with and without the cap, required in advance to be at least 0.9 for every type. The check failed in six of 30 types, with a Jaccard of 0.60 for central memory CD4 T cells, which had four markers in both runs, and between 0.75 and 0.86 in five other types, while the number of markers per type changed by at most eight. As specified in advance, the cap was therefore doubled to 20,000 in every tissue; at 20,000 the Jaccard index was at least 0.9 in 28 of 30 types, 0.75 for central memory CD4 T cells (three markers with the cap, four without) and 0.86 for MAIT cells. MAIT cells were below the cap and entered whole, so the remaining differences arise from the cells of the other types against which each type is tested."
- CD4 T-cell states in arm P → Discussion: "In the lymph node, four of the seven cell types of the pseudo-spots are CD4 T-cell states with three to six markers each, and their separability in P may therefore be higher or lower than in the real cells."
- G may exceed E′ (population average over many donors) → Discussion; already listed above.
-->
