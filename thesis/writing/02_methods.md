# 3. Methods

<!--
Draft v2.6 (2026-12-14): arm G removed from Methods (Tables 2.1, 2.4, old §2.4.4, H3, decision rules, controls, software); direct quotes paraphrased (§2.2, §2.6); Sections 2.6, 2.7.1, 2.8 and 2.9 rewritten in the style of §2.5; cell2location settings, versions and n_c2l (20 replicates at ten cells, α = 20 on 14) filled; MuSiC identity check filled; Aim 1 B and repetitions per tissue filled; pilot, cost, reference-cap and tolerance details kept in the text (restored 2026-12-14 after a first cut); δ-pairs shares filled (§2.8.3; colon from `scripts/11_results_numbers.R`, lymph node and brain from `*_crule_hd_s100_pilot_nsim.csv`). Lymph node B (10) and anchor reuse (§2.5.4) from the server files on 2026-12-14. SD_upper against the UMI-share truth dropped (§2.8.5): the main run reports the MCSEs of sensitivity (c) directly.
Draft v2.5 (2026-11-30): changes since v2.4 (last versioned commit e255f64, 2026-11-17). R6 datasets named and approval date (2026-11-18); RCTD and MuSiC wording approved by Luca (2026-11-18); Section 2.5 rewritten in the style of Spotless ("we", past tense) on 2026-11-27; Sections 2.1–2.4 rewritten in the same style on 2026-11-30. Marker-cap check moved to Appendix B and CD4 T-cell states of P to the Discussion (end comment). Sections 2.6–2.9 still in v2.4 form.
Draft v2.4 (2026-11-12): aligned with ADEMP v1.5 and DECISIONS of 2026-11-12. One Visium HD depth level per tissue (174, 62 and 121 UMI per cell), 30 data-generating mechanisms, ten cells read as an aggregated HD bin (Sections 2.1, 2.5.3, Tables 2.1, 2.5, 2.6); n_sim = 118 (Section 2.8.3); MuSiC basis computed once (Section 2.6). Sources of the lymph node and brain depths added on 2026-11-13. Still open: run time with 118 replicates.
Draft v2.3 (2026-11-11): aligned with ADEMP v1.4 and DECISIONS of 2026-11-11. Brain pilot values (n_sim 33, final n_sim 169, null-baseline formula, CPU cost per tissue); marker cap of P (10,000 cells per type failed the lymph node check, so 20,000; P values of the three tissues at 20,000 in Table 2.6); streamed VST checked against Seurat, HVGs of P from its simulated reference; rule for the number of repetitions of P and C− and for B per tissue; reference cap checked in lymph node and brain; scripts, functions and tests listed in Section 2.9. Dispersion sample check failed in colon (r = 0.88), so φ on 50,000 cells. Still open: depth design (question to Luca), B and repetitions per tissue, cell2location timing, colon pilot rerun with the new φ and n_sim, source of the null-baseline values, numerical residues and seed check in the lymph node, 10x dataset pages.
Draft v2.2 (2026-11-10): review pass against DECISIONS up to 2026-11-06 and ADEMP v1.3. Brain cell count; cell filters before the partition; "lymph node" throughout; per-type fold-changes of P; Open Problems source; pilot numbers with the c rule (colon, lymph node: depth below target, n_sim, null-baseline formula with c); RMSE relative to the null baseline in Section 2.7.2; noise ceiling cited for the concept only (Nili et al. 2014), Spearman–Brown, Seurat (Stuart et al. 2019), Leiden settings, Benjamini–Hochberg and Pullin references checked; lymph node P calibration in Table 2.6; package versions from renv.lock; colons inside sentences removed. Still open: brain values, final n_sim (169 with the c rule vs 217 with c = 1), rule for the high depth level, 10x dataset pages.
Draft v2.1 (2026-11-03): aligned with DECISIONS of 2026-11-02 and 2026-11-03 (arm M with scDesign3 cells as a secondary analysis, exact thinning, failed spots filled with the null baseline, n_sim on paired differences with δ = 0.02, cell-share estimand with the UMI-share sensitivity) and with Pierangela's rules of 2026-11-03 from the literature and the colon pilot (parameters of P after OSCA, scDesign3 defaults, S = 500, pseudocount, top-100 markers with Jaccard, silhouette width, noise-ceiling B by MCSE, bootstrap B = 1,000, closest-arm rule, tolerance 1e-5 for numerical residues, uv environment, study seed 42); 2026-11-04: source check (P markers, SpatialDWLS Leiden clustering, reference cap) and silhouette and Jaccard settings; 2026-11-04 later: aligned with ADEMP v1.1 and PROTOCOLLO 1.4 (P as a de novo world with a simulated reference, oracle arm O, arm M removed, H1 and H3 rewritten, cell2location replicates from a GPU budget, RMSE relative to the null baseline, P markers with `pval.type = "some"`, φ of P genes by rank). Values that depend on the lymphoid and brain pilots stay marked.
Draft v2.0 (2026-11-01, for review). Same content as v1.0 (2026-10-31, from ADEMP v0.5 and DECISIONS up to 2026-10-30), reorganised and rewritten in the style of the Methods of a scientific paper, with thesis-level detail: standard section titles, factual reporting, short justifications with citations, equations and parameter tables. Internal references (DECISIONS rows, PROTOCOLLO sections, approval dates) are removed from the text; they go to the appendix on the protocol and its deviations (PROTOCOLLO §8 item 5). Hypotheses are in Section 2.8.1. Longer rationales from v1.0 are kept in the comment at the end of the file, for the Discussion.
Tense: "we" and the past tense for what was done, present for what the design is and for tables (Pierangela, 2026-11-27; Spotless-style rewrite of §2.5 on 2026-11-27, §2.4 and §2.1–2.3 on 2026-11-30).
Placeholders: *[from the pilot]* or *[values per tissue]* = values still to be computed by a fixed rule (Aim 1 plans, server timing of cell2location, remaining pilot checks); no rule is left open. [REF] marks a statement that still needs a checked source.
-->

## 3.1 Study design
We designed and report the study following the ADEMP structure for simulation studies (Morris et al. 2019), which specifies aims, data-generating mechanisms, estimands, methods and performance measures. The protocol, including the hypotheses, the decision rules and the number of replicates, was fixed before any result of the main study was examined (Appendix A), and deviations from it are listed in Appendix B.5.5.

The **principal factor** is the source of the matrix μ of mean expression, with one row per gene and one column per cell type. We compared five arms (Section 3.4), comprising two sources of profiles, empirical (E) and parametric (P), and three reference arms, a negative control (C−), an independent donor (E′) and an oracle (O). All other components of the data-generating process are shared by the arms: the pseudo-spot generator, the noise model, and the spot compositions. 
Two **secondary factors**, three tissue types and two levels of cell number per spot, are crossed with the principal factor in a fixed grid (**Table 3.1**), giving 30 data-generating mechanisms. Sequencing depth is not a separate factor, because each tissue was simulated at the depth of Visium HD for that tissue. Each of the six combinations of tissue and cells per spot is matched by a real anchor, made of pseudo-spots built from real cells of a held-out donor (Section 3.5.4). A simulation replicate is one independent run of the data generation with new random numbers, which produces the pseudo-spots of every arm and of the real anchor at both numbers of cells per spot (Section 3.5.5).
The **estimands** are the mean profile of each cell type for Aim 1 (Section 3.7.1) and the proportion of cells of each type in each spot for Aim 2 (Section 3.7.2), and the hypotheses are stated in Section 3.8.1.
Five deconvolution **methods** were compared, RCTD, cell2location, SpatialDWLS, MuSiC and NNLS (Section 3.6). The **performance measures** were the fidelity of each source to the held-out profiles for Aim 1 and, for Aim 2, the error of the estimated proportions and the agreement between the ranking of the methods on each arm and on the real anchor (Section 3.7).

**Table 3.1. Elements of the simulation study.**

| Element | Levels | Role | Section |
|---|---|---|---|
| Expression source (μ) | E (empirical), P (parametric), C− (negative control), E′ (independent donor), O (oracle) | Principal factor | 2.4 |
| Tissue | Colorectal cancer (MMRp), thoracic lymph node, dorsolateral prefrontal cortex | Secondary factor | 2.2 |
| Cells per spot | 2, 10 | Secondary factor | 2.5.3 |
| Sequencing depth per cell | One Visium HD level per tissue, 174 (colon), 62 (lymph node), 121 (brain) UMI | Fixed per tissue | 2.5.3 |
| Deconvolution method | RCTD, cell2location, SpatialDWLS, MuSiC, NNLS | Methods compared | 2.6 |

## 3.2 Single-cell datasets
For this project, we used one single-cell RNA sequencing (scRNA-seq) dataset per tissue, and extracted the training, held-out and independent donors from the same dataset. These groups therefore share chemistry, processing pipeline and annotation, while platform effects, which can otherwise dominate the biological signal in reference-based deconvolution (Cable et al. 2022), do not enter the comparison. We queried several databases, in particular CZ CELLxGENE Discover, the Broad Single Cell Portal and the Gene Expression Omnibus. A dataset was considered eligible if it included at least ten donors and provided, for every cell, a cell-type label and a donor label assigned by the original authors, as for the single-cell datasets of the silver standards of Spotless (Sang-aram et al. 2024). For colon, only healthy tissue or colorectal cancer was eligible. We used the authors' cell-type annotation rather than the harmonized Cell Ontology term, and no cell was re-annotated. The three datasets are summarized in **Table 3.2**.

**Table 3.2. Single-cell datasets.**

| Tissue | Dataset | Technology | Subset used | Donors | Cells | Cell-type field |
| ---------- | ----------------------------- | ---------------------------------- | ------------------------------------------------------------------------------------------------------- | ------ | ------- | ------------------ |
| Brain      | PsychAD (Fullard et al. 2025) | 10x Genomics 3′ v3, single-nucleus | Dorsolateral prefrontal cortex; disease status "normal"; age ≥ 18 years; donors of unknown age excluded | 208    | 920,515 | `subclass`         |
| Colon      | Pelka et al. 2021             | 10x Genomics 3′ v2                 | tumors with proficient mismatch repair (MMRp)                                                          | 20     | 89,242  | `ClusterMidway`    |
| Lymph node | Wells et al. 2025             | 10x Genomics 5′ v2                 | Thoracic lymph nodes                                                                                    | 21     | 185,437 | `author_cell_type` |

Donor and cell counts after the subsetting and the cell filters (Section 3.3.3), before donor quality control (Section 3.3.1), from the CELLxGENE cell metadata (accessed 27 October 2026) and the partition script (Section 3.9).

For brain, PsychAD provides single-nucleus profiles of healthy adult cortex. Single-nucleus data capture only part of the cellular mRNA but, when intronic reads are counted, still resolve closely related cell types (Bakken et al. 2018). For colon, we restricted the dataset of Pelka et al. (2021) to MMRp tumors, because MMRp and mismatch-repair-deficient tumors differ both in composition and in the expression of the same cell types, and the original authors analyzed the two tumor types separately to capture their immunological differences (Pelka et al. 2021). For the lymph node, we restricted the atlas of Wells et al. (2025) to one anatomical site, the thoracic lymph node. **This dataset was generated from isolated mononuclear immune cells (Wells et al. 2025), so lymph node pseudo-spots are mixtures of immune populations without stromal or endothelial cells.** Because the three datasets differ in chemistry (3′ cells, 3′ nuclei and 5′ cells), all comparisons were made within tissue.

## 3.3 Data preprocessing

### 3.3.1 Donor quality control and partition
Donors with an outlying low number of cells were removed from each dataset before the partition. Donor d was removed if

$$\log N_d < M - 3\,\mathrm{MAD}, \qquad M = \underset{d'}{\mathrm{median}}\left(\log N_{d'}\right), \qquad \mathrm{MAD} = 1.4826\;\underset{d'}{\mathrm{median}}\left|\log N_{d'} - M\right|,$$

where N_d is the number of cells of donor d, log is the natural logarithm, M is the median of the log cell numbers over all donors d′ of the dataset, and MAD is their median absolute deviation from M. The constant 1.4826 makes the MAD comparable to a standard deviation when the values are normally distributed. The same threshold is applied to cells by `scater::isOutlier` (Amezquita et al. 2020). The rule removed seven brain donors, with 61 to 770 nuclei each and 3,335 nuclei in total, and no donor in colon or lymph node.

The data were partitioned by donor, never by cell. Among the donors that passed quality control, four were sampled at random (seed 20261029) to form the held-out group. All four are used in Aim 1, where each donor is in turn the target of the fidelity measures (Section 3.7.1), while Aim 2 uses only the first two. The first donor sampled is the held-out donor, whose real cells are combined into pseudo-spots of known composition. These form the real anchor, to which the simulated data are compared (Section 3.5.4). The second is the independent donor, whose expression profiles show how much two real individuals differ from each other (arm E′, Section 3.4.5). All remaining donors form the training split (**Table 3.3**). In colon, all samples of a donor were assigned to the same split. The training split supplies the empirical expression profiles (arm E), the parameters from which the parametric profiles are generated (arm P), and the library sizes and dispersions of the noise model. It also supplies the single-cell reference given to the deconvolution methods, except in arm P, where this reference is simulated (Section 3.4.2). **Throughout the text, the words training, held-out and independent refer to the donors, whereas the letters of the arms refer to the expression profiles used in the simulation.** An automated test verified that no donor belongs to both the training split and the held-out group. Where a step could not process the full brain training split of about 900,000 nuclei, cells were subsampled within that split with a fixed seed.

**Table 3.3.** Donors assigned to each group and number of cell types available for each analysis, by tissue.

| | Brain | Colon | Lymph node |
|---|---|---|---|
| Donors removed by quality control | 7 | 0 | 0 |
| Training donors | 197 | 16 | 17 |
| Held-out group (in order of selection) | Donor_207, Donor_680, Donor_307, Donor_957 | C104, C105, C134, C162 | 583B, 591C, D543, D512 |
| Cell types with ≥ 50 training cells (sources and reference) | 27 | 18 | 30 |
| Cell types with ≥ 50 cells in the first held-out donor (Aim 1) | 20 | 8 | 9 |
| Cell types with ≥ 50 cells in training, held-out and independent donor (spots) | 11 | 6 | 7 |

<!-- Source: scripts/02_split.R -->

### 3.3.2 Cell-type sets
Cell types with fewer than 50 cells were excluded. Crowell et al. (2023) used the same threshold to remove small batches or clusters from their real datasets, because too few cells interfere with the estimation of simulation parameters. Three sets of cell types were defined in each tissue, depending on the donors in which the cells were counted (**Table 3.3**). The first set includes the types with at least 50 cells in the training split, and it is used for the expression sources and for the reference of the deconvolution methods. The second includes the types that reach this number in the target held-out donor, and it is used to evaluate fidelity in Aim 1, where the remaining types are reported as not evaluated. The third includes the types that reach it in the training split, in the held-out donor and in the independent donor. It is used for the pseudo-spots of every arm and of the anchor, so that all arms, including the one built from the independent donor, share the same compositions.

The reference therefore contains more types than the spots, as a real atlas usually contains more types than a tissue section. Reference types absent from the spots have a true proportion of zero, and any proportion assigned to them counts as error. Types present in the spots but absent from the reference do not occur by construction. The omission of a cell type from the reference is known to increase deconvolution error substantially (Avila Cobos et al. 2020).

### 3.3.3 Gene and cell filters
Before the partition, we removed cells with fewer than 100 detected genes and cells without an author cell-type label. After the partition, genes were filtered, keeping those with a count greater than one in at least ten training cells. The gene list was determined on the training split only and applied unchanged to all splits and arms, so that all matrices μ share the same genes. Both thresholds follow Crowell et al. (2023), who filtered their real datasets before estimating simulation parameters. Files downloaded from the public databases were never modified, and all filtered data were written to separate files.

## 3.4 Expression sources
Each arm supplies a profile matrix μ of dimension G × K, where G is the number of filtered genes and K the number of cell types. A column of μ is the relative expression profile of one cell type. Each of its values is the expected fraction of the transcripts of a cell of that type that come from one gene, so the values of a column sum to one. **Table 3.4** summarizes the five arms, the data from which each derives μ and its role in the study.

**Table 3.4.** Expression sources compared in the study.

| Arm | How μ is obtained | Data used | Random across replicates | Role in the study |
|---|---|---|---|---|
| E, empirical | Mean profile of the real training cells of each type | Training donors | No | Practice of using a real reference as source of profiles |
| P, parametric | Gene means sampled from a gamma distribution; marker genes multiplied by a fold-change | Training donors, only to calibrate the distributions | Yes | Fully synthetic world, with a method reference simulated from μ^P; maximal control, minimal realism |
| C−, negative control | Profiles of arm E with gene labels permuted within each type | Training donors | Yes | Profiles without biological content; expected to fail |
| E′, independent donor | Mean profile of the real cells of one other donor | One donor outside training | No | Reference for donor-to-donor variability |
| O, oracle | Mean profile of the real cells of the held-out donor itself | Held-out donor | No | Reference for the effect of the noise model (Aim 2 only) |

### 3.4.1 Empirical arm (E)
For cell type k, with C_k the set of its training cells and y_gc the count of gene g in cell c, we estimated

$$\mu^{E}_{gk} = \frac{\sum_{c \in C_k} y_{gc}}{\sum_{c \in C_k} L_c}, \qquad L_c = \sum_{g'} y_{g'c},$$

where the library size L_c is summed over all genes before filtering. The columns of μ^E restricted to the filtered genes therefore sum to slightly less than one, and the expected count μ_gk L_c reproduces the real counts of the filtered genes. This pooled estimate is the maximum-likelihood rate of a Poisson model with log L_c as offset. RCTD (Cable et al. 2022) and muscat (*Crowell et al. 2020*) model counts in the same way, as a relative expression scaled by the library size of the cell or spot. We applied the same estimator to the cells of the independent donor (arm E′), of the held-out donor of Aim 2 (arm O) and of each held-out donor of Aim 1, whose profiles are the targets of the fidelity measures.

### 3.4.2 Parametric arm (P)
We generated μ^P de novo, following Splatter, a published framework for scRNA-seq data simulation (*Zappia et al. 2017*). Baseline gene means were sampled from a gamma distribution, a set of marker genes of each type was multiplied by a fold-change, and the columns were normalized to sum to one. Unlike the other arms, μ^P contains no real profile, and the training split was used only to calibrate the distribution of baseline means, the fold-changes and the number of markers of each type, so that the profiles of P span the same range of expression as those of arm E. The calibrated parameters are listed in **Table 3.5**, and a new μ^P was generated in every replicate.

The markers of each type were identified on the training cells with `scran::findMarkers` (*Amezquita et al. 2020*). For each pair of cell types, this function compares the expression of every gene with a Welch t-test within each donor and then combines the results. The test asks whether the log2 fold-change exceeds one rather than zero, following the TREAT approach (McCarthy & Smyth 2009). A gene was considered a marker of a type when it was up-regulated against at least half of the other cell populations (pval.type = "some"), with a Benjamini–Hochberg false discovery rate (FDR) below 0.05 (*Benjamini & Hochberg 1995*). We used this criterion to handle the presence of closely related populations, which could share the same marker genes and would then show no up-regulation against each other (Amezquita et al. 2020). The cell-type labels were derived from the same data, so the p-values served to rank genes and not for formal inference (*Amezquita et al. 2020*), and we therefore also counted the markers at a FDR of 0.01 (Appendix B.1). To limit memory use, marker detection was run on at most 20,000 cells of each type in every tissue, sampled at random with a fixed seed, and smaller populations were used in full (Appendix B.1). The gene filter, the baseline profile and the fold-changes were computed on all training cells.

The baseline distribution was estimated with the procedure of Splatter (*Zappia et al. 2017*) on the pooled training profile of the genes that are not markers of any type, after removing genes with zero mean. A gamma distribution was fitted to these means, winsorized at their 10th and 90th percentiles, by minimizing the Cramér–von Mises distance (*Parr & Schucany 1980*), with the method of moments as fallback. Genes whose log mean exceeded the median by more than two median absolute deviations were treated as expression outliers, and their share and the log-normal distribution of their ratio to the median mean were estimated separately. Splatter estimates these parameters from library-size normalized counts of single cells, whereas we used the pooled profile on which our generator is defined (Section 3.4.1). In each replicate, every gene became an outlier with probability equal to the estimated share. Outlier genes received the median mean multiplied by a log-normal factor, and all other genes a value sampled from the gamma distribution.

For each marker gene identified in the training split, the fold-change was the ratio between its expression in its own cell type and its average expression in the other populations. In each simulation replicate, every type received as many markers as in the training split, assigned to random genes. Each marker was multiplied by a fold-change drawn with replacement from the training values of its type, so that the number and the strength of the markers matched those of the training split. A gene drawn as a marker of two types received both fold-changes, and markers were therefore shared between related populations only by chance. As a consequence, arm P reproduces cell types defined by a few strong markers, but not the many small shifts in expression that separate closely related states. The separation of the types of P was measured by the silhouette width (Section 3.7.1).

Arm P also differs from the other arms in the reference supplied to the deconvolution methods. Ideed, the genes of P are fully synthetic and have no real counterpart, so pseudo-spots generated from μ^P would resemble none of the cell types of that reference. For arm P, the reference was therefore simulated from the same μ^P in every replicate, matching the real reference cell by cell. Each simulated cell carried the cell type, donor label and library size of its real counterpart, so that the differences in RNA content between cell types were preserved. Its counts were generated with the common noise model (Section 3.5.1). In this design, arm P tests whether a benchmark in which both the spots and the reference are synthetic ranks the methods as a benchmark on real cells does.

Each gene of P took the dispersion of the real gene with the same rank of mean expression. Genes of P were ranked by their mean baseline value across types and real genes by their pooled training mean. Overdispersion depends on the mean, and in Splatter, too, it does so through the biological coefficient of variation (Zappia et al. 2017). Matching by rank preserves both this relation and the real scatter of the dispersions among genes of similar expression.

**Table 3.5.** Parameters of arm P calibrated on the training split.

| Parameter | Calibration | Source |
|---|---|---|
| Gamma shape and rate | Splatter procedure (Cramér–von Mises on winsorized means) on the pooled training profile of non-marker genes, counts per 10,000 | Zappia et al. 2017 |
| Expression outliers | Share and log-normal factor of genes with log mean > median + 2 MAD | Zappia et al. 2017 |
| Dispersion of a gene | φ of the real gene with the same rank of mean expression | Zappia et al. 2017 (mean-dependent dispersion) |
| Markers per type and fold-changes | `findMarkers` (`lfc = 1`, `pval.type = "some"`, FDR < 0.05) on at most 20,000 cells per type; fold-change relative to the other populations | Amezquita et al. 2020 |


### 3.4.3 Oracle arm (O)
Arm O applied the estimator of Section 3.4.1 to the cells of the held-out donor, which are the same cells from which the anchor spots were sampled (Section 3.5.4), and its pseudo-spots were generated with the common noise model. Arm O is therefore a reference arm rather than a competing source of profiles, because its μ is the mean expression of the anchor cells themselves. The difference between the anchor and arm O reflects the simulated noise model, whereas the difference between arm O and the other arms reflects the source of μ. Arm O was used only in Aim 2, since in Aim 1 its profile coincides with the held-out target by construction.

### 3.4.4 Negative control (C−)
Arm C− took μ^E and permuted the gene labels independently within each cell type, with a new permutation in every replicate. This preserved the distribution of expression values of each type while removing its biological content.

### 3.4.5 Independent donor (E′)
Arm E′ applied the estimator of Section 3.4.1 to the cells of a real donor of the held-out group, the four donors kept out of training in each tissue (Section 3.3.1), on which no parameter was tuned. In Aim 1, each of the four donors served in turn as the source of E′ and was compared with each of the other three, which gives six distinct pairs of donors. In Aim 2, the source of E′ was the second donor of the group, the independent donor, whose profiles were used to generate the pseudo-spots. In both aims, E′ provides a reference for the variability between donors against which the other arms are read. It is not an upper bound on fidelity, which was estimated separately by a noise ceiling (Section 3.7.1). Table 3.6 summarizes the roles of the four donors of the held-out group.

**Table 3.6.** Roles of the four donors of the held-out group.

| Donor | Aim 1 (fidelity) | Aim 2 (deconvolution) |
|---|---|---|
| 1st, held-out donor | Reference for the fidelity of every arm, and source of E′ for the other three donors | Real cells of the anchor; profiles of arm O |
| 2nd, independent donor | Reference for the fidelity of every arm, and source of E′ for the other three donors | Profiles of arm E′ |
| 3rd and 4th | Reference for the fidelity of every arm, and source of E′ for the other three donors | Not used |

## 3.5 Simulation of pseudo-spots
We built the pseudo-spots following the scheme of synthspot (*Sang-aram et al. 2024*), itself derived from SPOTlight (*Elosua-Bayes et al. 2021*). Unlike synthspot, which samples real cells, we generated each cell from the profile matrix μ of the arm with the noise model described below (Section 3.5.1).

### 3.5.1 Noise model
The count of gene g in a simulated cell c of type k was drawn as

$$y_{gc} \sim \mathrm{NB}\left(\mu_{gk} L_c,\; \phi_g\right), \qquad \mathrm{Var}(y_{gc}) = \mu_{gk} L_c + \phi_g \left(\mu_{gk} L_c\right)^2,$$

where μ_gk is the relative expression of gene g in type k given by the arm (each column of μ sums to one), L_c is the library size of the cell and φ_g is the dispersion of gene g. The dispersion measures how much more a gene varies between cells of the same type than a Poisson count with the same mean, and with φ_g = 0 the model reduces to a Poisson distribution. The negative binomial without zero inflation describes droplet data with unique molecular identifiers (*Svensson 2020*),  and in biological data its dispersion differs between genes and depends on their mean expression (*Hafemeister & Satija 2019*).

The library size L_c was sampled at random from the library sizes of the training cells of type k, as in muscat (*Crowell et al. 2020*). The dispersions were estimated on the training split with glmGamPoi (*Ahlmann-Eltze & Huber 2020*), with design `~ cell_type + donor`, log L_c as offset, per-gene maximum-likelihood estimates without shrinkage (`overdispersion_shrinkage = FALSE`) and the default Cox–Reid adjustment. The donor term removes the differences between donors from φ_g, which would otherwise make the simulated cells more variable than those of the single donor from which the anchor is built. To limit memory use, the fit was run on 50,000 training cells in every tissue, sampled with a fixed seed and stratified by cell type in proportion to the share of each type (Appendix B.1).

### 3.5.2 Spot composition
Each dataset contained S = 500 spots, the default of the single-region generator of synthspot. A pseudo-spot was defined by the following components:

**Cell types.** The types that could enter the spots were those with at least 50 cells in the training split, in the held-out donor and in the independent donor of the tissue (Section 3.3.2), and we denote their number by K_s. Each spot could contain any combination of these types.

**Composition.** The proportions of the K_s types in spot s were drawn as

$$\boldsymbol{\pi}_s \sim \mathrm{Dirichlet}(\boldsymbol{\alpha}), \qquad \alpha_k = c \, p_k,$$

where p_k is the share of cell type k in the training split, computed over these K_s populations, and c is a concentration parameter.

**Number of cells.** Each spot contained n = 2 or n = 10 cells (Section 3.5.3), which were assigned to types by multinomial sampling with probabilities π_s. The true composition is the fraction of cells of each type, π_sk = n_sk / n.

**Expression of each cell.** The counts of every cell were generated from the profile matrix μ of the arm with the common noise model and the library size of the cell (Section 3.5.1).

**Depth.** The counts of the cells were summed and thinned to the target depth of the spot, which was fixed for each tissue at the depth of Visium HD rather than varied as a factor (Sections 3.1 and 3.5.3).

The Dirichlet distribution generates vectors of proportions that sum to one. Because α_k is proportional to p_k, the expected proportion of type k in a spot equals its share in the tissue whatever the value of c, and c sets only how mixed the spots are. A small c gives spots dominated by one type, and a large c gives spots close to the tissue average. Rare types therefore appear in few spots. The shares were taken from the training split, so that the held-out donor does not shape its own test.

We estimated c from real tissue, separately for each tissue and number of cells per spot. In the public Visium HD sections `Visium_HD_Human_Colon_Cancer`, `Visium_HD_Human_Lymph_Node_FFPE` and `Visium_HD_6p5mm_Mouse_Brain` (Oliveira et al. 2025; 10x Genomics 2026a, 2026b), nuclei typed by marker enrichment were grouped into sets of 2 and 10 neighbors within regions of 1 mm². In each region, c was the value at which the variance of the compositions of these sets under a Dirichlet-multinomial model equals the observed one, and we used the median over regions. Five regions were analysed per tissue and ten in the colon, where tumor and stromal regions were pooled because a tumor sample contains both. The resulting values of c are given in Table 4.1.

### 3.5.3 Cells per spot and sequencing depth
The two numbers of cells per spot used in Section 3.5.2 correspond to the lower and upper bounds of synthspot (*Sang-aram et al. 2024*). Two cells represent an 8 µm bin of Visium HD, which approaches single-cell scale but can contain two cell types, so that its deconvolution allows one or two types per bin (*Oliveira et al. 2025*). Ten cells represent Visium HD data aggregated at a larger scale, such as the 16 µm bins that Space Ranger produces alongside the 8 µm ones (*Oliveira et al. 2025*), since adjacent bins are merged to reach sufficient depth for downstream analyses (*Sun & Zhang 2025*). The density of UMIs per cell is the same at both levels, so ten cells do not represent a standard Visium spot.

The target depth of a spot was n times the number of UMIs per cell observed with Visium HD in each tissue. This number was the mean UMI count per 8 µm bin under tissue, taken from the Space Ranger metrics (field "Mean UMIs Under Tissue per Bin 8 µm") of five public Visium HD samples of 10x Genomics, two of colon, two of lymph node and one of brain (Oliveira et al. 2025; 10x Genomics 2026a, 2026c, 2026d), averaged over samples and divided by two cells (Appendix B.1). The resulting targets are listed in Table 3.7.

A spot above its target was downsampled to exactly the target, keeping UMIs sampled at random without replacement from all UMIs of the spot. Because every UMI has the same probability of being kept, the expected count of every gene in every cell is reduced by the same factor. The relative contributions of cells and genes are therefore preserved in expectation, and a cell rich in RNA still dominates the spot as it does in tissue. This step represents the loss of transcripts between whole cells and the part of them that a spot captures. A spot below its target was left unchanged, as in synthspot (Appendix B.2). Thinning was applied identically to the simulated arms and to the anchor.

**Table 3.7.** Target depth per spot (UMI).

| Cells per spot | Colon (174 UMI per cell) | Lymph node (62 UMI per cell) | Brain (121 UMI per cell) |
|---|---|---|---|
| 2 | 348 | 124 | 242 |
| 10 | 1,740 | 620 | 1,210 |

### 3.5.4 Real anchor
The real anchor consists of pseudo-spots built from real cells of the held-out donor (Section 3.3.1), with the same compositions as the simulated arms. For each spot, the n_sk cells of type k were sampled with replacement from the held-out cells of that type, and their counts were summed and thinned to the target depth, so that the true composition is known while the expression is entirely real. Each anchor spot was built from the cells of a single sample. Because a held-out donor contains a few thousand cells, cells were reused across spots and replicates, as in synthspot (Sang-aram et al. 2024) (Appendix B.2).

### 3.5.5 Generation of a spot replicate
A spot replicate contains, for each tissue, the anchor and arms E, P, O, E′ and C− at 2 and 10 cells per spot, that is 12 datasets of 500 spots, or 1,416 datasets per tissue over 118 replicates. The profiles of arms E, E′ and O are fixed. A new profile matrix with its dispersions for arm P, and a new permutation of gene labels for arm C−, were generated at each replicate and shared by the two levels of cells per spot.

Within a replicate, all arms and the anchor share the same compositions, and the simulated arms also share the cell type and library size of every cell. Only μ, and hence the counts, differs between them. These common random numbers make the results of different arms positively correlated within a replicate and thus reduce the Monte Carlo variance of between-arm comparisons, following the principle recommended for comparisons between methods (*Morris et al. 2019*). The anchor uses the same compositions but takes counts and library sizes from the held-out cells. Each dataset was stored with the true proportions of cells and the true proportions of UMIs before thinning.

Each step of the simulation used its own sequence of random numbers, separate for every arm and every tissue, so that the data of one arm did not change when another arm was added or removed. The reference of arm P was not saved as a count matrix, because it can be regenerated exactly from its profiles, its dispersions and the starting point of its random sequence, which were saved instead. Table 3.8 summarizes the parameters of the generator.

**Table 3.8.** Parameters of the generator.

| Parameter | Value | Source |
|---|---|---|
| μ_gk | Arm-specific (Section 3.4; arm P in Table 3.5) | — |
| Library size L_c | Sampled from the training cells of type k | Crowell et al. 2020 |
| Dispersion φ_g | glmGamPoi, `~ cell_type + donor`, 50,000 training cells | Ahlmann-Eltze & Huber 2020 |
| Dirichlet α_k | c p_k, p_k = training share of type k | Dirichlet as in Open Problems `task_spatial_decomposition`; α proportional to tissue shares, this study |
| Concentration c | Median over regions of Visium HD neighborhoods of real nuclei, per tissue and number of cells per spot | Visium HD sections of colon, lymph node and mouse brain (Oliveira et al. 2025; 10x Genomics 2026a, 2026b) |
| Cells per spot n | 2, 10 | synthspot; Oliveira et al. 2025; Elosua-Bayes et al. 2021 |
| Depth per cell | colon 174, lymph node 62, brain 121 UMI | Space Ranger metrics of two colon, two lymph node and one brain sample (Oliveira et al. 2025; 10x Genomics 2026a, 2026c, 2026d) |
| Spots per dataset S | 500 | synthspot single-region default (Sang-aram et al. 2024) |

### 3.5.6 Verification of the generator
The generation script included automatic checks and stopped if any of them failed. Before the data were generated, a first check confirmed that the training, held-out and independent donors were different individuals. For every replicate, further checks confirmed that the true proportions summed to one and were zero for the reference types absent from the spots, that all datasets of a condition contained the same spots and genes, that no spot exceeded its target depth, that the permutation of arm C− preserved the column sums of μ, and that μ^P was normalized and carried the calibrated number of markers per type. Before the main run, four additional checks were applied to the first two replicates of each tissue, testing reproducibility, independence between arms, regeneration of the reference of arm P and variation between replicates. Finally, a positive and a negative control compared the correlation of the spots of each arm with those of the anchor, for which the expected order was O above E above C− and O above E′ above C−. All checks and their results are reported in Appendix B.2.

## 3.6 Deconvolution methods
We compared five methods (Table 3.9), selected for their formulations and for their results in independent benchmarks rather than for how often they are used, which need not reflect performance (Crowell et al. 2023). RCTD and cell2location were the two best methods overall in Spotless (Sang-aram et al. 2024), and SpatialDWLS, cell2location and RCTD the three best in the benchmark of Li et al. (2022). The three dedicated methods represent three formulations, a Poisson likelihood with a correction for platform effects (RCTD), a Bayesian negative binomial model of absolute cell abundance (cell2location) and dampened weighted least squares (SpatialDWLS). Two baselines complete the set, non-negative least squares (NNLS) and MuSiC, a method developed for bulk tissue.

In every arm except P (Section 3.4.2), all methods received the same reference, made of at most 1,000 training cells per cell type sampled at random with a fixed seed. The smaller cap limits the cost of the methods that work on dense matrices, and its effect on the profile of each capped type was checked in every tissue (Appendix B.3). The methods were run with their default parameters and built-in filters, or with the settings recommended by their authors, and no parameter was tuned on the simulated data (departures from the defaults in Table 3.9).

The methods do not all estimate the same quantity. RCTD (*Cable et al. 2022*) and SpatialDWLS (*Dong & Yuan 2021*), whose signature is built on expression normalized per cell, estimate the share of UMIs that each cell type contributes to a spot, whereas cell2location (*Kleshchevnikov et al. 2022*), MuSiC (*Wang et al. 2019*) and NNLS, whose profiles are mean counts per cell, estimate the share of cells. A cell type rich in RNA, such as tumor epithelial cells, therefore receives a larger share from the first two methods than from the others (Appendix B.3). The error of every method was computed against the known composition of each spot, the proportion of its cells that belong to each type (Section 3.5.2), and against the share of UMIs in a sensitivity analysis (Section 3.7.2). Because the library sizes are the same in every simulated arm, this difference does not affect the comparison between sources of μ.

**RCTD** (*Cable et al. 2022*) was run with the R package spacexr in full mode, which the authors recommend when a spot may contain three or more cell types, instead of the default doublet mode. Placeholder coordinates were supplied, since full mode does not use positions. RCTD discards spots with fewer than 100 UMI, requires integer counts and at least 25 reference cells per type, and estimates the variance of its platform effect only on spots above `UMI_min_sigma` UMI (300 by default). At the target depths of Table 3.7, spots with two cells in the lymph node and brain fall below this default, so `UMI_min_sigma` was set to 100, the minimum for a spot to be deconvolved, in every condition, as Bilous et al. (2026) did for low-coverage Xenium data.

**cell2location** (*Kleshchevnikov et al. 2022*) estimates a signature for each cell type from the reference with a negative binomial regression that accounts for batch effects. It then uses these signatures to infer the abundance of each cell type in every spot with a Bayesian model that also accounts for differences in detection sensitivity. We used the donor as batch and set the expected number of cells per spot to the true n. The reference model was fitted once per tissue and in every replicate for arm P. We set `detection_alpha` to 200 instead of the current default of 20, following Spotless, which found no difference in performance between the two values (*Sang-aram et al. 2024*). The proportions of each spot were the posterior mean abundances divided by their sum. We preferred the mean to the 5% quantile shown in the tutorial, which represents a lower bound of the abundance, because our error was measured as RMSE. We also kept the mitochondrial genes, which the tutorial removes from real Visium data as largely technical, since in our pseudo-spots they derive from the same profiles or cells as the reference. Given its computational cost, cell2location was run on the first 20 replicates and at ten cells per spot only (Section 3.8.3).

**SpatialDWLS** (*Dong & Yuan 2021*) first identifies the cell types likely to be present in each spot by enrichment of marker genes. It then estimates their proportions by dampened weighted least squares, with gene weights that minimize the relative error and are shared among spots of the same cluster. We ran the standalone package spatialDWLS, which implements the method outside the Giotto framework, with the signature and the clustering settings of the Spotless pipeline (*Sang-aram et al. 2024*). Unlike that pipeline, we built the clustering graph with bluster and igraph instead of Giotto, and computed the principal components on the marker genes and not on the highly variable genes. The expected number of cells per spot (`n_cell`) was set to the true n. The method keeps a cell type in a cluster only when its proportion reaches 1/`n_cell` in at least one spot. With two cells per spot this threshold equals the true proportion of a type, so that whole clusters may return no estimate, as also happens in the Giotto implementation.<!-- Giotto default n_cell = 50 verified 2026-12-29 in the source of runDWLSDeconv (drieslab/Giotto, branches master and suite). PCs on marker genes = our change, see R/deconvolve.R:130-134. Spotless script: subworkflows/deconvolution/spatialdwls/script_nf.R. -->

**MuSiC** (*Wang et al. 2019*) was developed for bulk tissue and estimates the proportions of cells by weighted non-negative least squares. It gives more weight to genes with consistent expression across the subjects of the reference, and for this reason it received the donor label of every reference cell. The reference was the same in every replicate of all arms except P, so we computed the MuSiC basis once per tissue, which gives the same proportions as the full function (Appendix B.3). For arm P, the basis was computed again in every replicate.

**NNLS** served as the simplest baseline. It regressed each spot on the mean count per cell of each reference type under a non-negativity constraint, with the Lawson–Hanson algorithm of the R package nnls (*Lawson & Hanson 1974*), and the coefficients were normalized to proportions.

**Table 3.9.** Deconvolution methods.

| Method | Implementation (version) | Model | Settings that differ from the defaults or depend on the condition | Built-in filter |
|---|---|---|---|---|
| RCTD | spacexr (2.2.1) | Poisson likelihood with platform-effect correction | Full mode; placeholder coordinates; `UMI_min_sigma` = 100 | Spots < 100 UMI; types < 25 cells |
| cell2location | cell2location (0.1.5) | Bayesian negative binomial | `N_cells_per_location` = n; `detection_alpha` = 200 (20 in sensitivity); reference with donor as batch, 250 epochs; mapping 30,000 epochs on all spots; 1,000 posterior samples; proportions from the posterior mean; mitochondrial genes kept | Reference genes (`cell_count_cutoff` = 5, `cell_percentage_cutoff2` = 0.03, `nonz_mean_cutoff` = 1.12) |
| SpatialDWLS | spatialDWLS (0.1.1) | Dampened weighted least squares | `n_cell` = n (50 in sensitivity); top 100 markers per type; signature and clustering of the Spotless pipeline; Leiden clustering (Traag et al. 2019; k = 4 neighbors, 10 principal components of the marker genes, resolution 0.4, 1,000 iterations) with bluster and igraph | None on spots; cell types below 1/`n_cell` in a cluster |
| MuSiC | MuSiC (1.0.0) | Weighted non-negative least squares | Donor labels of the reference; basis computed once per tissue (per replicate for arm P) | Genes with zero mean in the spots |
| NNLS | nnls (1.6) | Non-negative least squares | Coefficients normalized to sum to one | None |

## 3.7 Performance measures

Table 3.10 lists the performance measures of the two aims, their role in the analysis and their settings.

### 3.7.1 Fidelity (Aim 1)
The estimand of Aim 1 is the profile μ_·k of each cell type, which we compared with the profile μ^H_·k of the same type in the donors of the held-out group, the four donors kept out of training in each tissue (Section 3.3.1), estimated as in Section 3.4.1. Fidelity was computed for each arm, tissue and cell type rather than over all cells jointly, because a comparison across all cells can hide differences that concern single cell types, and Crowell et al. (2023) made cluster-level comparisons for the same reason. The profiles of every arm were compared with those of each of the four donors, and those of arm E′ with the other donors of the group (Section 3.4.5 and Table 3.6).

#### 3.7.1.1 Primary measure
The primary measure was the Pearson correlation of the log-profiles over the filtered genes,

$$r_k = \mathrm{cor}\left(\log\left(1 + 10^4\,\mu_{\cdot k}\right),\; \log\left(1 + 10^4\,\mu^{H}_{\cdot k}\right)\right),$$

in which profiles are expressed as counts per 10,000 with a pseudocount of one, the default log-normalization of Seurat (*Stuart et al. 2019*).

Because μ^H is itself estimated from a finite number of cells, even a perfect source cannot reach a correlation of one. We estimated the attainable maximum by a noise ceiling, the expected performance of a perfect model given the noise in the data, a concept used in representational similarity analysis (*Nili et al. 2014*). For each tissue and cell type, the cells of the held-out donor were divided at random into two halves of equal size, the extra cell of an odd count going to one half at random. The correlation r_half between the two half-profiles was computed with the same coefficient and genes. The reliability of the full profile follows from the Spearman–Brown formula (*Spearman 1910; Brown 1910*), and its square root is the noise ceiling,

$$\rho_{\max} = \sqrt{\frac{2\,r_{\mathrm{half}}}{1 + r_{\mathrm{half}}}}.$$

The split was repeated B times and the ceilings were averaged. B was chosen so that the Monte Carlo standard error of the averaged ceiling, SD(ρ_max)/√B, was below 0.005 for every cell type, below the second decimal place at which fidelity is reported. As for the number of replicates (Section 3.8.3), the SD was taken as the upper limit of its 95% confidence interval from a pilot of ten splits, and B = ⌈(SD_upper/0.005)²⌉ with a minimum of ten, computed in each tissue (Appendix B.4).

#### 3.7.1.2 Secondary measures
Two secondary measures described further aspects of fidelity, and arm P was evaluated on distributional properties.

**Overlap of the markers.** For every type, we selected 100 marker genes with the highest log2 fold-change against the mean of the other types as in Spotless (*Sang-aram et al. 2024*), and their overlap between the source and each donor of the held-out group was measured by the Jaccard index, the size of the intersection divided by the size of the union. scDesign3 used 50 markers (*Song et al. 2024*), and in a benchmark of marker selection methods the number of genes, between 5 and 40, had little effect on their ranking (*Pullin & McCarthy 2024*). We therefore also report the index for 10 to 200 markers, as in Koytiger et al. (2025).

**Separability of the cell types.** Separability was measured as in Crowell et al. (2023) by the silhouette width (*Rousseeuw 1987*) of cells grouped by cell type. For each source, we simulated cells with the common noise model (Section 3.5.1). Each cell type received as many cells as in the donor of the held-out group used as reference. The mean silhouette width of each type was then compared with that of the real cells of the same donor. Counts were log-normalized with scuttle, a shifted logarithm that performs as well as or better than more complex transformations (*Ahlmann-Eltze & Huber 2023*), and distances were computed on the first principal components, as in Crowell et al. (2023). The components were based on 2,000 highly variable genes, selected once on the training split with the variance-stabilizing method of Seurat (*Stuart et al. 2019*), so that the held-out data did not influence the choice. This method ranked best overall in a recent benchmark of feature selection, where 2,000 features consistently scored high (*Zappia et al. 2025*), within the range of 1,000 to 5,000 recommended by Luecken & Theis (2019). Because the brain training split does not fit in memory, the selection was reimplemented on per-gene sums accumulated over blocks of cells (Appendix B.3). For arm P, which has no real genes, it was applied to the simulated reference in each repetition (Section 3.4.2).

**Distributions of arm P.** Arm P has no real genes, so its gene-by-gene correlation and marker overlap with the held-out profiles are close to zero by construction. It was therefore evaluated on the separability of its cell types and on the distributions of its gene means and of the fold-changes of its top 100 markers per type, each compared with the donors of the held-out group and with arm E. The distributions were summarized by percentiles and by the two-sample Kolmogorov–Smirnov distance (Table 3.10).

### 3.7.2 Deconvolution error (Aim 2)
The estimand of Aim 2 is the proportion π_sk of cell type k in spot s, which is known for every pseudo-spot (Section 3.5.2).

#### 3.7.2.1 Primary measure
The primary measure was the root mean squared error (RMSE) over spots and reference types. For method m in replicate i, with S spots and K_r cell types in the reference,

$$\mathrm{RMSE}_i = \sqrt{\frac{1}{S K_r}\sum_{s=1}^{S}\sum_{k=1}^{K_r}\left(\hat\pi_{sk} - \pi_{sk}\right)^2},$$

where π_sk = 0 for reference types absent from the spots. The RMSE was computed for every method, arm and condition and for the anchor, and averaged over the n_sim replicates with its Monte Carlo standard error, MCSE = SD_i / √n_sim (*Morris et al. 2019*).

**Error against the share of UMIs.** In the sensitivity analysis on the scale of the method outputs (Section 3.6), the error of RCTD and SpatialDWLS was computed against the share of UMIs of each type in the spot,

$$\pi^{\mathrm{UMI}}_{sk} = \frac{\sum_{c \in s,\, k(c) = k} L_c}{\sum_{c \in s} L_c},$$

and that of cell2location, MuSiC and NNLS against the known composition.

#### 3.7.2.2 Secondary measures
Three secondary measures described further aspects of performance.

**Jensen–Shannon divergence.** The mean Jensen–Shannon divergence (JSD) over spots was computed for method m in replicate i as

$$\mathrm{JSD}_i = \frac{1}{S}\sum_{s=1}^{S} \mathrm{JSD}\left(\hat{\boldsymbol{\pi}}_s,\, \boldsymbol{\pi}_s\right),$$

and averaged over replicates with its MCSE, in the same way as the RMSE.

**Comparison with the null baseline.** The null baseline assigns to every spot the proportion of each cell type in the training split, p_k (Section 3.5.2). The RMSE of each method was divided by that of the null baseline in the same replicate, arm and condition, so that a ratio below one indicates that the method adds information beyond the expected composition. A ratio close to one must be read against its Monte Carlo error, so we also report the paired difference between the two RMSEs within each replicate, with its MCSE. The ratio was averaged over the replicates, which departs from the pre-specified ratio of the two means (Appendix B.5).

**Failure rate.** The failure rate is the fraction of spots on which a method fails within a replicate, with failures defined in Section 3.8.5. It was averaged over replicates with its MCSE and compared with the rate on the anchor, which gives the level of failure expected on real cells.

### 3.7.3 Rankings and their agreement
Within each arm and condition, the five methods were ranked by mean RMSE and, as a secondary analysis, by mean JSD. Agreement between the ranking of an arm and that of the anchor was measured with Kendall's τ, and agreement among the rankings of all arms with Kendall's W. Their MCSEs were estimated by a bootstrap over replicates with 1,000 resamples, more than the 200 usually sufficient for a standard error and enough for percentile intervals (*Efron & Tibshirani 1993*, chapters 6 and 19). With five methods, τ takes eleven values, and a single exchange of two adjacent methods lowers it from 1 to 0.8. The pairwise differences in mean RMSE between methods were therefore reported with their MCSEs, so that exchanges within Monte Carlo error can be identified.

**Table 3.10.** Performance measures.

| Measure | Aim | Role | Settings |
|---|---|---|---|
| Pearson correlation of the log-profiles | 1 | Primary | log(1 + 10⁴ μ) over the filtered genes; per arm, tissue, cell type and held-out donor |
| Spearman correlation of the log-profiles | 1 | Sensitivity | Same genes and scale |
| Jaccard index of the markers | 1 | Secondary | Top 100 genes per type by log2 fold-change; also 10, 20, 50 and 200 |
| Silhouette width | 1 | Secondary | scuttle log-normalization; 2,000 highly variable genes (Seurat `FindVariableFeatures`, `selection.method = "vst"`) from the raw training counts; first 50 principal components (scater); Euclidean distance |
| Noise ceiling | 1 | Upper reference for fidelity | Split-half reliability with the Spearman–Brown formula; B random splits |
| Distributions of gene means and marker fold-changes | 1 | Arm P only | 10th, 50th, 90th, 99th and 99.9th percentiles (gene means on log(1 + 10⁴ μ)); two-sample Kolmogorov–Smirnov distance |
| RMSE | 2 | Primary | Over spots and reference types; mean and MCSE over n_sim replicates |
| Jensen–Shannon divergence | 2 | Secondary | Mean over spots |
| Ratio and paired difference to the null baseline | 2 | Secondary | Per replicate, with MCSE |
| Failure rate | 2 | Secondary | Per replicate, with MCSE (failures defined in Section 3.8.5) |
| Error against the share of UMIs | 2 | Sensitivity | RCTD and SpatialDWLS |
| Kendall's τ and W | 2 | Agreement of rankings | Bootstrap MCSE with 1,000 resamples |

## 3.8 Statistical analysis

### 3.8.1 Hypotheses
Three hypotheses were stated before the study.

**H1.** Among the arms whose genes are real genes, the negative control C− has the lowest fidelity in every tissue, and its ranking of methods differs from that of the anchor. Arm P is excluded from this comparison, because it has no real genes (Section 3.7.1).

**H2.** Arm E′ quantifies the fidelity and the agreement with the anchor ranking attained by a second real donor, and provides the scale on which the other arms are interpreted.

**H3.** The principal hypothesis states that the ranking of methods obtained with arm P differs from the anchor ranking more than the rankings of the reference arms O and E′ do.

### 3.8.2 Decision rules
Rankings were compared pair by pair. A pair of methods changed sign when the difference in their mean RMSE had opposite signs in an arm and in the anchor, so that the arm reversed their order, and both differences exceeded twice their MCSE. A ranking differed from the anchor ranking when at least one pair changed sign. For H3, we counted the sign changes of each arm over all pairs of methods, conditions and tissues. With five methods there are ten pairs at ten cells per spot. At two cells per spot cell2location was not run, which leaves six pairs. H3 was supported if the count of arm P exceeded those of O and E′, which give the background of sign changes expected by chance. Between the source arms E and P, the arm closer to the anchor was the one with the higher τ, and ties were broken by the mean absolute difference in RMSE from the anchor.

### 3.8.3 Number of replicates
We chose the number of replicates to reach a target precision of the key performance measure (*Morris et al. 2019*). Rankings are decided by differences between methods, so the key measure is the paired difference in RMSE between two methods within the same replicate, D_i = RMSE_i(m_1) − RMSE_i(m_2), which under common random numbers varies less than the RMSE of a single method. We set the smallest relevant difference between two methods to δ = 0.02 and required the MCSE of D to satisfy 2 × MCSE ≤ δ/2, so that

$$n_{\mathrm{sim}} = \left(\frac{4\,\mathrm{SD}_{\mathrm{upper}}(D)}{\delta}\right)^2.$$

The SD was estimated in a pilot with ten replicates (Section 3.8.4). With ten replicates, an estimated SD has a relative standard error of about 1/√(2 × 9), or 24%. To avoid too few replicates, we used the upper limit of its 95% confidence interval, SD_upper, which with nine degrees of freedom is about 1.83 times the estimate. We took the largest SD_upper across method pairs, arms and conditions. The rule was applied in each tissue at its Visium HD depth, and the largest number of replicates over the three tissues, n_sim = 118, was used in every tissue. The total computational cost, n_sim × data-generating mechanisms × methods × time per run, was checked against the available resources (Appendix B.4).

**cell2location.** cell2location runs on a GPU, for which a budget of 240 hours was available. Its number of replicates was set by this budget, with a minimum of 20 replicates, below which it was to be run at ten cells per spot only (Appendix B.4). It was therefore run on the first 20 replicates at ten cells per spot, and its paired differences with the other methods were computed on these replicates. At two cells per spot, the rankings include the other four methods. The remaining budget was used for the sensitivity analysis with `detection_alpha` = 20 on the first 14 replicates. These numbers were fixed before any result of cell2location was examined.

**Repetitions in Aim 1.** The profiles of arms E and E′ are computed directly from real cells, so they do not change between repetitions and have no Monte Carlo error. The profiles of arms P and C− are random, because P is simulated and C− permutes the gene labels, and their fidelity was therefore averaged over repetitions. The number of repetitions followed the same rule as the noise ceiling (Section 3.7.1). The SD of each fidelity measure was estimated from ten repetitions, for each cell type and each donor of the held-out group, and replaced by its upper 95% confidence limit. The number of repetitions was ⌈(SD_upper/0.005)²⌉, so that the MCSE of the mean fidelity stays below 0.005. We used the largest value over cell types and measures, with a minimum of ten, in each tissue (Appendix B.4).

### 3.8.4 Pilot study
A pilot study, whose results are not part of the findings, provided the SD for n_sim, the computing time per run, the types of failure, the number of spots, the reuse of anchor cells and the check of seed handling (Section 3.9). It was run in the three tissues, with arms E and C−, the anchor, the four methods that run on a CPU (RCTD, SpatialDWLS, MuSiC and NNLS) and ten replicates for each arm and condition. The pilot used only the training donors, and the held-out group remained unseen until the main study. In each tissue, a pilot held-out donor and a pilot independent donor were sampled from the training donors, and the pilot reference was built from the remaining training donors. The successive pilots and the settings they changed are listed in Appendix B.4.

### 3.8.5 Failures
A failure is a spot that a method discards or cannot process, a run that does not converge, or an estimated composition with missing values, with a proportion below −10⁻⁴ or with proportions whose sum differs from one by more than 10⁻⁴. Values between −10⁻⁴ and zero were treated as numerical zeros, set to zero, and the proportions were rescaled to one. This tolerance was fixed before any result, as the smallest power of ten above the largest numerical residue observed in the pilots (Appendix B.3). Failures were not discarded silently (*Morris et al. 2019*) but counted for every combination of method, arm and condition. Their frequency was reported as the failure rate (Section 3.7.2.2).

**Handling of failed spots.** No method was excluded because of failures. The failure rate differed between arms, so a threshold could exclude a method from some arms but not from others. The rankings of these arms would then contain different methods and could not be compared with Kendall's τ. Excluding a method would also hide its poor performance (*Pawel et al. 2026*). Removing only the failed spots would score each method on a different set of spots, and a method could appear accurate by failing on the most difficult ones. Every failed spot therefore received the estimate of the null baseline (Section 3.7.2), the prediction made without any information on the spot. Each failure thus counts in the RMSE as a spot that the method could not resolve, and all methods are compared on the same spots in every arm.

**Expected error of the null baseline.** Under the composition model of Section 3.5.2, the expected proportion of each cell type in a spot equals its proportion in the training split, p_k. The null baseline predicts this value for every spot. Its error therefore depends only on how much the true proportions vary around p_k from spot to spot. With concentration c and n cells per spot, the expected squared error for type k is

$$\mathrm{E}\left[(\pi_{sk} - p_k)^2\right] = p_k(1 - p_k)\left[\frac{1}{c + 1} + \frac{c}{(c + 1)\,n}\right].$$

This error decreases as the number of cells per spot increases, and increases as c decreases (Appendix B.4).

### 3.8.6 Sensitivity analyses
Five sensitivity analyses tested whether the results depended on choices of the main analysis. In the first four, the RMSE, τ and W were recomputed.

**Common spots.** Methods were compared only on the spots returned by all methods within a replicate. A method that failed on every spot of a replicate was left out of this set, so that the set was not empty.

**`n_cell` of SpatialDWLS.** SpatialDWLS was run with `n_cell` = 50, the default of Giotto, instead of the true number of cells (Section 3.6).

**Error against the share of UMIs.** The error of each method was computed against the quantity that its output represents (Section 3.7.2.1). The number of replicates was set on the main analysis, so this analysis is less precise, and its MCSEs are reported with the results.

**`detection_alpha` of cell2location.** cell2location was run with `detection_alpha` = 20 on the first 14 replicates (Sections 3.6 and 3.8.3).

**Tolerance for numerical residues.** Failure rates were also computed with the original tolerance of 10⁻⁵ (Section 3.8.5).

### 3.8.7 Control analyses
Three control analyses tested whether the study could detect a source without biological content and whether its results could arise from errors in the data.

**Negative control.** Arm C− was expected to give low fidelity and rankings different from the anchor. A ranking unchanged under C− would indicate that the benchmark is insensitive to expression.

**Fidelity above the noise ceiling.** A synthetic arm whose fidelity exceeded the noise ceiling beyond Monte Carlo error was to be examined as a possible error or leakage before the analysis continued. A synthetic arm closer to the held-out donors than E′ was not taken as evidence of leakage, because E′ is not an upper bound on fidelity (Section 3.4.5).

**Provenance of the data.** We checked that no donor of the held-out group occurs in the training split (Section 3.3.1).

## 3.9 Software, code and data availability
**Software.** All analyses were performed in R 4.6.1, and in R 4.6.2 on the computing server. cell2location ran in a separate Python environment created with uv. The versions of the R packages were recorded with renv, and the environment was rebuilt from the lock file on the server. The versions of the Python packages were fixed in a requirements file under version control. Table 3.11 lists the main packages. The selection of highly variable genes by variance stabilization was reimplemented (Section 3.7.1) and checked against Seurat 6.0.0, which is not part of the pipeline.

**Table 3.11.** Main software.

| Package | Version | Use |
|---|---|---|
| glmGamPoi | 1.24.0 | Dispersions of the noise model |
| scran | 1.40.0 | Marker genes |
| scuttle | 1.22.0 | Log-normalization |
| scater | 1.40.2 | Cell filters and principal components |
| bluster, igraph | 1.22.0, 2.3.4 | Spot clustering for SpatialDWLS |
| spacexr | 2.2.1 | RCTD |
| spatialDWLS | 0.1.1 | SpatialDWLS |
| MuSiC | 1.0.0 | MuSiC |
| nnls | 1.6 | NNLS |
| rhdf5 | 2.56.1 | Reading of the count files |
| Python | 3.10.22 | Environment of cell2location |
| cell2location, scvi-tools | 0.1.5, 1.3.3 | cell2location |
| PyTorch, Pyro | 2.14.1, 1.9.0 | Variational inference of cell2location |

**Code.** The pipeline consists of numbered scripts in the `thesis/` folder of the repository `lucavd/2025.geo_spatialtrans`, branch `thesis/expression-sources` (Table 3.12). Shared functions are in the folder `R/`. Automated tests in `tests/` cover the partition, the generator, arms P and O, the dispersion sample, the cell cap for the markers of P, the MuSiC basis and the measures of Aim 1. Data paths are read from an environment variable, so the same scripts run unchanged on a personal computer and on the server. Every figure and table is produced by a script from the stored data.

**Table 3.12.** Scripts and functions of the pipeline.

| File | Step |
|---|---|
| `01_download.R` | Download of the data, recorded in a manifest with URL, size, MD5 checksum and date |
| `02_split.R` | Donor quality control and partition |
| `03_reference.R` | μ of arms E and E′, library sizes, dispersions, method reference and held-out cells |
| `04p_calibrate_p.R` | Calibration of arm P |
| `04_simulate.R` | Pseudo-spots of all arms and of the anchor |
| `05_deconvolve.R` | Deconvolution with the four methods that run on a CPU |
| `05b_diag_rctd_spots.R` | Diagnostic of the spots discarded by RCTD |
| `05c_dwls_ncell50.R` | SpatialDWLS with `n_cell` = 50 (sensitivity analysis) |
| `06_pilot.R`, `06b_pilot_nsim.R`, `06c_pilot_cost.R`, `06d_pilot_residues.R` | Pilot study, number of replicates, computing cost and numerical residues |
| `07_aim1.R` | Fidelity measures of Aim 1 |
| `08_aim2_summary.R` | Performance measures of Aim 2 |
| `08b_null_differences.R` | Ratio and paired difference to the null baseline |
| `08c_rankings.R` | Error of cell2location, rankings, τ, W and sign changes |
| `09a_export_c2l.R`, `09_cell2location.py` | Export of the datasets and references, and runs of cell2location |
| `10_figures.R` | Figures from the summary tables |
| `11_results_numbers.R` | Numbers of the Results that are not in the figure tables |
| `R/read_h5ad.R`, `R/stream_counts.R` | Reading of the count files |
| `R/assign_split.R` | Partition of the donors |
| `R/simulate_spots.R` | Generator of the pseudo-spots |
| `R/arm_p.R` | Arm P |
| `R/deconvolve.R` | Wrappers of the deconvolution methods |
| `R/pilot_metrics.R` | Performance measures |
| `R/aim1.R` | Measures of Aim 1 |
| `R/fig_style.R` | Style of the figures |

**Data.** The downloaded data are not under version control and were never modified. On the server they were downloaded again, and their checksums were compared with the manifest.

**Random seeds.** All random steps used fixed seeds written in the code. The seeds of the donor partition (20261029), of the pilot (20261030 and 20261101) and of the sampling of the method reference and of the cells for φ_g (20261031) were fixed when these steps were run. All later steps used the study seed 42. These steps are the main simulation, the calibration of arm P, the noise ceiling and the bootstrap. The state of the random number generator was stored at the start of each replicate (*Morris et al. 2019*). Parallel processes used independent streams of the L'Ecuyer-CMRG generator derived from the study seed, with a fixed number of workers. In cell2location, the real reference used seed 0 and the reference of arm P seed 1,000 × replicate. Each mapping run used a seed derived from the replicate, the condition and the dataset. The state of the generator was checked after the runs of each method in the pilots, to confirm that no method reset it (Appendix B.2). The simulated datasets, or their seeds and generator states, are stored, so that any replicate can be regenerated.

<!-- References of this chapter moved to references.md, the single list of the thesis (2026-12-30). -->

<!--
Material moved out of Methods in v2.0 (from v1.0), to reuse in the Discussion or in Appendix B. Not thesis text.
- Why one dataset per tissue: platform effects quote (Cable 2022 p. 517); chemistries of Visium (poly(A) 3′ vs CytAssist probes) do not match any reference exactly → absolute errors transfer only partly to real spatial data (Discussion, limits). Source still needed: 10x product documentation on the chemistries (pages seen 2026-10-23 and 2026-10-31: `Visium_HD_Human_Colon_Cancer`, `Visium_HD_Human_Colon_Cancer_P1`, `CytAssist_11mm_FFPE_Human_Colorectal_Cancer`). Also for the Discussion: capture on the slide recovers fewer transcripts per cell than droplet protocols (source needed; removed from Methods §2.5.3).
- Brain nuclei / lymphoid 5′ acceptable because all comparisons are within tissue; between-tissue patterns confound tissue with chemistry and training size (limits).
- Colon MMRp: MMRp vs MMRd differ in T-cell compartment and in 16 of 43 malignant programmes (Pelka 2021); pooling would average two states; MMRp chosen over MMRd for ≥10 donors and more types with ≥50 cells (CELLxGENE metadata 2026-10-27). Colon results describe MMRp tumors, not CRC in general.
- Lymphoid thoracic only: one homogeneous site, more literature for biological checks; lymph nodes at different sites drain different organs.
- Partition by donor vs by cell (Spotless): a cell split ignores donor variability and is optimistic; E′ measures that variability.
- Random selection of the held-out donor: typical donor, not the best sampled one. No rotation of the held-out donor (Steyerberg & Harrell 2016) → results hold for the sampled donors (limit, reduced by the held-out group of 4).
- Closed-set rule: unseen test class = dataset shift (Moreno-Torres 2012) [ref removed from the list on 2026-12-30, not cited in the text: Moreno-Torres JG, et al. A unifying view on dataset shift in classification. *Pattern Recognition* 2012;45:521–530. doi:10.1016/j.patcog.2011.06.019]; Avila Cobos 2020 median RMSE up ≥2-fold in several settings when a type is removed.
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
- Depth limits → Discussion: lymph node value averages two chemistries (probe-based FFPE, fresh-frozen 3′); brain value from a shallow FFPE brain tumor, not healthy cortex; in the cell-rich regions used for c, counts per bin ~1.5× (colon, lymph node) and ~2.8× (brain) the whole-tissue means, so brain depth most uncertain; division by two cells assumes equal UMI per cell; depth confounded with tissue; one HD level preferred because at a standard-Visium level part of the spots stayed below target differently in anchor and arms (source of μ mixed with depth).
- Thinning limit → Discussion: a spot may contain most of one cell and a small part of another; pseudo-spots have no geometry.
- Exact thinning replaced binomial thinning before the main run (binomial matches the target only in expectation; pre-registered depth check failed by chance in the pilot) → Appendix B. Per arm and anchor: spots at target, below target, median depth before thinning → Appendix B / T4. Pilots at 175 UMI per cell: all spots of the three tissues reached the target.
- RCTD 100 UMI minimum vs 124 UMI lymph node target: already in §2.6.
- Generator checks and K1, verbatim → Appendix B (MOVED to appendix_b.md "Verification of the generator" on 2026-12-29; marker-cap check below also moved, to "Cell cap for marker detection"):
  Before the main run, four further checks, specified in advance, are applied to the first two replicates of each tissue. The first replicate generated twice must be identical. Its datasets for the anchor and arms E, C− and O must be unchanged when arms P and E′ are omitted. The reference of arm P regenerated twice from the saved information must be identical, contain the same cells, types and donors as the real reference, and have a mean ratio of total counts to assigned library size within 1% of one. The first two replicates must differ in μ^P, in the counts of arm C− and in the compositions. As a positive and negative control, the mean correlation between corresponding spots of each arm and the anchor is computed on log-normalised counts in the first replicate at 10 cells per spot. The expected order is O above E above C−, and O above E′ above C−; arm P is excluded because its genes have no real counterpart.
  
  The four checks passed in colon and lymph node, and every spot reached the target depth. In the lymph node the control followed the expected order, with mean correlations of 0.375 for O, 0.367 for E, 0.339 for E′ and 0.004 for C−. In the colon it did not. The mean correlations were 0.478 for O, 0.475 for E, 0.478 for E′ and 0.000 for C−, and O did not exceed E′. In 20 further colon replicates, run after this result, O and E′ were indistinguishable at the target depth (mean difference 0.00002, Monte Carlo standard error 0.00014), whereas without thinning O exceeded E and E′ in every replicate (means 0.877, 0.865 and 0.864). At this depth the correlation between two anchors built with different cells was 0.481. The difference between O and E′ increased with sequencing depth (0.0003 at the target depth, 0.0053 at 5,000 UMI per spot and 0.0131 without thinning, 20 further replicates), indicating that the control has little power to separate profiles of real donors at the depth of the study. *[Values of the 20 replicates to be recomputed with the final dispersions by a script of the pipeline; brain results.]*
Material moved out of §2.4 in the Spotless-style rewrite (2026-11-29). Text kept verbatim.
- Marker-detection cap check → Appendix B: "A first cap of 10,000 cells, the default number of cells per type retained in the reference of RCTD (Cable et al. 2022), was checked in the lymph node, which has four types above 10,000 cells and fits in memory, by the Jaccard index between the marker sets obtained with and without the cap, required in advance to be at least 0.9 for every type. The check failed in six of 30 types, with a Jaccard of 0.60 for central memory CD4 T cells, which had four markers in both runs, and between 0.75 and 0.86 in five other types, while the number of markers per type changed by at most eight. As specified in advance, the cap was therefore doubled to 20,000 in every tissue; at 20,000 the Jaccard index was at least 0.9 in 28 of 30 types, 0.75 for central memory CD4 T cells (three markers with the cap, four without) and 0.86 for MAIT cells. MAIT cells were below the cap and entered whole, so the remaining differences arise from the cells of the other types against which each type is tested."
- CD4 T-cell states in arm P → Discussion: "In the lymph node, four of the seven cell types of the pseudo-spots are CD4 T-cell states with three to six markers each, and their separability in P may therefore be higher or lower than in the real cells."
- G may exceed E′ (population average over many donors) → Discussion; already listed above.
-->
