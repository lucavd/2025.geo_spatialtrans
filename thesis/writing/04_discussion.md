# 4. Discussion

Draft started on 2026-11-25. It holds only the limits already written; the rest follows the results.

## 4.1 Limits

### Cell-type proportions in the colon training data

In the colon dataset, 14 of the 16 training donors also contributed a CD45-enriched aliquot, which accounts for 40% of the training cells (29,308 of 73,062). Because the pseudo-spot compositions and the null baseline are based on the training cell-type proportions, immune cells are over-represented in the colon pseudo-spots relative to the unsorted aliquots. Among the six spot types, tumour epithelial cells are 52% instead of 65%, macrophages 10% instead of 6% and plasma cells 7% instead of 4%. The expression profiles are estimated within cell types, and every arm and the anchor share the same compositions, so this shift affects how closely the spots resemble the tissue but not the comparison between sources.

*[Numbers from `colon_cells.csv.gz` (`scripts/02_split.R`) and `colon_main.rds` (`scripts/03_reference.R`), computed on 2026-11-25; CD45 enrichment in Pelka et al. 2021, doi:10.1016/j.cell.2021.08.003, Methods.]*

### Generative profiles from public archives

The comparison did not include profiles from generative models trained on public archives of transcriptomic data, the most recent of the sources described in Section 1.6. The protocol planned to include GEM-1 (Koytiger et al. 2025), whose single-cell model returns mean expression profiles for a specified tissue and cell type, provided that its provider gave written permission to publish the results. This permission, requested on 15 October 2026 and solicited on 27 October 2026, was not received, and the arm was therefore excluded before any of its results were examined. As a consequence, the study cannot establish whether profiles learned from large archives, which do not depend on the training donors, behave more like the empirical or like the parametric profiles.

*[Source: DECISIONS 2026-10-30 (entry condition) and 2026-12-02 (exclusion, approved by Luca 2026-12-06).]*

## 4.2 Separability of cell types in simulated data

The separability of cell types illustrates why a single property of simulated data cannot establish its realism. Cells drawn from the negative control were more clearly separated than the real cells of the held-out donors in every tissue, although their profiles carried no biological information. Real cell types share most of their transcriptome, so that related populations such as the CD4 T-cell states of the lymph node or the cortical neuron subclasses lie close to each other, and the permutation of gene labels turned each profile into a vector unrelated to the others. This agrees with the observation of Crowell et al. (2023) that simulators reproduce the structure within groups of cells better than the relations between them, with the consequence that clustering methods appeared more accurate on simulated than on real data. The silhouette width rewards compact and well separated groups (Rautenstrauch & Ohler 2025), and it therefore scores the loss of shared structure as an improvement. Arm P showed the opposite pattern, with types less separated than in the real data, which indicates that its markers, drawn at random among the genes, distinguish the types less than the real markers do.

*[Numbers in Results §3.1.3 (silhouette and between-type correlation of the E and C− profiles, `scripts/11_results_numbers.R`). Crowell et al. 2023: Results, silhouette width among the worst reproduced summaries (Fig. 2) and F1 scores of clustering consistently higher on simulated data (Fig. 4a–b), checked in the full text 2026-12-14. Rautenstrauch & Ohler 2025: Main text and Fig. 1 legend, preference of the silhouette for compact, spherical, well separated clusters, checked in the full text on PMC 2026-12-14; their critique concerns integration benchmarks, cited here only for the behaviour of the metric. Section order to decide: 4.2 follows the limits for now.]*

## References

Crowell HL, Morillo Leonardo SX, Soneson C, Robinson MD. The shaky foundations of simulating single-cell RNA sequencing data. *Genome Biology* 2023;24:62. doi:10.1186/s13059-023-02904-1

Rautenstrauch P, Ohler U. Shortcomings of silhouette in single-cell integration benchmarking. *Nature Biotechnology* 2026;44:954–958 (published online 30 July 2025). doi:10.1038/s41587-025-02743-4
