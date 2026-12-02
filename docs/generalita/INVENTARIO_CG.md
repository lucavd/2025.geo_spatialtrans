---
type: Facts
title: "Inventario per la prova sul colon: codice congelato e dati del colon"
description: "Due ricognizioni in sola lettura (2026-12-02, conferma 4): quali pezzi della catena congelata girano sul colon, con quali sostituzioni; dati, versioni di Space Ranger, riferimento Flex, contatore dei dati di verifica, aree archiviate."
status: draft
generated: { by: geo-agent/progetto-master, at: 2026-12-02T11:30:00+01:00 }
sources:
  - { id: cf, path: docs/conferma/REGOLA_CF.md }
  - { id: fattib, path: docs/riesame/FATTI_B.md }
---
# Sintesi

Due sotto-agenti, sola lettura, nessuna espressione del colon letta oltre a intestazioni e metadati. Ogni riga cita il file. Limiti dichiarati dai sotto-agenti: lettura statica (grep) degli script del simulatore, non riga per riga; versione di Space Ranger di P1, P5 e polmone dal manifesto di download; md5 non ricalcolati, letti dai registri.

Conteggi del Flex per Level1 e paziente (QCFilter = Keep, letti dai metadati il 2026-12-02): pazienti senza Visium HD (P3CRC + P3NAT + P4CRC) B cells 13638, Endothelial 3129, Fibroblast 11329, Intestinal Epithelial 9707, Myeloid 10925, Neuronal 1446, Smooth Muscle 17068, T cells 13559, Tumor 33554. Profilo intorno al nucleo del polmone (`CF_run/C1/params/nuc_profile_{tumour,stroma}.json`): chiavi rings, edges_um, w, frac_bins, per_area_w, tissue, source; per tessuto, non per tipo.

Discrepanza trovata: DEC-093 R-8 scrive 18 107 geni comuni fra Space Ranger 3.0.0 e 4.0.1; dai file features.tsv risultano 18 024 (fonte di 18 107 non trovata). Non tocca questa prova, che usa solo sezioni 3.0.0 (18 085 geni identici).

# Rapporti (in inglese, come restituiti)

## Code inventory
CODE PORTABILITY OF THE FROZEN MAIN CHAIN TO COLON (P1, P2, P5): read-only audit. Repo ~/2025.geo_spatialtrans, branch riesame @16c7ae1.

1. Entry point. docs/conferma/REGOLA_CF.md:34-35 lists the frozen files and says only area lists, output roots and the half-guard may change. The rule also requires a fixed path to become an env var whose default is today's value. tools/conferma/CF_run.sh and CF_*.py are thin wrappers around tools/sonda/*. They work by overriding module attributes at runtime (CF_common.py: patch_S3_common, patch_C3). They are lung-specific throughout: SEC_OF H2/H1/X1, hold-half guard, H1/X1 homology in CF_areas.py, U/C/A5 chains. A colon test needs a new wrapper in the same style. The frozen files themselves do not need edits.

2. Main chain (S3_chain.sh -> F3.1_b2c.py -> F3.1_rctd.R -> S3_measures.py/F3_3_common.py). The code does not depend on any cell-type vocabulary. Cell types come only from markers_<A>.csv in $S3_REF; the only hard-coded HLCA labels are in S3_reference.py (grep). Inputs: env S3_ROOT and S3_REF, plus a jobs TSV. The archetype literal "L" is fixed in S3_chain.sh:16-20, so a substitute reference must use the ref_L_* / markers_L.csv file names.
   The lung content is the HLCA reference itself (/mnt/micron/geo_spatialtrans/S3_sonda/ref; ref_L.json types_ref). It has 11 ann_level_2 lung types: Airway epithelium, Alveolar epithelium, Blood vessels, Fibroblast lineage, Hematopoietic stem cells, Lymphatic EC, Lymphoid, Mesothelium, Myeloid, Smooth muscle, Submucosal Gland. It has no colon epithelium. The M-3 'foreign marker' sets are the top-50 HLCA markers per type (S3_reference.py:5, markers_L.csv); M-5 and M-6 also use HLCA types.
   Gene universe: 17,015 of 17,015 HLCA reference genes are present in colon SR 3.0.0 sections. In P2 SR 4.0.1 the count is 16,983 (computed from h5 headers).
   Verdict: the chain runs on colon technically. Keeping HLCA is a scientific decision for the PI.

3. Space Ranger and genes. H1, H2, P1, P5 and the P2 bridge (data_bridge/CRC_P2_SR300) are all spaceranger-3.0.0 with 18,085 features in identical order. P2 in data_real is spaceranger-4.0.1 with 18,132 features, and that copy was used by the archived chain (F3.1 ref n_genes 18132). Pixel size is read from scalefactors: 0.2737-0.2739 um/px on colon, 0.2738 on lung. There is no hard-coded pixel size.
   Recommendation: use the SR 3.0.0 P2 bridge. The simulator asserts genes.tsv == parameter genes (S4_sim_arms.py:144, C3_sim_sub.py:66, S3_sim_B.py:20), so it needs the 18,085 list. The E score also stays identical, because KRT18 is absent from SR 3.0.0 in both lung and colon (results/sonda/S3/areas_H2.json missing_E) but present in SR 4.0.1.
   Catch: the bridge folder has no *_tissue_image.btf. The image in data_real has the same md5 (results/F3.2/F3.2_bridge_image_md5.csv). Its 3.0.0 raw matrix lacks some bins (tools/F3.2_bridge.py:4); S3_export already counts missing bins as zero.

4. Paths. S3_common.py:7 maps SEC to data_lung/{H1,H2}/visium. bdir() expects <SEC>/binned/binned_outputs/square_*, but colon uses binned_outputs_x/binned_outputs. image() globs a btf inside SEC. guard() always enforces x < m-50. S3_export.py:15 has ARM={"H2":"V","H1":"T"}. T has two sections (P1, P5), so unit names collide unless each gets its own S3_ROOT or an exec-replace like CF_export.py:47-49.
   S3_areas.py has three problems:
   - It keeps only candidates with x0 < m-50-side (left half) and calls C.guard unconditionally.
   - It writes to the fixed path results/sonda/S3 (:11), which would overwrite lung dev results.
   - It uses the 1000->750 relaxation ladder; the CF rule used 750 only (REGOLA_CF:39a).
   Its E/S lists are generic epithelium/stroma markers (S3_areas.py:9), not lung-specific. Agent remark, not from the repo: KRT7 is usually negative in CRC; it is one of 5 summed genes.

5. Simulator (S3_Bparams, S3_sim_B, C1_params, C3_sim_sub + S4/S6/C1_sim_nuc). Changes are path-only, through env vars (S3_ROOT, S3_BPAR, C1_ROOT, C3_ROOT) and the CF_common.patch_C3 overrides. Unit directory names are hard-coded "H2_<tissue>_<k>"; P2 can reuse them as aliases.
   Side effects:
   - S6_sim_types.py:21-22 reads the lung registration results/sonda/S3b/overlap.json at import time. Only the YH1 arm uses it, so this is harmless.
   - S3_Bparams writes results/sonda/S3/B_params.json; CF_export.py:30-32 shows how to redirect it.
   - C1_params creates results/costruzione/C1 when imported.
   Ysub is not purely parametric: it reads real cells from the next V area and their transferred types (C3_sim_sub.py:37, S6_sim_types.py:55).
   The 'lung parameters as-is' arm has no frozen driver. Parameter files exist in two copies: CF_run/{B,C1/params,params/sub_0..9} (confirmation) and S3_sonda/B, C1_costr/params, C3_costr/params (dev). Three things must be decided: which copy to use, how lung unit i maps to colon unit i for sub_i.npz, and the type vocabulary. Lung types are HLCA, so this arm only works if the colon chain also uses HLCA.

6. Metric and h. S3c_D.py runs as-is, with constraints:
   - load() asserts arms V, T, P, B, B0, B1 with 5 areas each (S3c_D.py:38-40), so the permuted P arm is mandatory.
   - T may have 10 rows: P1 and P5 are averaged per area index k and paired to P2 area k. That pairing is arbitrary across patients.
   - Extra arms are added with S6_D.add, as in CF_D.py:19.
   S3b_h.py runs as-is with kappa=1, using bootstrap percentile limits. Its MAP tumour->A2, stroma->A3 are colon archetype codes from R7; the kappa file is read but kappa is not used.

7. Archived colon chain (riesame B, commit 0be3df1, 2026-11-20). It is an OLDER chain and shares only F3.1_b2c.py, F3.1_rctd.R and the F3_3_common measures. The differences:

| Component | Archived colon chain | Frozen lung chain |
|---|---|---|
| Driver | tools/riesame_panel_run.sh (+ riesame_panel_restrict/measures/table) | S3_chain.sh |
| Genes | restricted to the 18,024 common genes | full feature list |
| RCTD reference / M-3 markers | /mnt/micron/geo_spatialtrans/F3.1/main/ref, per tissue: A2 = epiteliale, fibroblasti; A3 = endoteliale, epiteliale, fibroblasti, immunitario. Built from the colon P2 Visium nuclei of the 5 calibration areas with R6 labels (tools/F3.1_reference.py) | HLCA (section 2) |
| Nuclei | Cellpose RGB, R6 (F3.1_export_real.py:4) | StarDist |
| Areas | manually annotated 1000 um R2 ROIs (results/R2/R2_rois_checked.csv); T = F3.3 verification areas (tools/F3.2_areas.py) | S3 E/S score r |
| h | tools/riesame_B_h.py with kappa_boot from R7: A2 1.655-1.666, A3 2.817-3.193 (results/riesame/B_h_panel.csv); corrected limits | kappa = 1 |
| D | tools/riesame_D.py: unpaired, parametric t bootstrap, pooled SD; T_P1 2.007 and T_P5 2.431, combined T 2.229 | paired S3c_D |

   B_D_common.json was produced by tools/riesame_D.py on results/riesame/B_area_values.csv with B_h_panel.csv. The archived floor (7.77) and ceiling (2.23) are not comparable with a kappa=1, paired, HLCA rerun.

8. Run time (provisional). HLCA-only chain units: V 10 + T 20 (P1+P5) + P 10 + B 20 (2 seeds) + Ysub 10 + lung arm 10 = 80.
   Measured per-unit chain time in the confirmation run: means of 2579-3767 s (logs/driver.log; runs/*/chain_times.tsv). That run had HLCA and U in parallel at 10+10 workers. REGOLA_C3.md:93 gives 22-34 min per unit. The archived colon RCTD took 660-740 s with 2-4 types (results/riesame/B_timings.csv); HLCA has 11.
   At 20 workers: 4 waves, about 1.5-4.2 h, central about 3.5 h. Add export plus StarDist (≤0.5 h; StarDist about 4 s per area), simulations (<2 min) and tables/h/metric (about 2 min). Total about 2-5 h. Building a substitute reference is not measured.
-- items --
* CF_run.sh / CF_common.py / CF_D.py / CF_areas.py (confirmation drivers) | NEEDS-SUBSTITUTION | Lung-specific wrappers: SEC_OF {V,P,B,Ysub:H2, T:H1, X1}, hold-half guard x>m+50, REF_L/REF_U, U/C/A5 chains, H_DEV=results/sonda/S3b/h.csv, CF_areas H1/X1 homology via overlap.json/orient_X1.json. A new colon wrapper in the same override style is needed (frozen files untouched). | tools/conferma/CF_common.py:9-31,70-85; CF_areas.py:18-24; CF_D.py:14; CF_run.sh:21,31-36
* S3_chain.sh + C5_full_chain.sh | RUNS-AS-IS | Env S3_ROOT, S3_REF (defaults S3_sonda, S3_sonda/ref); jobs TSV; archetype literal 'L' passed to b2c/RCTD/measures (substitute ref must keep file names ref_L_*, markers_L.csv); W capped 20; thermal guard in C5_full_chain.sh. | tools/sonda/S3_chain.sh:8-20; tools/sonda/C5_full_chain.sh:6-7
* S3_common.py (section paths, guard) | PATH-ONLY | SEC only H1/H2 -> data_lung/<s>/visium; bdir = <SEC>/binned/binned_outputs/square_* (colon layout: binned_outputs_x/binned_outputs); image() globs *_tissue_image.btf in SEC (P2 SR3.0.0 bridge has no btf; identical md5 btf in data_real); guard() hard x<m-50; areas via env S3_AREAS_<sec>; S3_NOGUARD env. Pixel size read from scalefactors (colon 0.2737-0.2739, lung 0.2738). | tools/sonda/S3_common.py:6-14,20-22,62-67; results/F3.2/F3.2_bridge_image_md5.csv
* Area selection S3_areas.py ('Aree' rule, score r from E and S) | PATH-ONLY (+ design decision) | E=[EPCAM,KRT8,KRT18,KRT19,KRT7,CDH1], S=[COL1A1,COL1A2,COL3A1,DCN,LUM,COL6A3]: generic, not lung-specific. KRT18 is absent in SR3.0.0 (lung and colon) but present in P2 SR4.0.1, so use SR3.0.0 for an identical E set. Candidates restricted to x0 < m-50-side (left half) and C.guard unconditional; output path hard-coded to results/sonda/S3 (would overwrite lung dev files); ladder 1000->750 vs CF 750-only. CF_areas.py is unusable (H1/X1 homology). No homology between P2 and P1/P5: T areas are chosen independently. | tools/sonda/S3_areas.py:9-11,24-26,37; results/sonda/S3/areas_H2.json (missing_E); docs/conferma/REGOLA_CF.md:39
* S3_export.py (crop/export/perm) + S3_stardist.py | PATH-ONLY | ARM={'H2':'V','H1':'T'} hard-coded; T = two sections (P1, P5) so unit names collide unless separate S3_ROOT per section or an exec-replace as in CF_export xv. Reads raw_feature_bc_matrix.h5 (SR3.0.0 P2 raw lacks some bins -> zero by design), filtered features, tissue_positions, scalefactors, btf. Perm arm (P) needed by S3c_D. StarDist 2D_versatile_he, S3_ROOT env, generic H&E model: as-is. | tools/sonda/S3_export.py:1-9,15,35-48; tools/sonda/S3_stardist.py:7-17; tools/F3.2_bridge.py:4; tools/conferma/CF_export.py:47-49
* bin2cell F3.1_b2c.py and RCTD F3.1_rctd.R | RUNS-AS-IS | Positional args (area_dir, ref_dir, archetype, side). bin2cell 0.3.5 destripe + expand_labels 2 bins; RCTD doublet, seed 20261118, UMI_min 20, CELL_MIN_INSTANCE 25, max_cores 1; .libPaths relative renv. RCTD uses ref genes common with the area. | tools/F3.1_b2c.py:2-15; tools/F3.1_rctd.R:2-7,13-15,30-32
* RCTD reference HLCA (S3_REF) and M-3 marker sets (markers_L.csv) | NEEDS-SUBSTITUTION (PI decision; runs technically as-is) | HLCA core ann_level_2, 11 lung types (Airway epithelium, Alveolar epithelium, Blood vessels, Fibroblast lineage, Hematopoietic stem cells, Lymphatic EC, Lymphoid, Mesothelium, Myeloid, Smooth muscle, Submucosal Gland), no colon epithelium; M-3 markers = top 50 per HLCA type (lfc vs other types, mean>=1 CP10k). Ref genes present: 17,015/17,015 in colon SR3.0.0, 16,983 in P2 SR4.0.1. S3_reference.py is HLCA-specific (tissue!='nose', asserts H1==H2 features), so a colon reference needs a new builder. Substituting breaks the lung-parameter arm vocabulary. | /mnt/micron/geo_spatialtrans/S3_sonda/ref/ref_L.json (types_ref, n_genes_common=17015); tools/sonda/S3_reference.py:1-11,49-56
* Measures M-1..M-6: S3_measures.py + F3_3_common.py; S3_table.py | RUNS-AS-IS | Vocabulary-agnostic: types from markers file; no hard-coded HLCA labels (grep of all main-chain scripts: only S3_reference.py). L.REF overridden by S3_REF. S3_table args; unit names must end _(tumour|stroma)_k for the S3c_D regex. | tools/sonda/S3_measures.py:8-13; tools/F3_3_common.py:10,32-44,65-106; tools/sonda/S3_table.py:5-16; tools/sonda/S3c_D.py:25
* S3_Bparams.py + S3_sim_B.py (trivial arm B) | PATH-ONLY | Reads $S3_ROOT/runs/V/H2_<tissue>_<k> (prefix hard-coded); writes $S3_ROOT/B and results/sonda/S3/B_params.json via C.REPO (redirect as CF_export bparams). Types = transferred labels (reference vocabulary). Seeds default_rng([20261125,i,k]). Gene assertion genes.tsv == params genes. | tools/sonda/S3_Bparams.py:9-15,36-39; tools/sonda/S3_sim_B.py:12-20; tools/conferma/CF_export.py:30-32
* S3b_h.py (h) | RUNS-AS-IS | kappa=1, cv_factor=1, bootstrap percentile lo_boot/hi_boot, default_rng([20261115,i,j]), i=1 tumour (A2), 2 stroma (A3); requires exactly 5 V areas per tissue. Calls S2_5_common.corrected_interval, which reads results/R7/coverage/R7_kappa_final_v4.csv (colon kappa) but kappa is not used. | tools/sonda/S3b_h.py:1-17; tools/S2_5_common.py:6,38-50
* C1_params.py (UMI profile around nucleus, rings) | PATH-ONLY | EDGES=[0.1,2.9,4.5,6.5,10.0] um, rings nuc/d2/d4/d6/d10/far: generic. Use via CF_sim nucprof with pattern RT['V']/runs/V/H2_{t}_{k}; C1_ROOT env; import side effect makedirs results/costruzione/C1 (relative) and C1_ROOT/params. | tools/sonda/C1_params.py:12-14,29-35; tools/conferma/CF_sim.py:28-33
* Simulator Ysub: C3_sim_sub.py + S4_sim_arms.py + S6_sim_types.py + C1_sim_nuc.py | PATH-ONLY | Roots via env (S3_BPAR, C1_ROOT, C3_ROOT, S6_ROOT) and attribute overrides (S4_sim_arms.S3 fixed at :29), as CF_common.patch_C3. Unit names H2_<t>_<k>_k0. S6 reads lung results/sonda/S3b/overlap.json at import (YH1 only; harmless). Types come from the real next V area (k mod 5 + 1) with transferred labels. Gene-order asserts need SR3.0.0 exports (18,085 identical order); P2 SR4.0.1 (18,132) would fail. | tools/sonda/C3_sim_sub.py:21-23,37,66,102,109; tools/sonda/S4_sim_arms.py:29-30,140-154; tools/sonda/S6_sim_types.py:17-22,55; tools/sonda/C1_sim_nuc.py:19,37-40; tools/conferma/CF_common.py:patch_C3
* Arm 'lung parameters as-is' | NEEDS-SUBSTITUTION | No frozen driver. Parameter files exist: CF_run/B/params_{tumour,stroma}.npz+json, CF_run/C1/params/nuc_profile_*.json, CF_run/params/sub_0..9 (confirmation); S3_sonda/B, C1_costr/params, C3_costr/params/sub_0..9 (dev). Must define which set, the lung-unit -> colon-unit mapping for sub_i (load_sub(i)), and type vocabulary: lung types are HLCA, so this arm requires the colon chain to keep HLCA. Unmatched types fall back to a fallback profile (behaviour not verified). | ls /mnt/micron/geo_spatialtrans/CF_run/{B,C1/params,params}, S3_sonda/B, C1_costr/params, C3_costr/params; tools/sonda/C3_sim_sub.py:102; tools/sonda/S4_sim_arms.py:133,154
* Metric S3c_D.py | RUNS-AS-IS (with constraints) | Paired estimator, B=2000, seed 20261123, f=sqrt(n/(n-1)) t/1.96 (1.584). load() asserts arms V,T,P,B,B0,B1 each 5 areas, rows 5 or 10: P arm mandatory; T=P1+P5 allowed (10 rows) and averaged per area index k, paired to P2 area k (arbitrary pairing across patients). Extra arms via S6_D.add (CF_D.py:19). C-2 gate reads results/riesame (--skip-c2 available). | tools/sonda/S3c_D.py:1-18,25-41,160-182; tools/conferma/CF_D.py:15-19
* Space Ranger version / gene universe | PATH-ONLY | H1, H2, P1, P5, P2 bridge: spaceranger-3.0.0, 18,085 features, identical order. P2 data_real: spaceranger-4.0.1, 18,132 features (18,024 common). Use data_bridge/CRC_P2_SR300 plus the btf from data_real (same md5). SR3 vs SR4 UMI difference about +0.9% (F3.2 P-1). | h5 attrs software_version and matrix/features read 2026-12-02; results/F3.2/F3.2_bridge_predictions.csv; results/F3.2/F3.2_bridge_image_md5.csv
* Archived colon chain (riesame B, 0be3df1, 2026-11-20) | OLDER CHAIN (not the S3 chain) | Driver tools/riesame_panel_run.sh (restrict to 18,024 common genes -> F3.1_b2c.py -> F3.1_rctd.R -> riesame_panel_measures.py with F3_3_common). RCTD ref /mnt/micron/geo_spatialtrans/F3.1/main/ref per tissue (A2: epiteliale, fibroblasti; A3: endoteliale, epiteliale, fibroblasti, immunitario), built from P2 SR4.0.1 calibration-area nuclei with R6 labels (tools/F3.1_reference.py); M-3 = markers_A2/A3 top 50. Nuclei Cellpose RGB (R6). V areas = manual R2 ROIs, 1000 um; T = F3.3 verification areas on P1, P5 (F3.2_areas.py). h = riesame_B_h.py with R7 kappa (A2 1.655-1.666, A3 2.817-3.193). D = tools/riesame_D.py (unpaired, parametric t bootstrap) -> results/riesame/B_D_common.json (T 2.229, T_P1 2.007, T_P5 2.431, B 7.770, S 7.832). | tools/riesame_panel_run.sh:1-30; tools/riesame_B_run.sh; tools/riesame_B_h.py:1-30; tools/riesame_D.py:1-12; docs/riesame/REGOLA_B.md; /mnt/micron/geo_spatialtrans/F3.1/main/ref/ref_A2.json, ref_A3.json; tools/F3.1_export_real.py:1-5; results/riesame/B_h_panel.csv
* Run-time estimate (3 arms x 10 areas + V, T, P) | PROVISIONAL | 80 HLCA chain units (V10, T20, P10, B20, Ysub10, lung-arm10). Per unit measured 2579-3767 s mean by arm in the confirmation run (HLCA+U in parallel, 10+10 workers); REGOLA_C3 22-34 min; colon archived RCTD 660-740 s with 2-4 types. At 20 workers: 4 waves = 1.5-4.2 h (central about 3.5 h); plus export/StarDist <=0.5 h, sims <2 min (Ysub 3.3 s/unit, B about 2 s/unit), tables+metric about 2 min. Total about 2-5 h; reference build not included. | /mnt/micron/geo_spatialtrans/CF_run/logs/driver.log; CF_run/runs/*/*/chain_times.tsv; CF_run/logs/sim.log, simB.log; docs/costruzione/REGOLA_C3.md:93; results/riesame/B_timings.csv

## Colon data
COLON CRC DATA AND REFERENCE INVENTORY (read-only; repo ~/2025.geo_spatialtrans @ riesame 16c7ae1; host ssh:lesexp-ts)

(1) DATA ON DISK. All five colon sections and both lung sections have Space Ranger 2 um square outputs (square_002um/filtered_feature_bc_matrix[.h5], spatial/tissue_positions.parquet, spatial/scalefactors_json.json), checked with find.
- P2, calibration (V): /mnt/micron/geo_spatialtrans/data_real/Visium_HD_Human_Colon_Cancer, Space Ranger 4.0.1 (web_summary 'spaceranger-4.0.1'; data/real/README.md:12-13). H&E Visium_HD_Human_Colon_Cancer_tissue_image.btf (48740 x 75250 x 3 px, 11.1 GB). microns_per_pixel 0.273701. 18,132 genes; 8,176,117 filtered 2 um bins. md5: 38/38 files recomputed and equal to the 10x-published md5 (data/real/README.md:43; data/real/checksums.md5:7-14).
- P2, same block re-run with SR 3.0.0 ('bridge'): /mnt/micron/geo_spatialtrans/data_bridge/CRC_P2_SR300. Contains binned_outputs, spatial, metrics, web_summary but no H&E. The 4.0.1 btf has the same published md5 (83bea5bc...) on the 3.0.0 page and on the 4.0.1 page (data/real/inventory/files_10x_pages_2026-09-18.csv:275,579). 18,085 genes, with gene IDs identical to P1. 8,731,400 filtered 2 um bins. microns_per_pixel 0.273892. Published md5 matched (data/holdout/F3.2_download_status.csv, CRC_P2_SR300 rows).
- P1 (T): /mnt/micron/geo_spatialtrans/data_holdout/CRC_P1_SR300, SR 3.0.0 (data/holdout/F3.2_download_manifest.csv:2-6). H&E Visium_HD_Human_Colon_Cancer_P1_tissue_image.btf (58791 x 71106 x 3). mpp 0.273808. 18,085 genes; 8,115,564 bins.
- P5 (T): /mnt/micron/geo_spatialtrans/data_holdout/CRC_P5_SR300, SR 3.0.0 (manifest:7-11). btf 64370 x 72897 x 3. mpp 0.273693. 18,085 genes; 8,665,632 bins.
- md5 for P1/P5: 10x published no md5 (md5_published is empty). Integrity was checked against the multipart ETag, all files status OK (F3.2_download_status.csv:2-11).
- P1, P5 and the 6.5 mm section are not listed in data/real/README.md, which covers only data_real.
- 6.5 mm CRC: /mnt/micron/geo_spatialtrans/data_holdout/CRC_6p5mm_SR410, SR 4.1.0 (web_summary 'Pipeline Version 4.1.0'; manifest:12-19). btf 43603 x 53020 x 3. mpp 0.273779. 18,085 genes; 9,393,726 bins. Published md5 matched. DEC-093 R-8 calls it a "paziente incerto" (uncertain patient) (docs/decisions/DEC-093.md:46).
- Lung (frozen chain): /mnt/micron/geo_spatialtrans/data_lung/H1 and H2/visium. SR 3.0.0 (data/real/inventory/datasets_10x_pages_2026-09-18.csv:32,34). btf 43630 x 25625 (H1) and 43266 x 25078 (H2). mpp 0.273755 and 0.273812. 18,085 genes each, with IDs identical to P1/P5/6.5 mm.
- Lung vs colon file layout: lung binned outputs are under H*/visium/binned/binned_outputs/square_002um; colon ones are under binned_outputs_x/binned_outputs/square_002um. The lung folders have no CytAssist image.tif, no web_summary and no segmented outputs. Lung md5: 9 OK lines in /mnt/micron/geo_spatialtrans/S3_sonda/md5_recheck_H.txt.
- Version match: P1, P5, the P2 bridge and lung are all SR 3.0.0. The archived P2 used in V is SR 4.0.1, and 6.5 mm is 4.1.0.
- The 3.0.0 vs 4.0.1 bridge test on P2 (CP-2, P-1a..f) confirmed 6/6 predictions. 3.0.0 gives about 0.9 % more UMI and genes per bin (docs/steps/F3.2.md:156).

(2) RCTD REFERENCE OF THE ARCHIVED COLON CHAIN. No external single-cell reference was used. Arms B/V/T/S were run with RCTD from tools/F3.1_rctd.R using the F3.1 reference /mnt/micron/geo_spatialtrans/F3.1/main/ref (docs/riesame/DECISIONI_B.md:24, C-2). That reference is built by tools/F3.1_reference.py:1-12 from true Visium HD nuclei of the 5 P2 (SR 4.0.1) areas, labelled with the R6 labels.
- ref_A2.json: 2 types (epiteliale, fibroblasti); n_ref 6,000 (pool 29,892); 18,132 genes.
- ref_A3.json: 4 types (endoteliale, epiteliale, fibroblasti, immunitario); n_ref 10,729 (pool 21,241).
- Transferred labels use the same reference (DECISIONI_B.md:26, C-4).
- A 10x Chromium Flex CRC reference (Oliveira 2025, same patients) IS on disk: /mnt/micron/geo_spatialtrans/S2.2/atlas/crc/.
  - crc_count_filtered_feature_bc_matrix.h5 is 18,082 genes x 279,609 cells.
  - SingleCell_MetaData.csv.gz has columns Barcode, Patient, BC, QCFilter, Level1, Level2, UMAP1, UMAP2.
  - Patients: P1CRC, P2CRC, P3CRC, P4CRC, P5CRC, P2NAT, P3NAT, P5NAT. QCFilter=Keep gives 260,506 cells, of which P1CRC 18,856, P2CRC 35,673 and P5CRC 23,823.
  - Level1 (Keep): Tumor 63,900; Smooth Muscle 41,185; B cells 33,438; Fibroblast 30,681; T cells 29,364; Myeloid 25,002; Intestinal Epithelial 24,699; Endothelial 7,916; Neuronal 4,321. Level2 has 243 Level1 x Level2 pairs, including mixed ones (e.g. Level1 'B cells' with Level2 'Tumor I'). Level1 can separate tumour from stroma.
  - Source URLs are in tools/S2.2_atlas_fetch.sh:10-13.
  - The only processed use is S2.2 (profile contest): P2CRC, Keep, Level1 mapped to preset types, 34,428 cells (/mnt/micron/geo_spatialtrans/S2.2/atlas/crc_cells.parquet; tools/S2.2_atlas_prep.py:3,13,27). It was never used for RCTD in the colon chain.
- Lung chain reference, for comparison: HLCA core ann_level_2, n_ref 27,066, 17,015 genes (/mnt/micron/geo_spatialtrans/S3_sonda/ref/ref_L.json; tools/sonda/S3_reference.py:1-7).

(3) PRIOR READS (data/holdout/HOLDOUT_LOG.tsv, 3 rows)
- 2026-11-18 F3.2: identity only; reads_count_after = 0.
- 2026-11-19 F3.3: L2 includes CRC_P1_SR300, CRC_P5_SR300 and CRC_6p5mm_SR410; counter = 1.
- 2026-11-20 riesame B: same three sets, tumour and stroma only, 18,024 genes; counter = 2.
- change_judged reads 'nessuno' (none) in all rows, but the counter was incremented at each read. DEC-093 R-6 allows at most 3 changes per holdout set (DEC-093.md:42), so 1 read remains. PAPER_colon_SC1.md:52 agrees: "P1 e P5: una lettura residua".
- P2 is calibration data and is not counted.
- ALLOWED_READERS.tsv has 30 scripts (F3.2_*, F3.3_*, riesame_panel_*, riesame_B_h/md5). No S3/C*/CF chain script is listed.

(4) AREAS. Listed in results/F3.3/F3.3_areas.csv (columns area, A, klass, level, section, ..., side_um); square side 1000 um in every colon area.
- V (P2, SR 4.0.1): A2_r1..r5 (tumour) and A3_r1..r5 (stroma), level IN, from results/R2/R2_rois_checked.csv (tools/F3.3_areas.py:1-3). 3 further A23_tumore_1..3 at L1.
- T: the counts are not 5+5. P1: 4 tumour + 3 stroma. P5: 3 tumour + 1 stroma. 6.5 mm: 5 tumour + 3 stroma.
- The same counts appear in results/riesame/B_area_values.csv (arm T, genes common).
- The 3 stroma areas of 6.5 mm are in the T rows but outside the ceiling: tools/riesame_D.py:75 sets tsets=(P1,P5), and 6p5 is reported separately as T_6p5 (line 71). REGOLA_B.md:39 calls 6.5 mm a sensitivity analysis.
- The ceiling stroma therefore rests on 4 areas (P1 3 + P5 1).

(5) GENES. These are feature-file ID counts only, not expression.
- P1 ∩ P2(4.0.1) ∩ P5 = 18,024. This equals results/F3.3/F3.3_crc_common_genes.txt (18,024 lines, 0 differences).
- P2(4.0.1) has 108 IDs that are not in the SR 3.0.0 set; SR 3.0.0 has 61 not in P2(4.0.1).
- P1 = P5 = 6.5 mm = lung H1 = H2 = P2 bridge (18,085 identical IDs).
- Lung HLCA chain genes: 17,015, of which 16,983 are in the colon 18,024.
- Flex: 18,082 genes, all within the SR 3.0.0 set; 18,021 are in the colon 18,024.
- Discrepancy: DEC-093.md:46 (R-8) says 3.0.0 ∩ 4.0.1 = 18,107. Recomputed from filtered features.tsv it is 18,024 (raw ID intersection 36,815; symbol intersection 17,699). The source of 18,107 was not found.

-- items --
* P2 calibration Visium HD (V) | present | SR 4.0.1; 2um filtered matrix + tissue_positions.parquet + scalefactors present; btf 48740x75250x3; mpp 0.273701; 18,132 genes; 8,176,117 bins; md5 38/38 vs published | /mnt/micron/geo_spatialtrans/data_real/Visium_HD_Human_Colon_Cancer; data/real/README.md:12-13,43; data/real/checksums.md5:7-14
* P2 SR 3.0.0 bridge | present (no own H&E; same btf md5 as 4.0.1) | 18,085 genes (= P1 IDs); 8,731,400 bins; mpp 0.273892; published md5 OK; CP-2 6/6 confirmed | /mnt/micron/geo_spatialtrans/data_bridge/CRC_P2_SR300; data/real/inventory/files_10x_pages_2026-09-18.csv:275,579; docs/steps/F3.2.md:156
* P1 Visium HD (T) | present | SR 3.0.0; 2um outputs present; btf 58791x71106x3; mpp 0.273808; 18,085 genes; 8,115,564 bins; no published md5, multipart ETag OK | /mnt/micron/geo_spatialtrans/data_holdout/CRC_P1_SR300; data/holdout/F3.2_download_manifest.csv:2-6; F3.2_download_status.csv:2-6
* P5 Visium HD (T) | present | SR 3.0.0; 2um outputs present; btf 64370x72897x3; mpp 0.273693; 18,085 genes; 8,665,632 bins; no published md5, ETag OK | /mnt/micron/geo_spatialtrans/data_holdout/CRC_P5_SR300; manifest:7-11; status:7-11
* 6.5 mm CRC | present; 'uncertain patient' | SR 4.1.0; 2um outputs present; btf 43603x53020x3; mpp 0.273779; 18,085 genes; 9,393,726 bins; published md5 OK | /mnt/micron/geo_spatialtrans/data_holdout/CRC_6p5mm_SR410; manifest:12-19; docs/decisions/DEC-093.md:46
* Lung inputs vs colon | same SR version as P1/P5 (3.0.0), different from archived P2 (4.0.1); layout differs in path | H1/H2 SR 3.0.0, 18,085 genes identical IDs to P1; btf 43630x25625 / 43266x25078; binned under visium/binned/; no image.tif/web_summary/segmented | /mnt/micron/geo_spatialtrans/data_lung/H1,H2/visium; data/real/inventory/datasets_10x_pages_2026-09-18.csv:32,34; /mnt/micron/geo_spatialtrans/S3_sonda/md5_recheck_H.txt
* Archived colon RCTD reference | internal P2 Visium HD nuclei reference (not single-cell) | F3.1/main/ref: A2 2 types n_ref 6,000; A3 4 types n_ref 10,729; 18,132 genes; labels from R6 | /mnt/micron/geo_spatialtrans/F3.1/main/ref/ref_A2.json, ref_A3.json; tools/F3.1_reference.py:1-12; docs/riesame/DECISIONI_B.md:24,26
* Chromium Flex CRC reference (Oliveira 2025) | present on disk, unused for RCTD | 18,082 genes x 279,609 cells; QCFilter Keep 260,506 (P1CRC 18,856; P2CRC 35,673; P5CRC 23,823); labels Level1 (9 classes incl. Tumor, Fibroblast, Smooth Muscle, Endothelial, immune) and Level2 | /mnt/micron/geo_spatialtrans/S2.2/atlas/crc/crc_count_filtered_feature_bc_matrix.h5, SingleCell_MetaData.csv.gz; tools/S2.2_atlas_fetch.sh:10-13; tools/S2.2_atlas_prep.py:3,13,27
* Holdout reads counter (DEC-093 R-6) | 2 of 3 used for P1, P5, 6.5 mm; 1 left | F3.2 (0), F3.3 (1), riesame B (2); change_judged 'nessuno' in all rows; P2 is calibration, not counted; ALLOWED_READERS has 30 scripts, no S3/C/CF chain scripts | data/holdout/HOLDOUT_LOG.tsv rows 2-4; data/holdout/ALLOWED_READERS.tsv; docs/decisions/DEC-093.md:42; docs/archivio/PAPER_colon_SC1.md:52
* Areas V and T | V 5+5; T unbalanced | all 1000 um squares; V A2_r1..r5, A3_r1..r5 (IN); T P1 4T+3S, P5 3T+1S, 6.5mm 5T+3S; ceiling uses tsets=(P1,P5), 6.5mm only as T_6p5 sensitivity, so ceiling stroma = 4 areas | results/F3.3/F3.3_areas.csv; results/riesame/B_area_values.csv; tools/riesame_D.py:71,75; docs/riesame/REGOLA_B.md:38-39
* Gene universe | 18,024 common P1/P2/P5 | = results/F3.3/F3.3_crc_common_genes.txt; lung HLCA chain 17,015 genes, 16,983 inside colon set; Flex 18,082, 18,021 inside colon set; DEC-093 R-8 states 18,107 (not reproduced; source not found) | filtered_feature_bc_matrix/features.tsv.gz of each section; {M}/S3_sonda/ref/ref_L_genes.tsv, ref_L.json; docs/decisions/DEC-093.md:46