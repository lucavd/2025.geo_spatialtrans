---
type: State
title: "Stato di geo_spatialtrans"
description: "Memoria fra le sessioni: fase, dati, numeri, bilancio dell'errore, minacce, strade fallite, prossima mossa."
status: draft
generated: { by: geo-agent/progetto-master, at: 2026-12-07T21:00:00+01:00 }
---
# Fase

Costruzione, 10 sessioni di 14 (proroga del 2026-12-07 dopo il riesame D, `docs/riesame/RIESAME_D.md`). C9 chiusa come colpo su A2 (`ESITO_C9.md`). C10 chiusa: esito 2, niente correzione (`docs/costruzione/ESITO_C10.md`). Conferma: polmone A′ (`docs/conferma/G3.md`), colon B (G-GEN).

# Dati

- Polmone 10x (CG000709, 1 donatore): H1, H2, X1 in `/mnt/micron/geo_spatialtrans/data_lung/`.
- Colon 10x: P2 taratura; P1, P5 letti. Sigillati: rene umano e fegato di ratto (`data_holdout/HumanKidney_FFPE_SR401`, `RatLiver_6p5mm_SR410`).
- Uscite: `CF_run/`, `CG_run/`, `C7_run/`, `C8_run/`, `C9_run/` su micron; tabelle `results/conferma/`, `results/generalita/`, `results/costruzione/C6/`-`C10/`, `results/riesame/D/`.

# Numeri dell'articolo (firmati)

Polmone: pavimento′ 2,443, tetto′ 0,760, soglia′ 1,760; A1 D(Ysub′) 0,371 (−0,426; 1,434) regge; A2 incerta; A4 U regge, C non misurabile; A5 −0,400 ± 0,052 non regge.
Colon: pavimento_c 3,085, tetto_c 0,736 (estremo 1,681), soglia_c 1,736; D(Ysub) 1,286 (0,779; 2,308) incerta.
Dopo la conferma (C8, Yreg): polmone 0,673 (0,167; 1,507), colon 1,229 (0,730; 2,279). Ricalcolo indipendente (riesame D): scarto ≤ 7,1e-15.

# Metro

Congelato: `S3c_D.py`, B = 2000, seme 20261123, (ii), f = 1,58378. `results/misura.json` resta quello di sviluppo (0,200): gli allarmi di `progetto.py` vanno riletti sui numeri di `results/conferma/esiti.json`.

# Bilancio dell'errore

Sostituzione perfetta in Yreg (`results/riesame/D/`):
1. Colon: stroma M-5 = 87 % della somma netta delle voci (q 15,77 h²). Chiusa tutta: D 0,444 (−0,496; 1,660), A1 sul colon regge (21 semi su 21). Serve chiuderne almeno il 71 % (20 semi: 54-82 %). Media: V 0,799, Yreg 0,954, banale B 0,943: il banale ha lo stesso scarto.
2. Polmone: nessuna voce domina (stroma M-1 1,98, M-4 1,88, M-5 1,82 h²); A1 al tetto, non cambia più.
3. Sfasamento (C8): 4 % dello scarto di stroma M-5 sul colon, 13 % sul polmone. Nel simulatore.
4. Spostamento: ricetta dei bordi fallita (C7, C9). Limite dichiarato.
5. Mescolamento fra cellule (C10, stroma): Δ S2_out polmone 0,093 (−0,093; 0,332), colon 0,096 (−0,049; 0,254); ΔG sopra 0; il banale ha lo stesso scarto. Non sostenuto con 5 aree: M-5 è limite comune.
6. CP-PROF di C10: anello d10 del tumore del polmone (Δw 0,068; 0,018 a 0,124). Piccola.

Rifatto dopo due colpi (C9, C10), 2026-12-07 (`results/riesame/D/C_voices_colon_Yreg.csv`, quote della somma netta): stroma M-5 86,9 %, senza ipotesi aperta (sfasamento tenuto, spostamento chiuso, mescolamento non sostenuto); sopra il 10 % anche tumore M-1 17,6 % (rapporto nucleo/resto fallito in C1) e tumore M-5 17,1 % (C10: Δ S2_out 0,028, −0,107 a 0,144). Il piano approvato da Luca passa alla generalità; riaprire il colon su queste voci è una proposta da portargli, non una mossa già decisa.

# Minacce alla validità

1. Un donatore sul polmone; sul colon il tetto dipende dal paziente (T1 1,669, T5 −0,373).
2. Scala h: con h di sviluppo A1 sul polmone è incerta (1,118).
3. A4 solo con U.
4. Controllo positivo del colon non passa (P − T 1,311, w 1,836).
5. Pochi punti: 5 aree per tessuto; il colon è aperto: ogni correzione lì è sviluppo, non conferma.

# Strade fallite

- Generatore dello strato cellulare: 7,83 contro 7,77 del banale (riesame B).
- Tetto di S3 su aree non omologhe; A3 su X1; X2 non registrabile.
- A5 con il coseno grezzo (S8); LuCA per i tipi tumorali (S9); nuclei veri per A5 (C4); verità indipendente (C5).
- Rapporto nucleo/resto per M-1 (C1). Miscela dei profili (C2).
- Spostamento con la ricetta dei bordi: scarto libero (C7) e fissato a (−8, −4) µm (C9), G-PLAUS fallito due volte. Strada chiusa.
- Mescolamento fra cellule come causa di M-5 (C10, esito 2 di REGOLA_C10): nessuna correzione.

# Prossima mossa

C11 (costruzione 11 di 14) = metro di rene e fegato prima di aprirli (piano approvato da Luca: riesame, misura della voce 2, correzione solo con esito 1, generalità su rene e fegato, scrittura). Dati sigillati in `data_holdout/` (HumanKidney_FFPE_SR401, RatLiver_6p5mm_SR410): regola scritta prima (aree, riferimento dei tipi, tetto fra metà, pavimento B, soglia = tetto + δ), ok di Luca alle previsioni, poi corsa unica contro B; poi scrittura. Niente riavvio del server (Luca, 2026-12-07).

# Aperti

- StarDist su CPU (driver 595.99, librerie 595.112): C-3 usa `results/sonda/S3/smoke_ref_cpu.json` (scarto contro GPU 2,648e-04, nel file). Un check rosso riscrive `results/misura.json` con il banale: `git checkout`.
- `results/misura.json` resta quello di sviluppo (0,200): gli allarmi TETTO e REGRESSIONE A4 (falso, criterio cambiato il 2026-12-01, d8a2104) vanno riletti su `results/conferma/esiti.json`.
- DEC-093 R-8: 18 107 geni comuni dichiarati, 18 024 dai file; fonte non trovata.
- `tools/okf.py check` rosso da SC1.
- `.venv-enact` non ricostruibile da script; modelli CellTypist in `~/.celltypist`.
- Non tracciati: `results/F3.2/sheets/` (PNG 18-19 novembre).
- REGOLA_C6 punto 3: b = 0,197 è il fondo del vetro lontano, non la b della C2 (0,395).
