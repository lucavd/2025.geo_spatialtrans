---
type: State
title: "Stato di geo_spatialtrans"
description: "Memoria fra le sessioni: fase, dati, numeri, bilancio dell'errore, minacce, strade fallite, prossima mossa."
status: draft
generated: { by: geo-agent/progetto-master, at: 2026-12-08T21:40:00+01:00 }
---
# Fase

Costruzione, 14 sessioni di 14: budget finito. C14: messaggio candidato «il metro» esaminato senza calcolo (`docs/costruzione/REGOLA_C14.md`, da approvare). C11-C13: prova sigillata (`REGOLA_C11.md`, `tools/generalita/CK_*.py`), rene B, fegato C (`docs/costruzione/ESITO_C13.md`). Conferma: polmone A′ (`docs/conferma/G3.md`), colon B (G-GEN).

# Dati

- Polmone 10x (CG000709, 1 donatore): H1, H2, X1 in `/mnt/micron/geo_spatialtrans/data_lung/`.
- Colon 10x: P2 taratura; P1, P5 letti. Rene umano e fegato di ratto (`data_holdout/HumanKidney_FFPE_SR401`, `RatLiver_6p5mm_SR410`): sigillati fino a C13, misure lette nella corsa `CK_run`, ora sviluppo.
- Riferimenti di C12 in `CK_run/<tessuto>/ref`: rene Lake 2023 (13 donatori, 87 467 nuclei, 16 tipi, 17 056 geni comuni); fegato Pouyabahar 2023, conteggi grezzi GEO abbinati per contenuto (22 925 di 23 036 cellule, 6 tipi, 16 811 geni).
- Uscite su micron (`CF_run/`, `CG_run/`, `C7_run/`-`C9_run/`, `CK_run/`); tabelle `results/conferma/`, `results/generalita/`, `results/costruzione/C6/`-`C10/`, `results/riesame/D/`.

# Numeri dell'articolo (firmati)

Polmone: pavimento′ 2,443, tetto′ 0,760, soglia′ 1,760; A1 D(Ysub′) 0,371 (−0,426; 1,434) regge; A2 incerta; A4 U regge, C non misurabile; A5 −0,400 ± 0,052 non regge.
Colon: pavimento_c 3,085, tetto_c 0,736 (estremo 1,681), soglia_c 1,736; D(Ysub) 1,286 (0,779; 2,308) incerta.
Rene (C13): pavimento 7,307, tetto −0,760, soglia 0,240; D(Yreg) 3,446 (2,527; 4,729), Yreg − B −3,861 (w 1,185): B. Fegato: pavimento 4,877, tetto 0,858, soglia 1,858; D(Yreg) 8,933 (7,599; 10,923), Yreg − B +4,056 (w 1,155): C. Sfasamento arrotondato a 0 su entrambi: Yreg = Ysub. Messaggio non allargato.
Dopo la conferma (C8, Yreg): polmone 0,673 (0,167; 1,507), colon 1,229 (0,730; 2,279). Ricalcolo indipendente (riesame D): scarto ≤ 7,1e-15.

# Metro

Congelato: `S3c_D.py`, B = 2000, seme 20261123, (ii), f = 1,58378.

# Bilancio dell'errore

Sostituzione perfetta in Yreg (`results/riesame/D/`):
1. Colon: stroma M-5 = 87 % della somma netta delle voci (q 15,77 h²). Chiusa tutta: D 0,444, A1 sul colon regge; serve chiuderne il 71 %. Il banale ha lo stesso scarto.
2. Polmone: nessuna voce domina (stroma M-1 1,98, M-4 1,88, M-5 1,82 h²); A1 al tetto.
3. Sfasamento (C8): 4 % dello scarto di stroma M-5 sul colon, 13 % sul polmone. Nel simulatore.
4. Spostamento: ricetta dei bordi fallita (C7, C9). Limite dichiarato.
5. Mescolamento fra cellule (C10, stroma): Δ S2_out polmone 0,093 (−0,093; 0,332), colon 0,096 (−0,049; 0,254); il banale ha lo stesso scarto. M-5 è limite comune.
6. CP-PROF di C10: anello d10 del tumore del polmone (Δw 0,068; 0,018 a 0,124). Piccola.

Rifatto dopo C9, C10 (2026-12-07, `results/riesame/D/C_voices_colon_Yreg.csv`): stroma M-5 86,9 %, senza ipotesi aperta; sopra il 10 % anche tumore M-1 17,6 % (C1 fallito) e tumore M-5 17,1 %. Tornare sul colon: sconsigliato e non scelto da Luca (2026-12-07).

# Minacce alla validità

1. Un donatore sul polmone; sul colon il tetto dipende dal paziente (T1 1,669, T5 −0,373).
2. Scala h: con h di sviluppo A1 sul polmone è incerta (1,118).
3. A4 solo con U.
4. Controllo positivo del colon non passa (P − T 1,311, w 1,836).
5. Pochi punti: 5 aree per tessuto. Fegato: C-4 fallita (P − T indeterminato); riferimento da conteggi grezzi (2,54 volte quelli degli autori); simulato più «pulito» del vero su M-5 e M-6 (ESITO_C13). Rene: tetto −0,76 con se 1,52.

# Strade fallite

- Generatore dello strato cellulare: 7,83 contro 7,77 del banale (riesame B).
- Tetto di S3 su aree non omologhe; A3 su X1; X2 non registrabile.
- A5 con il coseno grezzo (S8); LuCA per i tipi tumorali (S9); nuclei veri per A5 (C4); verità indipendente (C5).
- Rapporto nucleo/resto per M-1 (C1). Miscela dei profili (C2).
- Spostamento con la ricetta dei bordi (C7, C9).
- Mescolamento fra cellule come causa di M-5 (C10): nessuna correzione.

# Prossima mossa

Cancello di C14, decide Luca: chiudere l'obiettivo (raccomandato, `docs/CHIUSURA.md`) o aprire la prova di REGOLA_C14 (3 sessioni oltre il budget). Fatti di C14: articolo sul metro non trovato (più vicino Open Problems v0.2.0); nessun simulatore pubblicato misurabile così com'è; «più pulito» atteso per costruzione (C2) e noto come principio; M-5 più alta nel simulato in 4 tessuti su 4; controllo positivo passato in 2 su 4; revisore simulato: rigetto Genome Biology.

# Aperti

- StarDist su CPU (driver 595.99, librerie 595.112): C-3 usa `results/sonda/S3/smoke_ref_cpu.json`; rene e fegato segmentati su CPU, polmone e colon su GPU. Un check rosso riscrive `results/misura.json` con il banale: `git checkout`.
- `results/misura.json` resta quello di sviluppo (0,200): allarmi TETTO e REGRESSIONE A4 (falso, criterio cambiato il 2026-12-01, d8a2104) vanno riletti su `results/conferma/esiti.json`. Allarme INFRASTRUTTURA (C11, C12) atteso: C13 misura.
- DEC-093 R-8: 18 107 geni comuni dichiarati, 18 024 dai file; fonte non trovata.
- REGOLA_C6 punto 3: b = 0,197 è il fondo del vetro lontano, non la b della C2 (0,395).
