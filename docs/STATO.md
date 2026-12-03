---
type: State
title: "Stato di geo_spatialtrans"
description: "Memoria fra le sessioni: fase, dati, numeri, bilancio dell'errore, minacce, strade fallite, prossima mossa."
status: draft
generated: { by: geo-agent/progetto-master, at: 2026-12-02T23:30:00+01:00 }
---
# Fase

Costruzione, budget 9 (proroga di Luca 2026-12-03, «ok allora»: C8-C9). C7 chiusa come infrastruttura: REGOLA_C6 non corsa (G-PLAUS e G-REC falliti), esito in `docs/costruzione/ESITO_C7.md`. Ordine deciso: prima lo sfasamento H&E-RNA sul polmone; poi la decisione sullo spostamento, con la ricetta dei bordi del polmone rifatta tenendo conto dello sfasamento (l'adattatore di R5 corregge al piu' 6 um, lo sfasamento del polmone e' circa 9 um); sul colon G-REC resta fallito comunque (usare i parametri di S2.0 su SR 4.0.1 cambierebbe la regola: decide Luca); un'eventuale terza sessione si firma a parte. Dopo: decisioni 1-3 di `docs/generalita/G-GEN.md`. Conferma: polmone A′ (`docs/conferma/G3.md`), colon B (G-GEN).

# Dati

- Polmone 10x (CG000709, 1 donatore): H1, H2, X1 in `/mnt/micron/geo_spatialtrans/data_lung/`.
- Colon 10x: P2 taratura (`data_bridge/CRC_P2_SR300`; SR 4.0.1 in `data_real`); P1, P5 letti. Nessun dato nascosto resta.
- Uscite: `CF_run/`, `CG_run/`, `C7_run/` (ricetta, gcode, dry) su micron; tabelle `results/conferma/`, `results/generalita/`, `results/costruzione/C6/`, `results/costruzione/C7/`.

# Numeri dell'articolo (firmati)

Polmone: pavimento′ 2,443, tetto′ 0,760, soglia′ 1,760; A1 D(Ysub′) 0,371 (−0,426; 1,434) regge; A2 incerta; A4 U regge, C non misurabile; A5 −0,400 ± 0,052 non regge.
Colon: pavimento_c 3,085, tetto_c 0,736, soglia_c 1,736; D(Ysub) 1,286 (0,779; 2,308) incerta; Ysub − B −1,800; Ylung − Ysub −0,012.

# Metro

Congelato: `S3c_D.py`, B = 2000, seme 20261123, (ii), f = 1,584. `results/misura.json` resta quello di sviluppo; `progetto.py` non vede i numeri della conferma.

# Bilancio dell'errore

Voce più grande in entrambi i tessuti: stroma M-5 (polmone Ysub 0,840 contro vero 0,567; colon 0,960 contro 0,799). Candidati: (1) sfasamento H&E-RNA nei dati veri, polmone circa 9 µm (righe −8,2, colonne −4,0), colon circa 2 µm, stesso segno in 20 aree V su 20, nullo in Ysub (C7, revisione indipendente in `results/costruzione/C7/grev/`); nel colon troppo piccolo per lo scarto di M-5; (2) spostamento dei trascritti: spiegazione parziale (C6), non provato (C7: ricetta instabile).

# Minacce alla validità

1. Un donatore sul polmone; sul colon tetto dipendente dal paziente.
2. Scala h: con h di sviluppo A1 sul polmone è incerta (1,118).
3. A4 solo con U.
4. Sfasamento H&E-RNA nei dati veri: tocca il vero di M-5 e le regole di A5 che usano i nuclei.
5. Pochi punti: 5 aree per tessuto.

# Strade fallite

- Generatore dello strato cellulare: 7,83 contro 7,77 del banale (riesame B).
- Tetto di S3 su aree non omologhe; A3 su X1; X2 non registrabile.
- A5 con il coseno grezzo (S8); LuCA per i tipi tumorali (S9); nuclei veri per A5 (C4); verità indipendente (C5).
- Rapporto nucleo/resto per M-1 (C1). Miscela dei profili (C2).
- Spostamento con ricetta automatica dei bordi (C7): sul polmone scarto di registrazione e nucleo non separabili (picchi della correlazione RNA-H&E fra −20 e +20 µm), G-PLAUS fuori su σ_e e w; G-REC fuori su σ_e e D. Non è un colpo.

# Prossima mossa

C8, regola scritta prima: stima automatica dello sfasamento per sezione su quadratini fuori dalle aree di D (correlazione UMI-nuclei, `C7_regdiag_areas.py` come base, con incertezza bootstrap), braccio Yreg = Ysub con le etichette dei nuclei spostate dello sfasamento stimato prima della catena; cancelli: identità a sfasamento 0, ritrovamento dello sfasamento su Yreg; regola di esito come REGOLA_C6 regola 1 (M-5 stroma, D, M-3/M-4). C9: corsa (20 catene, un giro a 20 processi, circa 1 h) e giudizio; se Yreg entra, ricetta dei bordi del polmone rifatta con lo sfasamento noto (circa 40 min) e G-PLAUS. Il driver `tools/costruzione/C7_run.sh` e `C7_D.py` sono riusabili. Altrimenti: scrittura con A′, spostamento e sfasamento come limiti.

# Aperti

- DEC-093 R-8: 18 107 geni comuni dichiarati, 18 024 dai file; fonte non trovata.
- `tools/okf.py check` rosso da SC1.
- `.venv-enact` non ricostruibile da script; modelli CellTypist in `~/.celltypist`.
- Non tracciati: `results/F3.2/sheets/` (PNG 18-19 novembre).
- REGOLA_C6 punto 3: b = 0,197 è il fondo del vetro lontano, non la b della C2 (0,395).
