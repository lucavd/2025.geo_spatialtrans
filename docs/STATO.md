---
type: State
title: "Stato di geo_spatialtrans"
description: "Memoria fra le sessioni: fase, dati, numeri, bilancio dell'errore, minacce, strade fallite, prossima mossa."
status: draft
generated: { by: geo-agent/progetto-master, at: 2026-12-06T10:00:00+01:00 }
---
# Fase

Costruzione, budget 9 (proroga di Luca 2026-12-03, «ok allora»). C8 chiusa: lo sfasamento H&E-RNA entra per REGOLA_C8 (`docs/costruzione/ESITO_C8.md`); decisione di Luca 2026-12-06: lo sfasamento resta per ora; dopo la prova sullo spostamento si tiene la versione, con o senza sfasamento, più vicina al vero su polmone e colon; a parità entro l'incertezza si tiene lo sfasamento (PAPER). Resta C9: decisione sullo spostamento con la ricetta dei bordi del polmone rifatta tenendo conto dello sfasamento (ordine deciso da Luca). Dopo: decisioni 1-3 di `docs/generalita/G-GEN.md`. Conferma: polmone A′ (`docs/conferma/G3.md`), colon B (G-GEN).

# Dati

- Polmone 10x (CG000709, 1 donatore): H1, H2, X1 in `/mnt/micron/geo_spatialtrans/data_lung/`.
- Colon 10x: P2 taratura (`data_bridge/CRC_P2_SR300`; SR 4.0.1 in `data_real`); P1, P5 letti. Nessun dato nascosto resta.
- Uscite: `CF_run/`, `CG_run/`, `C7_run/`, `C8_run/` su micron; tabelle `results/conferma/`, `results/generalita/`, `results/costruzione/C6/`, `C7/`, `C8/`.

# Numeri dell'articolo (firmati)

Polmone: pavimento′ 2,443, tetto′ 0,760, soglia′ 1,760; A1 D(Ysub′) 0,371 (−0,426; 1,434) regge; A2 incerta; A4 U regge, C non misurabile; A5 −0,400 ± 0,052 non regge.
Colon: pavimento_c 3,085, tetto_c 0,736, soglia_c 1,736; D(Ysub) 1,286 (0,779; 2,308) incerta; Ysub − B −1,800; Ylung − Ysub −0,012.
Dopo la conferma (C8, Yreg): polmone D 0,673 (0,167; 1,507), A1 regge ancora; colon 1,229 (0,730; 2,279), incerta.

# Metro

Congelato: `S3c_D.py`, B = 2000, seme 20261123, (ii), f = 1,58378 (scritta 1,584). `results/misura.json` resta quello di sviluppo; `progetto.py` non vede i numeri della conferma: C8 registrata con l'intervallo appaiato di M-5.

# Bilancio dell'errore

Voce più grande in entrambi i tessuti: stroma M-5 (polmone Yreg 0,805 contro vero 0,567; colon 0,954 contro 0,799).
1. Sfasamento H&E-RNA (C8): spiega il 13 % dello scarto di M-5 nello stroma del polmone (11 % dal lato del vero), 4 % nel colon. Chiusa come voce.
2. Distribuzione dell'RNA attorno ai nuclei (nuova, C8): il simulato è da 1,8 a 3,2 volte più sensibile del vero all'allineamento su M-1, da 1,6 a 4,1 su M-2 (`results/costruzione/C8/align_sensitivity.csv`); con lo sfasamento M-1 del polmone si allontana dal vero (stroma 0,457 contro 0,537), D del polmone sale di 0,30 h. Misura diretta possibile: profilo radiale degli UMI dal nucleo, Vreg contro Yreg.
3. Spostamento dei trascritti: spiegazione parziale (C6), non provato (C7: ricetta instabile sui bordi del polmone).

# Minacce alla validità

1. Un donatore sul polmone; sul colon tetto dipendente dal paziente.
2. Scala h: con h di sviluppo A1 sul polmone è incerta (1,118).
3. A4 solo con U.
4. Sfasamento non rigido: l'altra metà di H2 ha 1,6 µm in più in riga (G-STAB).
5. Pochi punti: 5 aree per tessuto.

# Strade fallite

- Generatore dello strato cellulare: 7,83 contro 7,77 del banale (riesame B).
- Tetto di S3 su aree non omologhe; A3 su X1; X2 non registrabile.
- A5 con il coseno grezzo (S8); LuCA per i tipi tumorali (S9); nuclei veri per A5 (C4); verità indipendente (C5).
- Rapporto nucleo/resto per M-1 (C1). Miscela dei profili (C2).
- Spostamento con ricetta automatica dei bordi (C7): scarto di registrazione e nucleo non separabili sul polmone. Non è un colpo.

# Prossima mossa

C9 (ultima del budget): regola scritta prima per lo spostamento sopra Yreg e sopra Ysub, polmone e colon (la scelta fra i due segue la decisione del 2026-12-06): ricetta dei bordi del polmone con lo sfasamento di H2 fissato (−8, −4 µm) invece che stimato insieme, G-PLAUS; se passa, bracci come REGOLA_C6 con regole di esito su M-5 e su M-1. Il driver `tools/costruzione/C8_run.sh` e `C7_D.py` sono riusabili. Lo spostamento allarga l'RNA attorno ai nuclei: è anche il primo test della voce 2. Altrimenti: scrittura con A′, sfasamento nel simulatore, spostamento come limite.

# Aperti

- DEC-093 R-8: 18 107 geni comuni dichiarati, 18 024 dai file; fonte non trovata.
- `tools/okf.py check` rosso da SC1.
- `.venv-enact` non ricostruibile da script; modelli CellTypist in `~/.celltypist`.
- Non tracciati: `results/F3.2/sheets/` (PNG 18-19 novembre).
- REGOLA_C6 punto 3: b = 0,197 è il fondo del vetro lontano, non la b della C2 (0,395).
- Allarme REGRESSIONE A4 alla chiusura di C8: falso. Valore identico a C5 (−1,8825 ± 0,888); il criterio è cambiato il 2026-12-01 (d8a2104: A4 regge solo se regge anche la catena C, incerta). C6 e C7 senza righe nel quadro.
