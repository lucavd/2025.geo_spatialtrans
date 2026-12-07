---
type: State
title: "Stato di geo_spatialtrans"
description: "Memoria fra le sessioni: fase, dati, numeri, bilancio dell'errore, minacce, strade fallite, prossima mossa."
status: draft
generated: { by: geo-agent/progetto-master, at: 2026-12-06T23:59:00+01:00 }
---
# Fase

Costruzione, budget 9 di 9 finito. C9 chiusa senza bracci: la ricetta dei bordi del polmone a sfasamento fissato fallisce G-PLAUS (`docs/costruzione/ESITO_C9.md`); spostamento = limite dichiarato. Decisione di Luca 2026-12-06 applicata (regola 2 di REGOLA_C9 sui numeri di C8): lo sfasamento resta nel simulatore (colon Δ −0,056 (−0,101; −0,012)). Registro non chiuso: `chiudi` rifiuta con check smoke rosso (Aperti). Conferma: polmone A′ (`docs/conferma/G3.md`), colon B (G-GEN).

# Dati

- Polmone 10x (CG000709, 1 donatore): H1, H2, X1 in `/mnt/micron/geo_spatialtrans/data_lung/`.
- Colon 10x: P2 taratura (`data_bridge/CRC_P2_SR300`; SR 4.0.1 in `data_real`); P1, P5 letti. Nessun dato nascosto resta.
- Uscite: `CF_run/`, `CG_run/`, `C7_run/`, `C8_run/`, `C9_run/` su micron; tabelle `results/conferma/`, `results/generalita/`, `results/costruzione/C6/`, `C7/`, `C8/`, `C9/`.

# Numeri dell'articolo (firmati)

Polmone: pavimento′ 2,443, tetto′ 0,760, soglia′ 1,760; A1 D(Ysub′) 0,371 (−0,426; 1,434) regge; A2 incerta; A4 U regge, C non misurabile; A5 −0,400 ± 0,052 non regge.
Colon: pavimento_c 3,085, tetto_c 0,736, soglia_c 1,736; D(Ysub) 1,286 (0,779; 2,308) incerta; Ysub − B −1,800; Ylung − Ysub −0,012.
Dopo la conferma (C8, Yreg): polmone D 0,673 (0,167; 1,507), A1 regge ancora; colon 1,229 (0,730; 2,279), incerta.

# Metro

Congelato: `S3c_D.py`, B = 2000, seme 20261123, (ii), f = 1,58378 (scritta 1,584). `results/misura.json` resta quello di sviluppo; `progetto.py` non vede i numeri della conferma: C8 registrata con l'intervallo appaiato di M-5.

# Bilancio dell'errore

Voce più grande in entrambi i tessuti: stroma M-5 (polmone Yreg 0,805 contro vero 0,567; colon 0,954 contro 0,799).
1. Sfasamento H&E-RNA (C8): 13 % dello scarto di M-5 nello stroma del polmone, 4 % nel colon. Chiusa, nel simulatore.
2. Distribuzione dell'RNA attorno ai nuclei (C8): simulato da 1,8 a 3,2 volte più sensibile del vero all'allineamento su M-1, da 1,6 a 4,1 su M-2 (`results/costruzione/C8/align_sensitivity.csv`). Misura diretta possibile: profilo radiale degli UMI dal nucleo, Vreg contro Yreg. Mai provata.
3. Spostamento dei trascritti: spiegazione parziale (C6); parametri del polmone non stimabili dai bordi (C7, C9). Limite dichiarato.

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
- Stessa ricetta con lo scarto fissato a (−8, −4) µm (C9): G-PLAUS fallito (σ_e 6,64, D 268, w 0,248 fuori), adattamento peggiore di C7 in 17 tessere su 24. Strada chiusa (due tentativi).

# Prossima mossa

Luca 2026-12-07, in chat: «ok per una sessione extra ed eventualmente due per correggere» (voce 2: una di misura, profilo radiale degli UMI su polmone e colon; fino a 2 di correzione, due colpi); piano approvato: «ok. va bene». Seconda proroga della costruzione: `proroga` rifiutata senza riesame. Ordine: riavvio, `check smoke`, `chiudi --sessione C9`; riesame (fatti, voce 2, generalità su rene umano e fegato di ratto (mai letti; il cervello di topo è nel pannello): una sezione ciascuno, niente tetto, solo confronto con il banale, una volta sul simulatore finale); poi `proroga` con il consenso di Luca.

# Aperti

- Check smoke rosso dal 2026-12-06: C-3 devia di 2,6e-4 sul solo braccio vero (8 UMI su 49 cellule). Causa probabile: driver NVIDIA aggiornato da apt il 2026-12-05 senza riavvio (modulo 595.99, librerie 595.112); TensorFlow non vede la GPU (torch sì), StarDist gira sulla CPU. Riavvio (Luca) da concordare con gli altri utenti. Poi: `python3 tools/progetto.py check smoke`; `chiudi --sessione C9 --affermazione A2 --ipotesi "spostamento con ricetta dei bordi a sfasamento fissato" --atteso 0` (nessuna misura nuova).
- DEC-093 R-8: 18 107 geni comuni dichiarati, 18 024 dai file; fonte non trovata.
- `tools/okf.py check` rosso da SC1.
- `.venv-enact` non ricostruibile da script; modelli CellTypist in `~/.celltypist`.
- Non tracciati: `results/F3.2/sheets/` (PNG 18-19 novembre).
- REGOLA_C6 punto 3: b = 0,197 è il fondo del vetro lontano, non la b della C2 (0,395).
- Allarme REGRESSIONE A4 alla chiusura di C8: falso. Valore identico a C5 (−1,8825 ± 0,888); il criterio è cambiato il 2026-12-01 (d8a2104: A4 regge solo se regge anche la catena C, incerta). C6 e C7 senza righe nel quadro.
