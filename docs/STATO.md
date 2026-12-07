---
type: State
title: "Stato di geo_spatialtrans"
description: "Memoria fra le sessioni: fase, dati, numeri, bilancio dell'errore, minacce, strade fallite, prossima mossa."
status: draft
generated: { by: geo-agent/progetto-master, at: 2026-12-07T13:00:00+01:00 }
---
# Fase

Costruzione, budget 9 di 9 finito. C9 corsa senza bracci (`docs/costruzione/ESITO_C9.md`), non registrata: check smoke rosso. Riesame D fatto il 2026-12-07 (`docs/riesame/RIESAME_D.md`, fatti in `FATTI_D.md`): obiettivo continuare con A′; proposta proroga 9 → 14 con regola scritta (§ 6); decide Luca (§ 7). Conferma: polmone A′ (`docs/conferma/G3.md`), colon B (G-GEN).

# Dati

- Polmone 10x (CG000709, 1 donatore): H1, H2, X1 in `/mnt/micron/geo_spatialtrans/data_lung/`.
- Colon 10x: P2 taratura; P1, P5 letti. Sigillati: rene umano e fegato di ratto (`data_holdout/HumanKidney_FFPE_SR401`, `RatLiver_6p5mm_SR410`).
- Uscite: `CF_run/`, `CG_run/`, `C7_run/`, `C8_run/`, `C9_run/` su micron; tabelle `results/conferma/`, `results/generalita/`, `results/costruzione/C6/`-`C9/`, `results/riesame/D/`.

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
Ipotesi del riesame: lo scarto di M-5 viene da RNA mescolato fra cellule vicine nel vero (spostamento o fondo), non dalla distribuzione dentro la cellula.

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

# Prossima mossa

Proroga 9 → 14 registrata (Luca 2026-12-07: «ok proproga prepara la prossima sessione»). C10 = misura del mescolamento fra cellule: regola `docs/costruzione/REGOLA_C10.md` approvata (Luca 2026-12-07: «1. ok»), codice `tools/costruzione/C10_mix.py` provato su un'area (`dry`). Niente riavvio del server: Luca 2026-12-07, «no e non chiederlo più». Ordine di C10: riparare il check senza riavvio (C-3 confronta la catena ridotta con un riferimento scritto con StarDist su GPU; ora StarDist gira su CPU: riferimento separato per il percorso CPU, scritto con `S3_smoke_check.py --init`, scelto dal dispositivo che TensorFlow vede, identità 1e-9 invariata; scarto CPU contro GPU dichiarato), `check smoke`, `chiudi --sessione C9`; poi `.venv/bin/python -B tools/costruzione/C10_mix.py run` (pochi minuti), esito in `results/costruzione/C10/summary.json`. Poi correzione solo con l'esito 1; metro di rene e fegato prima di aprirli; corsa unica contro B; scrittura.

# Aperti

- Check smoke rosso dal 2026-12-06: solo C-3 (2,648e-04), StarDist su CPU (driver NVIDIA 595.99 contro librerie 595.112, nessun riavvio per decisione di Luca). Il check rosso riscrive `results/misura.json` con il banale: ripristinare con `git checkout`.
- C9: `chiudi --sessione C9 --affermazione A2 --ipotesi "spostamento con ricetta dei bordi a sfasamento fissato" --atteso 0` dopo il check verde.
- DEC-093 R-8: 18 107 geni comuni dichiarati, 18 024 dai file; fonte non trovata.
- `tools/okf.py check` rosso da SC1.
- `.venv-enact` non ricostruibile da script; modelli CellTypist in `~/.celltypist`.
- Non tracciati: `results/F3.2/sheets/` (PNG 18-19 novembre).
- REGOLA_C6 punto 3: b = 0,197 è il fondo del vetro lontano, non la b della C2 (0,395).
- Allarme REGRESSIONE A4: falso (criterio cambiato il 2026-12-01, d8a2104).
