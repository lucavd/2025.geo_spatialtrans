---
type: State
title: "Stato di geo_spatialtrans"
description: "Memoria fra le sessioni: fase, dati, numeri, bilancio dell'errore, minacce, strade fallite, prossima mossa."
status: draft
generated: { by: geo-agent/progetto-master, at: 2026-12-02T15:40:00+01:00 }
---
# Fase

Conferma, 6 di 6: finita. Polmone (conferma 1-3): esito A′, `docs/conferma/G3.md`. Colon (conferma 4-6, `docs/generalita/REGOLA_CG.md`): corsa unica `CG_run.sh run` 2026-12-02 11:26:55-15:05:38, EXIT=0, 80/80 unità; esito B; pagina `docs/generalita/G-GEN.md` (pi_approval pending). Luca (CF6): numeri firmati, prima una prova su spostamento e fondo (costruzione, 2 sessioni); messaggio, scrittura e rivista dopo.

# Dati

- Polmone 10x (CG000709, 1 blocco, 1 donatore): H1, H2, X1 in `/mnt/micron/geo_spatialtrans/data_lung/`; metà tenuta da parte letta (conferma). X2 mai registrata.
- Colon 10x: P2 taratura; P1 e P5 letti in conferma 5 (contatore 3 su 3): ora dati di taratura (DEC-093 R-6). Nessun dato nascosto resta.
- Uscite: `CF_run/`, `CG_run/` su micron; tabelle `results/conferma/`, `results/generalita/`.

# Numeri dell'articolo

Polmone (catena L, tumore + stroma): pavimento′ 2,443, tetto′ 0,760, soglia′ 1,760; A1 D(Ysub′) 0,371 (−0,426; 1,434) regge; A2 incerta; A4 U regge, C non misurabile; A5 −0,400 ± 0,052 non regge.

Colon (`results/generalita/D_generalita.json`): pavimento_c 3,085 (2,749; 3,514), tetto_c 0,736 (−0,306; 1,681), soglia_c 1,736; D(Ysub) 1,286 (0,779; 2,308) incerta; Ysub − B −1,800, w 0,957: batte il banale (200/200 semi); Ylung − Ysub −0,012, w 0,133: profilo del polmone si trasferisce. Sensibilità: solo P1 regge, solo P5 non regge, δ 0,5 incerta. C-4 indeterminata (1,311, w 1,836); CP-PAT passa; CP-REF passa. G-REV 29 valori, 4,4e-16.

# Metro

Congelato: `S3c_D.py`, B = 2000, seme 20261123, (ii), f = 1,584. Sul colon i controlli interni G-ID e CP-perm falliscono per costruzione (T con due pazienti, nessuna omologia): G-GEN «Dichiarazioni» 1, verifica in `tools/generalita/CG_post.py`. `results/misura.json` resta quello di sviluppo.

# Bilancio dell'errore

Chiuso: nessun lavoro sul simulatore. Voce più grande in entrambi i tessuti: stroma M-5 (concordanza tipo RCTD e nucleo): polmone in sviluppo 70 % di A1; colon voce di Ysub 4,15.

# Minacce alla validità

1. Un donatore sul polmone; sul colon tetto dipendente dal paziente (T1 1,669, T5 −0,373).
2. Scala h: con h di sviluppo A1 sul polmone è incerta (1,118).
3. A4 solo con U: CellTypist non discrimina.
4. A5 sul coseno grezzo dipende dal volume dei conteggi (CP-shuf); la misura è il guadagno.
5. Pochi punti: 5 aree per tessuto; C-4 sul colon indeterminata.

# Strade fallite

- Generatore dello strato cellulare (colon, vecchia catena): 7,83 contro 7,77 del banale.
- Tetto di S3 su aree non omologhe; A3 su X1; X2 non registrabile; fase per X1.
- A5 con il coseno grezzo (S8); LuCA come rimedio ai tipi tumorali (S9).
- Rapporto nucleo/resto per M-1 (C1). Miscela dei profili per cellula (C2).
- Nuclei veri della sorgente per A5 (C4). C5: la verità indipendente non toglie il legame fra conteggi e guadagno.

# Prossima mossa

Vincolo di Luca (2026-12-02, chat CF6): «voglio un simulatore generale (specifico del tessuto forse come abbiamo fatto) ma deve essere abbastanza generalizzabile. Senza overfittare». In REGOLA_C6: (1) un meccanismo con la stessa forma per tutti i tessuti, solo i valori per sezione; (2) 2-3 parametri da una ricetta automatica sul bordo e sul fuori tessuto, mai da M-5 o D; (3) braccio di trasferimento: parametri del polmone sul colon; (4) plausibilità: stessa ricetta su sezioni fuori pannello (cervello di topo, rene, fegato di ratto), solo parametri, nessuna misura; spostamento molto diverso fra tessuti = segnale di sovradattamento, la prova si ferma; (5) entra solo se non peggiora oltre il margine polmone, colon, M-3, M-4.

Luca 2026-12-02 (CF6): numeri firmati; prima di scrivere una prova pre-registrata (fase costruzione, budget 2). Sessione C6 (nuova chat): cercare l'esistente (spostamento laterale e fondo in Visium HD: articoli, bin2cell, SpotClean, Oliveira 2025); rileggere perché il riesame Parte B chiuse la taratura dello spostamento (`docs/riesame/CHIUSURA_GENERATORE.md`); diagnostica sul vero: disaccordo di M-5 nei nuclei linfoidi contro UMI del nucleo e vicini; stimare nucleo di spostamento e fondo dal bordo e dal fuori tessuto di H2 e P2 (mai da M-5); scrivere REGOLA_C6 (braccio Ysub+sf, esiti su A1 polmone e colon, voci M-3, M-4, M-5, controprove) e farla approvare. C7: corsa unica, giudizio, poi le decisioni 1-3 di G-GEN e `cancello --fase scrittura`.

# Aperti

- Fase costruzione rientrata dopo la conferma: lo strumento conta anche C1-C5, quindi budget registrato 7 = 5 + 2 firmate (C6, C7). Allarme BUDGET atteso solo dopo C7.

- `tools/progetto.py` legge solo `results/misura.json` (sviluppo): CF3-CF6 chiuse come infrastruttura; i numeri della conferma stanno in `results/conferma/esiti.json`, `results/generalita/D_generalita.json` e nelle pagine G3, G-GEN.
- `results/F3.2/sheets/` non tracciato (PNG del 18-19 novembre): lasciato com'è.
- DEC-093 R-8 scrive 18 107 geni comuni 3.0.0/4.0.1, dai file 18 024: fonte non trovata (INVENTARIO_CG).
- `tools/okf.py check` rosso da SC1.
- `.venv-enact` non ricostruibile da script; modelli CellTypist in `~/.celltypist`.
- Cartelle di prova non usate per numeri: `C4_costr_dev`, `C5_costr_dev`, `C5_full_dev`, `CF_frozen_dev`, `CG_frozen_check`, `CG_run/ref_hlca_check`.
