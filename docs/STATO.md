---
type: State
title: "Stato di geo_spatialtrans"
description: "Memoria fra le sessioni: fase, dati, numeri, bilancio dell'errore, minacce, strade fallite, prossima mossa."
status: draft
generated: { by: geo-agent/progetto-master, at: 2026-12-02T12:10:00+01:00 }
---
# Fase

Conferma, 4 di 6 (prova di generalità sul colon, G3). Conferma 1-3 sul polmone finite: esito A′, corsa unica CF_run EXIT=0, cancelli passati, pagina `docs/conferma/G3.md`. Conferma 4: `docs/generalita/REGOLA_CG.md` committata prima di ogni calcolo (8f0a709; ok di Luca sul riferimento b1f5cd0; correzione dichiarata da2d3b6); `INVENTARIO_CG.md`; costruttore `tools/generalita/CG_reference.py`, cancello G-REF 9/9 (`results/generalita/G-REF.tsv`). Nessuna espressione delle sezioni del colon letta.

# Dati (polmone 10x, CG000709, 1 blocco FFPE, 1 donatore)

- H1, H2, X1 in `/mnt/micron/geo_spatialtrans/data_lung/`. Metà tenuta da parte di H2 e X1 ora LETTA (conferma): nessun dato nascosto resta. X2 mai registrata.
- Uscite della conferma: `/mnt/micron/geo_spatialtrans/CF_run/`, tabelle `results/conferma/` (non ancora tracciate: da committare a G3).

# Numeri dell'articolo (conferma, catena L, tumore + stroma)

- Pavimento′ 2,443 (1,970; 2,936), tetto′ 0,760 (0,241; 1,379), soglia′ 1,760; P′ 2,814.
- A1: D(Ysub′) 0,371, se 0,478, (ii) −0,426; 1,434: regge. Sensibilità: h di sviluppo 1,118 incerta; δ = 0,5 incerta.
- A2: 0 voci oltre T_max 1,943, se 1,500: incerta.
- A4: U e −1,391 ± 0,448 regge; C CP-chain fallisce (|Δ| − w = −0,031): non misurabile.
- A5: −0,400 ± 0,052 non regge; coppie discordi b2c/E-naive (X1′ 9/10, Ysub′ 0/10), b2c/E-gene (8/10, 0/10).
- CP-shuf su X1′ fallisce (T5_shuf 1,000 ± 0,013), come in S8 (0,872).
- Sviluppo, per confronto: pavimento 3,151, tetto 0,336, D(Ysub) 0,200.

# Metro

Congelato (REGOLA_CF): `S3c_D.py`, B = 2000, seme 20261123, metodo (ii), f = 1,584; h′ dalle 5 aree di V′ per tessuto.

# Bilancio dell'errore

Chiuso con la conferma: nessun lavoro sul simulatore. Voci di A1 in sviluppo: stroma M-5 70 %, M-4 19 %, tumore M-1 8 %. In conferma h′ / h di sviluppo: mediana 1,18, stroma M-5 1,56.

# Minacce alla validità

1. Scala h: con h di sviluppo A1 è incerta (1,118). Da scrivere come sensibilità.
2. Un donatore, un blocco, 5 aree per tessuto.
3. A4 solo con U: CellTypist non discrimina sui dati nuovi (anche C-4 in C indeterminato).
4. A5 sul coseno grezzo dipende dal volume dei conteggi (CP-shuf); la misura è il guadagno.
5. In L, B′ − T′ non «diverso» con il margine (0,757 < 1), solo nel valore puntuale.

# Strade fallite

- Generatore dello strato cellulare (colon): 7,83 contro 7,77 del banale.
- Tetto di S3 su aree non omologhe; A3 su X1; X2 non registrabile; fase per X1.
- A5 con il coseno grezzo (S8); LuCA come rimedio ai tipi tumorali (S9).
- Rapporto nucleo/resto per M-1 (C1). Miscela dei profili per cellula (C2).
- Nuclei veri della sorgente per A5 (C4): classifica invariata.
- C5: la verità indipendente non toglie il legame fra conteggi e guadagno.

# Prossima mossa

Conferma 5 (nuova chat, «conferma 5»): leggere REGOLA_CG e INVENTARIO_CG (sezioni 4-6 del rapporto sul codice). Scrivere il driver `tools/generalita/CG_*` nello stile di `tools/conferma/CF_common.py` (override in memoria, nessun file congelato toccato): sezioni colon (`binned_outputs_x/binned_outputs`; P2 = `data_bridge/CRC_P2_SR300` con il btf di `data_real`), `S3_areas` su sezione intera senza guardia e con radice propria, P1 e P5 con radici separate (nomi delle unità), braccio Ylung con `CF_run/C1/params/nuc_profile_<t>.json`, riferimento `CG_run/ref`. Test, G-FROZEN, poi righe in `data/holdout/HOLDOUT_LOG.tsv` (P1, P5: contatore 3/3) e `ALLOWED_READERS.tsv` prima della lettura; corsa unica in tmux (80 unità, stima 2-5 h, 20 processi). Conferma 6: G-REV, pagina del cancello, chiusura. Poi decisioni 1 e 2 di G3 (messaggio, budget di scrittura) e rivista.

# Aperti

- `results/F3.2/sheets/` non tracciato (PNG del 18-19 novembre): lasciato com'è.
- Numeri del colon d'archivio (7,77; 2,23; 3,23) da una catena più vecchia: non confrontabili, si rimisurano (REGOLA_CG).
- DEC-093 R-8 scrive 18 107 geni comuni 3.0.0/4.0.1, dai file 18 024: fonte non trovata (INVENTARIO_CG).
- `tools/progetto.py` legge solo `results/misura.json` (sviluppo): non registra i numeri della conferma. CF3 chiusa come sessione di infrastruttura con la nota; i numeri stanno in `results/conferma/esiti.json` e G3.
- Revisione statica del driver (artifact CF_hold_review.md): rischi 2-10 senza conseguenze in questa corsa.
- `tools/okf.py check` rosso da SC1.
- `.venv-enact` non ricostruibile da script; modelli CellTypist in `~/.celltypist`.
- Cartelle di prova non usate per numeri: `C4_costr_dev`, `C5_costr_dev`, `C5_full_dev`, `CF_frozen_dev`, `CG_run/ref_hlca_check` (controllo positivo).
