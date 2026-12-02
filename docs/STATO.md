---
type: State
title: "Stato di geo_spatialtrans"
description: "Memoria fra le sessioni: fase, dati, numeri, bilancio dell'errore, minacce, strade fallite, prossima mossa."
status: draft
generated: { by: geo-agent/progetto-master, at: 2026-12-02T11:45:00+01:00 }
---
# Fase

Conferma, 5 di 6 (prova di generalità sul colon, G3). Conferma 1-3 sul polmone finite: esito A′, pagina `docs/conferma/G3.md`. Conferma 4: `docs/generalita/REGOLA_CG.md` (8f0a709), riferimento Flex, G-REF 9/9. Conferma 5: driver `tools/generalita/CG_*` (7a53648), CG_test 38/38, registri P1 e P5 (3 su 3) prima della lettura; preparazione di G-FROZEN 32/32 (le 9 righe della catena arrivano dalla corsa); corsa unica `CG_run.sh run` in tmux `cgrun` dalle 11:26 del 2026-12-02, 20 processi; G-AREAS 30/30 (750 µm, 0,9).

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

Conferma 6 (nuova chat, «conferma 6»): `tmux ls`, `tail CG_run/logs/driver.log` e `cgrun.out` (EXIT=0; se si è fermata, rilanciare `bash tools/generalita/CG_run.sh run`, salta ciò che esiste). Leggere in quest'ordine i cancelli: G-FROZEN 41/41 (`results/generalita/G-FROZEN.json`), G-MD5, G-AREAS, cancelli di `S3c_D.json`; poi G-REV (sotto-agente senza storia: D di tutti i bracci e le due differenze appaiate dalla tabella per unità, ≤ 1e-9); poi `D_generalita.json` (esito con REGOLA_CG, C-4, CP-PAT, CP-REF, sensibilità). Completare la colonna «esito» della riga di conferma 5 in `HOLDOUT_LOG.tsv`. Pagina del cancello, chiusura della conferma. Poi decisioni 1 e 2 di G3 (messaggio, budget di scrittura) e rivista.

# Aperti

- Scelte tecniche del driver CG (docstring di `CG_common.py`, `CG_D.py`): cartelle V, P, B con nome P2_ e alias `runs/V/H2_*` per i lettori congelati; Ysub e Ylung con il nome fisso H2_*_k0, Ylung in `CG_run/Ylung` con i sottotipi di Ysub; CP-REF sulle cellule misurate tipizzate; regola 2 con d + w < 0 stretto.
- Corsa CG: 20 processi più 3 processi R di un altro utente (pierang*), Tctl ~78 °C all'avvio.
- `results/F3.2/sheets/` non tracciato (PNG del 18-19 novembre): lasciato com'è.
- Numeri del colon d'archivio (7,77; 2,23; 3,23) da una catena più vecchia: non confrontabili, si rimisurano (REGOLA_CG).
- DEC-093 R-8 scrive 18 107 geni comuni 3.0.0/4.0.1, dai file 18 024: fonte non trovata (INVENTARIO_CG).
- `tools/progetto.py` legge solo `results/misura.json` (sviluppo): non registra i numeri della conferma. CF3 chiusa come sessione di infrastruttura con la nota; i numeri stanno in `results/conferma/esiti.json` e G3.
- Revisione statica del driver (artifact CF_hold_review.md): rischi 2-10 senza conseguenze in questa corsa.
- `tools/okf.py check` rosso da SC1.
- `.venv-enact` non ricostruibile da script; modelli CellTypist in `~/.celltypist`.
- Cartelle di prova non usate per numeri: `C4_costr_dev`, `C5_costr_dev`, `C5_full_dev`, `CF_frozen_dev`, `CG_run/ref_hlca_check` (controllo positivo).
