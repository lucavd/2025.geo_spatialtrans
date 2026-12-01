---
type: State
title: "Stato di geo_spatialtrans"
description: "Memoria fra le sessioni: fase, dati, numeri, bilancio dell'errore, minacce, strade fallite, prossima mossa."
status: draft
generated: { by: geo-agent/progetto-master, at: 2026-12-01T18:00:00+01:00 }
---
# Fase

Conferma, 2 di 3 (proroga di 1, Luca 2026-12-01: «Proroga di 1»; corsa oltre 4 h: «Sì, 20 processi»). CF2: ok di Luca sulla riga «A con limiti» (`REGOLA_CF.md`, adeb83a); `docs/conferma/CHIARIMENTI_CF.md` (14 scelte tecniche prima della corsa); driver `tools/conferma/CF_run.sh` con wrapper `CF_*.py`, nessun file congelato toccato (diff tools/sonda contro dfc5fee vuoto); `CF_test.py` 31/31 (7 mutanti); G-FROZEN dev su `H2_tumour_1`: 105/105 identici, md5 346 file identici (`/mnt/micron/geo_spatialtrans/CF_frozen_dev`). Commit fa5d994. Corsa unica avviata 2026-12-01 16:36 (tmux `cfrun`, CF_MODE=hold, CF_W=20), radice `/mnt/micron/geo_spatialtrans/CF_run`, log `CF_run_driver.out` (riga EXIT= alla fine). Già stampati dal driver: G-AREAS True, CP-2 True; export 1805 s. Nessun risultato letto. Il simulatore non si tocca più.

# Dati (polmone 10x, CG000709, 1 blocco FFPE, 1 donatore)

- H1 (T), H2 (V) in `/mnt/micron/geo_spatialtrans/data_lung/`; md5 in `results/sonda/S3/MD5_download_H.txt`. HLCA e LuCA core in `ref_lung/`.
- Metà tenuta da parte: solo H2 (x < m − 50 µm, m = 3372), X1 (m = 3300), X2. H1 letta intera.

# Metro

A1: `tools/sonda/S3c_D.py`, B = 2000, seme 20261123, metodo (ii), f = 1,584. Pavimento 3,151, tetto 0,336, soglia 1,336. A5 (da C5): verità simulata = profilo atteso della cellula (Te), lato X1 invariato (`tools/sonda/C5_A5.py`).

# Simulatore di oggi (Ysub, C3)

Tipi dall'area successiva di H2, UMI addensati intorno ai nuclei (C1), sottotipi con profilo e densità propri (C3). Centri Poisson, nuclei a disco. `tools/sonda/C3_sim_sub.py`.

- A1 D 0,200 (−0,777; 1,103), se 0,470: regge.
- A2 2, se 2,32: incerta.
- A4 (C5, prima misura sul simulatore): catena U e −1,883 ± 0,888 regge; catena C e −1,664 ± 1,060 incerta. Per S9 A4 regge solo se reggono tutte e due: lo strumento ora lo calcola (chiave `anche`, test 6/6): «incerta».
- A5 (C5, Te) −0,400 ± 0,066: non regge. Con Tr era −0,600.

# Check

`check smoke` = `S3c_smoke.sh` + `S8_to_misura.py` … `C5_to_misura.py` (copiano). `check full` = `bash tools/sonda/C5_full.sh`: 61 min con 20 processi, verde il 2026-11-30 (per rifarlo, radice nuova).

# Bilancio dell'errore

A1: stroma M-5 70 %, stroma M-4 19 %, tumore M-1 8 %. Al tetto: altro lavoro non si distingue.

A5 (dopo C5): delle 3 coppie discordi ne restano 2, tutte su b2c (X1 9/10, simulato 0/10). Cambia il rapporto dei conteggi b2c / E-naive (mediana X1 0,98 e 1,13, Ysub 0,81 e 0,80). Causa probabile, non provata: selezione delle cellule abbinate in X1. Prove possibili scritte in G2; decide Luca.

# Minacce alla validità

1. Adattamento a H2: tutto tarato su H2; D(Ysub) negativo sulle catene U e C (−0,56 e −0,48): il simulato sta vicino a H2 quanto H1. Solo la conferma lo distingue.
2. Il guadagno di C3 viene soprattutto dal tumore (stroma: estremo superiore +0,019).
3. A5: in X1 un nucleo su cinque abbinato; il metro di A5 è cambiato in C5 (dichiararlo).
4. Un donatore, 5 aree per tessuto; tipi tumorali non risolti da LuCA (S9).
5. Geometria del simulatore: dischi su Poisson; D non ne risente (C4, S4).

# Strade fallite

- Generatore dello strato cellulare (colon): 7,83 contro 7,77 del banale.
- Tetto di S3 su aree non omologhe; A3 su X1; X2 non registrabile; fase per X1.
- A5 con il coseno grezzo (S8); LuCA come rimedio ai tipi tumorali (S9).
- Rapporto nucleo/resto per M-1 (C1). Miscela dei profili per cellula (C2).
- Nuclei veri della sorgente per A5 (C4): classifica invariata.
- C5: la verità indipendente non toglie il legame fra conteggi e guadagno (tau 1,00); toglie l'artefatto su E-area.

# Prossima mossa

Conferma 3 (nuova chat): verificare fine della corsa (`EXIT=0`, `logs/driver.log`), G-MD5, G-HALF, G-XR; se un passo è fallito per un difetto del driver, correggere solo il driver, dichiararlo, rilanciare (salta ciò che esiste) prima di aprire i riepiloghi. Poi leggere `CF_summary`, G-REV con un sotto-agente senza storia (D di tutti i bracci, A2, e_U, e_C, A5 ≤ 1e-9), pagina G3 con «In breve» ed esito dell'articolo secondo REGOLA_CF. Nessuna sessione oltre la terza.

# Aperti

- `results/F3.2/sheets/` non tracciato (PNG del 18-19 novembre): lasciato com'è.
- Prova del driver mai eseguita in hold prima della corsa: `CF_areas select`, `CF_export x1/xv`, `CF_ct` su bracci diversi da Ysub, `CF_a5 s8/te B`, `CF_summary`.
- Stima della corsa 4,1-5,4 h (mappa del sotto-agente, tempi RCTD di S3, S9, C5); REGOLA_CF diceva 2-3 h.
- `tools/conferma/CF_geom_*.py`: esplorativi, fuori dalla catena.
- `tools/okf.py check` rosso da SC1.
- REGOLA_S3c: 1,96 contro z = 1,959964 in f; ordine delle estrazioni bootstrap non scritto (G-REV C5). Nessun esito cambia.
- `.venv-enact` non ricostruibile da script; modelli CellTypist in `~/.celltypist`.
- `results/misure.tsv`: la riga S9 registra solo A4.
- Cartelle di prova non usate per numeri: `C4_costr_dev`, `C5_costr_dev`, `C5_full_dev`, `CF_frozen_dev` (prova G-FROZEN).