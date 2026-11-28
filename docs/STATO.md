---
type: State
title: "Stato di geo_spatialtrans"
description: "Memoria fra le sessioni: fase, dati, numeri, bilancio dell'errore, minacce, strade fallite, prossima mossa."
status: draft
generated: { by: geo-agent/progetto-master, at: 2026-11-28T23:15:00+01:00 }
---
# Fase

Costruzione, budget 5 (G1, Luca «va bene», 2026-11-28), usate 1 (C1). Sonda chiusa: 9 sessioni; RC e G1 non contano.

# Dati (polmone 10x, CG000709, 1 blocco FFPE, 1 donatore)

- H1 (T), H2 (V) in `/mnt/micron/geo_spatialtrans/data_lung/`; md5 in `results/sonda/S3/MD5_download_H.txt`. HLCA core e LuCA core in `ref_lung/`.
- Metà tenuta da parte: solo H2 (x < m − 50 µm, m = 3372), X1 (m = 3300), X2. H1 letta intera.

# Metro (S3c)

`tools/sonda/S3c_D.py`, bootstrap per coppie stratificato, B = 2000, seme 20261123, metodo (ii) f = 1,584. Pavimento D(B) 3,151, tetto 0,336, soglia 1,336.

# Simulatore di oggi (dopo C1)

Ynuc = banale B + tipi dall'area successiva dello stesso tessuto in H2 (Yalt, G1) + UMI addensati intorno ai nuclei: peso per anello di distanza dal nucleo (6 numeri per tessuto, tarati su H2, `results/costruzione/C1/nuc_profile.json`; H1 dà lo stesso profilo). Codice: `bin_weight` in `S4_sim_arms.simulate`, `tools/sonda/C1_sim_nuc.py`. Uscite `/mnt/micron/geo_spatialtrans/C1_costr/`.

# C1 (`docs/costruzione/REGOLA_C1.md`, `results/costruzione/C1/`)

- D(Ynuc) 0,824 (0,155; 1,665); Yalt 1,735; Ynuc − Yalt −0,911 (−1,348; −0,474): il pezzo entra. A1 incerta (D + 2 se = 1,625).
- CP-RAND passa: Yrand (stessi pesi, nuclei finti) 1,708, uguale a Yalt (−0,027 ± 0,058).
- M-1 tumore 3,86 → 0,51, stroma 2,97 → −0,55; M-2 tumore 508 → 645 (V 672).
- A2 = 2 voci oltre T_max (tumore M-4, stroma M-5), tutte e 12 indeterminate.
- A5 invariata: S5c 0,400, A5 −0,600 ± 0,066; guadagno dei metodi sul simulato 0,62-0,71 (B 0,58-0,70, X1 0,19-0,21): l'addensamento non rende il compito più difficile (P3 smentita). Stesso ordine dei metodi del banale.
- A4 non misurata con il simulatore nuovo (regola 6).
- Cancelli passati: G-CODE 16/16, G-ONE 10/10 bit per bit, G-ID 30/30, G-INT 0, G-MD5, G-A5ID 0, G-REV (sotto-agente con codice proprio: D, voci e A2 identici oltre 1e-9, `results/costruzione/C1/grev_C1.csv`). Dubbio spiegato: il bootstrap delle differenze e' spostato verso 0 (mediana -0,79 contro -0,91 osservato) per le aree duplicate con 5 aree; il metodo (ii) centra sull'osservato (S3c); segno uguale in 2000 repliche su 2000.

# Check

`check smoke` = `S3c_smoke.sh` + `S8_to_misura.py` + `S9_to_misura.py` + `C1_to_misura.py` (copia A1 = D(Ynuc), A2, A5 da C1; non ricalcola). `check full` da scrivere: deve rifare C1 e A4.

# Bilancio dell'errore (Ynuc, quote della somma dei q positivi, 11,35)

1. Stroma M-5 (primo tipo di RCTD = tipo del nucleo): 60 %. Simulato 0,875, V 0,584: le cellule simulate hanno il profilo medio del tipo, RCTD le riconosce troppo bene. In S4 solo i profili veri per cellula (AE) lo chiudevano (q 3,56 → 0,10).
2. Tumore M-4 (quota di singoletti): 27 %. Simulato 0,734, V 0,812.
3. Stroma M-6, tumore M-5: 5 % ciascuna. Tumore M-1: 2 %. Nessuna sessione.

# Minacce alla validità

1. Tipi tumorali: LuCA non li risolve (S9).
2. Il valore di D e la sua voce più grande dipendono dalla catena di misura (S9).
3. Con 5 aree per tessuto A1 resta incerta anche sotto la soglia: semi-ampiezza circa 0,75.
4. Un donatore: tetto fra sezioni seriali.
5. A5: su X1 si abbina circa un nucleo su cinque; il guadagno in X1 è piccolo e non dipende dalla distribuzione delle letture nella cellula.

# Strade fallite

- Generatore dello strato cellulare (colon): 7,83 contro 7,77 del banale.
- Tetto di S3 su aree non omologhe; A3 sul pannello di X1; X2 non registrabile; correlazione di fase per X1.
- A5 con il coseno grezzo (S8); LuCA come rimedio ai tipi tumorali (S9).
- Rapporto a due livelli nucleo/resto per M-1 (previsto 0,40 contro 0,50): sostituito dal profilo per anello (C1).

# Prossima mossa

Costruzione 2 (A1, A5): eterogeneità dell'espressione fra cellule dello stesso tipo, stimata dai dati e non copiata (per esempio profilo della cellula estratto intorno al profilo del tipo con dispersione tarata su H2, oppure profili veri da un'area non misurata); bersaglio stroma M-5 e tumore M-4, guardando anche A5. Prima: ricerca dell'esistente, regola prima del calcolo.

# Aperti

- `results/F3.2/sheets/` non tracciato: lasciato com'è.
- `tools/okf.py check` rosso da SC1.
- REGOLA_S3c: 1,96 contro z = 1,959964 in f; nessun esito cambia.
- `.venv-enact` non ricostruibile da script; modelli CellTypist in `~/.celltypist`.
- `results/misure.tsv`: la riga S9 registra solo A4.
