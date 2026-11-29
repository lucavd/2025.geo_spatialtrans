---
type: State
title: "Stato di geo_spatialtrans"
description: "Memoria fra le sessioni: fase, dati, numeri, bilancio dell'errore, minacce, strade fallite, prossima mossa."
status: draft
generated: { by: geo-agent/progetto-master, at: 2026-11-29T14:30:00+01:00 }
---
# Fase

Costruzione, budget 5 (G1, Luca «va bene», 2026-11-28), usate 2: C1 avanza, C2 colpo. Sonda chiusa: 9 sessioni; RC e G1 non contano.

# Dati (polmone 10x, CG000709, 1 blocco FFPE, 1 donatore)

- H1 (T), H2 (V) in `/mnt/micron/geo_spatialtrans/data_lung/`; md5 in `results/sonda/S3/MD5_download_H.txt`. HLCA core e LuCA core in `ref_lung/`.
- Metà tenuta da parte: solo H2 (x < m − 50 µm, m = 3372), X1 (m = 3300), X2. H1 letta intera.

# Metro (S3c)

`tools/sonda/S3c_D.py`, bootstrap per coppie stratificato, B = 2000, seme 20261123, metodo (ii) f = 1,584. D = radice con segno della media dei 12 q. Pavimento D(B) 3,151, tetto 0,336, soglia 1,336.

# Simulatore di oggi (dopo C2: invariato)

Ynuc (C1) = banale B + tipi dall'area successiva dello stesso tessuto in H2 (Yalt) + UMI addensati intorno ai nuclei (profilo per anello, `results/costruzione/C1/nuc_profile.json`). Codice: `bin_weight` in `S4_sim_arms.simulate`, `tools/sonda/C1_sim_nuc.py`. D 0,824 (0,155; 1,665), A1 incerta. C2 ha aggiunto `cell_profile` a `simulate` (assente = percorso di prima, G-ONE 10/10 bit per bit).

# C2 (`docs/costruzione/REGOLA_C2.md`, `results/costruzione/C2/`)

- Diagnostica prima della regola (`C2_diag_het.py`): la M-5 approssimata (argmax del quadratino da 8 µm) ordina V, AE, Ynuc come RCTD; il gamma indipendente per gene non la sposta anche con la dispersione del vero; la struttura del profilo (Ycp, Ymix) sì.
- Ymix (pesi di miscela sui profili dei tipi, da cellule vere dell'area successiva): D 1,650, Ymix − Ynuc +0,827 (−0,163; 1,817): colpo. I singoletti di RCTD crollano (tumore 0,612, stroma 0,610; vero 0,812 e 0,775; 10 aree su 10): una miscela di tipi è un doppietto per RCTD. M-5 stroma 0,754 e M-3 0,573 come previsti.
- Ycp (profili veri copiati, riferimento): D 0,541; M-5 stroma 0,722, ma singoletti sopra il vero (stroma 0,901).
- Gm (gamma, dispersione del vero, controprova): D 0,528, Gm − Ynuc −0,296 (−0,633; 0,041), non oltre l'incertezza; singoletti del tumore 0,734 → 0,763 (q 3,04 → 0,64).
- A5 invariata: Ymix −0,605, Ycp −0,803.
- Lezione: la previsione senza M-4 era cieca sulla voce decisiva; prima di una corsa, pilota di RCTD su 2 aree.
- Anomalia spiegata in REGOLA_C2 (pareggi di bin2cell decisi dall'espressione).

# Check

`check smoke` = `S3c_smoke.sh` + `S8_to_misura.py` + `S9_to_misura.py` + `C1_to_misura.py` + `C2_to_misura.py` (copiano, non ricalcolano). `check full` da scrivere: deve rifare C1 e A4.

# Bilancio dell'errore (Ynuc, quote della somma dei q positivi, 11,35)

1. Stroma M-5: 60 %. Scende solo con struttura dentro la cellula (q: Ycp 1,1, Ymix 1,9; Gm 5,3).
2. Tumore M-4 (singoletti): 27 %. Simulato 0,734, V 0,812. Sale con Gm e Ycp, crolla con Ymix.
3. Stroma M-6, tumore M-5: 5 % ciascuna. Tumore M-1: 2 %. Nessuna sessione.

Le due voci grandi rispondono al profilo della cellula in versi legati: va cercata una forma che abbassi M-5 senza abbassare i singoletti.

# Minacce alla validità

1. Tipi tumorali: LuCA non li risolve (S9).
2. Il valore di D e la sua voce più grande dipendono dalla catena di misura (S9); in C2 RCTD decide da solo l'esito (M-4).
3. Con 5 aree per tessuto A1 resta incerta anche sotto la soglia: semi-ampiezza circa 0,75.
4. Un donatore: tetto fra sezioni seriali.
5. A5: su X1 si abbina circa un nucleo su cinque; il guadagno in X1 non dipende dalla distribuzione delle letture nella cellula (confermato in C1 e C2).

# Strade fallite

- Generatore dello strato cellulare (colon): 7,83 contro 7,77 del banale.
- Tetto di S3 su aree non omologhe; A3 su X1; X2 non registrabile; fase per X1.
- A5 con il coseno grezzo (S8); LuCA come rimedio ai tipi tumorali (S9).
- Rapporto a due livelli nucleo/resto per M-1 (C1).
- Miscela dei profili dei tipi come eterogeneità della cellula (C2, Ymix): RCTD la legge come doppietto.

# Prossima mossa

Costruzione 3 (A1), seconda e ultima prova sull'eterogeneità dentro il tipo: bersaglio stroma M-5 senza abbassare i singoletti. Candidati generativi da `results/costruzione/C2/esistente_C2.md` (gamma con dispersione dipendente dalla media e per gene, come Splatter e sctransform, partendo da Gm). Prima una prova pilota di RCTD su 2 aree per candidato, regola scritta prima; si corre solo se l'effetto atteso supera la semi-ampiezza appaiata (circa 0,35 h). Copiare i profili interi (Ycp) resta fuori senza una decisione di Luca.

# Aperti

- `results/F3.2/sheets/` non tracciato: lasciato com'è.
- `tools/okf.py check` rosso da SC1.
- REGOLA_S3c: 1,96 contro z = 1,959964 in f; nessun esito cambia.
- `.venv-enact` non ricostruibile da script; modelli CellTypist in `~/.celltypist`.
- `results/misure.tsv`: la riga S9 registra solo A4.
