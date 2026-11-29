---
type: State
title: "Stato di geo_spatialtrans"
description: "Memoria fra le sessioni: fase, dati, numeri, bilancio dell'errore, minacce, strade fallite, prossima mossa."
status: draft
generated: { by: geo-agent/progetto-master, at: 2026-11-29T17:20:00+01:00 }
---
# Fase

Costruzione, budget 5 (G1), usate 3: C1 avanza, C2 colpo, C3 avanza (differenza appaiata −0,623, intervallo −1,116; −0,131; lo strumento non appaiato dava colpo). Cancello G2 (Luca, 2026-11-29, «ok» e «ok»): decide la differenza appaiata (`chiudi --appaiato LO,HI`); costruzione continua con 2 sessioni, poi conferma. Allarme TETTO su A1: atteso, non si lavora più su A1.

# Dati (polmone 10x, CG000709, 1 blocco FFPE, 1 donatore)

- H1 (T), H2 (V) in `/mnt/micron/geo_spatialtrans/data_lung/`; md5 in `results/sonda/S3/MD5_download_H.txt`. HLCA core e LuCA core in `ref_lung/`.
- Metà tenuta da parte: solo H2 (x < m − 50 µm, m = 3372), X1 (m = 3300), X2. H1 letta intera.

# Metro (S3c)

`tools/sonda/S3c_D.py`, bootstrap per coppie stratificato, B = 2000, seme 20261123, metodo (ii) f = 1,584. Pavimento D(B) 3,151, tetto 0,336, soglia 1,336.

# Simulatore di oggi (dopo C3)

Ysub = Ynuc (C1: tipi dall'area successiva di H2, UMI addensati intorno ai nuclei) + sottotipi per tipo largo (miscela di multinomiali, BIC, K ≤ 4, almeno 30 cellule, cellule dell'area sorgente) con profilo e densità di RNA del sottotipo. Codice: `tools/sonda/C3_sim_sub.py` (passo `fit`, parametri in `C3_costr/params/`), argomento `cell_scale` di `S4_sim_arms.simulate` (assente = percorso di prima, G-ONE 10/10). D 0,200 (−0,777; 1,103), se 0,470: A1 regge. Tumore −0,459, stroma 0,540.

# C3 (`docs/costruzione/REGOLA_C3.md`, `results/costruzione/C3/`)

- Diagnostica (`C3_diag_*.py`): stroma M-5, divario 0,291 = composizione 0,038 + accordo per tipo 0,253; linfoidi 0,90 contro 0,42. Densità per quadratino nel vero dipendente dal tipo (epitelio 31-33, muscolo liscio 6-7), uniforme nel simulatore. Profilo linfoide del banale per il 24,6 % immunoglobuline: la somma è dominata dalle plasmacellule.
- Fattoriale: Ysp (profili) 0,647, Yden (densità) 0,577, Ysub (entrambi) 0,200; da soli non oltre l'incertezza, insieme sì (più della somma). CP-SUB passa di poco (−0,377; −0,699; −0,055).
- Il BIC divide il linfoide in 9 aree sorgente su 10; gli altri tipi quasi sempre interi. P2 smentita (7/10), P3-P6 confermate.
- G-REV: 163 quantità, scarto 0.

# Check

`check smoke` = `S3c_smoke.sh` + `S8_to_misura.py` + `S9_to_misura.py` + `C1_to_misura.py` + `C2_to_misura.py` + `C3_to_misura.py` (copiano, non ricalcolano). `check full` da scrivere: deve rifare C3 e A4.

# Bilancio dell'errore (Ysub, quote della somma dei q positivi, 4,00)

1. Stroma M-5: 70 % (q 2,81; Ynuc 6,84). Resta l'accordo dei linfoidi (0,52 contro 0,42) e la composizione (fuori perimetro per G1).
2. Stroma M-4 (singoletti): 19 % (q 0,77; simulato 0,707, vero 0,775). La densità per tipo li abbassa nello stroma (Yden 1,17).
3. Tumore M-1: 8 %. Tumore M-4: 2 %. Nessuna sessione.

Su A1 altro lavoro non si distingue dal tetto. Restano A5 (−0,600, serve −0,2), A4 (3,108, catena U) e A2 (incerta).

# Minacce alla validità

1. Adattamento a H2: tutto è tarato su H2 e nel tumore D è sotto il tetto (−0,459 contro 0,321); solo la conferma su dati tenuti da parte lo distingue.
2. Il guadagno di C3 viene soprattutto dal tumore: nello stroma Ysub − Ynuc ha estremo superiore +0,019 (G-REV).
3. Criterio dell'esito: deciso a G2, differenza appaiata; i `*_to_misura.py` e la chiusura devono passarla a `chiudi --appaiato`.
4. Un donatore e 5 aree per tessuto; tipi tumorali non risolti da LuCA (S9).
5. A5: su X1 si abbina circa un nucleo su cinque; il guadagno di A5 non risponde alla distribuzione delle letture (C1, C2, C3).

# Strade fallite

- Generatore dello strato cellulare (colon): 7,83 contro 7,77 del banale.
- Tetto di S3 su aree non omologhe; A3 su X1; X2 non registrabile; fase per X1.
- A5 con il coseno grezzo (S8); LuCA come rimedio ai tipi tumorali (S9).
- Rapporto a due livelli nucleo/resto per M-1 (C1).
- Miscela dei profili dei tipi per cellula (C2, Ymix): RCTD la legge come doppietto.

# Prossima mossa

Costruzione 4 (A5, classifica dei metodi: −0,600, serve −0,2) con il simulatore Ysub; poi costruzione 5 con `check full` (rifà C3 e A4); poi conferma. Prima di C4: bilancio dell'errore di A5 (S8, S9, C1-C3 dicono che non risponde alla distribuzione delle letture).

# Aperti

- `results/F3.2/sheets/` non tracciato: lasciato com'è.
- `tools/okf.py check` rosso da SC1.
- REGOLA_S3c: 1,96 contro z = 1,959964 in f; nessun esito cambia.
- `C2_D.py`, `C3_D.py`: D_se con F, differenze con f (uguali col metodo ii).
- `.venv-enact` non ricostruibile da script; modelli CellTypist in `~/.celltypist`.
- `results/misure.tsv`: la riga S9 registra solo A4.
