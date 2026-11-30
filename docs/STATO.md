---
type: State
title: "Stato di geo_spatialtrans"
description: "Memoria fra le sessioni: fase, dati, numeri, bilancio dell'errore, minacce, strade fallite, prossima mossa."
status: draft
generated: { by: geo-agent/progetto-master, at: 2026-11-29T19:00:00+01:00 }
---
# Fase

Costruzione, budget 5 (G1), usate 4: C1 avanza, C2 colpo, C3 avanza (appaiata), C4 colpo (A5). G2 (Luca, 2026-11-29): differenza appaiata decide (`chiudi --appaiato`); C4 su A5, C5 = check completo, poi conferma. Allarme TETTO su A1: atteso, non si lavora su A1.

# Dati (polmone 10x, CG000709, 1 blocco FFPE, 1 donatore)

- H1 (T), H2 (V) in `/mnt/micron/geo_spatialtrans/data_lung/`; md5 in `results/sonda/S3/MD5_download_H.txt`. HLCA e LuCA core in `ref_lung/`.
- Metà tenuta da parte: solo H2 (x < m − 50 µm, m = 3372), X1 (m = 3300), X2. H1 letta intera.

# Metro (S3c)

`tools/sonda/S3c_D.py`, bootstrap per coppie stratificato, B = 2000, seme 20261123, metodo (ii) f = 1,584. Pavimento 3,151, tetto 0,336, soglia 1,336.

# Simulatore di oggi (Ysub, C3)

Ynuc (C1: tipi dall'area successiva di H2, UMI addensati intorno ai nuclei) + sottotipi per tipo largo con profilo e densità propri. Centri Poisson, nuclei a disco. Codice `tools/sonda/C3_sim_sub.py`; D 0,200 (−0,777; 1,103), se 0,470: A1 regge. A5 −0,600 ± 0,065.

# C4 (`docs/costruzione/REGOLA_C4.md`, `results/costruzione/C4/`)

- Bilancio di A5 (`C4_diag_geom.py`): 3 coppie discordi su 10; b2c sotto E-naive ed E-gene (2/3), E-area sopra E-cluster (1/3); nel vero sistematiche (10/10, 9/10, 9/10), nel simulato 0/10.
- Ygeo = Ysub con i nuclei StarDist dell'area sorgente (`C4_sim_geo.py`, area virtuale; `simulate` accetta i pesi per anello con geo V). Geometria come il vero; rapporto b2c / E-naive 0,79 → 0,91 e 0,86 (X1 0,93 e 0,88). A5 invariato: −0,600, differenza appaiata 0 (−0,004; 0,004). Ypos (dischi alle posizioni vere) −0,583. P3, P4 smentite (0/10, 2/10).
- D(Ygeo) −0,487 (−2,18; 0,67); Ygeo − Ysub −0,687 (−1,877; 0,502): la geometria vera non peggiora D, non entra per la regola di A5.
- G-REV 208 quantità, scarto 1,1e-16. Gate G-A5ID: errore dello strumento (JSON contro CSV riletto), dati identici.

# Check

`check smoke` = `S3c_smoke.sh` + `S8_to_misura.py` … `C4_to_misura.py` (copiano). `check full` da scrivere in C5: deve rifare C3 e A4.

# Bilancio dell'errore

A1 (Ysub, somma dei q positivi 4,00): stroma M-5 70 %, stroma M-4 19 %, tumore M-1 8 %. Su A1 altro lavoro non si distingue dal tetto.

A5 (dopo C4): la classifica del simulato segue la quota degli UMI propri raccolti da ogni metodo (tau conteggi-guadagno 0,8 in 20/20 aree di B), qualunque sia la geometria. Causa probabile, non provata: nel simulato la verità della cellula sono i suoi UMI realizzati, superinsieme dei conteggi assegnati; in X1 la verità è una misura indipendente (Xenium). Asimmetria del metro: decide Luca. Prova più economica: verità simulata = profilo atteso della cellula (sottotipo) oppure estrazione indipendente; solo A5, circa 10 minuti di calcolo, nessuna nuova simulazione. Residuo secondo: selezione delle cellule abbinate in X1 (rapporto 1,08 e 0,97 contro 0,93 e 0,88 su tutte).

# Minacce alla validità

1. Adattamento a H2: tutto tarato su H2, tumore sotto il tetto (−0,459 contro 0,321); solo la conferma lo distingue.
2. Il guadagno di C3 viene soprattutto dal tumore (stroma: estremo superiore +0,019).
3. A5: verità simulata non indipendente dai conteggi assegnati; in X1 un nucleo su cinque abbinato.
4. Un donatore, 5 aree per tessuto; tipi tumorali non risolti da LuCA (S9).
5. Geometria del simulatore: dischi su Poisson, diversa dal vero (allungamento 1,08-1,27 contro 1,6-1,7); D non ne risente (C4, S4 braccio G).

# Strade fallite

- Generatore dello strato cellulare (colon): 7,83 contro 7,77 del banale.
- Tetto di S3 su aree non omologhe; A3 su X1; X2 non registrabile; fase per X1.
- A5 con il coseno grezzo (S8); LuCA come rimedio ai tipi tumorali (S9).
- Rapporto nucleo/resto per M-1 (C1). Miscela dei profili per cellula (C2, Ymix).
- Nuclei veri della sorgente per A5 (C4, Ygeo): classifica invariata. Regola 8: nessuna seconda prova sulla geometria.

# Prossima mossa

Costruzione 5, l'ultima (Luca, 2026-11-30, in chat: «ok ma fai in modo che sia l'ultima anche se devi prolungarla. Non sprechiamo altre sessioni»): budget invariato a 5. Una sessione lunga con due parti: (1) A5 con verità simulata indipendente dai conteggi assegnati (profilo atteso della cellula o estrazione indipendente), regola scritta prima, lato X1 invariato, cambio del metro dichiarato; (2) `check full` (rifà C3 e A4) sul simulatore che ne esce. Poi conferma.

# Aperti

- `results/F3.2/sheets/` non tracciato: lasciato com'è (avviso di `apri`).
- `tools/okf.py check` rosso da SC1.
- REGOLA_S3c: 1,96 contro z = 1,959964 in f; nessun esito cambia.
- `C2_D.py`, `C3_D.py`, `C4_D.py`: D_se con F, differenze con f (uguali col metodo ii).
- `.venv-enact` non ricostruibile da script; modelli CellTypist in `~/.celltypist`.
- `results/misure.tsv`: la riga S9 registra solo A4.
- `/mnt/micron/geo_spatialtrans/C4_costr_dev`: prova del codice su un'area, non usata per numeri.
