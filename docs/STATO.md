---
type: State
title: "Stato di geo_spatialtrans"
description: "Memoria fra le sessioni: fase, dati, numeri, bilancio dell'errore, minacce, strade fallite, prossima mossa."
status: draft
generated: { by: geo-agent/progetto-master, at: 2026-12-01T15:00:00+01:00 }
---
# Fase

Conferma, 1 di 2. CF1 (2026-12-01): strumento corretto su A4, pre-registrazione `docs/conferma/REGOLA_CF.md` committata (dfc5fee; ok di Luca atteso sulla riga «A con limiti»), fattibilità geometrica senza espressione. Costruzione chiusa 5 di 5 (C1 avanza, C2 colpo, C3 avanza, C4 colpo, C5 avanza). G2 2026-12-01, Luca «va bene procediamo» (`docs/costruzione/G2.md`): conferma con Ysub e metro C5 congelati, nessuna proroga per A5, esito A′ nel contratto. Il simulatore non si tocca più.

# Dati (polmone 10x, CG000709, 1 blocco FFPE, 1 donatore)

- H1 (T), H2 (V) in `/mnt/micron/geo_spatialtrans/data_lung/`; md5 in `results/sonda/S3/MD5_download_H.txt`. HLCA e LuCA core in `ref_lung/`.
- Metà tenuta da parte: solo H2 (x < m − 50 µm, m = 3372), X1 (m = 3300), X2. H1 letta intera.

# Metro

A1: `tools/sonda/S3c_D.py`, B = 2000, seme 20261123, metodo (ii), f = 1,584. Pavimento 3,151, tetto 0,336, soglia 1,336. A5 (da C5): verità simulata = profilo atteso della cellula (Te), lato X1 invariato (`tools/sonda/C5_A5.py`).

# Simulatore di oggi (Ysub, C3)

Tipi dall'area successiva di H2, UMI addensati intorno ai nuclei (C1), sottotipi con profilo e densità propri (C3). Centri Poisson, nuclei a disco. `tools/sonda/C3_sim_sub.py`.

- A1 D 0,200 (−0,777; 1,103), se 0,470: regge.
- A2 2, se 2,32: incerta.
- A4 (C5, prima misura sul simulatore): catena U e −1,883 ± 0,888 regge; catena C e −1,664 ± 1,060 incerta. Per S9 A4 regge solo se reggono tutte e due: lo strumento ora lo calcola (chiave `anche` in `progetto.json`, test `tools/test_progetto_anche.py` 6/6) e mostra «incerta».
- A5 (C5, Te) −0,400 ± 0,066: non regge. Con Tr era −0,600.

# Check

`check smoke` = `S3c_smoke.sh` + `S8_to_misura.py` … `C5_to_misura.py` (copiano). `check full` = `bash tools/sonda/C5_full.sh` (C3 rifatta, catene HLCA, LuCA, CellTypist, A5 con le quattro verità, md5, misura): 61 min con 20 processi, verde il 2026-11-30, radice `/mnt/micron/geo_spatialtrans/C5_full` (per rifarlo, radice nuova).

# Bilancio dell'errore

A1: stroma M-5 70 %, stroma M-4 19 %, tumore M-1 8 %. Al tetto: altro lavoro non si distingue.

A5 (dopo C5): delle 3 coppie discordi ne restano 2, tutte e due su b2c (b2c sotto E-naive ed E-gene; X1 9/10, simulato 0/10). A parità di rapporto dei conteggi b2c / E-naive il simulato si comporta come X1; cambia il rapporto (mediana X1 0,98 e 1,13, Ysub 0,81 e 0,80). Causa probabile, non provata: selezione delle cellule abbinate in X1 (rapporto 1,08 e 0,97 sulle tenute contro 0,93 e 0,88 su tutte); con i nuclei veri (C4) il simulato riproduce il rapporto su tutte le cellule. Prova più economica: tenere nel simulato le cellule con un criterio analogo all'abbinamento di X1, oppure misurare X1 su tutte le cellule con una verità Xenium per territorio. Decide Luca (metro).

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

Conferma 2 (nuova chat), dopo l'ok di Luca su REGOLA_CF: driver `tools/conferma/CF_run.sh` (percorsi fissi → variabili d'ambiente con predefinito di oggi; G-FROZEN su `H2_tumour_1`); aree V′ (750 µm, candidati prefiltrati per omologia, riserva (c)), T′, X1′; corsa unica (stima 2-3 h a 20 processi, da misurare); G-REV; pagina G3. Rischio: se driver, corsa e G3 non stanno in una sessione, proroga di 1.

# Aperti

- `results/F3.2/sheets/` non tracciato: lasciato com'è.
- Messaggio del commit dfc5fee: «A1» sta per A′ (apice perso in ASCII); la regola dice A′.
- `tools/conferma/CF_geom_*.py`: esplorativi, fuori dalla catena.
- `tools/okf.py check` rosso da SC1.
- REGOLA_S3c: 1,96 contro z = 1,959964 in f; ordine delle estrazioni bootstrap non scritto (G-REV C5). Nessun esito cambia.
- `C2_D.py`, `C3_D.py`, `C4_D.py`: D_se con F, differenze con f (uguali col metodo ii).
- `.venv-enact` non ricostruibile da script; modelli CellTypist in `~/.celltypist`.
- `results/misure.tsv`: la riga S9 registra solo A4.
- Cartelle di prova non usate per numeri: `C4_costr_dev`, `C5_costr_dev`, `C5_full_dev` in `/mnt/micron/geo_spatialtrans/`.
