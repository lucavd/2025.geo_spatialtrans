---
type: Rule
title: "C4, quarta prova della costruzione: i nuclei veri dell'area sorgente al posto dei dischi su centri casuali"
description: "Regola scritta e committata prima del calcolo: bilancio dell'errore di A5, ipotesi, bracci, cancelli, controprova, regole di esito per pezzo e affermazioni, attese."
status: stable
generated: { by: geo-agent/progetto-master, at: 2026-11-29T18:20:00+01:00 }
sources:
  - id: stato
    path: docs/STATO.md
  - id: a5c3
    path: results/costruzione/C3/A5_Ysub.json
  - id: diag
    path: results/costruzione/C4/diag/per_unit_X1_B_Ynuc_Ysub_H2real_H1real.csv
  - id: wins
    path: results/costruzione/C4/diag/pair_wins_X1_B_Ynuc_Ysub_H2real_H1real.csv
  - id: nn
    path: results/costruzione/C4/diag/ratio_by_nn_X1_B_Ynuc_Ysub_H2real_H1real.csv
  - id: rad
    path: results/costruzione/C4/diag/radial_X1_B_Ynuc_Ysub_H2real_H1real.csv
  - id: s4
    path: results/sonda/S4/D.json
---
# Perché

Dopo C3 il simulatore è Ysub: A1 regge (D 0,200), A5 non regge (−0,600 ± 0,065)[^a5c3]. Cancello G2 (Luca, 2026-11-29): costruzione 4 su A5, costruzione 5 con il check completo. Affermazione servita: A5. Sessione 4 di 5 della costruzione.

# Bilancio dell'errore di A5 (descrittivo, prima della regola)

Script di sola lettura `tools/sonda/C4_diag_geom.py`; numeri dalle tabelle in `results/costruzione/C4/diag/`.

1. Classifiche medie (guadagno): X1 E-cluster > E-area > b2c > E-gene > E-naive; Ysub (come B, Ynuc, Ymix, Ycp) E-area > E-cluster > E-gene > E-naive > b2c. Tre coppie discordi su dieci, tau 0,4, A5 = 0,4 − 1,0. Nel vero le tre coppie sono sistematiche: E-cluster > E-area in 10 aree su 10, b2c > E-naive e b2c > E-gene in 9 su 10; in Ysub 0 su 10 per tutte e tre[^wins]. Quote del divario: b2c 2 coppie su 3 (67 %), E-area/E-cluster 1 su 3 (33 %).
2. Nel simulato il guadagno segue i conteggi raccolti (tau fra conteggi e guadagno 0,8 in 20 aree su 20 di B; X1 in media 0,64). Conteggi di b2c relativi a E-area: X1 0,772 (stroma) e 0,779 (tumore), Ysub 0,677 e 0,688, B 0,622 e 0,650; E-naive: X1 0,754 e 0,801, Ysub 0,856 e 0,864[^diag].
3. La zona di b2c è la stessa: quadratini di nucleo e quadratini allargati per cellula uguali nei due bracci. Rapporto b2c / E-naive sui conteggi dei geni di ENACT, tutte le cellule: X1 0,931 e 0,878; Ysub 0,792 e 0,793; sulle sole cellule tenute di X1 1,077 e 0,971[^diag].
4. Non è il profilo radiale: rispetto al nucleo, Ysub riproduce il calo del vero fino a 4 quadratini e oltre è più ripido (stroma, 5-6 quadratini: 0,31 contro 0,47 di X1 e 0,53 di H2)[^rad]. Non è la maschera del tessuto (quadratini di b2c fuori tessuto < 0,1 %).
5. È la geometria dei nuclei. Nel simulato i centri sono un processo di Poisson e il nucleo è un disco: allungamento mediano (radice del rapporto degli autovalori) 1,08 e 1,27, nuclei con rapporto > 2 1 % e 2 %; nel vero 1,6-1,7 e 15-24 %, simile in H1, H2 e X1. Nel tumore simulato un nucleo su 3,6 ha un vicino entro 6 µm (0,277), nel vero da uno su 7 a uno su 5 (0,139-0,188)[^diag]. A parità di distanza dal vicino il rapporto b2c / E-naive resta più alto nel vero (stroma, vicino entro 5 µm: X1 1,435, Ysub 0,985)[^nn]: conta la forma, non solo la distanza. ENACT ritaglia con il Voronoi dei baricentri, bin2cell segue il nucleo: con nuclei allungati e affiancati ENACT perde più quadratini condivisi.
6. Residuo fuori dal simulatore: le cellule tenute di X1 (nucleo StarDist abbinato a un nucleo Xenium) hanno un rapporto più alto delle altre (punto 3). È una selezione del metro, non della simulazione; questa sessione non la tocca.
7. In S4 la geometria vera dell'area stessa (braccio G) non peggiorò D: 3,014 contro 3,151 del banale[^s4].

# Ipotesi (una)

Prendere dall'area sorgente, oltre ai tipi, anche i nuclei veri (forma e posizione) avvicina al vero la divisione dei quadratini fra b2c ed ENACT, e quindi la classifica: b2c sale sopra E-naive ed E-gene, E-cluster sale sopra E-area (più quadratini condivisi, che E-cluster divide con i profili dei gruppi).

# Bracci (codice: `tools/sonda/C4_sim_geo.py`, `tools/sonda/C4_patch_sim.py`)

Area sorgente: l'area successiva dello stesso tessuto in H2, la stessa dei tipi di Yalt, Ynuc, Ysub. Sottotipi, densità, pesi per anello (calcolati dai nuclei simulati), semi: quelli di Ysub.

- Y0: Ysub rigenerato dal codice nuovo (cancello G-ONE).
- Ygeo (il pezzo in prova): nuclei StarDist della sorgente incollati nella griglia dell'area misurata per posizione locale del quadratino, ristretti ai suoi quadratini in tissue; territorio = quadratino al baricentro più vicino, nucleo nella sua cellula (geometria V di S4); tipo = tipo trasferito di quella cellula (non tipizzata: la tipizzata più vicina).
- Ypos (controprova CP-SHAPE): come Ygeo, ma nucleo = disco di raggio r del banale attorno al baricentro vero.

Modifica del simulatore condiviso: in `simulate` l'asserzione sui pesi per anello non chiede più geo = B (percorso geo B identico, G-ONE).

# Catena e metro (invariati)

A5: codice di S8 invariato attraverso `tools/sonda/C4_A5.py` (copia di `C3_A5.py`), guadagno, `a5_core` di S9 (B = 2000, `default_rng(20261201)`). Differenza appaiata Δ = A5(a) − A5(b) sulle stesse repliche (le estrazioni di `a5_core` non dipendono dai dati); se = deviazione standard delle differenze per replica; intervallo Δ ± 2 se. D: catena di S3 (bin2cell + RCTD con HLCA) solo su Ygeo, `tools/sonda/C4_D.py` (come `C3_D.py`), stessi indici bootstrap, metodo (ii), f = 1,584; differenza appaiata come C3. Corsa: `tools/sonda/C4_run.sh`, 10 processi.

# Cancelli (se uno fallisce, i numeri non si leggono)

| id | controllo | esito richiesto |
|---|---|---|
| G-CODE | `S4_test.py` dopo la modifica | 16/16 |
| G-ONE | Y0 = Ysub di C3: conteggi, nuclei, tipi, territori | 10/10 bit per bit |
| G-GEO | Ygeo: nuclei = nuclei della sorgente nei quadratini in tissue, tipi delle tipizzate = sorgente; Ypos: ogni quadratino di nucleo entro r dal baricentro vero; tutti: territori coprono il tessuto, nuclei nel proprio territorio, nessun UMI fuori tessuto, UMI totali entro 1 % di Ysub | 30/30 (`gates_sim.json`) |
| G-INT | A5 di Y0 per area = Ysub di C3; A5(Ysub) = `A5_Ysub.json` di C3; repliche appaiate (G-PAIR); `C4_D.py` ritrova D e intervalli di C3; md5 dei file letti prima e dopo | uguali; ≤ 1e-12 |
| G-REV | un sotto-agente ricalcola dalle tabelle per area A5 dei bracci, le differenze appaiate, D(Ygeo) e la sua differenza con Ysub, con codice proprio | entro 1e-9 |

# Regole di esito (scritte prima)

1. Pezzo (livello: pezzo). Ygeo entra se l'intervallo di A5(Ygeo) − A5(Ysub) sta tutto sopra 0 e A1 regge con Ygeo (D + 2 se ≤ 1,336). Se A5 sale ma A1 non regge, non entra: è una regressione e va a Luca. Altrimenti il simulatore resta Ysub: è un colpo sull'ipotesi (la prima sulla geometria).
2. Controprova CP-SHAPE. Passa se l'intervallo di A5(Ygeo) − A5(Ypos) sta tutto sopra 0. Se la regola 1 passa e CP-SHAPE fallisce, Ygeo entra comunque (posizioni e forma arrivano insieme dall'area sorgente, nessun costo in più) e la voce del bilancio si rinomina «posizione dei nuclei».
3. A5 (livello: affermazione), regola di S9 sul simulatore dopo la regola 1: regge se A5 − 2 se ≥ −0,2; non regge se A5 + 2 se < −0,2; altrimenti incerta.
4. A1 (livello: affermazione) sul simulatore dopo la regola 1, regola di C3.
5. Uscita di G1 (livello: obiettivo): estremo inferiore di D del simulatore > 2,151.
6. A2, regola di S9 sul simulatore dopo la regola 1.
7. A4 non si misura (la rifà il check completo della costruzione 5).
8. Se A5 non regge dopo questa sessione, non c'è una seconda prova sulla geometria in costruzione: il residuo (selezione delle cellule abbinate in X1, punto 6) si porta a Luca prima della conferma, come limite dichiarato o come scelta del metro.

# Attese (scritte prima)

| id | attesa | giudizio |
|---|---|---|
| P1 | A5(Ygeo) circa −0,3 | numero per il registro (atteso della sessione) |
| P2 | rapporto b2c / E-naive (tutte le cellule) di Ygeo fra 0,85 e 0,97 in tutti e due i tessuti (X1 0,931 e 0,878; Ysub 0,79), e Ypos sotto Ygeo in tutti e due | confermata se entrambe |
| P3 | E-cluster > E-area in Ygeo in almeno 7 aree su 10 (X1 10, Ysub 0) | confermata se ≥ 7 |
| P4 | b2c > E-naive in Ygeo in almeno 7 aree su 10 (X1 9, Ysub 0) | confermata se ≥ 7 |
| P5 | D(Ygeo) − D(Ysub): intervallo che contiene 0 (S4: geometria vera −0,14 sul banale) | confermata se contiene 0 |
| P6 | CP-SHAPE passa | regola della controprova |

Il rapporto delle cellule tenute di X1 (1,08 e 0,97) resta fuori portata (punto 6): anche con P2 confermata, b2c può restare sotto E-naive in alcune aree.

# Prova del codice prima della regola

Un'area (H2 tumore 1) in `/mnt/micron/geo_spatialtrans/C4_costr_dev`, nessuna misura letta: G-CODE 16/16; Y0 identico a Ysub (conteggi e territori); Ygeo 2.155 cellule (nuclei della sorgente 2.155; Y0 1.759), UMI totali +0,09 % su Y0, nessun UMI fuori tessuto.

[^stato]: docs/STATO.md
[^a5c3]: results/costruzione/C3/A5_Ysub.json
[^diag]: results/costruzione/C4/diag/per_unit_X1_B_Ynuc_Ysub_H2real_H1real.csv
[^wins]: results/costruzione/C4/diag/pair_wins_X1_B_Ynuc_Ysub_H2real_H1real.csv
[^nn]: results/costruzione/C4/diag/ratio_by_nn_X1_B_Ynuc_Ysub_H2real_H1real.csv
[^rad]: results/costruzione/C4/diag/radial_X1_B_Ynuc_Ysub_H2real_H1real.csv
[^s4]: results/sonda/S4/D.json

# Esito (scritto dopo il calcolo, 2026-11-29; le sezioni sopra non sono cambiate)

Da `results/costruzione/C4/A5.json`, `D.json`, `gates_sim.json`, `diag/*_X1_Ysub_Ygeo_Ypos.csv`, `grev_C4.json`. Cancelli: G-CODE 16/16; G-ONE 10/10 (Y0 = Ysub bit per bit); G-GEO 30/30 (UMI totali entro 0,33 % di Ysub); G-INT: D e intervalli di C3 ritrovati (84 valori, scarto 0), A5(Ysub) = C3, G-PAIR, G-MD5 (424 file); G-REV (sotto-agente con codice proprio: 208 quantità, scarto massimo 1,1e-16).

Correzione dello strumento di un cancello: il confronto «A5 di Y0 per area = Ysub di C3» in `C4_A5.py` dava falso perché prendeva Y0 dal JSON e Ysub da un CSV riletto (la rilettura del CSV in pandas non restituisce sempre l'ultima cifra binaria). Rilette entrambe dai CSV, le 50 righe coincidono esattamente (punteggio, punteggio permutato, cellule tenute); A5 identico (−0,600, se 0,06487). Il cancello è passato nella sostanza; il codice non è stato cambiato dopo il calcolo.

| regola o attesa | valore | esito |
|---|---|---|
| 1, pezzo: A5(Ygeo) − A5(Ysub) | 0,000 (−0,004; 0,004) | non entra: colpo sull'ipotesi; il simulatore resta Ysub |
| 2, CP-SHAPE: A5(Ygeo) − A5(Ypos) | −0,017 (−0,182; 0,148) | non passa |
| 3, A5 (Ysub) | −0,600 ± 0,065 | non regge |
| 4, A1 (Ysub) | 0,200, se 0,470 | regge (con Ygeo: −0,487, se 0,772, reggerebbe) |
| 5, uscita di G1 | estremo inferiore −0,777 | non scatta |
| 6, A2 (Ysub) | 2, se 2,32 | come C3 |
| P1: A5(Ygeo) circa −0,3 | −0,600 (Ypos −0,583) | registro |
| P2: rapporto b2c / E-naive di Ygeo fra 0,85 e 0,97, Ypos sotto | Ygeo 0,908 stroma, 0,862 tumore; Ypos 0,907 e 0,858 (sotto di 0,0007 e 0,004, senza incertezza) | confermata alla lettera; forma e posizione non si distinguono |
| P3: E-cluster > E-area in ≥ 7/10 | 0/10 | smentita |
| P4: b2c > E-naive in ≥ 7/10 | 2/10 (2 stroma, 0 tumore) | smentita |
| P5: D(Ygeo) − D(Ysub) contiene 0 | −0,687 (−1,877; 0,502) | confermata |
| P6: CP-SHAPE passa | vedi sopra | smentita |

Guadagni medi (Ysub → Ygeo): b2c 0,622 → 0,646, E-naive 0,670 → 0,671, E-area 0,717 → 0,737, E-cluster 0,693 → 0,703; X1: 0,199; 0,187; 0,205; 0,208. Classifica invariata, tau 0,4. La geometria di Ygeo è quella del vero: allungamento mediano 1,69 e 1,59 (X1 1,71 e 1,61), vicini entro 6 µm 0,31 e 0,15 (X1 0,27 e 0,14).

Lettura: il meccanismo dei punti 3 e 5 si è spostato come previsto (P2), ma la classifica no; quindi nel simulato la classifica non dipende dal rapporto dei conteggi. Ipotesi per il bilancio, non provata: nel simulato la verità di una cellula sono i suoi UMI realizzati, di cui i conteggi assegnati sono un sottoinsieme; il coseno cresce con la quota raccolta (tau fra conteggi e guadagno 0,8 in 20 aree su 20 di B). In X1 la verità è una misura indipendente (Xenium). Regola 8: nessuna seconda prova sulla geometria; il residuo va a Luca prima della conferma.
