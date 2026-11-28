---
type: Rule
title: "C1, prima prova della costruzione: le letture addensate intorno al nucleo sopra i tipi presi da un'altra area"
description: "Regola scritta e committata prima della catena: braccio, parametri tarati su H2, cancelli, controprova, regole di esito per pezzo, affermazioni e obiettivo, attese."
status: stable
generated: { by: geo-agent/progetto-master, at: 2026-11-28T20:55:00+01:00 }
sources:
  - id: g1
    path: docs/sonda/G1.md
  - id: r6
    path: docs/sonda/REGOLA_S6.md
  - id: d6
    path: results/sonda/S6/D.json
  - id: pm6
    path: results/sonda/S6/per_measure.csv
  - id: diag
    path: results/costruzione/C1/diag_nuc.csv
  - id: prof
    path: results/costruzione/C1/nuc_profile.json
  - id: pred
    path: results/costruzione/C1/prediction.json
---
# Perché

A G1 Luca ha deciso la costruzione con il messaggio ristretto: il simulatore prende la disposizione dei tipi da un'area vera diversa da quella misurata (braccio Yalt di S6[^r6]) e ci costruisce sopra le letture[^g1]. D(Yalt) = 1,735 h, intervallo (1,190; 2,489)[^d6]. In Yalt la voce M-1 (quota degli UMI nei nuclei allargati da bin2cell) fa il 66 % della somma dei q delle 12 voci: tumore q = 14,90, stroma q = 8,83 su 36,11[^pm6]. Nel simulato le letture sono uniformi nel territorio della cellula; nel vero si addensano intorno al nucleo. Affermazioni servite: A1 (misura principale) e A5. Sessione 1 di 5 della costruzione.

# Che cosa dicono già i dati di taratura (descrittivo, prima della regola)

`tools/sonda/C1_diag_nuc.py`[^diag], quadratini in_reg delle 5 aree per tessuto. La densità degli UMI relativa alla media cala con la distanza dal quadratino di nucleo più vicino; il simulato è piatto.

| anello (µm dal nucleo) | nucleo | ≤ 2,9 | ≤ 4,5 | ≤ 6,5 | ≤ 10 | > 10 |
|---|---|---|---|---|---|---|
| tumore, H2 (w usato) | 1,431 | 1,269 | 1,155 | 1,073 | 0,940 | 0,495 |
| tumore, H1 (solo descrittivo) | 1,414 | 1,256 | 1,139 | 1,054 | 0,922 | 0,551 |
| stroma, H2 (w usato) | 1,753 | 1,516 | 1,301 | 1,130 | 0,918 | 0,355 |
| stroma, H1 (solo descrittivo) | 1,768 | 1,506 | 1,271 | 1,100 | 0,907 | 0,439 |

Valori sommati sulle 5 aree (numeratori e denominatori), da `nuc_profile.json`[^prof]. La quota di quadratini nei nuclei allargati è quasi uguale fra vero e simulato (stroma 0,343 contro 0,360, tumore 0,391 contro 0,375): lo scarto di M-1 viene dalla densità, non dalla geometria. Un rapporto a due livelli (nucleo contro resto, 1,82 nello stroma) darebbe M-1 circa 0,40 contro 0,50 del vero: la scelta del profilo per anello la fanno i dati.

# Braccio

Ynuc = Yalt con un peso per quadratino in tissue: w dell'anello della sua distanza dal quadratino di nucleo del simulato più vicino (bordi 0,1; 2,9; 4,5; 6,5; 10 µm). Per cellula n ~ Poisson(ρ × somma dei pesi del territorio / peso medio dell'area), ogni UMI in un quadratino del territorio con probabilità proporzionale al peso. ρ, geometria, tipi, profili di espressione, seme della simulazione: quelli di Yalt (`default_rng([20261129, 0, i, 0])`). w tarato su H2 come gli altri parametri del banale (`tools/sonda/C1_params.py`); è un profilo di 6 numeri per tessuto, non una copia dei conteggi per quadratino (quella era il braccio U di S4).

Codice: argomento `bin_weight` di `tools/sonda/S4_sim_arms.simulate` (con i pesi assenti il percorso è quello di prima), `tools/sonda/C1_sim_nuc.py`, `C1_D.py`, `C1_A5.py`, `C1_run.sh`, `C1_md5.sh`. Uscite in `/mnt/micron/geo_spatialtrans/C1_costr/`, un file per unità, rilanciabile.

# Catena e metro (invariati)

Catena di S3 (`tools/sonda/S3_chain.sh`, bin2cell + RCTD con HLCA, seme RCTD invariato), tabella con `S3_table.py`, D con le funzioni di `S3c_D.py` attraverso `S6_D.py` senza modifiche: stessi indici bootstrap (seme 20261123, B = 2000), metodo (ii), f = 1,584. Un seme di simulazione, 10 aree, unità indipendente l'area.

# Cancelli (se uno fallisce, i numeri non si leggono)

| id | controllo | esito richiesto |
|---|---|---|
| G-CODE | `S4_test.py` dopo la modifica | 16/16 |
| G-ONE | Yone (pesi tutti 1, stesso codice) rigenera Yalt di S6: conteggi, nuclei, tipi | 10/10 bit per bit |
| G-ID | Ynuc e Yrand: nuclei e tipi identici a Yalt; nessun UMI fuori tessuto; totale in tissue entro 4 deviazioni Poisson da ρ × quadratini; profilo realizzato di Ynuc per anello entro 4 deviazioni Poisson dall'atteso; territori salvati coprono il tessuto | 30/30 (G-ID, G-RHO, G-PROF, G-TERR in `gates_sim.json`) |
| G-INT | `C1_D.py` ritrova D e intervalli di tutti i bracci di S6 (`results/sonda/S6/D.json`); md5 dei file letti prima e dopo; a5_core ritrova `results/sonda/S9/A5_gain.json` | ≤ 1e-12; uguali; ≤ 1e-12 |
| G-REV | un sotto-agente ricalcola dalla tabella D(Ynuc), D(Yrand), la differenza appaiata con Yalt e A2 con codice proprio | entro 1e-9 |

# Regole di esito (scritte prima)

Tumore + stroma, metodo (ii); differenza appaiata = D(a) − D(b) con semi-ampiezza f × metà dell'intervallo percentile al 95 % della differenza bootstrap.

1. Pezzo (livello: pezzo). Le letture addensate entrano nel simulatore se l'intervallo di D(Ynuc) − D(Yalt) sta tutto sotto 0. Altrimenti non entrano e il simulatore resta Yalt.
2. A1 (livello: affermazione). Valore = D del simulatore dopo la regola 1 (Ynuc se entra, altrimenti Yalt), se = f × deviazione standard bootstrap. Regge se D + 2 se ≤ 1,336; non regge se D − 2 se > 1,336; altrimenti incerta.
3. Uscita di G1 (livello: obiettivo). Se l'estremo inferiore dell'intervallo di D(Ynuc) supera 2,151, torniamo da Luca con la proposta di chiudere.
4. A5 (livello: affermazione), regola di S9 invariata con Ynuc al posto di B: A5 = S5c − T5 sul guadagno rispetto alla verità permutata; regge se A5 − 2 se ≥ −0,2.
5. A2, regola di S9 con Ynuc: numero di voci oltre il tetto più largo per voce (T_max = 0,806); regge a 0.
6. A4 non si misura in questa sessione: chiede altre due catene complete sullo stesso braccio (RCTD con LuCA, CellTypist). Si misura con il controllo completo, se il pezzo entra. Il quadro la riporta come «non misurata con il simulatore nuovo».

# Controprova

CP-RAND: Yrand ha gli stessi pesi e la stessa eterogeneità, ma intorno ai nuclei di un secondo disegno indipendente del banale (seme `default_rng([20261130, i])`), quindi non allineati ai nuclei che bin2cell vede. Passa se l'intervallo di D(Yrand) − D(Ynuc) sta tutto sopra 0. Se fallisce, il guadagno viene dall'eterogeneità della densità e non dal suo addensarsi sul nucleo: la voce del bilancio si rinomina e la regola 1 si legge così.

# Attese (scritte prima)

| id | attesa | giudizio |
|---|---|---|
| P1 | D(Ynuc) circa 0,96 h (previsione a tabella vuota: M-1 e M-2 calcolati con le intensità attese sui nuclei allargati di Yalt, le altre 4 misure come Yalt[^pred]) | numero per il registro (atteso della sessione) |
| P2 | M-1 di Ynuc vicino al vero: previsto 0,474 nel tumore e 0,497 nello stroma (vero 0,499 e 0,496) | confermata se le due voci M-1 di Ynuc stanno entro T_max |
| P3 | Il guadagno sulla verità permutata dei 5 metodi scende sul simulato rispetto al banale di S9 (0,58-0,70) verso X1 (0,19-0,21) | confermata se scende per tutti e 5 |
| P4 | CP-RAND passa | regola della controprova |

# Nota scritta prima del calcolo: precisione e soglia

L'intervallo di D(Yalt) è largo (semi-ampiezza circa 0,65), perché viene dalla variabilità fra le 5 aree per tessuto. Con D(Ynuc) intorno a 1, D + 2 se supera quasi certamente 1,336: A1 «incerta» è probabile per costruzione anche se la previsione si avvera. Il confronto appaiato con Yalt (regola 1) è invece più preciso, perché le aree sono le stesse. La regola non si cambia per questo.

Prima di scrivere la regola il codice è stato provato su un'area (H2 tumore 1) in una cartella di prova: `S4_test.py` 16/16, Yone identico a Yalt, M-1 approssimato con i nuclei allargati di Yalt 0,470 (Ynuc) e 0,373 (Yrand, uguale al piatto). Nessuna misura della catena è stata letta.

# Calcolo

Sul server girano 4 processi R della tesi; Tctl 80 °C all'apertura. Al più 5 processi per questa corsa (file `WORKERS`), sotto il tetto di 50 core e il limite termico. A5: 10 unità da circa 2 minuti. Catena: 20 unità da circa 34 minuti (RCTD), circa 2,3 ore. Prima A5, poi Ynuc, poi Yrand.

[^g1]: docs/sonda/G1.md
[^r6]: docs/sonda/REGOLA_S6.md
[^d6]: results/sonda/S6/D.json
[^pm6]: results/sonda/S6/per_measure.csv
[^diag]: results/costruzione/C1/diag_nuc.csv
[^prof]: results/costruzione/C1/nuc_profile.json
[^pred]: results/costruzione/C1/prediction.json

# Esito (scritto dopo il calcolo, 2026-11-28; le sezioni sopra non sono cambiate)

Da `results/costruzione/C1/D.json`, `A5.json`, `gates_sim.json`. Cancelli: tutti passati (G-REV nella riga di chiusura di `STATO.md`).

| regola o attesa | valore | esito |
|---|---|---|
| 1, pezzo: D(Ynuc) − D(Yalt) | −0,911 (−1,348; −0,474) | entra |
| 2, A1: D(Ynuc) | 0,824, se 0,401; D + 2 se = 1,625 | incerta |
| 3, uscita di G1: estremo inferiore di D(Ynuc) | 0,155 | non scatta |
| 4, A5 | −0,600 ± 0,066 | non regge |
| 5, A2 | 2 voci oltre 0,806 (tumore M-4 1,74; stroma M-5 2,62) | non regge |
| CP-RAND: D(Yrand) − D(Ynuc) | +0,884 (0,443; 1,325) | passa |
| P1: D(Ynuc) circa 0,96 | 0,824 | registro |
| P2: M-1 di Ynuc entro T_max | tumore 0,51, stroma −0,55 | confermata |
| P3: guadagno dei 5 metodi scende | 0,62-0,71 contro 0,58-0,70 del banale | smentita |
