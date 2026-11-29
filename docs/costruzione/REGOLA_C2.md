---
type: Rule
title: "C2, seconda prova della costruzione: ogni cellula con un profilo proprio, fatto di una miscela dei profili dei tipi presa da una cellula vera di un'altra area"
description: "Regola scritta e committata prima della catena: diagnostica descrittiva, bracci, cancelli, controprova, regole di esito per pezzo, affermazioni e obiettivo, attese."
status: stable
generated: { by: geo-agent/progetto-master, at: 2026-11-29T11:45:00+01:00 }
sources:
  - id: stato
    path: docs/STATO.md
  - id: c1d
    path: results/costruzione/C1/D.json
  - id: c1pm
    path: results/costruzione/C1/per_measure.csv
  - id: diag
    path: results/costruzione/C2/diag_het.csv
  - id: pred
    path: results/costruzione/C2/prediction.json
---
# Perché

Dopo C1 il simulatore è Ynuc, con D = 0,824 (intervallo 0,155; 1,665)[^c1d]. La voce più grande del bilancio è lo stroma M-5, q = 6,84 su una somma dei q positivi di 11,35[^c1pm]. M-5 è la quota dei quadratini da 8 µm con un nucleo in cui il primo tipo di RCTD coincide con il tipo trasferito al nucleo. Nel simulato vale 0,875, nel vero 0,584: ogni cellula simulata estrae i geni dal profilo medio del suo tipo, quindi RCTD e il trasferimento delle etichette la riconoscono troppo bene[^stato]. Affermazioni servite: A1 (misura principale), con A2 e A5. Sessione 2 di 5 della costruzione.

# Che cosa dicono già i dati (descrittivo, prima della regola)

`tools/sonda/C2_diag_het.py`[^diag], 10 aree, senza RCTD sui bracci nuovi. Le varianti tengono di Ynuc i quadratini, gli UMI per quadratino e la cellula di ogni quadratino; cambiano solo i geni. M-5 approssimata = tipo più verosimile del quadratino da 8 µm (multinomiale sul riferimento HLCA) contro il tipo del nucleo. Dispersione = stima a momenti oltre Poisson sui nuclei allargati, per tipo trasferito. Controlli: conteggi da 8 µm ricostruiti uguali a quelli della catena; etichette ricalcolate uguali a quelle salvate; M-3, M-4, M-5, M-6 ricalcolate uguali alla catena per V, Ynuc e AE in tutte le 10 aree (differenza 0).

Medie sulle 5 aree per tessuto:

| braccio | | M-5 appross. stroma | M-5 RCTD stroma | M-3 stroma | dispersione stroma | M-5 appross. tumore | M-5 RCTD tumore | M-3 tumore | dispersione tumore |
|---|---|---|---|---|---|---|---|---|---|
| V | vero H2 | 0,860 | 0,584 | 0,480 | 0,92 | 0,835 | 0,402 | 0,683 | 0,45 |
| Ynuc | simulatore di oggi | 0,975 | 0,875 | 0,494 | -0,00 | 0,943 | 0,581 | 0,682 | -0,00 |
| AE | S4, profili veri sul posto | 0,889 | 0,619 | 0,473 | 1,05 | 0,867 | 0,414 | 0,677 | 0,70 |
| Gm | gamma, dispersione del vero | 0,970 | n.d. | 0,508 | 0,91 | 0,936 | n.d. | 0,678 | 0,44 |
| Ycp | profili copiati da un'altra area | 0,900 | n.d. | 0,511 | 1,66 | 0,879 | n.d. | 0,689 | 1,35 |
| Ymix | pesi di miscela da un'altra area | 0,916 | n.d. | 0,571 | 0,12 | 0,889 | n.d. | 0,729 | 0,07 |

| braccio | M-5 approssimata meno Ynuc, media (min; max) su 5 aree |
|---|---|
| V | stroma -0,115 (-0,178; -0,063) ; tumour -0,108 (-0,154; -0,072) |
| AE | stroma -0,085 (-0,143; -0,052) ; tumour -0,076 (-0,128; -0,045) |
| Ycp | stroma -0,075 (-0,114; -0,049) ; tumour -0,064 (-0,094; -0,045) |
| Ymix | stroma -0,058 (-0,071; -0,046) ; tumour -0,054 (-0,062; -0,039) |
| Gm | stroma -0,004 (-0,008; +0,001) ; tumour -0,007 (-0,024; +0,010) |
| G1.0 | stroma -0,002 (-0,011; +0,005) ; tumour -0,009 (-0,024; +0,006) |

Lettura: la M-5 approssimata ordina i bracci come RCTD (V, AE, Ynuc), ma comprime le differenze circa di un fattore 2,5. Il rumore gamma indipendente per gene non la sposta, anche con la dispersione del vero (Gm). La sposta la struttura del profilo: le cellule vere stanno in parte fra un tipo e l'altro. Ymix ottiene circa l'80 % dell'effetto di Ycp copiando solo i pesi di miscela, ma alza M-3 (quota di marcatori di altri tipi): stroma 0,571 contro 0,480 del vero.

Una prima versione della diagnostica confrontava, per V e AE, i tipi con i nuclei di Ynuc (spazio di etichette sbagliato) e dava M-5 approssimata 0,23: corretta prima di leggere i numeri qui sopra (giro v2); le altre colonne erano identiche.

# Bracci (codice: `tools/sonda/C2_sim_het.py`, argomento `cell_profile` di `S4_sim_arms.simulate`)

Base: Ynuc di C1, stesso seme della simulazione, quindi stessa geometria, stessi tipi, stessi UMI per cellula e per quadratino. I geni di ogni cellula si estraggono con un flusso casuale separato, seme `default_rng([20261202, braccio, i])`. Cellule vere: area successiva dello stesso tessuto in H2 (la stessa da cui Yalt prende i tipi), cellule misurate con tipo trasferito e almeno 100 UMI nel nucleo allargato.

- Y0: nessun profilo per cellula (cancello G-ONE).
- Ymix (il pezzo in prova): la cellula simulata di tipo t prende a caso una cellula vera di tipo t e ne usa i pesi di miscela sui profili medi dei tipi del banale, stimati per massima verosimiglianza multinomiale (EM, 300 iterazioni) sui conteggi del nucleo allargato; profilo = pesi × profili. Verità per cellula salvata: pesi e cellula sorgente.
- Ycp (riferimento): profilo = conteggi normalizzati del nucleo allargato di quella cellula vera. Si misura ma non entra nel simulatore: allargare ciò che si copia dalla sezione vera, dai tipi ai profili interi, è una scelta di disegno di Luca.
- Gm (controprova): profilo medio del tipo × Gamma(1/φ, φ) indipendente per gene; φ = 1,329 nello stroma e 0,575 nel tumore, cioè il valore per cui la dispersione stimata sull'uscita ritrova quella di V (0,91 contro 0,92; 0,44 contro 0,45).

# Catena e metro (invariati)

Catena di S3 (`S3_chain.sh`, bin2cell + RCTD con HLCA, seme RCTD invariato), tabella con `S3_table.py`, D con le funzioni di `S3c_D.py` attraverso `S6_D.add` senza modifiche: stessi indici bootstrap (seme 20261123, B = 2000), metodo (ii), f = 1,584. Un seme di simulazione, 10 aree, unità indipendente l'area. A5 con il codice di C1 (`C2_A5.py`). D con `C2_D.py`.

# Cancelli (se uno fallisce, i numeri non si leggono)

| id | controllo | esito richiesto |
|---|---|---|
| G-CODE | `S4_test.py` dopo la modifica di `simulate` | 16/16 |
| G-ONE | Y0 rigenera Ynuc di C1: conteggi, nuclei, tipi | 10/10 bit per bit |
| G-ID | Ymix, Ycp, Gm: nuclei, tipi, territori e UMI per quadratino identici a Ynuc, nessun UMI fuori tessuto; verità per cellula completa (pesi ≥ 0 con somma 1 e sorgente per Ymix, sorgente per Ycp); geni diversi da Ynuc | 30/30 (`gates_sim.json`: G-ID, G-TRUTH) |
| G-INT | `C2_D.py` ritrova D e intervalli di tutti i bracci di C1; md5 dei file letti prima e dopo; a5_core ritrova `results/sonda/S9/A5_gain.json` | ≤ 1e-12; uguali; ≤ 1e-12 |
| G-REV | un sotto-agente ricalcola dalla tabella D(Ymix), D(Gm), D(Ycp), le differenze appaiate con Ynuc e Ymix e A2 con codice proprio | entro 1e-9 |

# Regole di esito (scritte prima)

Tumore + stroma, metodo (ii); differenza appaiata = D(a) − D(b) con semi-ampiezza f × metà dell'intervallo percentile al 95 % della differenza bootstrap.

1. Pezzo (livello: pezzo). Ymix entra nel simulatore se l'intervallo di D(Ymix) − D(Ynuc) sta tutto sotto 0. Altrimenti non entra e il simulatore resta Ynuc: è un colpo sull'ipotesi.
2. A1 (livello: affermazione). Valore = D del simulatore dopo la regola 1, se = f × deviazione standard bootstrap. Regge se D + 2 se ≤ 1,336; non regge se D − 2 se > 1,336; altrimenti incerta.
3. Uscita di G1 (livello: obiettivo). Se l'estremo inferiore dell'intervallo di D del simulatore supera 2,151, torniamo da Luca con la proposta di chiudere.
4. A5 (livello: affermazione), regola di S9 invariata con il simulatore dopo la regola 1: regge se A5 − 2 se ≥ −0,2.
5. A2, regola di S9 con il simulatore dopo la regola 1 (T_max = 0,806); regge a 0.
6. A4 non si misura in questa sessione (servono le catene U e C su questo braccio); il quadro la riporta come non misurata con il simulatore nuovo.
7. Ycp (riferimento, nessun livello): se l'intervallo di D(Ycp) − D(Ymix) sta tutto sotto 0, la scelta di copiare i profili interi va a Luca con i numeri; altrimenti non se ne parla.

# Controprova

CP-GAM: Gm ha la stessa quantità di eterogeneità del vero, misurata con lo stesso stimatore, ma senza struttura fra i tipi. Passa se l'intervallo di D(Gm) − D(Ymix) sta tutto sopra 0. Se fallisce, il guadagno di Ymix non viene dalla struttura della miscela: la voce del bilancio si rinomina e la regola 1 si legge così.

# Attese (scritte prima)

Da `results/costruzione/C2/prediction.json`[^pred]: area per area si parte da Ynuc; M-1 e M-2 invariate per costruzione; M-3 = valore esatto della diagnostica; M-5 e M-6 = Ynuc + pendenza × variazione dell'approssimata, pendenza dalla retta catena-approssimata sui bracci V, Ynuc, AE (variante: rapporto degli scarti); M-4 = Ynuc, non prevista.

| id | attesa | giudizio |
|---|---|---|
| P1 | D(Ymix) circa 0,38 (0,373 con la variante); D(Gm) circa 0,77; D(Ycp) circa −0,34 | numeri per il registro (atteso della sessione: 0,38) |
| P2 | M-5 di Ymix sotto Ynuc in ogni area; medie previste stroma 0,719, tumore 0,488 (vero 0,584 e 0,402) | confermata se sotto Ynuc in 10 aree su 10 |
| P3 | M-3 di Ymix sale sopra il vero: previsto stroma 0,571, tumore 0,729 (vero 0,480 e 0,683) | confermata se la media dello stroma supera 0,52 |
| P4 | Gm non migliora D: l'intervallo di D(Gm) − D(Ynuc) contiene 0 | regola dell'intervallo |
| P5 | M-4 del tumore sale verso il vero (in AE sale: 0,859 contro 0,734 di Ynuc) | confermata se Ymix supera Ynuc in almeno 4 aree su 5 |
| P6 | CP-GAM passa | regola della controprova |

# Nota scritta prima del calcolo: precisione e soglia

Con D(Ymix) intorno a 0,38 e un se simile a quello di Ynuc (0,40), D + 2 se starebbe intorno a 1,2, sotto la soglia di 1,336: A1 potrebbe reggere, ma il margine è piccolo rispetto all'incertezza della previsione. La M-4 del tumore (q = 3,04 in Ynuc) resta la voce più grande prevista. La previsione di Ycp sotto il tetto (0,336) segnala che copiare i profili interi dalla sezione di taratura porta nel simulato le particolarità di H2, che il metro premia: è il motivo della regola 7.

# Calcolo

Server libero all'apertura (carico 0,07, Tctl 40 °C). 10 processi per la catena (file `WORKERS`), sotto il tetto di 50 core e il limite termico di circa 20-28. Simulazione: pochi secondi per area. A5: 20 unità da circa 2 minuti. Catena: 30 unità da circa 34 minuti (RCTD), circa 1,7 ore con 10 processi.

[^stato]: docs/STATO.md
[^c1d]: results/costruzione/C1/D.json
[^c1pm]: results/costruzione/C1/per_measure.csv
[^diag]: results/costruzione/C2/diag_het.csv
[^pred]: results/costruzione/C2/prediction.json

# Esito (scritto dopo il calcolo, 2026-11-29; le sezioni sopra non sono cambiate)

Da `results/costruzione/C2/D.json`, `A5_Ymix.json`, `A5_Ycp.json`, `gates_sim.json`, `per_measure.csv`. Cancelli: G-CODE 16/16, G-ONE 10/10, G-ID e G-TRUTH 30/30, G-INT 0 su 60 valori, G-MD5, G-A5ID, G-REV (sotto-agente con codice proprio: 64 quantità, differenza massima 3,6e-15, `grev_C2.csv`).

| regola o attesa | valore | esito |
|---|---|---|
| 1, pezzo: D(Ymix) − D(Ynuc) | +0,827 (−0,163; 1,817) | non entra: colpo |
| 2, A1: D(Ynuc) | 0,824, se 0,401; D + 2 se = 1,625 | incerta (invariata) |
| 3, uscita di G1: estremo inferiore di D(Ynuc) | 0,155 | non scatta |
| 4, A5 (Ynuc, da C1) | −0,600 ± 0,066; con Ymix −0,605 ± 0,069, con Ycp −0,803 ± 0,068 | non regge |
| 5, A2 (Ynuc) | 2 voci oltre 0,806 | non regge |
| 7, Ycp − Ymix | −1,109 (−2,851; 0,632) | non scatta: nessuna decisione per Luca |
| CP-GAM: D(Gm) − D(Ymix) | −1,122 (−2,357; 0,112) | fallita |
| P1: D(Ymix) circa 0,38 | 1,650 (0,684; 3,106); Gm 0,528; Ycp 0,541 | registro |
| P2: M-5 di Ymix sotto Ynuc | 10 aree su 10; stroma 0,754, tumore 0,520 | confermata |
| P3: M-3 stroma di Ymix sopra 0,52 | 0,573 | confermata |
| P4: D(Gm) − D(Ynuc) contiene 0 | −0,296 (−0,633; 0,041) | confermata |
| P5: M-4 tumore di Ymix sopra Ynuc | 0,612 contro 0,734, sotto in 5 aree su 5 | smentita |
| P6: CP-GAM passa | vedi sopra | smentita |

Perché la previsione ha sbagliato: M-4 (quota di singoletti di RCTD) era tenuta al valore di Ynuc perché non prevedibile senza RCTD, ed è la voce che ha deciso. Con Ymix i singoletti scendono in 10 aree su 10 (stroma 0,610, tumore 0,612; vero 0,775 e 0,812) e i doppietti certi salgono in 10 su 10: una cellula fatta come miscela di profili di tipi è un doppietto per il modello di RCTD. Con i profili veri (Ycp) i singoletti salgono sopra il vero (stroma 0,901); con Gm salgono verso il vero (tumore 0,763). M-5 e M-3 sono usciti come previsti.

Anomalia spiegata: nella catena i nuclei allargati dei bracci nuovi differiscono da quelli di Ynuc in 600-800 quadratini per area (circa lo 0,6 %), perché bin2cell 0.3.5 decide i quadratini equidistanti fra due nuclei con la vicinanza nella PCA dell'espressione (`expand_labels`). La diagnostica, che riusava i nuclei allargati di Ynuc, era approssimata per quei quadratini; M-2 cambia di 0,03 UMI su 361, M-3 prevista 0,571 e osservata 0,573.
