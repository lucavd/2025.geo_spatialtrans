---
type: Rule
title: "C3, terza prova della costruzione: i tipi larghi divisi in sottotipi stimati dai dati, ognuno con il suo profilo e la sua quantità di RNA"
description: "Regola scritta e committata prima della catena: diagnostica descrittiva, bracci, cancelli, controprova, regole di esito per pezzo, affermazioni e obiettivo, attese."
status: stable
generated: { by: geo-agent/progetto-master, at: 2026-11-29T15:20:00+01:00 }
sources:
  - id: stato
    path: docs/STATO.md
  - id: c2d
    path: results/costruzione/C2/D.json
  - id: c2pm
    path: results/costruzione/C2/per_measure.csv
  - id: conf
    path: results/costruzione/C3/diag/confusion.csv
  - id: dens
    path: results/costruzione/C3/diag/per_type_area.csv
  - id: lymph
    path: results/costruzione/C3/diag/lymph_cells.parquet
---
# Perché

Dopo C2 il simulatore è ancora Ynuc, D = 0,824 (0,155; 1,665)[^c2d]. La voce più grande del bilancio è lo stroma M-5, q = 6,84; poi il tumore M-4, q = 3,04[^c2pm]. Affermazione servita: A1 (misura principale), con A2 e A5. Sessione 3 di 5 della costruzione, seconda e ultima prova sulla distribuzione delle letture e sull'eterogeneità dentro la cellula (G1).

# Che cosa dicono già i dati (descrittivo, prima della regola)

Tre script di sola lettura sulle uscite esistenti (`tools/sonda/C3_diag_confusion.py`, `C3_diag_density.py`, `C3_diag_lymph.py`); controllo: M-5 ricalcolata uguale a quella della catena in 60 unità su 60 (scarto 0).

1. Nello stroma il divario di M-5 fra Ynuc e vero (0,875 contro 0,584, 0,291) si scompone in composizione dei tipi 0,038 e accordo per tipo 0,253[^conf]. L'accordo dei nuclei linfoidi è 0,90 in Ynuc e 0,42 nel vero (Ycp 0,51, Gm 0,73); da solo vale circa 0,18 del divario. Il disaccordo più frequente nel vero è nucleo linfoide e primo tipo di RCTD fibroblasto: 0,156 dei blocchi con nucleo (Ynuc 0,023). Nel tumore il divario (0,179) è per 0,102 composizione: la composizione viene dalla disposizione presa da un'altra area (G1) e non si tocca qui.
2. La densità di RNA dipende dal tipo nel vero e non nel simulatore[^dens]. UMI per quadratino del nucleo, stroma: epitelio delle vie aeree 32,9, linfoide 17,0, mieloide 16,0, fibroblasti 10,6, vasi 10,3, muscolo liscio 7,3; Ynuc 17,0-17,3 per tutti. Tumore: 30,8; 15,9; 15,4; vasi 12,2; fibroblasti 11,7; muscolo liscio 6,4; Ynuc 24,1-24,3.
3. Le cellule linfoidi vere hanno il 30 % di UMI di marcatori di altri tipi, Ynuc il 13 % (Ycp 32 %; tumore 31 %, 15 %, 33 %)[^dens]. La quota di marcatori dei fibroblasti cresce con i vicini fibroblastici (da 0,067 a 0,162), ma due terzi delle cellule linfoidi non ne hanno entro 15 µm[^lymph].
4. Il profilo linfoide del banale (somma dei conteggi) è per il 24,6 % immunoglobuline nello stroma e per il 23,1 % nel tumore (IGKC 0,164, IGHG1 0,053; nomi dal file di feature 10x di H2). Nelle cellule linfoidi vere dello stroma 1.431 su 4.038 hanno meno del 5 % di immunoglobuline, il 26,4 % più del 30 %, e queste danno il 37,4 % degli UMI linfoidi (UMI mediani 396 contro 238). Il tipo largo mescola sottotipi (plasmacellule e linfociti) e la somma è dominata da quello ricco.
5. Sostituzione con la versione perfetta, da C2: Ycp porta lo stroma M-5 a q = 1,11 ma lo stroma M-4 a 4,42 (singoletti sopra il vero); Gm porta il tumore M-4 a 0,64. Ycp − Ynuc = −0,283 (−1,213; 0,647); Gm − Ynuc = −0,296 (−0,633; 0,041)[^c2d].

# Ipotesi (una)

Un tipo largo è una miscela di sottotipi, ognuno con il suo profilo e la sua quantità di RNA. Stimati sulle cellule vere dell'area sorgente e dati alle cellule simulate, i sottotipi abbassano l'accordo dove il vero lo abbassa (linfoidi poveri e poco specifici, tipi poveri di RNA accanto a tipi ricchi) e lasciano i singoletti dove sono, perché ogni profilo è una media di molte cellule vere di un sottotipo, non una miscela per cellula come Ymix.

# Bracci (codice: `tools/sonda/C3_sim_sub.py`, argomento nuovo `cell_scale` di `S4_sim_arms.simulate`, `tools/sonda/C3_patch_sim.py`)

Base: Ynuc di C1, stesso seme della simulazione: stessa geometria, stessi tipi. Area sorgente: l'area successiva dello stesso tessuto in H2, la stessa di Yalt e di C2. Sottotipi per tipo: miscela di multinomiali per EM, K da 1 a 4, 5 partenze, scelta di K col BIC, ogni sottotipo con almeno 30 cellule; cellule misurate con tipo trasferito e almeno 100 UMI nel nucleo allargato, geni con almeno 20 UMI nel tipo. Tutte le cellule tipizzate dell'area sorgente si assegnano al sottotipo più probabile. Profilo del sottotipo = somma dei conteggi dei nuclei allargati delle sue cellule, normalizzata, come il profilo del tipo nel banale; un tipo con K = 1 tiene il profilo del banale. Densità = UMI / quadratini del nucleo allargato, relativa a tutte le cellule tipizzate. Ogni cellula simulata riceve un sottotipo estratto con le quote del suo tipo, seme `default_rng([20261203, 0, i])`, uguale nei tre bracci; i geni con un flusso separato.

- Y0: nessun argomento nuovo (cancello G-ONE).
- Ysub (il pezzo in prova): profilo e densità del sottotipo.
- Ysp (ablazione): solo profilo del sottotipo; UMI per quadratino identici a Ynuc.
- Yden (ablazione e controprova): solo densità del tipo; profilo del banale.

Nessun profilo di una singola cellula vera entra nel simulatore (ogni sottotipo ha almeno 30 cellule): la regola 7 di C2 su Ycp resta intatta.

# Catena e metro (invariati)

Catena di S3 (`S3_chain.sh`, bin2cell + RCTD con HLCA, seme RCTD invariato), tabella con `S3_table.py`, D con le funzioni di `S3c_D.py` attraverso `S6_D.add` (`tools/sonda/C3_D.py`): stessi indici bootstrap (seme 20261123, B = 2000), metodo (ii), f = 1,584. Un seme di simulazione, 10 aree, unità indipendente l'area. A5 su Ysub con il codice di C2 (`C3_A5.py`, copia con i percorsi di C3). Corsa: `tools/sonda/C3_run.sh`.

# Cancelli (se uno fallisce, i numeri non si leggono)

| id | controllo | esito richiesto |
|---|---|---|
| G-CODE | `S4_test.py` dopo la modifica di `simulate` | 16/16 |
| G-ONE | Y0 rigenera Ynuc di C1: conteggi, nuclei, tipi | 10/10 bit per bit |
| G-ID | Ysub, Ysp, Yden: nuclei, tipi, territori identici a Ynuc, nessun UMI fuori tessuto; Ysp con UMI per quadratino identici; Ysub e Yden con UMI totali entro 1 % | 30/30 |
| G-TRUTH | sottotipo e fattore salvati per ogni cellula, sottotipi uguali nei tre bracci, fattore di Ysp = 1, geni di Ysub e Ysp diversi da Ynuc | 30/30 (`gates_sim.json`) |
| G-INT | `C3_D.py` ritrova D e intervalli di tutti i bracci di C2; md5 dei file letti prima e dopo; A5 con a5_core come in C2 | ≤ 1e-12; uguali |
| G-REV | un sotto-agente ricalcola dalla tabella D(Ysub), D(Ysp), D(Yden), le differenze appaiate con Ynuc e Yden e A2 con codice proprio | entro 1e-9 |

# Regole di esito (scritte prima)

Tumore + stroma, metodo (ii); differenza appaiata = D(a) − D(b) con semi-ampiezza f × metà dell'intervallo percentile al 95 % della differenza bootstrap.

1. Pezzo (livello: pezzo). Ysub entra nel simulatore se l'intervallo di D(Ysub) − D(Ynuc) sta tutto sotto 0. Altrimenti non entra e il simulatore resta Ynuc: è un colpo sull'ipotesi, il secondo sulla struttura dentro la cellula.
2. Controprova CP-SUB. Passa se l'intervallo di D(Ysub) − D(Yden) sta tutto sotto 0. Se la regola 1 passa e CP-SUB fallisce, il guadagno non viene dai profili dei sottotipi: entra Yden, il pezzo più semplice, se anche D(Yden) − D(Ynuc) sta tutto sotto 0; altrimenti entra Ysub, con la voce del bilancio rinominata.
3. A1 (livello: affermazione). Valore = D del simulatore dopo le regole 1 e 2, se = f × deviazione standard bootstrap. Regge se D + 2 se ≤ 1,336; non regge se D − 2 se > 1,336; altrimenti incerta.
4. Uscita di G1 (livello: obiettivo). Se l'estremo inferiore dell'intervallo di D del simulatore supera 2,151, torniamo da Luca con la proposta di chiudere.
5. A5 (livello: affermazione), regola di S9 invariata, misurata su Ysub; vale per il quadro solo se Ysub entra: regge se A5 − 2 se ≥ −0,2.
6. A2, regola di S9 con il simulatore dopo le regole 1 e 2 (T_max = 0,806); regge a 0.
7. A4 non si misura in questa sessione; il quadro la riporta come non misurata con il simulatore nuovo.
8. Ablazioni (bilancio, nessun livello): D(Ysp) − D(Ynuc) e D(Yden) − D(Ynuc) si riportano per il bilancio della prossima sessione; nessuno dei due bracci entra in questa sessione per la regola 1.

# Attese (scritte prima)

Stima dalla scomposizione del punto 1 e dalle sostituzioni del punto 5, senza RCTD sui bracci nuovi: se lo stroma M-5 di Ysub scendesse verso quello di Ymix e Ycp (q circa 1,5) e il tumore M-4 salisse come con Gm (q circa 1), la somma dei q scenderebbe da 8,1 a circa 1,2-2,4 e D a 0,3-0,45. L'effetto atteso, circa −0,37, è vicino alla semi-ampiezza appaiata di Gm (0,34): anche un guadagno vero può restare non oltre l'incertezza.

| id | attesa | giudizio |
|---|---|---|
| P1 | D(Ysub) circa 0,45 | numero per il registro (atteso della sessione) |
| P2 | il BIC sceglie K ≥ 2 per il tipo linfoide in 10 aree sorgente su 10, con un sottotipo con più del 30 % di immunoglobuline e uno con meno del 10 % | confermata se 10/10 |
| P3 | stroma: l'accordo dei nuclei linfoidi (diagnostica di confusione) scende sotto 0,75 in Ysp e in Ysub (Ynuc 0,90, vero 0,42) | confermata se entrambi |
| P4 | tumore M-4 di Yden sopra Ynuc in almeno 4 aree su 5 (le cellule tumorali, ricche di RNA, dominano i blocchi misti) | confermata se 4/5 |
| P5 | stroma M-4 di Ysub sotto 0,85 in media (vero 0,775, Ycp 0,901): niente eccesso di singoletti | confermata se sotto 0,85 |
| P6 | CP-SUB passa | regola della controprova |

# Nota scritta prima del calcolo

STATO proponeva una prova pilota di RCTD su 2 aree prima della corsa completa. Qui la corsa completa costa circa 1,2 ore con 15 processi (30 unità di catena da circa 22-34 minuti), sotto il limite termico di 20-28; le regole di esito non dipendono dalla previsione. La pilota non cambierebbe nessuna decisione, quindi non si fa. La lezione di C2 (previsione cieca su M-4) è coperta dalle attese P4 e P5, scritte sulla voce M-4.

# Calcolo

Server all'apertura: carico 0,08, Tctl 40 °C, un solo processo R di un altro progetto. 15 processi per la catena (file `WORKERS`).

[^stato]: docs/STATO.md
[^c2d]: results/costruzione/C2/D.json
[^c2pm]: results/costruzione/C2/per_measure.csv
[^conf]: results/costruzione/C3/diag/confusion.csv
[^dens]: results/costruzione/C3/diag/per_type_area.csv
[^lymph]: results/costruzione/C3/diag/lymph_cells.parquet

# Esito (scritto dopo il calcolo, 2026-11-29; le sezioni sopra non sono cambiate)

Da `results/costruzione/C3/D.json`, `per_measure.csv`, `A5_Ysub.json`, `gates_sim.json`, `subtypes.csv`, `P2.json`, `after/confusion.csv`, `grev_C3.csv`. Cancelli: G-CODE 16/16, G-ONE 10/10, G-ID e G-TRUTH 30/30 (UMI totali entro 0,04 %), G-INT 0 su 66 valori di C2, G-MD5 (310 file), G-A5ID, G-REV (sotto-agente con codice proprio: 163 quantità, 30 dal basso, scarto massimo 0).

| regola o attesa | valore | esito |
|---|---|---|
| 1, pezzo: D(Ysub) − D(Ynuc) | −0,623 (−1,116; −0,131) | entra |
| 2, CP-SUB: D(Ysub) − D(Yden) | −0,377 (−0,699; −0,055) | passa: entra Ysub |
| 3, A1: D(Ysub) | 0,200, se 0,470; D + 2 se = 1,141 | regge |
| 4, uscita di G1: estremo inferiore di D(Ysub) | −0,777 | non scatta |
| 5, A5 (Ysub) | −0,600 ± 0,065 | non regge |
| 6, A2 (Ysub) | 2 voci oltre 0,806, tutte e 12 indeterminate (se 2,32) | non regge per la regola di S9; incerta nel quadro |
| 8, ablazioni | Ysp − Ynuc −0,177 (−0,436; 0,082); Yden − Ynuc −0,246 (−0,694; 0,201) | nessuna oltre l'incertezza da sola |
| P1: D(Ysub) circa 0,45 | 0,200 (−0,777; 1,103); Ysp 0,647; Yden 0,577 | registro |
| P2: K ≥ 2 linfoide con sottotipo Ig > 0,3 e Ig < 0,1 | 7 aree su 10 (area 2: K = 1; aree 8 e 9: soglie mancate, 0,257 e 0,162) | smentita |
| P3: accordo linfoide stroma < 0,75 | Ysp 0,592, Ysub 0,519 (Ynuc 0,899, vero 0,423) | confermata |
| P4: tumore M-4 di Yden sopra Ynuc | 4 aree su 5 | confermata |
| P5: stroma M-4 di Ysub < 0,85 | 0,707 (vero 0,775) | confermata |
| P6: CP-SUB passa | vedi sopra | confermata |

Per tessuto: tumore D(Ysub) −0,459 (Ynuc 0,620, tetto 0,321); stroma 0,540 (Ynuc 0,986). Voci (q) di Ysub: stroma M-5 2,81 (Ynuc 6,84), stroma M-4 0,77 (−0,32), tumore M-4 0,09 (3,04), tumore M-1 0,33.

Rilievi del revisore: nello stroma da solo Ysub − Ynuc ha estremo superiore +0,019; con l'ordine degli indici bootstrap invertito l'estremo superiore di Ysub − Ynuc passa da −0,131 a −0,101 e quello di CP-SUB resta vicino a 0 (−0,055 col seme dichiarato); in `C3_D.py` (come in `C2_D.py`) D_se usa F e le differenze usano f: oggi uguali (1,5838), divergerebbero col metodo (i).

Esito dello strumento: `progetto.py chiudi` registra «colpo» con il suo criterio (guadagno oltre 2 errori standard non appaiati: 0,624 contro circa 0,94). La regola 1 di questa pagina, scritta prima, usa la differenza appaiata e fa entrare Ysub. Il simulatore resta Ysub; la scelta del criterio va a Luca al cancello G2 (allarme TETTO dello strumento).
