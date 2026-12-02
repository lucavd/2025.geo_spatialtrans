---
type: Rule
title: "Costruzione 6-7: spostamento dei trascritti e fondo, regola scritta prima"
description: "Prova pre-registrata chiesta da Luca a CF6: aggiungere al simulatore congelato lo spostamento dei trascritti e il fondo, con parametri dalla ricetta automatica dei bordi, giudicata una volta su polmone e colon."
status: stable
generated: { by: geo-agent/progetto-master, at: 2026-12-02T19:30:00+01:00 }
pi_approval: { by: human:luca-vedovelli, at: 2026-12-02, evidence: "in chat, risposta alle due decisioni del riassunto di C6: «ok ai due punti» (1: riaprire lo spostamento con questa prova, costo circa 5-6 h a 20 processi; 2: G-PLAUS sui 5 tessuti del pannello, rene e fegato restano sigillati)" }
sources:
  - id: ggen
    resource: "/generalita/G-GEN.md"
  - id: chiusura
    resource: "/riesame/CHIUSURA_GENERATORE.md"
  - id: s20
    resource: "/steps/S2.0.md"
  - id: diag
    resource: "results/costruzione/C6/diag_summary.csv, diag_areas.csv (tools/costruzione/C6_diag.py)"
---
# Domanda

Il simulatore congelato (Ysub) non sposta i trascritti. Nello stroma la concordanza fra il tipo RCTD del blocco da 8 µm e il tipo del nucleo (voce M-5) è troppo alta: polmone 0,840 contro 0,567 del vero, colon 0,960 contro 0,799 (`results/conferma/area_values_L.csv`, `results/generalita/area_values_L.csv`, medie di 5 aree). Ipotesi: lo spostamento dei trascritti verso le cellule vicine, misurato sui bordi del tessuto, spiega parte di questo scarto senza peggiorare le altre voci. Vincolo di Luca (CF6): meccanismo unico, parametri da una ricetta automatica, mai da M-5 o da D; generalità giudicata trasferendo i parametri fra tessuti.

# Fatti che la regola usa

1. Non è una terza prova sulla stessa ipotesi. Il riesame chiuse «la taratura attuale dello spostamento» insieme al generatore[^chiusura], ma i bracci che la isolavano (Xenium vero più spostamento, XC e XC2) non sono mai stati calcolati: lo Xenium pubblicato non era registrabile (XD-23). L'unico confronto (marcatori estranei nel tumore 8,1 con spostamento, 3,3 senza) era confuso con il generatore. Sul colon i valori sono però quelli del preset chiuso: riaprirli è una decisione di Luca.
2. Diagnostica sul vero (descrittiva, `C6_diag.py`, unità l'area, B = 2000, seme 20261202): il disaccordo dipende dai vicini di altro tipo più sul vero che su Ysub in 3 casi su 8 (polmone stroma linfoidi +0,158 (0,052; 0,236); colon stroma tutti +0,128 (0,075; 0,179); colon tumore tutti +0,190 (0,132; 0,248)), in nessuno meno; gli altri indeterminati. Il disaccordo non cresce nei nuclei con meno UMI. Lo spostamento è quindi una spiegazione parziale.
3. Ricetta esistente: R5 e S2.0[^s20]. Tessere di bordo di 300 µm scelte con una regola fissata prima dei conteggi; modello «zona di bordo» (C-2): sfocatura stretta σ_in = 0,7 µm ovunque, larga σ_e entro una profondità D dal bordo, coda esponenziale (w, ℓ) per tutti i trascritti, fondo b, scarto di registrazione stimato insieme; mediana per sezione, bootstrap sulle tessere. P2 (colon) è già stimata: σ_e 4,72 µm, D 8,94 µm, w 0,040, ℓ 24,73 µm, b 0,197 UMI per quadratino. Il polmone non è mai stato stimato.
4. Esistente (`docs/ESISTENTE.md`, righe C6): nessuna ricetta pubblicata e automatica per Visium HD. Riferimenti: colon FFPE 1-2 % dei marcatori nel compartimento adiacente (Oliveira 2025); meno dell'1,5 % dei trascritti oltre 10 µm (nota 10x CG000686). La coda stimata al bordo potrebbe essere più forte di quella dentro il tessuto: braccio a coda dimezzata.

# Ricetta dei parametri (automatica, prima di ogni braccio)

Codice di R5 e S2.0 invariato (tessere, adattamento C-2 con le partenze di PH-6, mediane), con i soli percorsi nuovi: polmone H2 (`data_lung/H2/visium/binned`), colon P2 Space Ranger 3.0.0 (`data_bridge/CRC_P2_SR300`, la versione usata dalla catena). Nessun conteggio delle aree di D, nessuna misura M-1...M-6 entra nella stima. Il fondo b è quello dello stesso adattamento (vetro); profilo dei geni del fondo = profilo medio dei quadratini dell'area simulata stessa.

# Bracci (stesse 10 aree per tessuto della conferma, stesso seme k0 di Ysub)

- Ysub: congelato, uscite esistenti (`CF_run`, `CG_run`), non rifatto.
- Ysf: gli UMI di Ysub spostati uno per uno con il nucleo C-2 della propria sezione, più il fondo b. Gli UMI che escono dall'area si perdono (dichiarato; le misure usano la regione interna).
- Ysf_tr: come Ysf con i parametri dell'altro tessuto (polmone sul colon, colon sul polmone).
- Ysf_half: come Ysf con w dimezzata (sensibilità alla letteratura).
- Ybg: solo il fondo b, nessuno spostamento (controprova).

Catena congelata (bin2cell, RCTD con HLCA o riferimento del colon, `S3_table.py`), metro `S3c_D.py` congelato (metodo (ii), B = 2000, seme 20261123, f = 1,584), differenze appaiate con Ysub.

# Cancelli (falliti: niente corsa)

| id | controllo | richiesto |
|---|---|---|
| G-CODE | batteria di test: nucleo normalizzato; con w = 0, σ → 0, b = 0 l'uscita è identica a Ysub; nuclei, tipi, territori identici a Ysub; su un bordo sintetico prodotto dal simulatore l'adattatore di R5 ritrova w entro 0,01 e ℓ, σ_e entro il 10 %; 4 mutanti (nucleo non normalizzato, coda ignorata, fondo su geni uniformi, peso di bordo invertito) rilevati | tutti PASS |
| G-REC | la ricetta rifatta su P2 Space Ranger 3.0.0 ritrova σ_e, D, w, ℓ, b dentro l'intervallo bootstrap di S2.0 su P2 4.0.1 | dentro |
| G-PLAUS | parametri del polmone dentro l'intervallo dei 5 tessuti del pannello allargato dai loro intervalli bootstrap (oggi w 0,040-0,112, ℓ 24,7-41,5 µm, σ_e 4,49-6,23 µm, D 6,9-24,8 µm); approvato da Luca il 2026-12-02; rene e fegato non si aprono | dentro, altrimenti stop: la ricetta non è stabile |
| G-MD5 | md5 di ogni file letto, prima e dopo | identità |
| G-REV | un sotto-agente senza storia ricalcola dalle tabelle le differenze appaiate e le voci | entro 1e-9 |

# Regole di esito (scritte prima)

1. Pezzo (livello: pezzo). Ysf entra nel simulatore se valgono tutte: (a) nello stroma la distanza della voce M-5 dal vero, in unità h, scende: intervallo di |s(Ysf)| − |s(Ysub)| tutto sotto 0 in entrambi i tessuti; (b) D non peggiora oltre il margine: estremo superiore di D(Ysf) − D(Ysub) sotto δ = 1 h in entrambi i tessuti; (c) nessuna delle voci M-3 e M-4 (stroma e tumore, 8 voci) peggiora oltre il margine: intervallo di |s(Ysf)| − |s(Ysub)| tutto sopra 1 h. Se (c) è a cavallo per una voce, si dichiara. Se non entra, il simulatore resta Ysub: è il primo colpo isolato sull'ipotesi dello spostamento.
2. Generalità (Luca, punto 3). D(Ysf_tr) − D(Ysf): intervallo tutto dentro (−1; 1) h in entrambi i tessuti = si trasferisce, un preset unico di spostamento basta; tutto fuori in un tessuto = specifico del tessuto; a cavallo = indeterminato, dichiarato.
3. Controprova CP-BG. Se Ybg da solo abbassa la voce M-5 dello stroma (intervallo come in 1a tutto sotto 0), il guadagno non è dello spostamento: la regola 1 si legge con la voce rinominata.
4. Dose (descrittiva). M-5 dello stroma in ordine Ysub > Ysf_half > Ysf in entrambi i tessuti; se non è monotona, è un dubbio da spiegare.
5. Affermazioni. I numeri della conferma restano firmati. Se Ysf entra, A1, A2, A4 si ricalcolano su Ysf e l'articolo la dichiara come prova successiva alla conferma; A5 non si rimisura (Luca, C4: «sia l'ultima»).

# Attese (registro, non decidono nulla)

- M-5 dello stroma scende in entrambi i tessuti; ordine di grandezza non stimato.
- Rischi già visibili: la quota di singoletti RCTD (M-4) è sul polmone già sotto il vero (stroma 0,550 contro 0,671) e lo spostamento la abbassa; i marcatori estranei (M-3) sono nello stroma del colon già sopra il vero (0,434 contro 0,395) e lo spostamento li alza. In C2 la miscela dei profili ha fatto proprio questo (M-3 stroma 0,571 contro 0,480).
- Previsione dell'agente: probabilità che il pezzo entri sotto una su due. Fondo: effetto nullo sulle voci dei tipi (b sotto l'1 % degli UMI del tessuto).

# Costi

Ricetta su H2 e P2: non misurata, stima 1-3 h. Bracci: 4 × 20 catene; con i tempi di CG_run (40 catene RCTD in 4 743 s a 19-20 processi) circa 2,6 h, più la simulazione. In tutto circa 5-6 h a 20 processi: sopra le 4 ore, decide Luca.

[^chiusura]: [Chiusura del generatore e della taratura attuale dello spostamento](/riesame/CHIUSURA_GENERATORE.md).
[^s20]: [S2.0: come passa il simulatore dalle cellule ai quadratini](/steps/S2.0.md), tabella `results/S2.0/S2.0_param_table.md`.
