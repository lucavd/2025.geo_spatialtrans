---
type: Rule
title: "Costruzione 8: sfasamento fra nuclei H&E e RNA nel simulatore, regola scritta prima"
description: "Prova pre-registrata: aggiungere al simulatore congelato lo sfasamento misurato nei dati veri fra nuclei dell'H&E e RNA, con controprova sul vero riallineato; giudicata una volta su polmone e colon."
status: stable
generated: { by: geo-agent/progetto-master, at: 2026-12-03T08:00:00+01:00 }
pi_approval: { by: human:luca-vedovelli, at: 2026-12-03, evidence: "direzione decisa da Luca con la proroga della costruzione a 9 («ok allora», commit d6e5671: sfasamento prima, poi decisione sullo spostamento); costo stimato sotto 4 h, regola tecnica dell'agente non soggetta a ok preventivo (progetto-master, «Fasi e cancelli»)" }
sources:
  - id: esito7
    resource: "/costruzione/ESITO_C7.md"
  - id: regola6
    resource: "/costruzione/REGOLA_C6.md"
  - id: grev
    resource: "results/costruzione/C7/grev/grev_area_shifts.csv, grev_set_shifts.csv (stimatore: /mnt/micron/geo_spatialtrans/C7_run/grev/grev_sym5.py)"
---
# Domanda

Nello stroma la concordanza fra il tipo RCTD del blocco da 8 µm e il tipo del nucleo (voce M-5) è troppo alta nel simulato: polmone 0,840 contro 0,567 del vero, colon 0,960 contro 0,799 (medie di 5 aree; REGOLA_C6, «Domanda»). In C7 una revisione indipendente ha trovato nei dati veri uno sfasamento sistematico fra nuclei StarDist dell'H&E e RNA (posizione dell'RNA meno posizione del nucleo): polmone righe −8,19 µm, colonne −4,00 µm; colon righe −2,04 µm, colonne 0,72 µm; nel simulato Ysub è nullo per costruzione[^esito7][^grev]. Uno sfasamento dell'ordine del diametro di una cellula fa sì che bin2cell assegni a un nucleo RNA della cellula vicina, e abbassa M-5 del vero. Ipotesi: riprodurre nel simulatore lo sfasamento misurato nella sezione vera spiega una parte rilevante dello scarto di M-5 nello stroma del polmone, senza peggiorare le altre voci. Livello: pezzo. Non è un'ipotesi già provata: nessuna sessione ha messo lo sfasamento nel simulatore.

# Ricetta dello sfasamento (automatica, prima di ogni braccio)

1. Stimatore: quello della revisione di C7 (`grev_sym5.py`, funzione `analyse`), copiato invariato in `tools/costruzione/C8_shiftest.py`: centro di simmetria della correlazione incrociata fra maschera dei nuclei e UMI per quadratino normalizzati per parità, con passa-alto; bootstrap su 5 × 5 blocchi dell'area, 200 repliche. Convenzione: s = posizione dell'RNA − posizione del nucleo, in µm; 1 quadratino = 2 µm.
2. Parametro per area, senza l'area stessa: per l'area i del tessuto t, s_i = mediana delle stime per area delle altre 9 aree vere V dello stesso tessuto (`grev_area_shifts.csv`, colonne s_row, s_col). Nessuna misura M-1...M-6 e nessun D entra nella stima.
3. Arrotondamento al quadratino: n_i = floor(s_i / 2 + 0,5) per righe e colonne (errore al più 1 µm per asse, dichiarato; nel colon la componente colonne 0,72 µm va a 0).
4. Applicazione: si spostano solo le etichette dei nuclei (colonna `label` di `bins.parquet`) sulla griglia da 2 µm; UMI, geni, cellule, verità invariati. L'etichetta che stava in (r, c) passa in (r + dr, c + dc); i quadratini senza sorgente prendono etichetta 0, le etichette che escono dall'area si perdono (dichiarato: una striscia di |dr| righe e |dc| colonne al bordo, come in ogni ritaglio).

# Bracci (stesse 10 aree per tessuto della conferma, stesso seme k0 di Ysub)

- Ysub: congelato, uscite esistenti (`CF_run`, `CG_run`), non rifatto.
- Yreg: Ysub con (dr, dc) = −n_i: nel simulato l'RNA sta rispetto ai nuclei come nella sezione vera. Polmone e colon.
- Yreg_half: Ysub con (dr, dc) = −floor(s_i / 4 + 0,5): metà dose. Solo polmone (nel colon metà di un quadratino non è definita).
- Vreg (controprova sul vero): le aree vere V con (dr, dc) = +n_i: nuclei riallineati all'RNA. Polmone e colon.

Catena congelata invariata (`tools/sonda/C5_full_chain.sh`: bin2cell, RCTD con HLCA o riferimento del colon, `S3_measures.py`), tabelle `S3_table.py`, metro `S3c_D.py` congelato (metodo (ii), B = 2000, seme 20261123, f = 1,584), h congelati della conferma e della generalità, differenze appaiate con Ysub come in C7 (`C7_D.py`). Driver: `C7_run.sh` con radice e bracci di C8 (`/mnt/micron/geo_spatialtrans/C8_run`, `results/costruzione/C8`).

# Cancelli (tutti richiesti; uno fallito ferma la corsa o il giudizio)

| id | controllo | richiesto |
|---|---|---|
| G-CODE | batteria `tools/costruzione/C8_test.py` (un comando, PASS/FAIL per asserzione): spostamento su griglia sintetica nota, composizione +n poi −n uguale all'identità all'interno, con (0, 0) `bins.parquet` identico bit per bit, cambia solo la colonna `label`, altri file identici (md5); parametro senza l'area stessa; arrotondamento; segno ritrovato dallo stimatore su un campo sintetico; 4 mutanti (segno invertito, assi scambiati, area non esclusa, arrotondamento troncato) rilevati; autotest delle regole di esito su numeri sintetici. Prova a vuoto: con (0, 0), braccio da Ysub e braccio da V su 1 area per tessuto (stroma 1) passati nella catena congelata: misure identiche bit per bit a Ysub e a V | tutti PASS |
| G-STAB | lo sfasamento è una costante della sezione: stesso stimatore sulle 10 aree di sviluppo di H2 della sonda (`S3_sonda/runs/V`, l'altra metà della sezione, fuori dalle aree del metro): mediana entro 2 µm (un quadratino) dalla mediana delle 10 aree della conferma, su righe e colonne | dentro, altrimenti stop: uno spostamento rigido non descrive la sezione |
| G-REC | stesso stimatore sulle uscite dei bracci, prima delle catene: mediana per tessuto di Yreg entro 1 µm da 2n (righe e colonne), di Yreg_half entro 1 µm dalla metà imposta, di Vreg entro 1 µm dallo sfasamento residuo atteso (mediana di s_V,i − 2 n_i) | dentro, altrimenti stop |
| G-MD5 | md5 di ogni file letto (aree Ysub e V, misure, riferimenti, tabelle, h, D congelati, stime della revisione di C7), prima e dopo | identità |
| G-REV | un sotto-agente senza storia ricalcola dalle tabelle le differenze appaiate di D, delle 12 voci per tessuto e di M-5 di Vreg − V | entro 1e-9 |

# Regole di esito (scritte prima)

1. Pezzo (livello: pezzo). Yreg entra nel simulatore se valgono tutte: (a) polmone, stroma: la distanza della voce M-5 dal vero, in unità h, scende: intervallo di |s(Yreg)| − |s(Ysub)| tutto sotto 0; (a′) colon, stroma: M-5 non peggiora oltre il margine: intervallo non tutto sopra 1 h (lo sfasamento del colon è un quadratino: non si chiede un guadagno); (b) D non peggiora oltre il margine: estremo superiore di D(Yreg) − D(Ysub) sotto δ = 1 h in entrambi i tessuti; (c) nessuna delle 12 voci per tessuto (24) peggiora oltre il margine: intervallo di |s(Yreg)| − |s(Ysub)| tutto sopra 1 h; le voci a cavallo di 1 h si dichiarano; (d) controprova sul vero (regola 2) superata sul polmone. Se non entra, il simulatore resta Ysub ed è il primo colpo sull'ipotesi dello sfasamento.
2. Controprova sul vero (CP-REAL). Polmone, stroma, M-5: differenza appaiata Vreg − V dei valori grezzi (media delle 5 aree, stessi indici bootstrap, stessa f): intervallo tutto sopra 0 = riallineare il vero alza la sua concordanza: il meccanismo agisce anche sul vero. Altrimenti la regola 1d fallisce: un guadagno su Yreg senza effetto sul vero è un dubbio da spiegare, non un pezzo. Sul colon la stessa differenza è descrittiva.
3. Dose (descrittiva, polmone). M-5 dello stroma in ordine Ysub > Yreg_half > Yreg; se non è monotona, è un dubbio da spiegare.
4. Quota dello scarto spiegata (descrittiva, per tessuto, stroma M-5): dal lato del simulato (M5(Ysub) − M5(Yreg)) / (M5(Ysub) − M5(V)); dal lato del vero (M5(Vreg) − M5(V)) / (M5(Ysub) − M5(V)); più D e voci di Ysub contro Vreg al posto di V.
5. Affermazioni. I numeri della conferma restano firmati. Se Yreg entra, A1 e A2 si ricalcolano su Yreg in entrambi i tessuti e l'articolo la dichiara come prova successiva alla conferma; A4 (altra catena) e A5 non si rimisurano qui. Poi, come deciso da Luca: ricetta dei bordi del polmone rifatta con lo sfasamento noto e decisione sullo spostamento.

# Attese (registro, non decidono nulla)

- Polmone, stroma, M-5: Yreg fra 0,60 e 0,75; Vreg sopra 0,65. Colon: variazioni di M-5 sotto 0,03.
- Rischi: le voci che usano i nuclei (M-1, M-2, M-6) cambiano anch'esse; se il simulatore le aveva già vicine al vero per un'altra ragione, lo sfasamento le allontana. Lo StarDist del vero sbaglia nuclei che il simulato non sbaglia: questo limita quanto Vreg possa salire.
- Previsione dell'agente: probabilità che Yreg entri circa una su due.

# Costi

Ricetta e G-STAB: minuti. Simulazione dei bracci: secondi per area. Catene: 50 (polmone 30, colon 20) più 4 della prova a vuoto; con i tempi di CG_run (40 catene RCTD in 4 743 s a 19-20 processi) circa 1,7 h a 20 processi. In tutto circa 2 h: sotto le 4 ore.

[^esito7]: [Costruzione 7: la prova dello spostamento dei trascritti non parte, e uno sfasamento fra H&E e RNA nei dati veri](/costruzione/ESITO_C7.md).
[^grev]: `results/costruzione/C7/grev/grev_area_shifts.csv`, `grev_set_shifts.csv`.
