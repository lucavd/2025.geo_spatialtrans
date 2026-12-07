---
type: Rule
title: "Costruzione 11: prova sigillata di generalità su rene umano e fegato di ratto, regola scritta prima di aprire i dati"
description: "Metro adattato a due sezioni sane mai lette (un compartimento, aree estratte dalla sola maschera, tetto fra aree della stessa sezione, riferimenti dei tipi nuovi), bracci V, T, P, B, Yreg, esiti, cancelli, controprove, attese e calcolo."
status: approved
generated: { by: geo-agent/progetto-master, at: 2026-12-07T23:30:00+01:00 }
pi_approval: { by: human:luca-vedovelli, at: 2026-12-07, evidence: "in chat, tre domande di C11: perimetro «Rene e fegato (Recommended)»; riferimenti «Lake 2023 e Pouyabahar 2023 (Recommended)»; previsioni e regola del messaggio «Ok (Recommended)»" }
sources:
  - { id: riesame, path: docs/riesame/RIESAME_D.md }
  - { id: cg, path: docs/generalita/REGOLA_CG.md }
  - { id: c8, path: docs/costruzione/REGOLA_C8.md }
  - { id: f32, path: docs/steps/F3.2.md }
  - { id: lake, doi: 10.1038/s41586-023-05769-3 }
  - { id: pouyabahar, doi: 10.1016/j.isci.2023.108213 }
---
Scritta in C11 senza leggere l'espressione delle due sezioni. Approvata da Luca il 2026-12-07 (perimetro rene e fegato, riferimenti, attese e regola del messaggio). Dopo quel commit nessuna parte cambia; un errore trovato dopo si scrive come tale e l'esito si giudica con la regola com'era.

# Perché

Riesame D, § 7, punto 1 (Luca, 2026-12-07: proroga a 14): rene umano e fegato di ratto sono l'unica prova sigillata che resta. La ricetta del simulatore si giudica su due tessuti sani, di due specie, senza tumore né stroma. Se il metro non si scrive senza guardare i dati, la prova si toglie: qui si scrive.

# Dati (fatti letti dai metadati, nessuna espressione)

- Rene: `data_holdout/HumanKidney_FFPE_SR401` (10x Visium_HD_Human_Kidney_FFPE, Space Ranger 4.0.1, pannello Visium_Human_Transcriptome_Probe_Set_v2.1.0_GRCh38, 18 132 geni, HD probe-based v1).
- Fegato: `data_holdout/RatLiver_6p5mm_SR410` (10x Visium_HD_6p5mm_Rat_Liver, Space Ranger 4.1.0, pannello Visium_Rat_Transcriptome_Probe_Set_v2.0.0_mRatBN7, 21 429 geni, HD probe-based v1).
- Letture precedenti: F3.2 (2026-11-18) H&E, maschera in tessuto e punteggi dei marcatori del pannello nelle aree candidate da 1 mm²; nessuna misura M-1…M-6 (`data/holdout/HOLDOUT_LOG.tsv`). Questa è la prima lettura delle misure; riga in HOLDOUT_LOG e script in `ALLOWED_READERS.tsv` prima della corsa. Dopo la prova le due sezioni diventano dati di sviluppo.
- Ogni sezione è una prova a sé, con pavimento, tetto e soglia propri. Le aree candidate di F3.2 non bastano (fegato: 7 concordi su 9), quindi le aree si estraggono di nuovo (sotto).

# Aree

- Quadrati di 750 µm (lato della catena) allineati alla griglia dei quadratini, vertici su un reticolo di 50 µm. Ammessi: copertura ≥ 0,90 (quota di quadratini da 8 µm in tessuto secondo la maschera di Space Ranger, valore di F3.2 per rene e fegato) e tessere H&E di 50 µm grigie senza colore ≤ 2 % (criterio di F3.2).
- Estrazione a caso fra gli ammessi con `numpy.random.default_rng([20261207, s, 11])`, s = 0 rene, 1 fegato; un quadrato si accetta se dista ≥ 280 µm da quelli già accettati e dalla tessera di prova di StarDist di F3.2. Si accettano 15 quadrati, in ordine: 1-5 = V (k = 1…5), 6-10 = T (k = 1…5, appaiati a V per ordine), 11-15 = S (solo per lo sfasamento).
- Un compartimento per sezione, «tessuto». Nei file congelati prende l'etichetta interna `tumour` (alias dichiarato, nessun significato biologico; nelle tabelle `kidney` e `liver`).

# Riferimento dei tipi

Un costruttore nuovo con un lettore per atlante e il corpo comune di `CG_reference.py` (al più 3000 cellule per tipo, tipi con almeno 25 cellule, cellule con almeno 20 UMI, marcatori = primi 50 per lfc con media ≥ 1 CP10k, stesso seme).

- Rene: Lake et al. 2023, parte a singolo nucleo su CELLxGENE, solo `disease == normal` (13 donatori, 87 467 nuclei), etichette `subclass.l1` (16 tipi), conteggi interi di `raw/X`, geni per ID Ensembl. Nessun donatore della sezione (atlante pubblico, analogo a HLCA per il polmone). Riserva: HKCA, parte a singolo nucleo.
- Fegato: Pouyabahar et al. 2023, mappa a singola cellula del fegato intero (TLH; 4 ratti, 23 036 cellule), 17 cluster raggruppati nei 6 tipi degli autori (epatociti, endotelio, cellule simili a Kupffer, monociti e macrofagi, mesenchimali, linfociti); conteggi = expm1 della matrice UCSC, arrotondati; simboli tradotti in ID di ratto con il file delle feature della sezione (ID e nome del pannello, metadato), simboli doppi o mancanti tolti. Tabella cluster → tipo committata con il costruttore, prima della corsa. Limite: niente colangiociti. Riserva: Liver Cell Atlas di topo con ortologhi uno a uno.

# Bracci (codice congelato, come in `REGOLA_CG.md`)

- V: le 5 aree V. T: le 5 aree T, appaiate per k.
- P: controllo positivo permutato su V, come S3.
- B: banale, 2 semi, parametri di `S3_Bparams.py` sulle 5 aree V.
- Yreg: simulatore della costruzione (C8): profilo intorno al nucleo da `C1_params.py` su V, tipi e sottotipi dall'area V successiva (k → k mod 5 + 1), sfasamento della sezione = mediana dello stimatore di `C8_shiftest.py` sulle 5 aree S, arrotondata al quadratino e applicato come in C8. Semi con la forma della conferma.
- Ysub (sensibilità, nessuna decisione ne dipende): come Yreg senza sfasamento.

# Metro e soglie

- h con `S3b_h.py` sulle 5 aree V. D, se e intervallo (ii) con `S3c_D.py` invariato (B = 2000, seme 20261123, f = 1,584) sulle 6 voci del compartimento (5 se M-4 di V ≥ 0,99, regola del metro).
- Pavimento_t = D(B), tetto_t = D(T), soglia_t = tetto_t + 1 h. Differenza appaiata D(Yreg) − D(B) come in C3.
- Sensibilità: δ = 0,5 h; D(Ysub).

# Esiti (per tessuto; livello: affermazione «generalità»)

1. Regge se l'estremo superiore di D(Yreg) ≤ soglia_t; non regge se l'estremo inferiore > soglia_t; altrimenti incerta.
2. Batte il banale se l'intervallo di D(Yreg) − D(B) sta tutto sotto 0.

| regola 2 | regola 1 | esito |
|---|---|---|
| batte | regge | A |
| batte | incerta o non regge | B |
| non batte | qualunque | C |

Messaggio: si allarga a «tessuti sani di due specie» solo con A su rene e fegato; altrimenti il risultato si scrive per tessuto, accanto a polmone (A′) e colon (B). Se pavimento_t − tetto_t ≤ 1 h la prova non distingue il simulatore dal banale: si scrive accanto all'esito.

# Cancelli (se uno fallisce i numeri della sua parte non si leggono)

| id | controllo | richiesto |
|---|---|---|
| G-FROZEN | `git diff` dei file congelati vuoto fra questo commit e la corsa; il driver nuovo con le radici del polmone rigenera un'unità della conferma (Ysub) e una di C8 (Yreg) | vuoto; md5 identici |
| G-REF | il costruttore rifà il riferimento HLCA (md5 identici); rene ≥ 8 tipi, fegato 6 tipi dopo i filtri; ≥ 5000 geni comuni con il pannello; ≥ 25 marcatori per tipo; conteggi del fegato interi entro 1e-6 | tutte |
| G-AREAS | 15 quadrati per sezione, disgiunti, con copertura, grigio e distanze della regola | 30/30 |
| G-TILE | la catena intera gira sulla tessera di prova di F3.2 di ogni sezione; si leggono solo codice d'uscita e presenza dei file | 2/2 |
| G-STAB | mediana dello sfasamento sulle aree S 11-13 e 13-15 entro 2 µm, righe e colonne | dentro |
| G-REC | come in C8, per tessuto | dentro |
| G-MD5 | md5 dei dati, degli atlanti e dei risultati letti, prima e dopo | identici |
| G-REV | un sotto-agente senza storia ricalcola D di tutti i bracci e la differenza appaiata dalle tabelle per unità | ≤ 1e-9 |

Se G-REF fallisce per il fegato, la prova del fegato si toglie e il rene corre da solo.

# Controprove

- C-4: D(P) − D(T) «diverso», P peggio.
- CP-REF: nelle aree V il tipo più frequente fra le cellule tipizzate è un epitelio tubulare nel rene e l'epatocita nel fegato.

# Attese (approvate; non decidono nulla)

- Tetto_t fra 0,2 e 1,5 h: aree della stessa sezione, senza differenze fra sezioni o pazienti (polmone 0,76, colon 0,74).
- Pavimento_t sopra il tetto_t di almeno 1 h.
- D(Yreg) fra tetto_t e pavimento_t, più vicina al tetto; esito A o B su ciascun tessuto; più facile A sul fegato, dominato dagli epatociti, che sul rene (16 tipi, corteccia e midollare).
- D(Ysub) entro l'incertezza di D(Yreg).

# Calcolo e sessioni

Per sezione 35 catene (V 5, T 5, P 5, B 10, Yreg 5, Ysub 5) e 5 aree S senza RCTD. Dal passo di CG (40 catene in 4 743 s a 20 processi): circa 2,5 h per le due sezioni, una sola corsa, al più 20 processi a un thread con la guardia termica di C5. Lavoro dell'agente stimato in circa 14 h. C12: driver `tools/generalita/CK_*.py`, riferimenti, G-FROZEN, G-REF, G-AREAS, G-TILE senza leggere misure. C13: corsa, G-REV, esito. C14: chiusura della costruzione. Se a fine C12 il driver non è pronto per due tessuti, corre il solo rene.

Note per il driver (inventario del codice in C11, sola lettura): il compartimento unico prende l'alias `tumour` e le unità `H2`-simili si ottengono con l'alias di `CG_export.py`; V e T stanno nella stessa sezione, quindi servono due chiavi (KV, KT) sulla stessa cartella in `C.SEC`, `bdir`, `image` (`CG_common.py`); `image()` cerca solo `.btf`; `S3b_h.py` (assert su 5 aree di stroma) e `S3_Bparams.py` si chiamano con exec e sostituzioni contate, come `CG_areas.py`; `S3c_D.py` si chiama come in `CG_D.py` dopo `SC.TIS = ("tumour",)` e `SC.GROUPS = {"tumour+stroma": ("tumour",)}`; il riferimento si incrocia per ID Ensembl; lo sfasamento passa per crop, StarDist ed export delle aree S, poi `C8_shiftest.py areas`.

# Errata (C12, 2026-12-07, prima di leggere qualunque misura)

- Fegato: la matrice UCSC è di conteggi corretti con SCTransform, non grezzi. Luca: «se c'è un errore si corregge». Il riferimento usa i conteggi grezzi di GEO GSE220075 (4 campioni TLH), abbinati per contenuto alle 23 036 cellule UCSC: 22 925 abbinate in modo univoco, 0 con l'ordine dei geni mescolato; grezzo ≥ conteggio degli autori in tutte; rapporto mediano 2,54 sugli stessi geni (SoupX degli autori o profondità diversa). Geni comuni 16 811. Riferimento SCT conservato in `CK_run/liver/ref_sct`; `CK_run/atlas/liver/geo/match.json`, `results/generalita/CK/G-REF.json`.
- Aree: il filtro del grigio non scarta nessun quadrato; decide la copertura. H&E specchiata rispetto alla griglia (x nel rene, y nel fegato): `S3_export` usa le coordinate per quadratino; AUC dell'H&E dentro contro fuori tessuto 0,964 (rene) e 0,993 (fegato), polmone 0,930 (`G-TILE_<tessuto>.json`).
- StarDist su CPU per rene e fegato (GPU per polmone e colon).
