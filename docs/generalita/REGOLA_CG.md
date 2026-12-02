---
type: Rule
title: "Prova di generalità sul tumore del colon: la ricetta congelata del polmone ristimata su un secondo tessuto"
description: "Regola scritta e committata prima di leggere l'espressione delle aree del colon con la catena congelata: dati, riferimento, aree, bracci, metro, esiti, cancelli, controprove, attese."
status: draft
generated: { by: geo-agent/progetto-master, at: 2026-12-02T11:30:00+01:00 }
pi_approval: { by: human:luca-vedovelli, at: 2026-12-02T11:45:00+01:00, evidence: "conferma 4, in chat: «Solo i pazienti senza Visium HD (Recommended)» fra due opzioni (l'altra: tutti i pazienti dell'atlante)" }
sources:
  - { id: prop, path: docs/generalita/PROPOSTA_generalita.md }
  - { id: g3, path: docs/conferma/G3.md }
  - { id: cf, path: docs/conferma/REGOLA_CF.md }
  - { id: s3, path: docs/sonda/REGOLA_S3.md }
  - { id: c3, path: docs/costruzione/REGOLA_C3.md }
  - { id: fattib, path: docs/riesame/FATTI_B.md }
  - { id: dec093, path: docs/decisions/DEC-093.md }
  - { id: inv, path: docs/generalita/INVENTARIO_CG.md }
---
# Perché

G3 (2026-12-02, Luca: «ok alla prova»)[^g3]: prova di generalità sul tumore del colon prima della scrittura, come la proposta[^prop]. Questa è l'unica pre-registrazione della prova. Dopo il commit nessuna parte cambia, salvo la scelta del riferimento, approvata da Luca prima di ogni lettura di espressione con la catena (sezione «Approvato»). Un errore trovato dopo si scrive come tale e l'esito si giudica con la regola com'era.

# Che cosa è cambiato rispetto alla proposta (fatti, inventario del 2026-12-02)[^inv]

1. I numeri del colon nella proposta (pavimento 7,77, tetto 2,23, soglia 3,23) vengono da una catena più vecchia, non da quella congelata: riferimento interno costruito sui nuclei di P2 con 2 o 4 tipi, nuclei Cellpose, aree manuali di 1000 µm, h con κ da R7, D non appaiato[^fattib]. Non sono confrontabili. Pavimento, tetto e soglia del colon si misurano in questa corsa con la catena congelata.
2. Il riferimento della catena congelata è l'atlante del polmone (HLCA, 11 tipi, nessun epitelio intestinale): sul colon va sostituito (riga «Da approvare»).
3. Il braccio «parametri del polmone tali e quali» si può definire solo per il profilo degli UMI intorno al nucleo, che è per tessuto e non per tipo. I sottotipi del polmone sono definiti sui tipi dell'atlante del polmone e non si trasferiscono.
4. P1 e P5 hanno una sola lettura residua come dati di verifica (DEC-093, R-6: contatore 2 su 3)[^dec093]. Questa prova la usa; dopo, P1 e P5 diventano dati di taratura.
5. Costo in sessioni: serve un driver nuovo (le aree, i percorsi e il formato delle cartelle del colon differiscono da quelli del polmone). La prova occupa le sessioni di conferma 4 (questa regola), 5 (driver, prove, corsa) e 6 (revisione e chiusura): dentro la proroga a 6.

# Dati

- Tre pazienti del tumore del colon 10x, una sezione Visium HD per paziente, tutte elaborate con Space Ranger 3.0.0 e con le stesse 18 085 sonde nello stesso ordine del polmone: P2 (`data_bridge/CRC_P2_SR300`, taratura, con l'immagine H&E di `data_real`, md5 identico), P1 e P5 (`data_holdout/CRC_P1_SR300`, `CRC_P5_SR300`, riferimento). Scelta decisa dai dati: il simulatore controlla che l'ordine dei geni sia quello della sezione, e con Space Ranger 4.0.1 (18 132 geni) il controllo fallisce.
- Esclusa la sezione da 6,5 mm (paziente incerto, DEC-093 R-8).
- Lettura di P1 e P5 registrata in `data/holdout/HOLDOUT_LOG.tsv` (contatore 3 su 3) e script lettori in `data/holdout/ALLOWED_READERS.tsv`, prima della lettura.

# Catena congelata

- Codice al commit di questa regola, gli stessi file congelati della conferma[^cf] limitati alla catena principale: `S3_chain.sh` e ciò che chiama (StarDist, esportazione, bin2cell, RCTD, misure M-1…M-6), `S3_Bparams.py` con `S3_sim_B.py` (banale), `S3b_h.py` (h con κ = 1), `C1_params.py` (profilo intorno al nucleo), `C3_sim_sub.py` con `S4_sim_arms.py`, `S6_sim_types.py`, `C1_sim_nuc.py` (simulatore Ysub), `S3c_D.py` (stimatore appaiato, B = 2000, seme 20261123, metodo (ii), f = 1,584), `S3_areas.py` (regola delle aree). Le catene U e C (A4) e A5 non entrano.
- Cambiano solo: il riferimento (sotto), le sezioni, la lista delle aree, le radici di uscita. Un driver nuovo `tools/generalita/CG_*.py` sostituisce percorsi e attributi in memoria, come quello della conferma, senza modificare i file congelati.

# Riferimento della catena (sostituzione dichiarata)

Costruttore nuovo `tools/generalita/CG_reference.py`: legge l'atlante Chromium Flex del colon (Oliveira et al. 2025, stesso studio 10x, `S2.2/atlas/crc/`), tiene le cellule con QCFilter = Keep, usa le etichette Level1 (9 tipi: Tumor, Intestinal Epithelial, Fibroblast, Smooth Muscle, Endothelial, Myeloid, T cells, B cells, Neuronal) e per il resto ripete i passi e le costanti di `S3_reference.py` (al più 3000 cellule per tipo, tipi con almeno 25 cellule, cellule con almeno 20 UMI, marcatori = primi 50 per lfc con media ≥ 1 CP10k, seme di `S3_reference.py`). Il costruttore ha due lettori, l'atlante del polmone e il Flex, e un solo corpo comune. File con i nomi attesi dalla catena (`ref_L_*`, `markers_L.csv`) in una radice propria.

## Approvato (Luca, 2026-12-02, prima di ogni lettura)

Scelta: «Solo i pazienti senza Visium HD (Recommended)». Testo della domanda com'era:

Quali pazienti del Flex entrano nel riferimento. Raccomandazione: solo i pazienti senza Visium HD (P3 tumore, P3 sano, P4 tumore; da 1 446 a 33 554 cellule per tipo). È l'analogo dell'atlante del polmone, che non contiene il donatore delle sezioni. Alternativa: tutti i pazienti (più cellule, ma il riferimento contiene le cellule degli stessi tumori che si confrontano).

## Correzione prima di ogni calcolo (2026-12-02)

Il testo committato in 8f0a709 diceva che il costruttore «chiama le funzioni di `S3_reference.py`». È sbagliato: `S3_reference.py` è uno script senza funzioni. Corretto come sopra, con un controllo positivo in più nel cancello G-REF. Nessuna espressione del colon era stata letta.

# Aree

- Regola di S3 «Aree»[^s3] con le scelte tecniche della conferma: lato fisso 750 µm, rilassamenti (750, 0,9) poi (750, 0,8); 5 aree di tumore con r massimo e 5 di stroma con r minimo, disgiunte, parità x poi y; nessuna restrizione a metà sezione (non c'è una metà tenuta da parte). Applicata nello stesso modo a P2, P1 e P5, ciascuna sezione da sola. Nessuna omologia fra pazienti: l'area k di P1 e di P5 è la k-esima per r, come l'area k di P2.
- Nomi: `P2_<tessuto>_<k>`, `P1_<tessuto>_<k>`, `P5_<tessuto>_<k>`; radice `/mnt/micron/geo_spatialtrans/CG_run`; tabelle in `results/generalita/`.

# Bracci

Ognuno con il codice congelato, come nella conferma alle aree nuove:

- V (vero): le 10 aree di P2.
- T (tetto): le 10 aree di P1 e le 10 di P5; nello stimatore, media per indice k dei due pazienti (10 righe, come ammesso da `S3c_D.py`).
- P (controllo positivo permutato, come S3) su V.
- B (banale, 2 semi, parametri di `S3_Bparams.py` stimati sulle 5 aree di V per tessuto).
- Ysub (simulatore): profilo intorno al nucleo da `C1_params.py` su V; tipi e sottotipi dall'area successiva dello stesso tessuto in V (k → k mod 5 + 1); semi con la stessa forma della conferma, indice i dell'unità 0…9.
- Ylung (controllo della regola 4): come Ysub, stessi semi, con il profilo intorno al nucleo del polmone della conferma (`CF_run/C1/params/nuc_profile_<tessuto>.json`) al posto di quello ristimato.

# Metro e soglie

- h con `S3b_h.py` sulle 5 aree di V per tessuto.
- Pavimento_c = D(B), tetto_c = D(T), soglia_c = tetto_c + 1 h. D, se e intervallo (ii) con `S3c_D.py` invariato; tumore + stroma.
- Differenza appaiata D(a) − D(b) come in C3[^c3]: semi-ampiezza f × metà dell'intervallo percentile al 95 % della differenza bootstrap.
- Sensibilità, nessuna decisione ne dipende: T con il solo P1 e con il solo P5; δ = 0,5 h.

# Esiti (regole scritte prima; livello: affermazione nuova «generalità»)

1. Regge se l'estremo superiore dell'intervallo (ii) di D(Ysub) ≤ soglia_c; non regge se l'estremo inferiore > soglia_c; altrimenti incerta.
2. Batte il banale se l'intervallo della differenza appaiata D(Ysub) − D(B) sta tutto sotto 0.
3. Se l'intervallo della differenza appaiata D(Ylung) − D(Ysub) contiene 0, si scrive: il profilo intorno al nucleo del polmone si trasferisce senza ristima. Non sposta l'esito.

| regola 2 | regola 1 | esito |
|---|---|---|
| batte il banale | regge | A: il messaggio si allarga a «la stessa ricetta su due tessuti, polmone e colon» |
| batte il banale | incerta o non regge | B: si scrive il limite; il messaggio resta sul polmone |
| non batte il banale | qualunque | C: la ricetta è specifica del polmone; limite dichiarato in evidenza |

Se pavimento_c − tetto_c ≤ 1 h, la prova non distingue il simulatore dal banale: si scrive accanto all'esito.

# Cancelli (se uno fallisce i numeri della sua parte non si leggono)

| id | controllo | esito richiesto |
|---|---|---|
| G-FROZEN | `git diff` dei file congelati fra il commit di questa regola e quello della corsa vuoto; il driver nuovo con le radici e il riferimento del polmone rigenera un'unità della conferma (`H2c_tumour_1`: file di Ysub e misure) | vuoto; md5 identici, ≤ 1e-12 |
| G-REF | con il lettore dell'atlante del polmone il costruttore rifà `S3_sonda/ref` (md5 identici dei conteggi, delle cellule, dei geni e dei marcatori); il riferimento del colon ha 9 tipi, al più 3000 cellule per tipo e i filtri di `S3_reference.py`, al più 50 marcatori per tipo; nessuna cellula dei pazienti esclusi | tutte |
| G-AREAS | 10 aree disgiunte di 750 µm per sezione, 5 di tumore e 5 di stroma, con la copertura in_tissue del rilassamento usato (0,9 o 0,8) | 30/30 |
| G-MD5 | md5 dei dati reali, del Flex e dei risultati della conferma letti, prima e dopo | identici |
| G-REV | un sotto-agente senza storia ricalcola dalle tabelle per unità D di tutti i bracci e le due differenze appaiate con codice proprio | ≤ 1e-9 |

# Controprove

- C-4: D(P) − D(T) «diverso», P peggio (il metro vede un difetto noto).
- CP-PAT: la differenza appaiata D(T con il solo P1) − D(T con il solo P5) non è «diversa» (|Δ| − w ≤ 1 h). Se è «diversa», il tetto fra pazienti dipende dal paziente scelto e si scrive accanto all'esito.
- CP-REF: nelle 10 aree di V, la quota di cellule tipizzate Tumor o Intestinal Epithelial ha mediana più alta nelle aree di tumore che in quelle di stroma (il riferimento vede il tessuto).

# Attese (scritte prima; non decidono nulla)

- Tetto_c fra 1 e 3 h (pazienti diversi, più largo del polmone, 0,76 in conferma); pavimento_c sopra il tetto di almeno 1 h.
- D(Ysub) fra il tetto_c e il pavimento_c, più vicina al tetto; esito atteso A o B.
- D(Ylung) vicina a D(Ysub): il profilo intorno al nucleo dipende poco dal tessuto.

# Calcolo

Driver rilanciabile, un file per unità, al più 20 processi a un thread con la guardia termica di C5. Unità della catena: V 10, T 20, P 10, B 20, Ysub 10, Ylung 10 = 80. Stima dell'agente da tempi misurati (CF_run: 2579-3767 s per unità con 10+10 processi; RCTD con 9 tipi contro 11 del polmone): 2-5 h, centrale 3,5 h, più la costruzione del riferimento (non misurata). Una sola corsa. Un errore di software trovato durante la corsa si corregge solo se è del driver, si dichiara, e si riesegue la sola parte colpita prima di aprire le tabelle di riepilogo.

[^prop]: docs/generalita/PROPOSTA_generalita.md
[^g3]: docs/conferma/G3.md
[^cf]: docs/conferma/REGOLA_CF.md
[^s3]: docs/sonda/REGOLA_S3.md
[^c3]: docs/costruzione/REGOLA_C3.md
[^fattib]: docs/riesame/FATTI_B.md
[^dec093]: docs/decisions/DEC-093.md
[^inv]: docs/generalita/INVENTARIO_CG.md
