---
type: Rule
title: "Costruzione 14: regola scritta prima per il messaggio candidato «l'articolo è il metro»"
description: "Quattro obiezioni al messaggio candidato, che cosa dicono già la ricerca e i dati esistenti, e la regola d'esito della prova (due sessioni di calcolo più il cancello), con «chiudere» fra gli esiti. Nessun calcolo in C14."
status: stable
generated: { by: geo-agent/progetto-master, at: 2026-12-08T21:30:00+01:00 }
pi_approval: { by: human:luca-vedovelli, at: 2026-12-08, evidence: "prova non aperta: «chiudi tutto fino a che non mi vengono altre idee»" }
sources:
  - { id: c13, path: docs/costruzione/ESITO_C13.md }
  - { id: c2, path: docs/costruzione/REGOLA_C2.md }
  - { id: colon, path: results/riesame/D/C_voices_colon_Yreg.csv }
  - { id: esistente, path: docs/ESISTENTE.md }
---
# Messaggio candidato

Scelta di Luca del 2026-12-08: «proviamo con 2 ma mi devi convincere molto bene del risultat». Il messaggio: un metro per i simulatori Visium HD, su scala ancorata a un tetto (vero contro vero) e a un pavimento (banale); nei quattro tessuti il simulato è più «pulito» del vero. Livello della regola: obiettivo (il messaggio candidato). Se cade, si chiude.

# Che cosa è già noto senza calcolo (C14)

1. Circolarità. Il profilo medio di un tipo è la media delle cellule che RCTD chiama con quel tipo: che RCTD le riconosca meglio è atteso per costruzione. Sul polmone, con i profili veri sul posto, la concordanza fra tipo e nucleo (M-5, stroma) passa da 0,875 a 0,619, contro 0,584 del vero[^c2]: la causa è il profilo medio, non la geometria. Il rumore indipendente per gene non la sposta (0,970 contro 0,975, M-5 approssimata). Come principio è noto (Hu e Chikina 2024, su bulk)[^esistente]. Il «più pulito» da solo non regge un articolo.
2. Direzione. M-5 è più alta nel simulato in 4 tessuti su 4: polmone, rene, fegato[^c13] e colon (stroma +4,04 h, tumore +1,85 h)[^colon].
3. Controllo positivo. Le cellule permutate risultano peggio del tetto su polmone e rene, non su colon (1,31, w 1,84) né su fegato (2,96, w 3,14)[^c13]: il metro è validato su 2 tessuti di 4.
4. Simulatori pubblicati. Nessuno, installabile, produce sulle nostre aree quadratini da 2 µm, nuclei e verità per cellula con geni veri (ALBIS: geni sintetici, RCTD non gira). Si possono provare solo come fonte dell'espressione dentro la nostra geometria: scDesign3 (modello per gene con copula), Spider (copia cellule vere del riferimento)[^esistente].
5. Articolo già scritto: non trovato. Il più vicino è Open Problems `task_spatial_simulators` v0.2.0: scala ancorata a controlli, ma il positivo è il dato stesso e i negativi sono rimescolamento e rumore; solo spot[^esistente].
6. Revisore simulato (senza storia, soli fatti): rigetto per Genome Biology, revisione maggiore per Bioinformatics. Obiezioni, dalla più grave: metro validato a metà; nessuna validità di criterio (A5 non regge dove D è sotto il tetto); scala non assoluta (h dipende dal numero di aree, tetti di tre tipi diversi, tetto del rene non misurato); circolarità; un solo simulatore, fatto in casa; D dominata da una voce; 5 aree; una sola catena.

# Prova (solo se Luca la apre; due colpi al più)

Dati: le 5 aree per tessuto già usate, ora sviluppo. Metro congelato. Semi della conferma. Unità: l'area; B = 2000.

Sessione 1, il metro vede ciò che deve vedere. Bracci nuovi sul vero di ogni tessuto, stessa catena:
- P25, P50, P100: quota di cellule con i profili permutati.
- Vm: geometria e UMI del vero, geni riestratti dal profilo medio del tipo.

Regola 1 (per tessuto): il controllo passa se l'intervallo di D(P100) − D(T) sta tutto sopra 0 e le stime di D(P25), D(P50), D(P100) sono in ordine crescente. Regola 2 (per tessuto): D(Vm) − D(T) tutto sopra 0 e Δ di M-5 di Vm sopra 0.
Esito della sessione 1: se la regola 1 passa in meno di 3 tessuti, il metro non è validato: chiudere, senza sessione 2. Un tessuto in cui non passa esce dal messaggio.

Sessione 2, fonti dell'espressione non nostre e circolarità. Dentro la geometria di Yreg, tre fonti per i geni di ogni cellula: profilo medio (Yreg), scDesign3, copia di cellule vere (Spider). Il riferimento a singola cellula si divide per donatore: una metà genera, l'altra metà è il riferimento di RCTD nel metro.
Regola 3: l'eccesso di M-5 del profilo medio resta sopra 0 con i donatori divisi, in almeno 3 tessuti. Se sparisce, il «più pulito» è un effetto della circolarità e il messaggio cade.
Regola 4: il metro ordina le tre fonti nell'ordine atteso (medio peggio, copia meglio; scDesign3 senza attesa), con differenza appaiata di D medio − copia tutta sopra 0 in almeno 3 tessuti.

# Esiti

- Regge: regole 1, 3 e 4 in almeno 3 tessuti. Si va al contratto nuovo (scommessa di una sessione), rivista Bioinformatics, con i limiti scritti: un solo simulatore completo, fonti dell'espressione dentro la nostra geometria, nessuna validità di criterio.
- Chiudere: regola 1 in meno di 3 tessuti, oppure regola 3 fallita, oppure regola 4 fallita due volte.
- Nessuna terza prova.

# Costo

Sessione 1: circa 80 catene (4 bracci × 5 aree × 4 tessuti), 3 ore a 20 processi (dal passo di C13: 35 catene per sezione in 1-2,3 h a 10 processi). Sessione 2: installazione di scDesign3 e Spider (nessuno dei due è nelle librerie), divisione dei riferimenti, circa 120 catene, 4 ore. Una terza sessione per ricalcolo indipendente e cancello. In tutto 3 sessioni oltre il budget firmato (14 di 14): serve una proroga o una fase nuova firmata da Luca.

[^c2]: [C2, prova sui profili per cellula](/costruzione/REGOLA_C2.md), tabella delle medie.
[^c13]: [Esito di C13](/costruzione/ESITO_C13.md).
[^colon]: `results/riesame/D/C_voices_colon_Yreg.csv`, colonna `mean_d_over_h`.
[^esistente]: `docs/ESISTENTE.md`, righe del 2026-12-08.
