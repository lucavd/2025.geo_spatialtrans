---
type: Review
title: "Riesame D: seconda proroga della costruzione? Criterio, pezzi, obiettivo e verdetto"
description: "Riesame prima della seconda proroga della costruzione (voce 2 del bilancio, generalità su rene e fegato): critica del criterio, giudizio dei pezzi, quattro condizioni sull'obiettivo, avvocati e ricalcolo indipendente, verdetto."
status: draft
generated: { by: geo-agent/progetto-master, at: 2026-12-07T12:00:00+01:00 }
sources:
  - { id: fatti, path: docs/riesame/FATTI_D.md }
  - { id: mis, path: results/misure.tsv }
  - { id: c8, path: results/costruzione/C8/ }
---
Non verificato da Luca. Fatti e numeri: `FATTI_D.md`[^fatti]. Nessun codice toccato.

# 1. Il criterio

1. Polmone: la misura sta al tetto. D(Ysub′) 0,371 è sotto il tetto′ 0,760 e non se ne distingue (Ysub′ − T′ −0,389, w 1,032). Nessuna modifica del simulatore può più cambiare lo stato di A1 sul polmone, né si può vedere. L'allarme TETTO dello strumento, calcolato sui numeri di sviluppo, vale anche sui numeri firmati.
2. Spazio fra pavimento′ e tetto′: 1,683 h, w 0,926: reale (estremo inferiore 0,757 > 0) ma non sicuramente più grande di δ. Il simulatore invece si stacca dal banale oltre δ (Ysub′ − B′ −2,072, |Δ| − w = 1,12).
3. Colon: l'estremo superiore del tetto_c (1,681) sta solo 0,055 h sotto la soglia_c (1,736). Con 5 aree, A1 sul colon regge solo per un simulatore vicino quanto un'altra sezione vera. Il tetto dipende poi dal paziente di confronto: con P1 (1,669) la soglia sarebbe 2,669 e Ysub reggerebbe, con P5 (−0,373) sarebbe 0,627 e non reggerebbe. Il controllo positivo sul colon non passa (P − T 1,311, w 1,836). Quindi lo stato di A1 sul colon lo decidono la scelta del paziente e la precisione di 5 aree, più che il simulatore. Le differenze appaiate fra versioni del simulatore invece sono precise (Yreg − Ysub w 0,045): un cambiamento si misura, ma difficilmente cambia lo stato dell'affermazione.
4. A2 è incerta per precisione, non per scarto: 0 voci oltre il tetto, se 1,500.
5. `tools/progetto.py` legge i numeri di sviluppo (D 0,200, tetto 0,336, soglia 1,336), non quelli firmati: gli allarmi vanno riletti sui numeri di `results/conferma/esiti.json`. Nessuna correzione in un riesame.

# 2. I pezzi

| pezzo | contro la versione di prima (sviluppo, differenza appaiata) | giudizio | osservazione che ribalterebbe il giudizio |
|---|---|---|---|
| tipi da un'altra area (Yalt) | banale 3,151 → 1,735 (1,190; 2,489) | tenere | nessuna attesa: è il pezzo che porta D sotto pavimento − δ |
| UMI addensati sul nucleo, profilo per anello tarato su H2 (C1) | 1,735 → 0,824; Ynuc − Yalt −0,91 (−1,35; −0,47) | tenere; è il pezzo che la voce 2 correggerebbe | profilo radiale del vero diverso da quello simulato nella stessa direzione in polmone e colon |
| sottotipi (C3) | 0,824 → 0,200; Ysub − Ynuc −0,623 (−1,116; −0,131) | tenere | nessuna attesa |
| sfasamento H&E-RNA (C8) | polmone +0,302 (−0,078; 0,682); colon −0,056 (−0,101; −0,012) | tenere per la regola di Luca (C8): batte la versione di prima solo sul colon, e di 0,056 h | un tessuto nuovo con Yreg − Ysub tutto sopra 0 |
| spostamento dei trascritti | non entrato (G-PLAUS fallito in C7 e C9) | limite dichiarato | una ricetta che passi G-PLAUS su un tessuto diverso dal polmone |

Nessun pezzo è sotto la sua versione banale. Lo sfasamento è il solo pezzo che sul polmone non batte la versione di prima.

# 3. L'obiettivo, sulle quattro condizioni

| condizione | vale? | fatto |
|---|---|---|
| 1. pavimento e tetto non distinguibili | no | polmone 1,683 h (inferiore 0,757); colon 2,349 h |
| 2. l'articolo esiste o non ha lettore | no | ricerca del 2026-12-07 dal 2026-10-01 (sotto-agente: 2402 preprint di bioinformatica e genomica di bioRxiv, PubMed, web, GitHub, PyPI): nessun simulatore con griglia a 2 µm, forme cellulari e verità per cellula. I più vicini: CellWeave (Visium HD simulato da Xenium, solo README, senza preprint) e le simulazioni interne di LUCID (decontaminazione, 10.64898/2026.11.07.765042). Il lettore c'è: Massimino e Ungaro (10.64898/2026.10.27.762235) provano 20 segmentazioni su Visium HD vero e nessuna ricostruisce le cellule in modo affidabile, senza verità per dirlo |
| 3. i dati per misurarlo non esistono | no per A1, A2, A4; sì per una nuova prova di A5 | nessun dato nascosto resta sul polmone |
| 4. budget finito senza avvicinarsi alla soglia | no | A1 sul polmone regge: D 0,371 contro soglia′ 1,760 |

Nessuna condizione vale per l'obiettivo. I costi già sostenuti (30 sessioni) non entrano nel giudizio.

# 4. Avvocati e ricalcolo

Ricalcolo indipendente (sotto-agente, codice proprio, sola lettura)[^ric]: D, intervalli e differenze appaiate di conferma, colon e C8 ritrovati con scarto ≤ 7,1·10⁻¹⁵. Con 20 semi diversi gli estremi degli intervalli si spostano fino a 0,17 h (mediana 0,02).

Sostituzione con la versione perfetta, stesso metro, braccio Yreg (valori di V al posto di quelli simulati, area per area):

| tessuto | caso | D | intervallo | A1 | D(sostituito) − D(Yreg) |
|---|---|---|---|---|---|
| polmone | solo stroma M-5 | 0,549 | −0,118; 1,355 | regge | −0,124 (−0,309; 0,061) |
| polmone | M-1, M-2, M-5 nei due compartimenti | 0,277 | −0,531; 1,135 | regge | −0,396 (−0,804; 0,011) |
| colon | solo stroma M-5 | 0,444 | −0,496; 1,660 | regge | −0,785 (−1,406; −0,165) |
| colon | M-1, M-2, M-5 nei due compartimenti | −0,542 | −1,976; 0,828 | regge | −1,772 (−2,917; −0,626) |

- Sul colon una voce domina: stroma M-5 fa l'87 % della somma netta delle voci di Yreg (q 15,77 h²; poi tumore M-1 3,19 e tumore M-5 3,10). Sul polmone nessuna voce domina (stroma M-1 1,98, stroma M-4 1,88, stroma M-5 1,82 h²).
- Dose: chiudendo la quota g dello scarto di stroma M-5 sul colon, A1 sul colon regge da g = 0,71 (seme del metro); con 20 semi diversi da 0,54 a 0,82, mediana 0,655. Con lo scarto chiuso tutto regge in 21 semi su 21.
- Stroma M-5, media delle 5 aree: colon V 0,799, Vreg 0,812, Ysub 0,960, Yreg 0,954, banale B 0,943; polmone V 0,567, Ysub 0,840, Yreg 0,805, B 0,854. Il banale, che mette gli UMI uniformi nel territorio della cellula, sbaglia questa voce quanto il simulatore, che li addensa sul nucleo. Il banale differisce anche in altro (tipi senza posizione, nuclei a disco), quindi non è una prova; ma suggerisce che lo scarto di M-5 non dipenda da come l'RNA si distribuisce dentro la cellula, e che nessun braccio riproduca il mescolamento fra cellule vicine del vero. Lo smentirebbe un profilo radiale simulato diverso dal vero vicino al nucleo e uguale lontano[^dose].

Avvocati (sotto-agenti senza storia, solo `FATTI_D.md`):

- «Continuare»: nessuna condizione di chiusura; la voce 2 è l'unica discrepanza con una direzione mai misurata (rapporti sopra 1 in 9 casi su 12); ammette che l'atteso onesto (circa −0,2 h) probabilmente non cambia lo stato di nessuna affermazione. Propone di correggere solo se il simulato risulta più concentrato del vero nei compartimenti con rapporti sopra 1,5, e non nel tumore del colon (controprova).
- «Chiudere»: chiudere la costruzione, non l'obiettivo; scrivere con A′ come diceva la prima proroga. La voce 2 non ha una direzione unica (tumore del polmone 3,24 e 4,11, tumore del colon 0,46 e 0,67) e la ricetta è comune ai due tessuti; per rene e fegato vale la condizione 3, perché il metro c'è solo per tumore e stroma.
- Entrambi supponevano che A1 sul colon non potesse cambiare stato. La sostituzione li smentisce in parte: può, ma solo chiudendo almeno il 70 % circa dello scarto di stroma M-5, e quello scarto è condiviso dal banale.

# 5. Verdetto

Obiettivo: **continuare**, con il messaggio ristretto ad A′ già deciso a G3. Nessuna delle quattro condizioni vale. La frase del messaggio in `PAPER.md` dice ancora «ordina i metodi come la verità», che A5 smentisce: va riscritta (decide Luca).

Proroga: i numeri firmati del polmone non possono più cambiare (A1 al tetto, metà nascosta spesa). L'unica leva che cambia lo stato di un'affermazione è stroma M-5 sul colon, e serve chiuderne circa il 70 %. Lo sfasamento ne ha chiuso il 4 %; la ricetta dei bordi per lo spostamento, il meccanismo più vicino al mescolamento fra cellule, è fallita due volte. Un risultato sul colon dopo una correzione sarebbe poi di sviluppo, non di conferma: il colon è già aperto. Rene e fegato di ratto sono l'unica prova sigillata che resta, ma il metro va riscritto prima di aprirli (niente tumore né stroma; riferimento dei tipi per il ratto da trovare).

# 6. Regola di esito della sessione di misura (se Luca la conferma; livello: ipotesi)

Ipotesi chiave: lo scarto di stroma M-5 viene da RNA che nel vero si mescola fra cellule vicine (spostamento o fondo) e che nessun braccio produce. Prova più economica: profilo radiale degli UMI dal centro del nucleo, vicino e lontano (oltre il bordo della cellula), Vreg contro Ysub (entrambi allineati; V contro Yreg come sensibilità, correzione del 2026-12-07 in `REGOLA_C10.md`), stroma e tumore, polmone e colon, bootstrap sulle 5 aree. Distanze e statistica si scrivono e si committano in `REGOLA_C10.md` prima del calcolo.

1. Il vero ha più UMI lontano dal nucleo del simulato, intervallo tutto sopra 0, nello stroma di entrambi i tessuti, e il parametro si stima dal profilo senza usare D: si aprono fino a due sessioni di correzione (due colpi), giudicate dalla differenza appaiata sul colon. La correzione avanza se l'intervallo della differenza è tutto sotto 0; cambia lo stato di A1 sul colon solo se chiude almeno il 70 % dello scarto di stroma M-5.
2. Altrimenti (intervalli a cavallo di 0, segni diversi fra i tessuti, parametro non stimabile senza D): niente correzione; si scrive con A′ e il profilo entra nell'articolo come spiegazione del limite.
3. Una correzione che peggiora il polmone oltre la sua incertezza appaiata è un colpo, anche se migliora il colon.

# 7. Decisioni per Luca

1. Proroga da 9 a 14 sessioni, con la regola del § 6 (consiglio: sì). Una sessione di misura del profilo radiale; fino a due di correzione solo se la regola le apre; per rene e fegato una sessione per scrivere e committare il metro adattato (compartimenti, riferimento dei tipi, aree) senza aprire i dati, e una per la corsa unica di Yreg contro il banale. Se il metro non si scrive senza guardare i dati, la prova si toglie. Atteso: il profilo spiega lo scarto di stroma M-5 ed entra nell'articolo in ogni caso; probabilità bassa che A1 sul colon cambi stato; una prova sigillata di generalità su due tessuti sani. Altrimenti: scrittura con A′.
2. Scrivere ora con A′ (0 sessioni): stroma M-5, sfasamento e spostamento come limiti dichiarati con i numeri di oggi. Si perdono la spiegazione dello scarto più grande e l'unica prova sigillata che resta.
3. Chiudere il progetto: nessuna condizione vale (§ 3); sconsigliato.

Decisione a parte: riscrivere la frase del messaggio in `PAPER.md` sull'esito A′.

[^fatti]: docs/riesame/FATTI_D.md
[^ric]: results/riesame/D/ricalcolo.json, B_substitution.csv, C_voices_*.csv (codice: ricalcolo.py, seeds.py)
[^dose]: results/riesame/D/dose_g.txt (codice: dose_g.py)
