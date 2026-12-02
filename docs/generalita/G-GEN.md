---
type: Gate
title: "Prova di generalità sul tumore del colon: esito e decisioni rimaste del cancello G3"
description: "Pagina di chiusura della conferma: corsa unica della ricetta congelata sul colon, cancelli, esiti con REGOLA_CG, ricalcolo indipendente, dichiarazioni, tre decisioni per Luca."
status: draft
generated: { by: geo-agent/progetto-master, at: 2026-12-02T15:30:00+01:00 }
pi_approval: { by: human:luca-vedovelli, at: 2026-12-02T18:00:00+01:00, evidence: "in chat, dopo la pagina: scelta «Una prova pre-registrata, poi scrittura (Recommended)» fra tre opzioni (le altre: scrivere ora e migliorare in un secondo lavoro; costruzione libera prima di scrivere)" }
sources:
  - { id: cg, path: docs/generalita/REGOLA_CG.md }
  - { id: g3, path: docs/conferma/G3.md }
  - { id: d, path: results/generalita/D_generalita.json }
  - { id: s3c, path: results/generalita/S3c_D.json }
  - { id: post, path: results/generalita/CG_post.json }
  - { id: grev, path: "results/generalita/G-REV_values.csv, tools/generalita/CG_grev_D.py (sotto-agente senza storia, conferma 6)" }
  - { id: gates, path: "results/generalita/{G-FROZEN,G-MD5,G-AREAS}.json, results/generalita/G-REF.tsv" }
  - { id: cpref, path: results/generalita/CP-REF.csv }
  - { id: log, path: /mnt/micron/geo_spatialtrans/CG_run/logs/driver.log }
---
Decisione di Luca (2026-12-02, in chat, dopo la pagina e una domanda sul punto debole dello stroma): «Una prova pre-registrata, poi scrittura (Recommended)». Conseguenze: i numeri della conferma sono firmati (polmone A′, colon B) e non cambiano; prima della scrittura una prova di al più 2 sessioni aggiunge al simulatore lo spostamento dei trascritti verso le cellule vicine e un fondo diffuso, con parametri misurati dal bordo del tessuto e dai quadratini fuori tessuto (non dalla misura), giudicata una volta su polmone e colon con il metro congelato e dichiarata nell'articolo come prova successiva alla conferma. Le decisioni 1 (messaggio), 2 (sessioni di scrittura) e 3 (rivista) di questa pagina si prendono dopo la prova. Scelta tecnica dell'agente: la prova si registra come fase di costruzione di 2 sessioni (cancello da conferma), non come terza proroga della conferma.

Corsa unica sul colon: `bash tools/generalita/CG_run.sh run`, tmux `cgrun`, commit 7a53648, avviata il 2026-12-02 alle 11:26:55, finita alle 15:05:38 con EXIT=0 (al più 20 processi, 80 unità della catena, 0 FAIL)[^log]. Tutti i cancelli di REGOLA_CG passano. Esito secondo la regola: B, uno dei due attesi.

# In breve

## In breve: la ricetta del simulatore funziona anche sul tumore del colon?

**A cosa serviva.** Il simulatore è stato costruito e confermato su un tumore del polmone di un solo donatore. Prima di scrivere l'articolo abbiamo applicato la stessa ricetta, congelata, al tumore del colon: stessi programmi, parametri ristimati su un paziente, confronto con le sezioni di altri due pazienti mai usate prima. Serviva a decidere se l'articolo può parlare di una ricetta valida su più tessuti o deve restare sul polmone.

**Cosa abbiamo trovato.**

1. **Sul colon il simulatore batte nettamente la versione più semplice, ma non possiamo dire che arrivi vicino al vero quanto un altro paziente: è l'esito intermedio previsto dalla regola, e il messaggio resta sul polmone.**
   - Il simulatore più semplice è a 3,1; le sezioni degli altri due pazienti sono a 0,7; per dire che il simulatore regge serviva 1,7 o meno. Il simulatore è a 1,3, ma con la precisione che i dati permettono può stare fra 0,8 e 2,3: non si decide.
   - Il vantaggio sul simulatore semplice, 1,8, resta netto anche rifacendo il conto con 200 estrazioni casuali diverse.
2. **Sul colon il termine di confronto vero dipende molto dal paziente che si sceglie.**
   - Contro il solo primo paziente il simulatore reggerebbe, contro il solo secondo no.
   - Per lo stesso motivo il controllo che il metro veda un difetto noto (le cellule rimescolate) va nella direzione attesa ma non è netto. Sul polmone, con due sezioni vicine dello stesso donatore, era netto.
3. **La parte del simulatore che descrive come gli UMI si distribuiscono intorno al nucleo passa dal polmone al colon senza ristima:** con i parametri del polmone il risultato è praticamente identico (1,27 contro 1,29).
4. **Il punto debole del simulatore è lo stesso nei due tessuti: nello stroma, l'accordo fra il tipo cellulare che RCTD (il programma che assegna un tipo a ogni cellula dai suoi conteggi) dà alla cellula e quello del suo nucleo.** Era già la voce più pesante sul polmone.
5. **I numeri sono verificati.** I controlli di correttezza scritti prima sono tutti passati e un revisore automatico senza storia ha ricalcolato i numeri principali con codice proprio, identici. Due controlli automatici del programma di misura, pensati per il polmone, risultano falliti sul colon per come sono costruiti: presuppongono un solo paziente di confronto e zone corrispondenti fra le sezioni. L'ho verificato con il calcolo e non toccano i numeri.

**Cosa devi decidere.**

1. **Firmiamo i numeri del polmone e scriviamo l'articolo sul polmone, con il colon come prova di generalità parziale dichiarata? Consiglio di sì.**
   - È ciò che la regola approvata prima della prova assegna a questo esito.
   - Messaggio proposto (quello del cancello di ieri): un simulatore Visium HD con verità per cellula, costruito sui tipi di una sezione vera, si avvicina a una parte mai vista della sezione quanto una sezione vera vicina, e ordina i metodi di assegnazione come lo Xenium tranne bin2cell. In più, fra i risultati: sul tumore del colon la stessa ricetta batte la versione semplice, ma la vicinanza al vero non si può affermare con due pazienti di confronto.
   - Alternativa: allargare il messaggio ai due tessuti. Non lo consiglio: la regola lo permetteva solo se il simulatore reggeva anche sul colon.
   - Alternativa: chiudere senza articolo. Non lo consiglio: nessuna delle condizioni di chiusura vale.
2. **Quante sessioni diamo alla scrittura? Propongo 6.**
   - Una per figure e tabelle, tratte solo dai file delle prove finali; una per i metodi; una per risultati e limiti; una per introduzione e discussione; una per la revisione interna avversariale; una per correzioni e pacchetto di invio.
   - Con 4 si salta la revisione interna; con 8 c'è margine per analisi chieste dalla revisione interna, che però andrebbero presentate come esplorative.
3. **A quale rivista puntiamo? Consiglio Bioinformatics.**
   - Un simulatore validato su dati mai visti, con un secondo tessuto che conferma il vantaggio sulla versione semplice ma non la vicinanza al vero, sta nel perimetro di Bioinformatics.
   - Genome Biology chiederebbe con buona probabilità più donatori o più tessuti con esito pieno, che non abbiamo.

**Comunque:**
- i numeri del polmone e del colon di oggi sono quelli dell'articolo e non cambiano più; le figure si fanno solo dai file delle due prove finali;
- nell'articolo scriviamo la dipendenza dal paziente di confronto sul colon e i controlli che non tornano;
- i due pazienti di confronto del colon ora sono stati letti: d'ora in poi valgono solo come dati di taratura, e per il colon non resta nessun dato nascosto;
- la fase di conferma ha usato tutte e 6 le sessioni firmate: la prossima sessione è di scrittura, se la approvi.

Appena decidi questi 3 punti, il cancello è chiuso.

**Sui tempi di calcolo.** I tempi sono misurati dal driver della prova. La corsa è durata 3 ore e 38 minuti con al più 20 processi, dentro la stima scritta nella regola (da 2 a 5 ore, centrale 3,5). Quasi tutto il tempo è andato nelle due tornate di catene di analisi (1,3 e 1,7 ore) e nell'esportazione delle sezioni (36 minuti). La scrittura non richiede calcolo nuovo.

# Fatti (numeri riletti dai file)

## Cancelli

| cancello | esito | dettaglio |
|---|---|---|
| G-FROZEN | passa | 41/41: file congelati invariati dal commit della regola 8f0a709; un'unità della conferma rigenerata identica[^gates] |
| G-REF | passa | 9/9: controllo positivo sull'atlante del polmone (4 md5 identici); 9 tipi, al più 3000 cellule per tipo (Neuronal 1446), al più 50 marcatori; pazienti P3CRC, P3NAT, P4CRC |
| G-AREAS | passa | 30/30: 10 aree disgiunte di 750 µm per sezione, 5 di tumore e 5 di stroma, rilassamento 0,9 |
| G-MD5 | passa | 189 file identici prima e dopo |
| G-REV | passa | sotto-agente senza storia, codice proprio dalla tabella per unità: 27 valori di D (9 bracci per 3 gruppi) e 2 differenze appaiate, scarto massimo 4,4e-16[^grev][^post] |

## Misura e regole (tumore + stroma, metodo (ii), B = 2000)[^d]

| braccio | D (h) | se | intervallo (ii) |
|---|---|---|---|
| T tetto (P1 e P5, media per k) | 0,736 | 0,522 | −0,306; 1,681 |
| B pavimento (2 semi) | 3,085 | 0,199 | 2,749; 3,514 |
| P permutato | 2,046 | 0,812 | 0,888; 4,007 |
| Ysub simulatore | 1,286 | 0,421 | 0,779; 2,308 |
| Ylung profilo del polmone | 1,274 | 0,433 | 0,770; 2,378 |
| T1 solo P1 | 1,669 | 0,439 | 1,006; 2,681 |
| T5 solo P5 | −0,373 | 1,256 | −3,059; 1,544 |

- Soglia_c = 1,736. Regola 1: intervallo di Ysub 0,779; 2,308 a cavallo della soglia: incerta.
- Regola 2: Ysub − B = −1,800, w 0,957, d + w = −0,843 < 0: batte il banale.
- Regola 3: Ylung − Ysub = −0,012, w 0,133: il profilo intorno al nucleo del polmone si trasferisce.
- Esito B. Pavimento_c − tetto_c = 2,350 > 1 h: la prova distingue, nessuna nota.
- Sensibilità (nessuna decisione ne dipende): T con il solo P1, soglia 2,669, regola 1 regge; T con il solo P5, soglia 0,627, non regge; δ = 0,5 h, soglia 1,236, incerta.
- Voci di Ysub (radice con segno di q): stroma M-5 4,15 la più grande; poi tumore M-5 1,99, tumore M-1 1,74. In sviluppo sul polmone stroma M-5 era il 70 % di A1.
- Robustezza al seme del bootstrap (descrittiva, 200 semi, codice proprio)[^post]: regola 2 vera in 200/200, w da 0,908 a 1,003.

## Controprove

| controprova | esito | lettura |
|---|---|---|
| C-4 (P peggio di T) | indeterminata | P − T = 1,311, w 1,836; direzione attesa, precisione insufficiente; indeterminata in 200 semi su 200 (w da 1,732 a 1,969). Sul polmone passava (2,054, w 1,012) |
| CP-PAT (T1 − T5 non «diversa») | passa | 2,042, w 2,399: indeterminata, quindi non «diversa»; ma la regola 1 cambia esito con il paziente (sensibilità) |
| CP-REF (il riferimento vede il tessuto) | passa | quota di cellule Tumor o Intestinal Epithelial: mediana 0,797 nelle aree di tumore, 0,0006 nello stroma[^cpref] |

## Attese scritte prima (non decidono nulla)

| attesa | osservato | |
|---|---|---|
| tetto_c fra 1 e 3 h | 0,736 | non verificata: più basso, intervallo −0,306; 1,681 |
| pavimento_c sopra il tetto di almeno 1 h | 2,350 | verificata |
| D(Ysub) fra tetto e pavimento, più vicina al tetto | 1,286 (0,55 dal tetto, 1,80 dal pavimento) | verificata |
| esito A o B | B | verificata |
| D(Ylung) vicina a D(Ysub) | 1,274 contro 1,286 | verificata |

# Dichiarazioni

1. Errore di pre-registrazione. REGOLA_CG non dice come leggere i controlli interni di `S3c_D.py`, scritti per il polmone. Sul colon `S3c_D.json` dà `gates_pass` falso[^s3c]: G-ID fallisce per costruzione, perché confronta la media appaiata con il solo primo insieme del tetto (P1) mentre lo stimatore usa il tetto mediato per k. Con il tetto mediato l'identità regge, scarto relativo massimo 9,8e-13 su 12 celle[^post]. C-4 interno coincide con la controprova C-4 della regola (sopra). CP-perm fallisce come atteso, perché la regola dice che fra pazienti non c'è omologia delle aree; non è fra i cancelli dello stimatore. Nessun esito di REGOLA_CG dipende da questi controlli. Conseguenza: `S3c_D.py` non scrive `results/misura.json`, che resta quello di sviluppo.
2. Regola 2 e margine. Il confronto Ysub − B è «indeterminato» con il margine di 1 h (|Δ| − w = 0,843 < 1), ma la regola 2 scritta chiede solo che l'intervallo stia sotto 0 (d + w < 0), ed è così. Si scrive «batte il banale», non «più vicino del margine».
3. Script aggiunti in questa sessione, dopo la corsa e fuori da ogni esito: `tools/generalita/CG_post.py` (G-ID con il tetto mediato, robustezza al seme, confronto G-REV) e `tools/generalita/CG_grev_D.py` (script del sotto-agente, copiato tale e quale).
4. Durante la corsa il server è stato irraggiungibile dal lato dell'agente per circa un'ora (13:25-14:28, entrambe le strade di rete); la corsa non ne è stata toccata (uptime invariato, 80/80 unità).
5. `results/F3.2/sheets/` resta non tracciato, come nelle sessioni precedenti.

# Da dove vengono i numeri del riassunto

| nel riassunto | fonte | valore letto |
|---|---|---|
| «più semplice è a 3,1» | D_generalita.json, pavimento_c | 3,0854 |
| «altri due pazienti a 0,7» | D_generalita.json, tetto_c | 0,7356 |
| «serviva 1,7 o meno» | D_generalita.json, soglia_c | 1,7356 |
| «simulatore a 1,3, fra 0,8 e 2,3» | D_generalita.json, regola1 | 1,2859; ci_ii 0,7786; 2,3083 |
| «vantaggio 1,8 ... 200 estrazioni» | D_generalita.json, comp_ii Ysub-B; CG_post.json, seed_robustness.rule2 | −1,7995; 200/200 |
| «contro il primo reggerebbe, contro il secondo no» | D_generalita.json, sensibilita T1, T5 | regge; non regge |
| «direzione attesa ma non netto ... sul polmone era netto» | D_generalita.json, C4; docs/conferma/G3.md | 1,3107, w 1,8364; 2,054, w 1,012 |
| «1,27 contro 1,29» | D_generalita.json, D Ylung, Ysub | 1,2743; 1,2859 |
| «stroma, accordo fra tipo RCTD e nucleo ... già la voce più pesante» | D_generalita.json, voices stroma Ysub M-5; docs/STATO.md | 4,15; 70 % |
| «revisore ... identici» | CG_post.json, G_REV | 29 valori, 4,4e-16 |
| «due controlli ... falliti per costruzione» | S3c_D.json GID, CP_perm; CG_post.json GID_Tmean | falso, falso; 9,8e-13 |
| «3 ore e 38 minuti ... 1,3 e 1,7 ore ... 36 minuti» | driver.log | 11:26:55-15:05:38; 4743 s, 6123 s; 2139 s |
| «da 2 a 5 ore, centrale 3,5» | REGOLA_CG.md, Calcolo | 2-5 h, 3,5 h |

[^cg]: docs/generalita/REGOLA_CG.md
[^g3]: docs/conferma/G3.md
[^d]: results/generalita/D_generalita.json
[^s3c]: results/generalita/S3c_D.json
[^post]: results/generalita/CG_post.json
[^grev]: results/generalita/G-REV_values.csv, tools/generalita/CG_grev_D.py
[^gates]: results/generalita/G-FROZEN.json, G-MD5.json, G-AREAS.json, G-REF.tsv
[^cpref]: results/generalita/CP-REF.csv
[^log]: /mnt/micron/geo_spatialtrans/CG_run/logs/driver.log
