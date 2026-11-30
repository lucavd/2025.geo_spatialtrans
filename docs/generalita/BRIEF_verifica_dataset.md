# Incarico: verificare e completare una collezione di dataset Visium HD pubblici

Supervisore: Luca Vedovelli (interviene quando indicato sotto). Data di riferimento: 2026-11-29.
Allegato da ricevere insieme a questo file: `collezione_dataset.csv` (62 righe, la collezione attuale da verificare e completare).

## Contesto in breve

Stiamo costruendo un simulatore di dati Visium HD (10x Genomics, griglia di quadratini da 2 µm) con la verità nota per ogni cellula, per mettere alla prova i metodi di analisi. Oggi è tarato su un solo blocco di tumore del polmone 10x (nota tecnica CG000709). Ci servono altri dataset pubblici per due scopi:

- **generalità**: un secondo tessuto (il candidato principale è il tumore del colon di Oliveira et al.);
- **conferma**: altri polmoni, indipendenti dal blocco CG000709.

Una prima ricerca automatica non ha potuto aprire le pagine di 10x Genomics (verifica anti-bot del sito), né tre archivi istituzionali. Per questo molti campi della collezione vengono da estratti dei motori di ricerca. Il tuo compito è aprire le pagine, verificare e completare.

## Che cosa rende un dataset utile (i criteri)

Per ogni dataset documenta ciascun punto con: `sì`, `no`, `non trovato` (cercato e non presente nella fonte) oppure `bloccato` (non raggiungibile: scrivi perché).

1. **Visium HD a 2 µm**: le uscite Space Ranger contengono `binned_outputs/square_002um` (o la matrice a 2 µm equivalente), più un'immagine istologica ad alta risoluzione (H&E o IF).
2. **Tetto**: due o più sezioni Visium HD dello stesso blocco (seriali), oppure dello stesso donatore, oppure più donatori dello stesso tessuto. Scrivi quale dei tre casi.
3. **Verità cellulare**: Xenium, Xenium Prime 5K, CosMx o MERSCOPE sulla stessa sezione o su una sezione adiacente dello stesso blocco. Scrivi il numero di geni del pannello e se la sezione è la stessa o adiacente.
4. **Compartimenti**: tumore e stroma, oppure due compartimenti tissutali chiari.
5. **Riferimento a cellula singola**: scRNA-seq, snRNA-seq o Chromium Flex dello stesso blocco o donatore, oppure un atlante dello stesso tessuto.
6. **Dati pratici**: specie, conservazione (FFPE, fresco congelato, fresco fissato), versione Space Ranger, dimensione totale dei file, md5 pubblicati (sì/no), licenza, accesso (libero, su richiesta, controllato), data di pubblicazione, identificativo del blocco o del donatore se la pagina lo dà.

## Regole

- Riporta solo ciò che hai aperto e letto. Niente valori a memoria. Un'inferenza si marca come `inferenza:`.
- Per ogni affermazione: l'URL esatto e una citazione breve (al massimo 25 parole) del passo che la sostiene.
- **Non scaricare dati grandi.** Sono ammessi elenchi dei file, file di md5, `filelist.txt` di GEO, intestazioni di archivi e pagine HTML. Niente oltre 50 MB senza l'ok del supervisore.
- Non aggirare login, captcha, paywall o termini d'uso.
- Annota data e ora di ogni accesso (ISO 8601).

**Fermati e chiedi al supervisore** quando:

- serve un login, una password (anche se è scritta in un articolo), un captcha o l'accettazione di termini d'uso;
- un download supera 50 MB;
- l'accesso è controllato o a pagamento;
- trovi due fonti che si contraddicono su un criterio decisivo (verità o tetto).

## Compiti, in ordine di priorità

### A. Pagine 10x da aprire direttamente (la prima ricerca non ci è riuscita)

A1. **Tumore del colon, Oliveira et al. (la riserva, priorità massima).** DOI dell'articolo: https://doi.org/10.1038/s41588-025-02193-3
- https://www.10xgenomics.com/products/visium-hd-spatial-gene-expression/dataset-human-crc
- https://www.10xgenomics.com/datasets/visium-hd-cytassist-gene-expression-libraries-of-human-crc
- https://www.10xgenomics.com/datasets/visium-hd-cytassist-gene-expression-libraries-of-human-crc-v4 (questo link non è nella collezione allegata: viene dall'inventario del repository, `data/real/README.md`, che lo indica come la pagina del dataset scaricato, Space Ranger 4.0.1)

Domande:
- Esiste Xenium su sezioni seriali **degli stessi blocchi** dei pazienti P1, P2, P5? Con quale pannello e quanti geni? Per quali pazienti?
- Quante sezioni Visium HD per paziente?
- Il tessuto normale adiacente (P3, P5) è dello stesso blocco?
- Chromium Flex è dagli stessi blocchi?
- Sono disponibili le uscite a 2 µm? Dimensioni dei file e md5?

A2. **Carcinoma ovarico, set multipiattaforma (fresco congelato).**
- https://www.10xgenomics.com/datasets/visium-hd-cytassist-gene-expression-ovarian-cancer-discovery-fresh-frozen
- https://www.10xgenomics.com/datasets/visium-hd-three-prime-ovarian-cancer-discovery-fresh-frozen
- https://www.10xgenomics.com/datasets/xenium-comparison-fresh-frozen-human-ovarian-cancer

Domande:
- Le sezioni sono dello stesso campione, e sono adiacenti?
- Quali pannelli Xenium (v1 e Prime 5K)?
- Esiste una **seconda** sezione Visium HD con la stessa chimica (WT, non 3')?

A3. **Polmoni 10x diversi da CG000709 (indipendenza della conferma).**
- Blocco in uso, per confronto: https://www.10xgenomics.com/datasets/visium-hd-cytassist-gene-expression-human-lung-cancer-post-xenium-expt e https://www.10xgenomics.com/datasets/xenium-human-lung-cancer-post-xenium-technote
- https://www.10xgenomics.com/datasets/visium-hd-cytassist-gene-expression-libraries-of-human-lung-cancer-if
- https://www.10xgenomics.com/datasets/visium-hd-cytassist-gene-expression-human-lung-cancer-fixed-frozen
- https://www.10xgenomics.com/datasets/visium-hd-cytassist-gene-expression-mouse-lung-fresh-frozen

Domanda: per ciascuno, fornitore, età e sesso del donatore, identificativo del campione o del blocco. Il polmone con IF (FFPE) è un blocco diverso da CG000709? Stesso fornitore (Avaden) non basta per dirlo.

A4. **Compagni Xenium Prime 5K (nota tecnica CG000775).**
- https://www.10xgenomics.com/datasets/visium-hd-cytassist-6p5mm-human-brain-cancer
- https://www.10xgenomics.com/datasets/visium-hd-cytassist-gene-expression-libraries-of-mouse-intestine

Domanda: lo Xenium è dello stesso blocco? Su sezioni seriali o no? Quanti geni?

A5. **Array multi-tessuto 11 mm (polmone, mammella, colon).** https://www.10xgenomics.com/datasets/visium-hd-cytassist-11mm-human-TA

Domanda: quante carote e quanti donatori per tessuto?

A6. **Catalogo completo**: https://www.10xgenomics.com/datasets (filtri: Visium HD; poi Xenium).
- Elenca tutti i dataset Visium HD presenti oggi.
- Segnala quelli **pubblicati dopo il 2026-09-18**, assenti dalla collezione allegata.
- Per ognuno cerca i dataset compagni dello stesso blocco o donatore.

### B. Archivi che la prima ricerca non ha raggiunto

B1. **Benchmark a 6 tumori** (Porta-Pardo et al., preprint, https://doi.org/10.1101/2024.05.21.593407). Contiene colon, mammella, ovaio, vescica, linfoma e polmone, con Xenium su sezioni seriali. Dati: https://nextcloud_admin.carrerasresearch.org/index.php/s/pJzKz4HBE4LPms6/authenticate/showShare
- La pagina chiede una password, che secondo la prima ricerca è scritta nel testo dell'articolo: **chiedi al supervisore prima di usarla**.
- Domande: formato dei dati, presenza di 2 µm, quante sezioni Visium HD per tessuto, quali Xenium.

B2. **NGDC (Cina)**: https://ngdc.cncb.ac.cn/bioproject/browse/PRJCA048275 (polmone, protocollo TRIDENT) e https://ngdc.cncb.ac.cn/gsa-human/s/6qIF6dzx (carcinoma squamoso del polmone, congelato). Domande: livello di accesso, presenza di 2 µm, numero di sezioni e di donatori.

B3. **NODE**: https://www.biosino.org/node/project/detail/OEP004944 (metastasi cerebrali da tumore del polmone). Domande: livello di accesso, presenza di 2 µm.

### C. Verifiche su GEO e altre fonti già aperte in parte

C1. **Fibrosi polmonare, Vannan et al.** (https://doi.org/10.1038/s41588-025-02080-x): https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276934
- Dal `filelist.txt` o dall'elenco dei supplementari: c'è `square_002um`?
- Dimensione totale.
- Xenium sulla stessa sezione: quanti geni (la prima ricerca dice 343)?
- Quanti donatori e quali condizioni?

C2. **Carcinoma polmonare EGFR-mutato** (https://doi.org/10.1186/s12943-025-02493-6): https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE288758 e https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE301973
- Quanti donatori?
- Quanti campioni per area di cattura, e come si separano?
- Ci sono tumore e stroma?

C3. **NSCLC neoadiuvante** (durvalumab con o senza SBRT): https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE302960. Domanda: è davvero Visium HD, o Visium standard? Quanti pazienti hanno il Visium HD?

C4. **ARDS e COVID**: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE312053
- Esistono uscite Space Ranger, o solo `.cloupe`?
- Le 9 sezioni sono dello stesso donatore?

C5. **Adenocarcinoma in non fumatori** (AACR 2026, Xenium 5K e Visium HD su sezioni adiacenti): https://doi.org/10.1158/1538-7445.AM2026-LB237. Domande: esiste un deposito dei dati (GEO, dbGaP, Zenodo, HTAN) o un preprint collegato? Chi sono gli autori corrispondenti?

### D. Ricerca nuova: Visium HD fuori dal catalogo 10x (altri tessuti)

Ultima per priorità.

- **Perimetro**: articoli e preprint 2024-2026 con dati Visium HD depositati in GEO, ArrayExpress/BioStudies, Zenodo, Figshare, CELLxGENE, HTAN, HCA, Broad Single Cell Portal o nei portali Vizgen/NanoString.
- **Priorità**: dataset con più sezioni Visium HD seriali **e** con Xenium o CosMx sulla stessa sezione o su una adiacente.
- **Escludi** i dataset già nella collezione allegata, ma aggiorna le loro righe se trovi informazioni nuove.
- **Metodo**: almeno 3 ricerche con parole diverse per tipo di fonte. Elenca tutte le ricerche fatte.

## Come voglio i risultati

Consegna due file.

### 1. `collezione_verifica_2026-MM-GG.csv`

Una riga per dataset (le righe dell'allegato più quelle nuove), codifica UTF-8, separatore virgola. Colonne, in quest'ordine:

| colonna | contenuto |
|---|---|
| `row_id` | il `name` dell'allegato per le righe esistenti; `NEW-n` per le nuove |
| `task` | A1…D |
| `name`, `tissue`, `species`, `condition`, `preservation` | come nell'allegato |
| `visiumhd_2um` | `sì` / `no` / `non trovato` / `bloccato` |
| `n_visiumhd_sections` | numero e identificativi delle sezioni |
| `tetto_tipo` | `seriali stesso blocco` / `stesso donatore` / `più donatori` / `no` |
| `n_donors` | numero |
| `truth_platform`, `truth_panel_genes` | piattaforma e numero di geni del pannello |
| `truth_section` | `stessa` / `adiacente` / `altro blocco` / `no` |
| `compartments` | come nell'allegato |
| `sc_reference` | come nell'allegato |
| `block_or_donor_id` | identificativo del blocco o del donatore |
| `space_ranger` | versione |
| `size_gb_total` | dimensione totale |
| `md5_published` | `sì` / `no` |
| `license`, `access`, `published` | come nell'allegato |
| `data_url`, `doi` | link |
| `evidence` | citazione di al massimo 25 parole, con il suo URL |
| `accessed_at` | ISO 8601 |
| `status` | `verificato` / `parziale` / `non verificato` |
| `changes_vs_collection` | che cosa cambia rispetto all'allegato, oppure `nessuna` |

### 2. `REPORT_verifica_2026-MM-GG.md`

1. **Deviazioni**, in testa: che cosa non è stato fatto e perché (bloccato, login, superati 50 MB, tempo); quali campi sono inferenze.
2. **Un blocco per compito** (A1…D): la domanda, la risposta in una riga, l'evidenza (URL e citazione), lo stato.
3. **Cosa cambia per noi**, al massimo 10 righe:
   - il colon ha davvero lo Xenium sugli stessi blocchi?
   - quale polmone è indipendente da CG000709 e ha una verità cellulare?
   - quali dataset nuovi entrano fra i candidati migliori (verità cellulare più tetto)?
4. **Elenco delle ricerche fatte** (compito D): fonte, parole, numero di risultati letti.

Non riassumere i testi degli articoli oltre ciò che serve a rispondere ai criteri.
