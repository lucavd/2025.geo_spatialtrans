# Verifica della collezione di dataset Visium HD pubblici

Data di esecuzione: 2026-11-30, accessi tra le 11:02 e le 11:26 UTC. Allegati usati: `BRIEF_verifica_dataset.md` e `collezione_dataset.csv` (62 righe). Uscita: `collezione_verifica_2026-11-30.csv` (62 righe originali + 15 nuove).

## 1. Deviazioni

Le pagine 10x Genomics oggi non sono "libere": ogni pagina dataset reindirizza a un modulo di registrazione (nome, email, istituzione, accettazione dei termini d'uso). Mi sono fermato e il supervisore ha compilato il modulo nel proprio browser; solo dopo ho letto le pagine. Nella colonna `access` le righe 10x riportano quindi "libero previa registrazione".

Non ho scaricato dati oltre i limiti. Le uniche letture di archivi sono state intestazioni o indici: 50 MB + 30 MB in testa al tar di GSE276934 (due richieste separate, ciascuna sotto i 50 MB) e gli indici degli zip Zenodo del benchmark a 6 tumori (circa 30 kB ciascuno, con richieste a intervalli di byte). Ho scaricato anche file piccoli di metadati: le due note tecniche 10x in PDF (4.7 e 15.8 MB), un xlsx di 9.7 kB di GSE301973, due CSV di riferimenti incrociati di GSE351850 e un file di barcode di 28 kB di GSE302960.

Nessuna password è stata usata: la condivisione Nextcloud del benchmark (B1) oggi risponde "Condivisione non trovata", e i dati sono ora su Zenodo senza password.

Quello che non è stato fatto, o è fatto solo in parte:

1. Il filtro Xenium del catalogo 10x non si è applicato (lo script ha restituito la lista generale). Non ho quindi elencato tutti i 44 dataset Xenium; ho controllato solo quelli in testa al catalogo generale (Atera, Xenium proteine).
2. Per 18 righe della collezione (articoli e GEO non inclusi nei compiti A-C, es. topi KP, macaco, BPCO) non ho riaperto le fonti: stato `non verificato`, `changes_vs_collection` = `nessuna`.
3. Per 22 dataset 10x del catalogo ho verificato solo che sono presenti nell'elenco filtrato, senza aprirne la pagina: stato `parziale`.
4. Il compito D è incompleto rispetto alla regola "almeno 3 ricerche per tipo di fonte": GEO, Zenodo, BioStudies e Figshare hanno 3 o più ricerche; HTAN, CELLxGENE, Broad Single Cell Portal, HCA e i portali Vizgen/Bruker hanno solo 1 ricerca web generica o nessuna (elenco nella sezione 4).
5. La ricerca su Figshare via API non filtra per frase: i 60 risultati letti non erano pertinenti.

Campi che sono inferenze (marcati `inferenza` nel CSV):

1. La presenza di `square_002um` nei dataset 10x è dedotta dal file "Binned outputs (all bin levels)" di Space Ranger 3 o 4; l'archivio non è stato aperto.
2. Per GSE276934 la pipeline ha prodotto i bin a 2 µm (lo dice lo stato finale di Space Ranger nel tar), ma la cartella `outs/binned_outputs` non era nei primi 50 MB.
3. Che il cervello 6.5 mm non sia il blocco della nota CG000775 è dedotto dalle date (nota Rev B di agosto 2025, dataset del 2026-07-14 con protocollo 2.0).
4. Che i NAT del colon siano blocchi separati è dedotto dagli "8 blocchi" (5 CRC + 3 NAT) della pagina Flex.
5. L'indipendenza del polmone fixed frozen da CG000709 è dedotta da fornitore e conservazione diversi.
6. Che l'Atera CRC venga da un blocco diverso dal Visium HD 11 mm colon è dedotto dai fornitori diversi.
7. L'autore corrispondente dell'abstract AACR è dedotto dalla posizione di ultimo autore.

Contraddizioni trovate. Nessuna riguarda l'esistenza della verità o del tetto per i candidati principali, quindi non mi sono fermato; le segnalo:

1. Per il colon l'articolo dichiara Xenium su 4 CRC, mentre le pagine 10x e GEO ne pubblicano 3 (P1, P2, P5).
2. Per la TMA 11 mm il testo dice "multiple vendors" e la scheda dice "Donor Count 1".
3. In GSE301973 xlsx e disegno parlano di 4 pazienti pre-trattamento, il testo del protocollo ancora di un paziente pre e post.
4. In GSE302960 la descrizione parla di Visium HD, ma i file sono Visium standard.
5. Per l'atlante mammario GSE351850 GEO dice che il record Zenodo è "access on request", mentre l'API Zenodo lo dà "open".

## 2. Risultati per compito

### A1. Colon, Oliveira et al.

| Domanda | Risposta | Evidenza | Stato |
|---|---|---|---|
| Xenium sugli stessi blocchi di P1, P2, P5? | Sì, per tutti e tre: sezioni adiacenti o quasi (5-10 µm) degli stessi blocchi FFPE; pannello Human Colon 322 + 100 custom = 422 geni | "Sections were adjacent or near-adjacent (within 5-10 µm of each other)." https://www.10xgenomics.com/platforms/visium/product-family/dataset-human-crc (11:09Z) | verificato |
| Sezioni Visium HD per paziente? | 1 per blocco: P1, P2, P5 CRC; P3 e P5 NAT (5 in tutto) | schede "Visium HD, Sample P1 CRC" ... "P5 NAT", stessa pagina | verificato |
| NAT dello stesso blocco? | No: 8 blocchi = 5 CRC + 3 NAT (inferenza); P5 NAT e P5 CRC sono sullo stesso vetrino (stesso file VLF), non nello stesso blocco | pagina Flex: "Matrices across all eight tissue blocks were aggregated" | verificato (inferenza sul numero) |
| Flex dagli stessi blocchi? | Sì, da riccioli FFPE seriali alle sezioni HD (5 CRC + 3 NAT) | "serial to the sections used for the Visium HD assay" | verificato |
| 2 µm, dimensioni, md5? | "Binned outputs" per ogni sezione (2 µm per inferenza); binned 67.1 GB per 5 sezioni, FASTQ 322 GB, BTF 62 GB, Xenium 42.7 GB; md5 pubblicati per ogni file | pagine /datasets/...human-crc (SR 3.0.0) e ...-v4 (SR 4.0.1, 11:06-11:08Z) | verificato |

Dati in più: P2 = sigma, maschio, 60 anni, vetrino H1-VM2JXXK A1; licenza CC BY 4.0; c'è anche un deposito GEO (GSE280318).

### A2. Ovaio, set multipiattaforma

| Domanda | Risposta | Evidenza | Stato |
|---|---|---|---|
| Stesso campione, sezioni adiacenti? | Sì: una donatrice (Discovery Life Sciences, 65 anni, carcinoma sieroso papillare II-A), sezioni adiacenti per HD WT, HD 3′, Xenium v1 e Xenium 5K | "datasets that were generated from adjacent tissue sections" https://www.10xgenomics.com/datasets/visium-hd-cytassist-gene-expression-ovarian-cancer-discovery-fresh-frozen (11:09Z) | verificato |
| Pannelli Xenium | v1 Multi-Tissue and Cancer 377 + 100 custom; Prime 5K Pan Tissue and Pathways (numero esatto di geni non scritto in pagina) | https://www.10xgenomics.com/datasets/xenium-comparison-fresh-frozen-human-ovarian-cancer | verificato |
| Seconda sezione HD WT? | No. Deep e minimum sono la stessa sezione (H1-6666KPN A1); l'altra sezione HD è 3′ (H1-YQJBZ7X D1) | "output files at two sequencing depths, deep and minimum" | verificato |

### A3. Polmoni 10x diversi da CG000709

| Dataset | Fornitore, donatore, identificativo | Indipendente da CG000709? | Stato |
|---|---|---|---|
| CG000709 (in uso) | Avaden; adenocarcinoma acinare invasivo IB, T2a N0 MX; età e sesso non pubblicati | riferimento | parziale |
| Polmone IF (FFPE) | Avaden; F 72; H1-HMD7CWH A-1; SR 3.0; 2024-03-29 | Non determinabile: CG000709 non ha età e sesso in nessuna fonte aperta letta (pagine 10x, CG000709 Rev D). Stesso fornitore, vetrino diverso | parziale |
| Polmone fixed frozen | Discovery Life Sciences; F 79; H1-TY834G7 D-1; SR 3.1.1 | Sì (inferenza: fornitore e conservazione diversi) | verificato |
| Topo polmone FF | Charles River; C57BL/6 M 8 settimane; H1-QD7CCD4 D-1; CC BY 4.0; 2024-09-17 | Sì (altra specie) | verificato |

Evidenza principale: "obtained from Avaden Biosciences. Sex: Female Age: 72 years" https://www.10xgenomics.com/datasets/visium-hd-cytassist-gene-expression-libraries-of-human-lung-cancer-if (11:10Z). Nessuno dei tre ha una verità cellulare.

### A4. Compagni Xenium Prime 5K (CG000775)

| Domanda | Risposta | Evidenza | Stato |
|---|---|---|---|
| Cervello 6.5 mm: Xenium stesso blocco? | Non dimostrato. La pagina (oligodendroglioma anaplastico, Avaden, F, 2026-07-14, protocollo 2.0) non cita Xenium. La nota CG000775 Rev B parla di sezioni seriali di un tumore cerebrale, ma è dell'agosto 2025, prima del dataset (inferenza: altro esperimento) | CG000775 Rev B: "performed on serial tissue sections (human brain cancer, human ovary cancer)" | verificato |
| Intestino di topo | Stesso blocco, sezioni non seriali; Xenium Prime 5K topo (~5.000 geni, numero esatto non nella nota); nessun dataset Xenium pubblico collegato trovato | CG000775 Rev B: "or non-serial sections from the same tissue block (mouse intestine)" | parziale |

### A5. Array multi-tessuto 11 mm

| Domanda | Risposta | Evidenza | Stato |
|---|---|---|---|
| Carote e donatori per tessuto? | Non pubblicati. Il testo dice "from multiple vendors", la scheda "Donor Count 1" | "lung (non-small cell cancer) tissue (FFPE) from multiple vendors" https://www.10xgenomics.com/datasets/visium-hd-cytassist-11mm-human-TA (11:13Z) | parziale |

### A6. Catalogo 10x

| Domanda | Risposta | Evidenza | Stato |
|---|---|---|---|
| Dataset Visium HD oggi | 42 HD (WT) + 15 HD 3′; elenco completo nelle note di lavoro e nel CSV | facet "HD Spatial Gene Expression (42)" e "HD 3’ Spatial Gene Expression (15)" https://www.10xgenomics.com/datasets (11:14Z) | verificato |
| Pubblicati dopo il 2026-09-18 | Nessun Visium HD. Il più recente è Rat Liver 6.5 mm (2026-08-03); per HD 3′, Lymph Node e Tonsil (2026-07-14) | date lette sulle pagine | verificato |
| Assenti dalla collezione | HD 3′: lymph node, tonsil, pancreatic cancer (umani); rhesus liver, rhesus kidney, arabidopsis, soybean, zebrafish head | righe NEW-12 ... NEW-15 | parziale |
| Compagni dei nuovi | Non applicabile. I nuovi dataset in testa al catalogo sono Atera (in situ a trascrittoma intero): CRC FF (Discovery, 2026-11-05), seno FF (ProteoGenex), rene FFPE (Donor Network West, 2026-10-15), cervello FF (2026-11-03). Nessuno dichiara un compagno Visium HD | pagine Atera | parziale |

### B1. Benchmark a 6 tumori (Porta-Pardo; ora Cervilla et al., Genome Biology 2026)

| Domanda | Risposta | Evidenza | Stato |
|---|---|---|---|
| Accesso | Nextcloud: condivisione non più esistente. Dati su Zenodo, CC BY 4.0, aperti, md5 pubblicati (17999961 Visium; 18000256 Xenium MT + 5K; 17986017 Xenium + CosMx) | "All data generated in this study are available via Zenodo" https://doi.org/10.1186/s13059-026-03937-y (11:17Z) | verificato |
| Formato e 2 µm | Uscite Space Ranger 3.0 per tessuto, con `binned_outputs/square_002um` (h5, mtx, tissue_positions.parquet) e 16 µm; solo immagine hires PNG, niente immagine a piena risoluzione | indice degli zip Zenodo (11:18Z) | verificato |
| Sezioni HD per tessuto | 1 per tessuto: colon, polmone, ovaio, vescica, linfoma (nessun HD del seno su Zenodo) | elenco file 17999961 | verificato |
| Quali Xenium | Xenium MT 377 geni (sezioni seriali processate insieme a CosMx 1.000 geni); Xenium MT con segmentazione e Xenium Prime 5K su sezioni dello stesso blocco tagliate mesi dopo (5 tumori, non la vescica) | articolo, risultati e limiti | verificato |

### B2. NGDC

| Domanda | Risposta | Evidenza | Stato |
|---|---|---|---|
| PRJCA048275 (TRIDENT) | Il BioProject contiene solo dati di topo (scRNA-seq e bulk, OMIX012329, aperti). Il record collegato OMIX012328 non è rilasciato. Visium HD umano: non presente | "The data you are retrieving is not released." https://ngdc.cncb.ac.cn/omix/release/OMIX012328 (11:19Z) | verificato |
| GSA-Human 6qIF6dzx (LUSC) | Link di anteprima annullato | "Wrong share code OR this preview is Cancelled." (11:20Z) | verificato |

### B3. NODE OEP004944

| Domanda | Risposta | Evidenza | Stato |
|---|---|---|---|
| Accesso e 2 µm | Accesso controllato (0 file pubblici). Il progetto contiene solo scRNA-seq (10x e Singleron), nessun Visium HD | pagina progetto, tipi di file "Restricted" (11:20Z) | verificato |

### C1. Fibrosi polmonare, Vannan et al. (GSE276934)

| Domanda | Risposta | Evidenza | Stato |
|---|---|---|---|
| `square_002um`? | Sì: lo stato finale di Space Ranger 3.0.0 nel tar elenca le uscite a 2 µm (matrici filtrate, posizioni) | lettura dei primi 50 + 30 MB del tar (11:04Z) | verificato (inferenza sulla cartella `outs`) |
| Dimensione | RAW.tar 52.7 GB (tar Visium HD 50.5 GB, H&E 2.1 GB) | filelist.txt | verificato |
| Xenium stessa sezione, geni | Sì, stessa sezione (Visium HD dopo Xenium); 343 geni | "we characterized the expression of 343 genes" https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276934 | verificato |
| Donatori e condizioni | 4 core da 3 mm su un'area: VUILD49 cHP, TILD113 IPF, TILD111 IPF (tutti "less affected"), VUHD049 controllo | GSE250346 (11:21Z) | verificato |

### C2. Polmone EGFR-mutato (GSE288758, GSE301973)

| Domanda | Risposta | Evidenza | Stato |
|---|---|---|---|
| Donatori | GSE288758: 4 pazienti (ER, SR, LR1, LR2) pre e post; GSE301973: 4 pazienti pre-trattamento (s1-s4). Sovrapposizione tra le serie non dichiarata | xlsx dei metadati di GSE301973 | verificato |
| Campioni per area, separazione | GSE288758: 4 campioni per area, separazione non descritta in GEO. GSE301973: 2 per area, sinistra e destra | "with four samples assigned to each capture area" (GSE288758) | verificato |
| Tumore e stroma | Sì: tumore con fibroblasti attivati (riassunto GEO); uscite a 2 µm più segmentazione StarDist | riassunto GSE288758 | verificato |

### C3. NSCLC neoadiuvante (GSE302960)

| Domanda | Risposta | Evidenza | Stato |
|---|---|---|---|
| Visium HD o standard? | Nei file depositati è Visium standard: 4.980 barcode a 16 nt, diametro dello spot 139.8 px, griglia a righe e colonne alternate. La descrizione parla di "paired Visium HD slide" | barcodes.tsv e scalefactors di DU6 (11:20Z) | verificato |
| Pazienti con Visium HD | 0 nei file pubblici; 15 campioni in formato standard; grezzi annunciati su dbGaP | | verificato |

### C4. ARDS e COVID (GSE312053)

| Domanda | Risposta | Evidenza | Stato |
|---|---|---|---|
| Uscite Space Ranger? | No: solo .cloupe, immagini brightfield e CytAssist | elenco file GEO (11:20Z) | verificato |
| 9 sezioni stesso donatore? | No: 7 regioni ARDS dello stesso paziente di 33 anni (lobi diversi, non seriali) + 1 controllo + 1 COVID | titoli dei campioni GEO | verificato |

### C5. Adenocarcinoma in non fumatori (AACR 2026 LB237)

| Domanda | Risposta | Evidenza | Stato |
|---|---|---|---|
| Deposito o preprint? | Nessuno trovato (2 ricerche web) | | parziale |
| Autori | Wei Zhao, Aaron Rozeboom, Phuc H. Hoang, Tam-Anh Tran, Maria Teresa Landi; corrispondente non indicato (inferenza: Landi, NCI DCEG) | pagina dell'abstract su aacrjournals.org (11:21Z) | verificato |
| Disegno | Xenium 5K su 15 NS-LUAD + 11 normali (+ 3 fumatori); Visium HD su 8 sezioni adiacenti; gli autori riportano una cattura HD molto ridotta nel polmone | "eight adjacent tissue sections ... were also analyzed using the Visium HD platform" | verificato |

### D. Ricerca nuova

| Candidato | Che cosa ha | Limiti | Stato |
|---|---|---|---|
| Benchmark 6 tumori, 4 tessuti oltre il polmone (NEW-1...4) | HD a 2 µm + Xenium MT, Xenium 5K e CosMx sullo stesso blocco; CC BY 4.0 | 1 sezione HD per tessuto; niente immagine a piena risoluzione | verificato |
| Atlante TLS/HEV del seno, GSE351850 (NEW-5) | HD a 2 µm per 4 pazienti; Xenium Prime 5K + 100 geni per 3 di questi; H&E su BioImage Archive | "stesso tumore": blocco e adiacenza non dichiarati; grezzi su EGA controllato; Space Ranger pre-release | parziale |
| SPATCH, Ren et al. (NEW-6) | HD FFPE + Xenium 5K (5.001) + CosMx 6K (6.175) su sezioni seriali; scRNA-seq degli stessi pazienti; CODEX adiacente; GSA aperto | 1 paziente per tumore (colon, fegato, ovaio); 2 µm come file di trascritti, non come cartella Space Ranger | parziale |
| HNSCC, GSE330644 (NEW-7) | 8 HD da 6 pazienti | nessuna verità; 2 µm non trovato | parziale |
| Amigdala, GSE342738 (NEW-8) | 5 HD da 2 donatori; Xenium nello studio | legame di sezione non trovato | parziale |
| Fegato da donatori viventi, Zenodo 21821264 (NEW-9) | HD a 2 µm per 3 donatori; snRNA-seq; MERFISH | relazione MERFISH-HD non trovata | parziale |
| Glioblastoma murino, Zenodo 21873496 (NEW-10) | 4 HD a 2 µm; Xenium su 1 campione comune | topo | parziale |
| SpatialBench milza murina (NEW-11) | HD + Xenium 100 geni + MERSCOPE 91 geni + Flex | topo; relazione tra sezioni non letta | parziale |

## 3. Cosa cambia per noi

1. Il colon ha davvero lo Xenium (422 geni) su sezioni adiacenti (5-10 µm) degli stessi blocchi di P1, P2 e P5, e il Flex viene da riccioli seriali degli stessi blocchi. C'è però 1 sola sezione HD per blocco, quindi il tetto è "più donatori" (3), non "seriali".
2. Il polmone indipendente da CG000709 con verità cellulare è quello del benchmark di Cervilla (IJC, adenocarcinoma acinare): HD a 2 µm, Xenium MT 377 e CosMx 1.000 su sezioni seriali, Xenium 5K su sezioni successive, tutto aperto. Ha 1 sola sezione HD e solo l'immagine hires.
3. Il polmone IF resta in dubbio, perché non si può dire se sia lo stesso blocco di CG000709. Il fixed frozen è indipendente ma senza verità, il Vannan ha verità sulla stessa sezione ma è fibrosi su core da 3 mm, l'NS-LUAD non è pubblico.
4. Fra i nuovi, entrano come candidati con verità e più donatori l'atlante del seno GSE351850 (3 pazienti con HD a 2 µm e Xenium 5K, adiacenza delle sezioni da chiarire) e SPATCH (Xenium 5K e CosMx 6K su sezioni seriali, scRNA-seq degli stessi pazienti, ma un paziente per tumore).
5. Nessun dataset pubblico trovato ha due o più sezioni Visium HD seriali dello stesso blocco con verità: il tetto "seriali" resta coperto solo da CG000709.

## 4. Ricerche fatte (compito D)

| Fonte | Parole | Risultati letti |
|---|---|---|
| GEO (E-utilities, db gds) | "Visium HD" AND Xenium | 26 trovati, 12 serie lette |
| GEO | "Visium HD" AND (CosMx OR MERSCOPE OR MERFISH) | 2 |
| GEO | ("VisiumHD" OR "Visium HD") AND (serial OR adjacent OR consecutive) | 14 |
| GEO | "Visium HD" AND Homo sapiens AND data 2026/09/18-2026/12/31 | 40 trovati, 11 serie lette |
| Zenodo (API) | "Visium HD" AND Xenium | 21 |
| Zenodo | "Visium HD" AND (CosMx OR MERSCOPE OR MERFISH) | 9 |
| Zenodo | ("VisiumHD" OR "Visium HD") AND (serial OR adjacent OR consecutive) | 5 |
| BioStudies/ArrayExpress (API) | "Visium HD" Xenium | 140 trovati, 25 letti |
| BioStudies | "Visium HD" CosMx | 89 trovati, 25 letti |
| BioStudies | "Visium HD" serial sections | 31.170 trovati, 25 letti (quasi tutti non pertinenti) |
| Figshare (API) | "Visium HD" Xenium; "Visium HD" CosMx; "Visium HD" serial sections | 3 x 20, nessuno pertinente (la ricerca non filtra per frase) |
| Web | Porta-Pardo benchmark Visium HD Xenium CosMx data availability | 10 |
| Web | Spatch benchmark Stereo-seq Visium HD Xenium 5K CosMx 6K | 10 |
| Web (HTAN) | HTAN Visium HD Xenium serial sections data release 2026 | 10, nessun dataset HTAN |
| Web (Bruker/NanoString) | CosMx and Visium HD same tissue block serial sections public dataset | 10 |
| Web (SCP, CELLxGENE) | single cell portal OR cellxgene "Visium HD" Xenium adjacent section lung | 10, nessun dataset dei due portali |
| Web (C5) | AACR 2026 LB237 never-smoker Xenium 5K Visium HD; Landi Zhao never smokers Xenium 5K preprint | 10 + 10 |

Non cercati: HCA, portali Vizgen. HTAN, CELLxGENE e SCP hanno avuto una sola ricerca web ciascuno, non 3.

Sources:
- [10x Genomics, catalogo dataset](https://www.10xgenomics.com/datasets)
- [10x CRC (Oliveira) hub](https://www.10xgenomics.com/platforms/visium/product-family/dataset-human-crc)
- [CG000775 Rev B](https://cdn.10xgenomics.com/image/upload/v1754601291/support-documents/CG000775_Prime5K_DataHighlightsTN_RevB.pdf)
- [CG000709 Rev D](https://cdn.10xgenomics.com/image/upload/v1756505806/support-documents/CG000709_Post-Xenium_TechnicalNote_RevD.pdf)
- [Cervilla et al., Genome Biology 2026 (PMC12888464)](https://doi.org/10.1186/s13059-026-03937-y)
- [Zenodo 17999961](https://zenodo.org/records/17999961), [18000256](https://zenodo.org/records/18000256), [17986017](https://zenodo.org/records/17986017)
- [Oliveira et al., Nat Genet 2025 (PMC12165841)](https://doi.org/10.1038/s41588-025-02193-3)
- [Ren et al., Nat Commun 2025 (PMC12534522)](https://doi.org/10.1038/s41467-025-64292-3), [GSA-Human HRA011129](https://ngdc.cncb.ac.cn/gsa-human/browse/HRA011129), [SPATCH](https://spatch.pku-genomics.org/)
- GEO: [GSE276934](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276934), [GSE250346](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE250346), [GSE288758](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE288758), [GSE301973](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE301973), [GSE302960](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE302960), [GSE312053](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE312053), [GSE351850](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE351850), [GSE330644](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE330644), [GSE342738](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE342738)
- NGDC: [PRJCA048275](https://ngdc.cncb.ac.cn/bioproject/browse/PRJCA048275), [OMIX012328](https://ngdc.cncb.ac.cn/omix/release/OMIX012328); NODE: [OEP004944](https://www.biosino.org/node/project/detail/OEP004944)
- [Abstract AACR LB237](https://doi.org/10.1158/1538-7445.AM2026-LB237)
- Zenodo: [21821264](https://zenodo.org/records/21821264), [21873496](https://zenodo.org/records/21873496), [18917100](https://zenodo.org/records/18917100); BioStudies: [S-BSST2361](https://www.ebi.ac.uk/biostudies/studies/S-BSST2361)
