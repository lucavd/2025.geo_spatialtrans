---
type: Collection
title: "Collezione di dataset Visium HD pubblici per la generalità e per la conferma su altri polmoni"
description: "77 voci: 62 dalle ricerche del 2026-11-29, verificate il 2026-11-30 da un agente con accesso ai siti sotto la supervisione di Luca, più 15 nuove. Classi di priorità con regola esplicita."
status: draft
generated: { by: geo-agent/progetto-master, at: 2026-11-30T14:00:00+01:00 }
sources:
  - id: csv
    path: docs/generalita/collezione_dataset.csv
  - id: report
    path: docs/generalita/REPORT_verifica_2026-11-30.md
---
# Da dove vengono i dati

La verifica del 2026-11-30 ha aperto le pagine 10x (dopo la registrazione fatta da Luca nel suo browser: l'accesso 10x è libero previa registrazione), GEO, Zenodo, NGDC, NODE e gli articoli. Stato delle 77 righe: 20 verificate, 39 parziali, 18 non verificate (righe fuori dai compiti, non riaperte). Le inferenze sono marcate `inferenza` nel CSV; la più frequente: per i dataset 10x la presenza dei quadratini da 2 µm è dedotta dal file «Binned outputs (all bin levels)», senza aprire l'archivio.

Limiti della verifica: filtro Xenium del catalogo 10x non applicato (i 44 dataset Xenium non sono elencati); ricerca nuova incompleta per HTAN, CELLxGENE, Broad Single Cell Portal, HCA e portali Vizgen (una sola ricerca o nessuna).

# Regola delle classi

0 = blocco già in uso; 1 = verità a risoluzione cellulare sulla stessa sezione o su una adiacente, più sezioni o più donatori; 2 = verità, una sezione o un donatore; 3 = più sezioni o donatori, senza verità; 4 = una sezione, senza verità; 5 = da seguire (verità dichiarata, dati a 2 µm non disponibili); 9 = non usabile (niente 2 µm). Le classi 1-3 richiedono dati a 2 µm disponibili. Correzioni a mano nella colonna `override`, col motivo.

Conteggi: 0: 3; 1: 3; 2: 8; 3: 13; 4: 42; 5: 1; 9: 7.

# Che cosa cambia rispetto al 2026-11-29

1. Il colon di Oliveira ha davvero lo Xenium (422 geni) su sezioni adiacenti (5-10 µm) degli stessi blocchi di P1, P2 e P5, e il Flex da sezioni seriali degli stessi blocchi. Una sola sezione Visium HD per blocco: il tetto è fra 3 pazienti. L'articolo dice Xenium su 4 tumori, le pagine ne pubblicano 3.
2. Il benchmark a 6 tumori (Cervilla et al., Genome Biology 2026, DOI 10.1186/s13059-026-03937-y) è ora su Zenodo, aperto, CC BY 4.0 (17999961, 18000256, 17986017): Visium HD a 2 µm per colon, polmone, ovaio, vescica e linfoma, con Xenium (377 geni), Xenium Prime 5K e CosMx (1.000 geni) sullo stesso blocco. Una sola sezione Visium HD per tessuto e solo l'immagine a bassa risoluzione.
3. Il carcinoma ovarico multipiattaforma 10x non ha una seconda sezione Visium HD con la stessa chimica: niente tetto proprio.
4. Fibrosi di Vannan et al. (GSE276934): uscite a 2 µm prodotte (dallo stato finale di Space Ranger), Xenium con 343 geni sulla stessa sezione, 4 donatori su carote da 3 mm, 52,7 GB.
5. Escono o scendono: GSE302960 (i file sono Visium standard, non HD), GSE312053 (solo .cloupe), NGDC PRJCA048275 (Visium HD umano non rilasciato), NODE OEP004944 (solo scRNA-seq), LUSC su NGDC (anteprima annullata).
6. Nuovi: il tumore mammario di GSE351850 (Visium HD a 2 µm per 4 pazienti, Xenium Prime 5K per 3; adiacenza delle sezioni da chiarire), SPATCH (Ren et al.: Visium HD, Xenium 5K e CosMx 6K su sezioni seriali, un paziente per tumore: colon, fegato, ovaio), più otto candidati senza verità o in topo.
7. Nessun dataset pubblico trovato ha due o più sezioni Visium HD seriali dello stesso blocco con una verità cellulare: il tetto fra sezioni seriali resta coperto solo dal blocco in uso (CG000709).

# Candidati migliori

Per un secondo tessuto (generalità):

1. Colon di Oliveira (classe 1): 3 pazienti FFPE, Xenium adiacente, Flex dagli stessi blocchi, tetto fra pazienti. Resta la scelta della proposta.
2. Benchmark a 6 tumori (classe 2): quattro tessuti oltre al polmone con verità sullo stesso blocco, ma una sola sezione per tessuto, quindi senza tetto: utile per la classifica dei metodi, non per la distanza.
3. Tumore mammario GSE351850 (classe 1, parziale): più pazienti con Xenium 5K, se l'adiacenza delle sezioni si conferma.

Per un polmone di conferma, indipendente da CG000709:

1. Polmone del benchmark a 6 tumori (classe 2): adenocarcinoma, Visium HD a 2 µm, Xenium e CosMx su sezioni dello stesso blocco; una sezione.
2. Fibrosi di Vannan et al. (classe 1): verità sulla stessa sezione, 4 donatori; senza tumore, i compartimenti del metro vanno ridefiniti.
3. Polmone 10x fresco fissato (classe 4): indipendente (fornitore e conservazione diversi), senza verità.
4. Da seguire: adenocarcinoma in non fumatori (abstract AACR 2026), Xenium 5K e Visium HD su 8 sezioni adiacenti; nessun deposito trovato.

Il polmone 10x con IF (FFPE) resta in dubbio: stesso fornitore di CG000709, e per CG000709 età e sesso del donatore non sono pubblicati.
