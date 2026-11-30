---
type: Proposal
title: "Proposta per il cancello dopo la conferma: prova di generalità del simulatore su un secondo tessuto"
description: "Che cosa si prova, con quale metro, con quali regole di esito scritte prima, quanto costa e che cosa cambia nell'articolo. Da portare nel repository quando nessun'altra chat ci lavora."
status: draft
generated: { by: geo-agent/progetto-master, at: 2026-11-30T14:00:00+01:00 }
sources:
  - id: paper
    path: docs/PAPER.md
  - id: colon
    path: docs/archivio/PAPER_colon_SC1.md
  - id: stato
    path: docs/STATO.md
  - id: c3
    path: docs/costruzione/REGOLA_C3.md
---
# In una frase

Dopo la conferma sul polmone, si rifà la stessa ricetta del simulatore su un secondo tessuto, il tumore del colon tenuto in riserva, e si misura con lo stesso metro: se la distanza dal vero sta sotto la soglia di quel tessuto, l'articolo può dire che il metodo di costruzione generalizza, non solo che funziona su un blocco di polmone.

# Perché

Oggi il simulatore è tarato e misurato su un solo blocco FFPE di polmone, un solo donatore[^paper]. I limiti accettati del contratto lo dicono. Un lettore che sviluppa metodi per Visium HD chiederà se il simulatore vale per il suo tessuto. Il principio del progetto sulla generalità (pannello di sei tessuti) oggi non è misurato.

C'è anche un motivo di validità. Nel tumore del polmone il simulatore è più vicino alla sezione di taratura dell'altra sezione vera (D del tumore −0,459 contro tetto 0,321)[^c3]. La conferma sui dati tenuti da parte dello stesso blocco dice se è adattamento a quella sezione. Un secondo tessuto dice se è adattamento a quel blocco.

# Che cosa si prova

Una sola ipotesi: la ricetta, non i parametri. Sul tessuto nuovo si ristimano con gli stessi script, senza cambiarli, i parametri del simulatore di oggi:

1. disposizione dei tipi presa da un'altra area dello stesso tessuto;
2. letture addensate intorno ai nuclei, profilo per anello stimato sul tessuto nuovo;
3. sottotipi stimati dai dati dentro ogni tipo largo, con profilo e densità di RNA propri (miscela di multinomiali, BIC, stessi limiti).

Non si aggiungono pezzi e non si ritocca nulla dopo aver visto il risultato. Ciò che non si può ristimare così (per esempio un riferimento a cellula singola diverso) si dichiara prima, come sostituzione.

Bracci: banale del tessuto nuovo (pavimento), ricetta ristimata (il simulatore), e come controllo i parametri del polmone usati tali e quali dove il formato lo permette (profilo per anello, regole dei sottotipi): misura quanto conta ristimare.

# Metro

Lo stesso del polmone: 12 voci (tumore e stroma per 6 misure dopo bin2cell e RCTD), unità l'area, bootstrap per aree, B = 2000, metodo (ii), confronto appaiato fra bracci (decisione di Luca del 2026-11-29). Tetto e soglia del tessuto nuovo, con lo stesso δ = 1 h.

Nel colon esistono già metro, pavimento e tetto, misurati nel contratto archiviato[^colon]: pavimento 7,77, tetto 2,23 (1,85; 2,71) fra pazienti, soglia 3,23. Due differenze dal polmone, da dichiarare:

- il tetto è fra pazienti, non fra sezioni dello stesso blocco: è più largo, quindi la soglia è più facile da raggiungere e meno severa;
- il contratto archiviato del colon diceva che mancava una verità a risoluzione cellulare per la classifica dei metodi. La verifica del 2026-11-30 (pagine 10x aperte) la trova: Xenium con 422 geni (Human Colon 322 + 100 custom) su sezioni adiacenti o quasi (5-10 µm) degli stessi blocchi FFPE di P1, P2 e P5, e Chromium Flex da sezioni seriali degli stessi blocchi. Nel colon si può quindi provare anche la classifica dei metodi. C'è una sola sezione Visium HD per blocco: il tetto resta fra pazienti. L'articolo dichiara Xenium su 4 tumori, le pagine 10x e GEO (GSE280318) ne pubblicano 3.

Dati tenuti da parte nel colon: P1 e P5 hanno già avuto una lettura (DEC-093), quindi non sono vergini; il rene umano e il fegato di ratto non sono mai stati letti.

# Regole di esito (da scrivere e committare prima della corsa, qui in bozza)

Livello: affermazione nuova dell'articolo, «generalità».

1. Regge se D della ricetta ristimata + 2 se ≤ soglia del tessuto nuovo.
2. Non regge se D − 2 se > soglia; in mezzo, incerta.
3. Il simulatore deve battere il banale del tessuto nuovo con la differenza appaiata tutta sotto 0; se non lo batte, la ricetta non generalizza, qualunque sia D.
4. Se il controllo con i parametri del polmone tali e quali è vicino quanto la ricetta ristimata (differenza appaiata che contiene 0), lo si scrive: i parametri trasferiscono senza ristima.

Esiti: A = regge (il messaggio si allarga a «metodo di costruzione», due tessuti); B = incerta o non regge ma batte il banale (si scrive il limite, il messaggio resta sul polmone); C = non batte il banale (la ricetta è specifica del polmone: limite dichiarato in evidenza).

# Quanto costa

Stime dai tempi misurati in C3: catena di 30 unità (3 bracci × 10 aree) in 1 ora e 14 minuti con 15 processi.

- Sessioni: 2. Una per portare la ricetta sul colon (parametri, bracci, regola scritta prima, corsa) e una per revisione indipendente e chiusura. Una terza solo se il formato dei dati del colon richiede adattamenti di lettura.
- Calcolo: circa 1-1,5 ore per 3 bracci sulle 10 aree del colon, entro 20-28 processi per il limite termico.
- Ore di Luca: nessuna annotazione manuale; una decisione al cancello.

# Che cosa cambia nell'articolo

Caso migliore: una figura in più e una frase nel messaggio («su due tessuti, polmone e colon, con la stessa ricetta»). È il genere di prova che un revisore di Genome Biology chiederebbe. Caso peggiore: un limite dichiarato meglio di oggi.

# Quando

Al cancello dopo la conferma (G3), prima della scrittura. Non prima: finché la catena del polmone non è congelata, la ricetta può ancora cambiare e la prova andrebbe rifatta.

# Opzioni per Luca al cancello (massimo 3)

1. Colon come prova di generalità, 2 sessioni (consigliata).
2. Colon più un secondo tessuto dalla collezione dei dataset (`docs/generalita/collezione_dataset.csv`), circa 4 sessioni: solo se esiste un tessuto con sezioni seriali e verità cellulare.
3. Nessuna prova: il limite «un solo blocco» resta nell'articolo.

# Nota sulla collezione

La collezione dei dataset, verificata il 2026-11-30, è in `docs/generalita/COLLEZIONE_dataset.md` e `collezione_dataset.csv`. Per un secondo tessuto, oltre al colon: il benchmark a 6 tumori di Cervilla et al. (Genome Biology 2026; colon, ovaio, vescica, linfoma e polmone, Visium HD a 2 µm con Xenium e CosMx sullo stesso blocco, ma una sola sezione Visium HD per tessuto, quindi senza tetto proprio) e il carcinoma ovarico multipiattaforma 10x (un donatore). Per un polmone di conferma indipendente con verità: il polmone dello stesso benchmark (una sezione) e la fibrosi di Vannan et al. (Xenium sulla stessa sezione, 4 donatori, senza tumore). Nessun dataset pubblico trovato ha due sezioni Visium HD seriali dello stesso blocco con una verità: il tetto fra sezioni seriali resta solo nel blocco in uso.

[^paper]: docs/PAPER.md
[^colon]: docs/archivio/PAPER_colon_SC1.md
[^stato]: docs/STATO.md
[^c3]: docs/costruzione/REGOLA_C3.md
