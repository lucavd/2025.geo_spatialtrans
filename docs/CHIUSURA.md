---
type: Closure
title: "Chiusura dell'obiettivo: simulatore Visium HD con verità per cellula"
description: "Il progetto si ferma il 2026-12-08 per decisione di Luca: che cosa abbiamo misurato, quale condizione vale, che cosa si riusa, che cosa lo riapre."
status: stable
generated: { by: geo-agent/progetto-master, at: 2026-12-08T22:15:00+01:00 }
pi_approval: { by: human:luca-vedovelli, at: 2026-12-08, evidence: "in chat, al cancello di C14: «chiudi tutto fino a che non mi vengono altre idee»" }
sources:
  - { id: stato, path: docs/STATO.md }
  - { id: c13, path: docs/costruzione/ESITO_C13.md }
  - { id: c14, path: docs/costruzione/REGOLA_C14.md }
  - { id: g3, path: docs/conferma/G3.md }
---
# Decisione

Luca, 2026-12-08: «chiudi tutto fino a che non mi vengono altre idee». Il progetto è sospeso senza data: nessuna sessione si apre finché Luca non porta un'idea nuova. Non si scrive un articolo.

# Che cosa abbiamo misurato

Distanza D del simulato dal vero dopo bin2cell e RCTD, in unità della precisione del vero (h); minore è meglio[^stato][^c13].

| tissue | simulator D (interval) | threshold | trivial simulator | outcome |
|---|---|---|---|---|
| lung | 0.371 (−0.426; 1.434) | 1.760 | 2.443 | holds |
| colon | 1.286 (0.779; 2.308) | 1.736 | 3.085 | uncertain |
| kidney (sealed) | 3.446 (2.527; 4.729) | 0.240 | 7.307 | fails, beats trivial |
| rat liver (sealed) | 8.933 (7.599; 10.923) | 1.858 | 4.877 | worse than trivial |

Sul polmone la classifica di 5 regole di assegnazione quadratino→cellula non concorda con quella contro lo Xenium (−0,400 ± 0,052, serviva ≥ −0,2)[^stato]. Il generatore dello strato cellulare ereditato non batteva il banale (7,83 contro 7,77).

# Quale condizione vale

Budget firmato finito, proroghe comprese (costruzione 14 sessioni su 14, due proroghe), e fuori dal polmone la misura non si è avvicinata alla soglia. Nessuna ipotesi aperta: la voce più grande, la concordanza fra tipo di RCTD e nucleo troppo alta nel simulato (4 tessuti su 4), viene dal profilo medio del tipo; miscela dei profili, spostamento ai bordi e RNA mescolato fra cellule vicine sono falliti.

Il messaggio di riserva, «l'articolo è il metro», è stato esaminato senza calcolo e non aperto[^c14]: articolo non trovato in letteratura, ma nessun simulatore pubblicato è misurabile così com'è, il controllo positivo passa in 2 tessuti su 4, il risultato «più pulito del vero» è atteso per costruzione, e un D basso non garantisce un simulato utile (polmone).

# Che cosa si riusa

- Il metro congelato (`S3c_D.py`), con tetto fra sezioni vere e pavimento banale, e i driver per un tessuto nuovo (`tools/generalita/CK_*.py`).
- Tetti e pavimenti di quattro tessuti, riferimenti a singola cellula preparati (HLCA, Lake 2023, Pouyabahar 2023), aree e segmentazioni su `/mnt/micron/geo_spatialtrans/`.
- Lo stimatore dello sfasamento fra nuclei H&E e RNA (C8).
- Il registro dell'esistente (`docs/ESISTENTE.md`) e la regola pronta della prova sul metro (`REGOLA_C14.md`).
- Il pacchetto R dello Step 1 e dello Step 2 su `dev`, come codice, senza affermazioni di realismo.

# Che cosa lo riapre

- Un modo di generare l'espressione per cellula che non sia il profilo medio del tipo e non alzi i doppietti di RCTD (la voce che domina in tutti i tessuti).
- Un simulatore Visium HD pubblicato, con geni veri, da misurare con il metro: renderebbe utile l'articolo sul metro.
- Un dato con Xenium e Visium HD sulla stessa sezione in più donatori o tessuti: darebbe una validità di criterio alla classifica dei metodi.

Chi riapre parte da una scommessa nuova, con la prova più economica dell'idea e la regola scritta prima.

[^stato]: [Stato](/STATO.md), numeri firmati.
[^c13]: [Esito di C13](/costruzione/ESITO_C13.md).
[^c14]: [Regola di C14](/costruzione/REGOLA_C14.md).
