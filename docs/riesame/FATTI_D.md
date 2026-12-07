---
type: Facts
title: "Fatti del riesame D: prima della seconda proroga della costruzione"
description: "Solo numeri riletti dai file: polmone (conferma), colon (generalità), sfasamento (C8), spostamento (C9), voce 2 del bilancio, storia e budget, proposta di proroga del 2026-12-07."
status: draft
generated: { by: geo-agent/progetto-master, at: 2026-12-07T10:00:00+01:00 }
sources:
  - { id: cf, path: results/conferma/D_conferma.json }
  - { id: cfe, path: results/conferma/esiti.json }
  - { id: cg, path: results/generalita/D_generalita.json }
  - { id: c8, path: results/costruzione/C8/ }
  - { id: c9, path: docs/costruzione/ESITO_C9.md }
  - { id: pj, path: progetto.json }
  - { id: mis, path: results/misure.tsv }
---
Nessun codice toccato. Intervalli al 95 % (metodo ii del metro), B = 2000, seme 20261123.

# 1. Obiettivo e misura

- Messaggio: «Un simulatore Visium HD con verità per cellula, sui tipi di una sezione vera, si avvicina a un'altra sezione e ordina i metodi come la verità». Lettore: chi sviluppa o confronta metodi Visium HD.
- D (unità h, meglio verso il basso): stessa catena (bin2cell, poi RCTD) sul simulato e sulla sezione vera V; 2 compartimenti (tumore, stroma) × 6 misure (M-1 quota di UMI assegnati alle cellule, M-2 UMI per cellula, M-3 marcatori estranei, M-4 quota di singoletti RCTD, M-5 concordanza del tipo, M-6 vicini dello stesso tipo); 5 aree appaiate per compartimento. Metro congelato: `tools/sonda/S3c_D.py`.
- Confronto fra due bracci (δ = 1 h): «uguale» se |Δ| + w ≤ δ, «diverso» se |Δ| − w > δ, altrimenti «indeterminato».
- A1 regge se l'estremo superiore di D ≤ soglia = tetto + δ.
- Bracci: T (tetto) = l'altra sezione vera; B (pavimento) = simulatore banale (Voronoi, nucleo a disco, tipi senza posizione, UMI uniformi); P = controllo positivo (banale peggiorato); Ysub = simulatore firmato; Yreg = Ysub con lo sfasamento H&E-RNA (C8).

# 2. Polmone, conferma sulla metà nascosta (firmato)[^cf][^cfe]

| braccio | D (h) | intervallo |
|---|---|---|
| T′ (tetto′) | 0,760 | 0,241; 1,379 |
| B′ (pavimento′) | 2,443 | 1,970; 2,936 |
| P′ | 2,814 | 2,265; 3,327 |
| Ysub′ | 0,371 | −0,426; 1,434 |

- Soglia′ 1,760: A1 regge. Ysub′ − B′ −2,072, w 0,951: diverso. Ysub′ − T′ −0,389, w 1,032: indeterminato. B′ − T′ 1,683, w 0,926: indeterminato (|Δ| − w = 0,757 < δ). P′ − T′ 2,054, w 1,012: diverso (controllo positivo passa). B0′ − B1′ −0,026, w 0,040: uguale.
- A2 = 0 voci oltre il tetto, se 1,500: incerta. A4: catena U (LuCA) e = −1,391 ± 0,448 regge; catena C (CellTypist) e = −1,997 ± 0,696, controllo della catena fallito: non misurabile. A5 = −0,400 ± 0,052: non regge (serve ≥ −0,2). Esito dell'articolo: A′.
- Sensibilità (G3.md): con h di sviluppo D 1,118 (−0,022; 2,466), soglia 1,336: incerta. Con δ = 0,5: incerta.

# 3. Colon, prova di generalità (ricetta congelata, corsa unica)[^cg]

| braccio | D (h) | intervallo |
|---|---|---|
| T (tetto_c) | 0,736 | −0,306; 1,681 |
| B (pavimento_c) | 3,085 | 2,749; 3,514 |
| P | 2,046 | 0,888; 4,007 |
| Ysub | 1,286 | 0,779; 2,308 |
| Ylung (profilo del polmone) | 1,274 | 0,770; 2,378 |
| T1 (tetto con il solo paziente P1) | 1,669 | 1,006; 2,681 |
| T5 (tetto con il solo paziente P5) | −0,373 | −3,059; 1,544 |

- Soglia_c 1,736: A1 sul colon incerta. Ysub − B −1,800, w 0,957: d + w < 0, batte il banale; indeterminato con δ. Ylung − Ysub −0,012, w 0,133: uguale. P − T 1,311, w 1,836: indeterminato, controllo positivo non passa (200 semi su 200).
- L'estremo superiore del tetto_c (1,681) sta 0,055 h sotto la soglia_c.

# 4. Sfasamento H&E-RNA (C8) e spostamento (C9)[^c8][^c9]

| tessuto | Ysub | Yreg | Yreg − Ysub | Vreg (vero riallineato) |
|---|---|---|---|---|
| polmone | 0,371 | 0,673 (0,167; 1,507) | +0,302 (−0,078; 0,682), uguale | 0,215 |
| colon | 1,286 | 1,229 (0,730; 2,279) | −0,056 (−0,101; −0,012), uguale | 0,061 |

- M-5 nello stroma (valore grezzo): polmone V 0,567, Vreg 0,597, Ysub 0,840, Yreg 0,805; colon V 0,799, Vreg 0,812, Ysub 0,960, Yreg 0,954.
- Spostamento dei trascritti: G-PLAUS fallito due volte (C7, C9); in C9 σ_e 6,64 µm, D 268 µm, w 0,248 fuori dall'inviluppo del pannello. Limite dichiarato.

# 5. Voce 2: sensibilità all'allineamento, simulato contro vero[^c8]

Rapporto = perdita del simulato spostato / guadagno del vero riallineato (`align_sensitivity.csv`).

| tessuto | compartimento | M-1 | M-2 | M-5 |
|---|---|---|---|---|
| polmone | tumore | 3,24 | 4,11 | 2,27 |
| polmone | stroma | 1,82 | 1,64 | 1,19 |
| colon | tumore | 0,46 | 0,67 | 7,92 (3 aree vere su 5 positive) |
| colon | stroma | 2,31 | 2,45 | 0,49 |

Profilo radiale degli UMI dal nucleo: mai misurato.

# 6. Storia e budget[^pj][^mis]

- Registro: 29 sessioni; costruzione 8 su 9 (4 avanza, 2 colpi, 2 infra); C9 corsa, non registrata (check rosso).
- Proroghe: sonda 2 (5→7→9); conferma 2 (2→3→6); costruzione 1 (7→9, 2026-12-03): atteso 0,2; «altrimenti: scrittura con i numeri firmati (A′), sfasamento e spostamento dichiarati come limiti».
- Proposta del 2026-12-07 (Luca): voce 2, 1 sessione di misura (profilo radiale su polmone e colon) e fino a 2 di correzione; poi generalità su rene umano (`data_holdout/HumanKidney_FFPE_SR401`) e fegato di ratto (`data_holdout/RatLiver_6p5mm_SR410`), mai letti, una sezione ciascuno, senza tetto, solo contro il banale, una volta sul simulatore finale; poi scrittura.
- Il metro è definito su tumore e stroma con RCTD e un riferimento del tessuto; rene e fegato di ratto non hanno né tumore né stroma.
- Allarmi dello strumento (sui numeri di sviluppo, 0,200 contro tetto 0,336): TETTO, INFRASTRUTTURA, REGRESSIONE A4 (criterio cambiato il 2026-12-01). Check smoke rosso dal 2026-12-06 (C-3 2,6e-4; driver NVIDIA non ricaricato, server acceso dal 2026-11-05).

[^cf]: results/conferma/D_conferma.json
[^cfe]: results/conferma/esiti.json
[^cg]: results/generalita/D_generalita.json
[^c8]: results/costruzione/C8/D_arms.csv, D_diff.csv, align_sensitivity.csv
[^c9]: docs/costruzione/ESITO_C9.md
[^pj]: progetto.json
[^mis]: results/misure.tsv
