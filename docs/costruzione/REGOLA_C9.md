---
type: Rule
title: "Costruzione 9: spostamento dei trascritti con la ricetta dei bordi a sfasamento fissato, regola scritta prima"
description: "Prova pre-registrata: ricetta dei bordi del polmone con lo sfasamento H&E-RNA fissato, poi spostamento dei trascritti sopra Yreg e Ysub su polmone e colon; regola di Luca sulla scelta con o senza sfasamento."
status: stable
generated: { by: geo-agent/progetto-master, at: 2026-12-06T11:00:00+01:00 }
pi_approval: { by: human:luca-vedovelli, at: 2026-12-06, evidence: "ordine deciso da Luca (proroga 2026-12-03: sfasamento, poi spostamento); regola di scelta con o senza sfasamento dettata da Luca il 2026-12-06 (PAPER, Decisioni); bracci, cancelli e regole 1, 3, 4 come REGOLA_C6 approvata il 2026-12-02; scelte tecniche nuove dell'agente (sfasamento fissato, colon da S2.0, Ysf_half tolto) dichiarate qui e non soggette a ok preventivo (progetto-master, «Fasi e cancelli»)" }
sources:
  - id: regola6
    resource: "/costruzione/REGOLA_C6.md"
  - id: esito7
    resource: "/costruzione/ESITO_C7.md"
  - id: esito8
    resource: "/costruzione/ESITO_C8.md"
---
# Domanda

Lo spostamento dei trascritti verso le cellule vicine, con i parametri di una ricetta automatica dei bordi, avvicina al vero la voce più grande del bilancio (M-5 dello stroma) senza peggiorare D e le altre voci? Dopo la prova, quale versione si tiene: con o senza lo sfasamento H&E-RNA di C8?

# Fatti che la regola usa

1. In C7 la ricetta del polmone H2 è fallita a G-PLAUS (σ_e 6,55 µm contro l'inviluppo 3,76-6,42; w 0,252 contro 0,032-0,219; D 31,8 e ℓ 35,8 dentro)[^c7]. Lo scarto di registrazione stimato insieme era al limite di −6 µm in righe in 15 tessere su 24 (colonne 4)[^bounds].
2. Lo sfasamento misurato all'interno del tessuto (RNA meno nuclei) è nel polmone −8,19 (−8,64; −7,79) µm in righe e −4,00 (−4,97; −3,06) in colonne sulle aree del metro, −9,57 e −5,03 sulle aree di sviluppo[^c8]. Il limite di −6 µm tagliava quindi lo scarto vero, e σ_e e w lo assorbivano. Yreg usa (−8, −4).
3. Nell'adattatore il campo atteso è il tessuto traslato di (dr, dc) (`R5_common.shift_ft`, f(x − d)): dr è la posizione dell'RNA meno quella dell'H&E, la stessa convenzione dello sfasamento.
4. Colon: in C7 G-REC è fallito su P2 Space Ranger 3.0.0 con 18 tessere (σ_e 5,27 (4,62; 6,26), D 27,5 (11,8; 73,6)) contro S2.0 su P2 4.0.1 con 59 tessere; il codice portato riproduce S2.0 su una tessera di A23 (`poscheck_A23.json`, identico). Il fallimento è di precisione, non di codice. Sui bordi del colon S2.0 trova scarto quasi nullo (dr 0,04, dc −0,17 µm); all'interno lo sfasamento è −2,04, +0,72.

# Ricetta del polmone (prima dei bracci)

Codice di C7 invariato (`C7_recipe.py`: K2, PH-5, C2, PH-6), stesse 24 tessere di H2 (`C7_run/recipe/tiles/H2`, md5), con un solo cambiamento: in tutti gli stadi lo scarto è fissato a dr = −8, dc = −4 µm (limiti uguali nell'ottimizzatore) invece che stimato. Mediane e bootstrap come C7 (B = 2000, seme 20261103). Uscite in `C9_run/recipe`.

Colon: parametri di S2.0 su P2 4.0.1, regola C2 (`results/S2.0/wfix/S2.0_edges_sections.csv`, A23): σ_e 4,724 µm, D 8,937 µm, w 0,0397, ℓ 24,73 µm, b 0,395, nessuna nuova stima.

# Cancelli

| id | controllo | richiesto |
|---|---|---|
| G-CODE | `C9_test.py`: limiti di dr, dc fissati in K2, PH-5, C2, PH-6 e invariati gli altri; su una tessera di H2 ogni stadio restituisce (−8, −4); con lo scarto fissato all'ottimo libero di C7 su una tessera con ottimo interno, NLL di C2 entro 1 unità da C7; 2 mutanti (segno invertito; scarto libero in PH-5) rilevati. Per i bracci: test di C7 (52 asserzioni) e prova a vuoto (w = 0, σ → 0, b = 0: YregSf identico a Yreg) | tutti PASS |
| G-PLAUS | come C7 (PREREG_recipe punto 5): mediane di H2 di σ_e, D, w, ℓ dentro l'inviluppo dei 5 tessuti del pannello | dentro, altrimenti stop |
| G-MD5 | md5 di ogni file letto, prima e dopo | identità |
| G-REV | un sotto-agente senza storia ricalcola dalle tabelle le differenze appaiate delle regole 1-4 | entro 1e-9 |

Se G-PLAUS fallisce (livello: ipotesi) la strada della ricetta dei bordi per il polmone è chiusa al secondo tentativo, non si corre nessun braccio, lo spostamento resta un limite dichiarato e la regola 2 si applica ai numeri di C8.

# Bracci (stesse 10 aree per tessuto della conferma, seme k0 di Ysub, stesse estrazioni casuali in ogni braccio)

- Yreg, Ysub: uscite esistenti (C8, conferma), non rifatte.
- YregSf: Yreg con gli UMI spostati uno per uno dal nucleo C-2 del proprio tessuto, più il fondo b (`C7_shift.py`).
- YsubSf: lo stesso spostamento sopra Ysub. Conteggi identici a YregSf: cambiano solo le etichette dei nuclei.
- YregSf_tr: come YregSf con i parametri dell'altro tessuto.
- YregBg: Yreg con il solo fondo b (controprova).

Ysf_half di C6 è tolto per stare sotto le 4 ore; la coda oltre 10 µm si riporta (descrittiva). Catena congelata, metro `S3c_D.py` congelato (metodo (ii), B = 2000, seme 20261123, f = 1,58378).

# Regole di esito (scritte prima)

1. Pezzo (livello: pezzo). Lo spostamento entra se, per YregSf contro Yreg, valgono: (a) nello stroma l'intervallo di |s(YregSf)| − |s(Yreg)| della voce M-5 è tutto sotto 0 in entrambi i tessuti; (b) l'estremo superiore di D(YregSf) − D(Yreg) è sotto δ = 1 h in entrambi; (c) nessuna voce M-3, M-4 (8 voci) ha l'intervallo di |s| tutto sopra 1 h; una voce a cavallo si dichiara. Altrimenti il simulatore resta senza spostamento: primo colpo isolato sull'ipotesi, che a budget finito diventa un limite dichiarato.
2. Sfasamento (Luca, 2026-12-06; livello: pezzo). Se lo spostamento entra, Δ = D(YregSf) − D(YsubSf); altrimenti Δ = D(Yreg) − D(Ysub) di C8. Intervallo appaiato per tessuto. Si toglie lo sfasamento solo se in nessun tessuto Δ è tutto sotto 0 e in almeno uno è tutto sopra 0. In ogni altro caso (parità entro l'incertezza, oppure tessuti discordi) lo sfasamento resta.
3. Generalità. D(YregSf_tr) − D(YregSf): tutto dentro (−1; 1) h in entrambi i tessuti = un preset unico basta; tutto fuori in un tessuto = specifico del tessuto; a cavallo = indeterminato.
4. Controprova CP-BG. Se YregBg da solo soddisfa 1a, il guadagno non è dello spostamento e la regola 1 si legge con la voce rinominata.
5. M-1 e M-2 (descrittiva, voce 2 del bilancio). Si riportano |s| e il verso; lo spostamento allarga l'RNA attorno ai nuclei e dovrebbe abbassare M-1 del simulato.
6. Affermazioni. I numeri della conferma restano firmati. Se lo spostamento entra, A1, A2, A4 si ricalcolano sulla versione scelta in una sessione successiva, dichiarati come prova dopo la conferma; A5 non si rimisura.

# Attese (registro, non decidono nulla)

- G-PLAUS passa con probabilità circa due su tre: con lo scarto vero fissato σ_e e w scendono verso il pannello.
- Se passa, M-5 dello stroma scende in entrambi i tessuti; probabilità che il pezzo entri sotto una su due (M-4 del polmone è già sotto il vero e lo spostamento la abbassa).
- Regola 2: senza spostamento lo sfasamento resta (colon Δ −0,056 (−0,101; −0,012)).

# Costi

Ricetta: 24 tessere, C2 da 230 a 350 s per tessera in C7, circa 1 h a 12 processi. Bracci: 4 × 20 catene, circa 2,6 h a 20 processi (tempi di CG_run) più la simulazione. In tutto sotto 4 h.

[^c7]: `results/costruzione/C7/recipe/G-PLAUS.json`.
[^bounds]: `results/costruzione/C7/recipe/diag_bounds.json`.
[^c8]: [Esito di C7](/costruzione/ESITO_C7.md), revisione indipendente; [esito di C8](/costruzione/ESITO_C8.md), G-STAB.
