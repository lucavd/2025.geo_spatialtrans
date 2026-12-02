---
type: Contract
title: "Contratto dell'articolo geo_spatialtrans"
description: "Contratto sul polmone 10x."
status: signed
generated: { by: geo-agent/progetto-master, at: 2026-11-20T21:00:00+01:00 }
---
# Messaggio

Un simulatore Visium HD con verità per cellula, sui tipi di una sezione vera, si avvicina a un'altra sezione e ordina i metodi come la verità.

Lettore: chi sviluppa o confronta metodi Visium HD. Rivista: Genome Biology (A), Bioinformatics (B). Simulatore = banale più i pezzi che lo battono.

# Dati

Polmone 10x (CG000709), un blocco FFPE, sezioni seriali: H1, H2 solo Visium HD; X1 (Xenium v1, 289 geni), X2 (Xenium 5K) con Visium HD sulla stessa sezione. Colon: `docs/generalita/REGOLA_CG.md`.

# Misura principale

D (h), meglio verso il basso; metro di `docs/riesame/FATTI_B.md`: 12 voci, tumore e stroma × 6 misure dopo bin2cell + RCTD (HLCA). Unità: l'area (5); bootstrap B = 2000. Soglia = tetto + δ, δ = 1,0 h (`docs/riesame/RIESAME_C.md` §1.4); sensibilità δ = 0,5.

# Affermazioni

- A1* (Fig. 1): D ≤ soglia, tarato su H2, H1 come riferimento.
- A2 (Fig. 2): nessuna voce oltre il tetto più largo per voce.
- A4 (Fig. 4): regge con una catena mai usata in taratura; ≤ suo tetto + δ.
- A5 (Fig. 5): classifica di 5 regole di assegnazione (ENACT, bin2cell) concorde fra simulato e Xenium di X1: ≥ concordanza di X1 fra sue metà − 0,2.

# Cancelli scritti ora

Pagine dei cancelli: `docs/sonda/G1.md`, `docs/costruzione/G2.md`.

# Esiti

- A: A1, A2, A4, A5 reggono.
- A′: A1 regge, A5 no: messaggio ristretto (G2).
- B: A1 non regge, D ≤ pavimento − δ; si dichiara lo scarto.
- C: G1 dice chiudere, oppure a costruzione finita D > pavimento − δ.

# Limiti accettati

- Un solo donatore: tetto fra sezioni seriali.
- Visium HD dopo Xenium meno sensibile (FATTI_B).
- La classifica dei metodi è misurata su un solo blocco.
- Nessuno Xenium in quadratini (S5).

# Dati tenuti da parte

Metà di H2, X1, X2 (S1); non H1 (S3b).

# Budget proposto

Scommessa 2; sonda 5; costruzione 5 (G1); conferma 2; scrittura firmata a G3.

# Decisioni del PI

- 2026-11-20 (SC2): polmone 10x, riserva il colon; G0: sonda 5.
- 2026-11-21 (S1): X2, metro più preciso.
- 2026-11-23 (S3-S3c): h senza κ, aree omologhe H1-H2, metà nascosta solo in H2; sonda a 7.
- 2026-11-25 (S6): δ = 1 h (RIESAME_C §1.4); sonda a 9.
- 2026-11-25/27 (S8, S9): A3 tolta; A5 con ENACT e bin2cell, margine 0,2, guadagno; A4 con LuCA e CellTypist.
- 2026-11-28 (G1): costruzione 5, tipi da un'altra area; uscita: estremo inferiore di D > 2,151.
- 2026-11-29 (C3): «ok»: decide la differenza appaiata.
- 2026-11-30 (C4): A5 con verità indipendente, «sia l'ultima».
- 2026-12-01 (G2): conferma 2, catena congelata, A′.
- 2026-12-02 (G3): «ok alla prova»: conferma A′; colon prima di scrivere (conferma a 6).
- 2026-12-02 (CF4): riferimento colon senza pazienti Visium HD.
- 2026-12-02 (CF6): numeri firmati; prova su spostamento e fondo, generale, senza sovradattamento (2 sessioni).
- 2026-12-02 (C6): «ok ai due punti»: REGOLA_C6, spostamento riaperto; plausibilità sui 5 tessuti, rene e fegato sigillati.
