---
type: Rule
title: "Costruzione 10: regola scritta prima, profilo radiale e mescolamento fra cellule"
description: "Misura della voce 2 (RIESAME_D § 6): profilo radiale degli UMI e quota di marcatori estranei per anello attorno ai nuclei, vero allineato contro simulato allineato, polmone e colon; controlli, esiti e che cosa apre la correzione."
status: draft
generated: { by: geo-agent/progetto-master, at: 2026-12-07T14:00:00+01:00 }
sources:
  - { id: riesame, path: docs/riesame/RIESAME_D.md }
  - { id: c1, path: tools/sonda/C1_params.py }
  - { id: c4, path: tools/sonda/C4_diag_geom.py }
  - { id: c8, path: tools/costruzione/C8_common.py }
---
Bozza per l'ok di Luca. In apertura di C10 si completano le parti segnate «da fissare in apertura» leggendo il codice citato, si committa, poi si calcola. Dopo il calcolo non si cambia.

# Ipotesi

Lo scarto di stroma M-5 (colon: V 0,799, Yreg 0,954, banale 0,943) viene da RNA che nel vero si mescola fra cellule vicine, e che nessun braccio produce (RIESAME_D § 4). Livello: ipotesi.

# Bracci e accoppiamento

- Principale: Vreg (vero con i nuclei riallineati) contro Ysub (simulato, nuclei allineati). Correzione rispetto a RIESAME_D § 6, che diceva «Vreg contro Yreg»: Yreg ha le etichette spostate, Vreg no, quindi non sono confrontabili.
- Sensibilità: V contro Yreg (entrambi con lo sfasamento).
- Banale B, solo descrittivo.
- Aree: le 5 per compartimento (tumore, stroma) di polmone (`CF_run/runs/`, `C8_run/lung/runs/`) e colon (`CG_run/runs/`, `C8_run/colon/runs/`). Nessun dato nuovo, nessuna catena da rifare.

# Statistiche

1. S1, profilo degli UMI: peso per anello di distanza dal nucleo, definizione di C1 (`profile`, bordi 0,1; 2,9; 4,5; 6,5; 10 µm). Serve da controllo: C1 ha tarato il simulato su V, quindi Ysub contro V deve tornare.
2. S2, mescolamento (statistica dell'ipotesi): per le cellule tipizzate dalla catena, quota di UMI di marcatori di altri tipi per anello, con le liste dei marcatori di M-3. Differenza Δ = S2(vero) − S2(simulato) negli anelli oltre il bordo del nucleo (da 2,9 a 10 µm), per compartimento e tessuto. Da fissare in apertura: quale file dà il tipo della cellula, quale le liste dei marcatori.
3. Incertezza: bootstrap sulle 5 aree, B = 2000, seme 20261123, intervallo al 95 %.

# Controlli

| id | controllo | atteso | se fallisce |
|---|---|---|---|
| CP-PROF | S1 di Ysub contro V, stroma e tumore | uguale entro l'intervallo in ogni anello (C1 lo ha tarato così) | stop: il codice della misura non è quello di C1 |
| CP-MIX | Ysub con una quota nota di UMI scambiata fra cellule vicine (10 % e 30 %) | Δ simulato cresce con la dose, intervallo sopra 0 al 30 % | stop: S2 non vede il mescolamento |
| CN-SELF | Ysub contro sé stesso con un altro seme del bootstrap | Δ = 0 | stop |

# Esiti (livello: ipotesi)

1. Δ con intervallo tutto sopra 0 nello stroma di entrambi i tessuti, e una quota di mescolamento stimabile da S2 senza usare D: si apre la correzione (C11, poi al più C12; due colpi). La correzione mescola gli UMI fra cellule vicine con la quota stimata; avanza se la differenza appaiata di D sul colon ha l'intervallo tutto sotto 0 e quella del polmone non sale oltre la sua incertezza; A1 sul colon cambia stato solo se si chiude almeno il 71 % dello scarto di stroma M-5.
2. Δ a cavallo di 0, o di segno diverso fra i tessuti: niente correzione. Si scrive con A′; S1 e S2 entrano nell'articolo come spiegazione del limite.
3. Δ sotto 0 (il simulato mescola più del vero): l'ipotesi è smentita; come 2, e lo scarto di M-5 resta senza spiegazione.

# Previsioni (da approvare)

- CP-PROF passa: probabilità alta (taratura di C1).
- Esito 1: probabilità circa una su due. Motivo: il banale e il simulato sbagliano M-5 allo stesso modo pur distribuendo l'RNA in modo diverso dentro la cellula, ma la causa potrebbe anche essere la tipizzazione del vero (cellule ambigue), che S2 non separa dal mescolamento.

# Costo

Solo letture di file esistenti e bootstrap: meno di un'ora di calcolo a 8 processi; una sessione con la scrittura.
