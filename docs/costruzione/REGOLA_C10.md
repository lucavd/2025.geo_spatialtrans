---
type: Rule
title: "Costruzione 10: regola scritta prima, profilo radiale e mescolamento fra cellule"
description: "Misura della voce 2 (RIESAME_D § 6): profilo radiale degli UMI e quota di marcatori estranei per anello attorno ai nuclei, vero allineato contro simulato allineato, polmone e colon; controlli, esiti e che cosa apre la correzione."
status: approved
generated: { by: geo-agent/progetto-master, at: 2026-12-07T14:00:00+01:00 }
sources:
  - { id: riesame, path: docs/riesame/RIESAME_D.md }
  - { id: c1, path: tools/sonda/C1_params.py }
  - { id: c4, path: tools/sonda/C4_diag_geom.py }
  - { id: c8, path: tools/costruzione/C8_common.py }
  - { id: code, path: tools/costruzione/C10_mix.py }
---
Completa il 2026-12-07. Ok di Luca alle previsioni, 2026-12-07 in chat: «1. ok». Codice: `tools/costruzione/C10_mix.py` (`run` calcola tutto, `summary` applica i controlli e la regola di esito). Provato solo su un'area simulata (sotto, Costo). Dopo il calcolo non si cambia.

# Ipotesi

Lo scarto di stroma M-5 (colon: V 0,799, Yreg 0,954, banale 0,943) viene da RNA che nel vero si mescola fra cellule vicine, e che nessun braccio produce (RIESAME_D § 4). Livello: ipotesi.

# Bracci e accoppiamento

- Principale: Vreg (vero con i nuclei riallineati) contro Ysub (simulato, nuclei allineati). Correzione rispetto a RIESAME_D § 6, che diceva «Vreg contro Yreg»: Yreg ha le etichette spostate, Vreg no, quindi non sono confrontabili.
- Sensibilità: V contro Yreg (entrambi con lo sfasamento).
- Banale B, solo descrittivo.
- Aree: le 5 per compartimento (tumore, stroma), appaiate per indice k come nel metro. Polmone: V `CF_run/runs/V/H2_{t}_{k}`, Ysub `CF_run/runs/Ysub/H2_{t}_{k}_k0`, Vreg e Yreg in `C8_run/lung/runs/`, B `CF_run/runs/B/` (media dei semi k0, k1). Colon: V `CG_run/runs/V/P2_{t}_{k}`, Ysub `CG_run/runs/Ysub/H2_{t}_{k}_k0`, Vreg e Yreg in `C8_run/colon/runs/`, B `CG_run/runs/B/P2_*`. Tutto su micron, nessuna catena da rifare.

# Statistiche

Per ogni quadratino in_reg: anello di distanza dal quadratino di nucleo più vicino (`ring_of` di C1, bordi 0,1; 2,9; 4,5; 6,5; 10 µm) e cellula di quel nucleo.

1. S1, profilo degli UMI: w per anello, formula di C1 (`area_rings`); il codice verifica area per area l'identità con C1 (scarto relativo ≤ 1e-12, altrimenti si ferma).
2. S2, marcatori estranei: tipo della cellula da `labels_transferred.parquet` della catena (lo stesso di M-3 e M-5); marcatori di M-3 (50 per tipo), polmone `S3_sonda/ref/markers_L.csv` (11 tipi, md5 bce8f7e7…), colon `CG_run/ref/markers_L.csv` (9 tipi, md5 3a09430d…). S2 per anello = 1 − UMI dei marcatori del tipo della cellula / UMI di tutti i marcatori, sommati sui quadratini dell'anello. S2_out = anelli da 2,9 a 10 µm insieme.
3. G = S2_out − S2_nuc: quanto la quota estranea cresce uscendo dal nucleo. Separa il mescolamento (cresce con la distanza) dalla tipizzazione ambigua del vero (alza tutti gli anelli allo stesso modo).
4. Statistiche dell'ipotesi: Δ = S2_out(vero) − S2_out(simulato) e ΔG, differenze appaiate per area, per compartimento e tessuto.
5. Quota di mescolamento stimata senza D: dose a cui S2_out medio di Ysub mescolato (CP-MIX) eguaglia quello di Vreg, interpolando fra le dosi 0; 10; 20; 30; 50 %. Fuori da quell'intervallo: non stimabile.
6. Incertezza: bootstrap sulle 5 aree, B = 2000, seme 20261123, intervallo (ii) del metro (f = 1,58378).

# Controlli

| id | controllo | atteso | se fallisce |
|---|---|---|---|
| CP-MIX | Ysub con una quota nota di UMI spostata in un quadratino entro 10 µm di un'altra cellula (dosi 0-50 %, seme 20261207; tipi delle cellule invariati) | S2_out cresce con la dose in ogni tessuto e compartimento; al 30 % intervallo tutto sopra 0 | stop: S2 non vede il mescolamento |
| CN-0 | dose 0 | S2_out identico a Ysub | stop: errore nel codice del mescolamento |
| CN-SEED | banale seme k0 contro seme k1 | intervallo di Δ con dentro 0 | stop: la misura vede differenze fra semi dello stesso generatore |
| CP-PROF | S1 di Ysub contro V, anelli da nuc a d10 | intervallo con dentro 0 (C1 ha tarato il simulato su V) | non ferma: si dichiara quali anelli non tornano, ed entrano nel bilancio |

# Esiti (livello: ipotesi)

Coppia principale Vreg contro Ysub, nello stroma; V contro Yreg come sensibilità; B solo descrittivo. Lo script li applica (`summary.json`, campo `esito`).

1. In entrambi i tessuti: Δ e ΔG con intervallo tutto sopra 0, e quota di mescolamento stimabile e maggiore di 0. Si apre la correzione (C11, poi al più C12; due colpi). La correzione mescola gli UMI fra cellule vicine con la quota stimata di ciascun tessuto. Avanza se la differenza appaiata di D sul colon ha l'intervallo tutto sotto 0 e quella del polmone non sale oltre la sua incertezza. A1 sul colon cambia stato solo se si chiude almeno il 71 % dello scarto di stroma M-5.
2. Altrimenti (Δ a cavallo di 0, segno diverso fra i tessuti, oppure Δ sopra 0 con ΔG a cavallo di 0, cioè tipizzazione del vero e non mescolamento): niente correzione. Si scrive con A′; S1 e S2 entrano nell'articolo come spiegazione del limite.
3. Δ con intervallo tutto sotto 0 in entrambi i tessuti: il simulato mescola più del vero, l'ipotesi è smentita. Come 2, e lo scarto di M-5 resta senza spiegazione.

# Previsioni (approvate da Luca il 2026-12-07)

- CP-MIX, CN-0, CN-SEED passano: probabilità alta (sull'area di prova S2_out sale da 0,274 a 0,384 al 30 %).
- CP-PROF: qualche anello può non tornare, perché C1 ha tarato il profilo su altre aree del polmone; probabilità media che tornino tutti.
- Esito 1: circa due su cinque. Il banale e il simulato sbagliano M-5 allo stesso modo pur distribuendo l'RNA diversamente dentro la cellula, il che indica una causa fra cellule; però la condizione su ΔG esclude la tipizzazione ambigua del vero, che è l'alternativa più probabile.

# Costo

Prova del 2026-12-07 su un'area (Ysub, colon, stroma 1): 1,5 s con le 5 dosi, S1 identico a C1. Tutte le 120 aree a 8 processi: pochi minuti. Il resto della sessione è lettura e scrittura.
