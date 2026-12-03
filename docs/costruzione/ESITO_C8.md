---
type: Result
title: "Costruzione 8: lo sfasamento fra nuclei H&E e RNA entra nel simulatore, ma spiega circa un ottavo dello scarto di M-5"
description: "Esito di REGOLA_C8: cancelli superati, Yreg entra per la regola scritta prima; quota dello scarto di M-5 spiegata dai due lati; M-1 si allontana dal vero e rivela che il simulato è più sensibile all'allineamento del vero."
status: draft
generated: { by: geo-agent/progetto-master, at: 2026-12-03T12:00:00+01:00 }
sources:
  - id: regola
    resource: "/costruzione/REGOLA_C8.md"
  - id: esiti
    resource: "results/costruzione/C8/esiti.json, D_arms.csv, D_diff.csv, voices_diff.csv, cp_real.csv"
  - id: gates
    resource: "results/costruzione/C8/G-STAB.json, G-REC.json, G-MD5.json, gstab_dev_areas.csv; /mnt/micron/geo_spatialtrans/C8_run/test/C8_test.json, dry/results/dry_ident.json"
  - id: sens
    resource: "results/costruzione/C8/align_sensitivity.csv"
  - id: grev
    resource: "/mnt/micron/geo_spatialtrans/C8_run/grev/grev_C8.csv, grev_C8_summary.csv, grev_C8.py"
---
# Esito

Per la regola[^regola] Yreg entra nel simulatore: valgono 1a, 1a′, 1b, 1c, 1d[^esiti]. Le voci a cavallo del margine (dichiarate): M-1 del tumore e dello stroma del polmone. L'effetto è piccolo e concorde dai due lati: nello stroma del polmone lo sfasamento spiega il 12,8 % dello scarto di M-5 dal lato del simulato e il 10,8 % dal lato del vero.

# Cancelli

| id | esito | dettaglio |
|---|---|---|
| G-CODE | PASS | `C8_test.py` 27/27 (4 mutanti rilevati; porting dello stimatore = revisione di C7 entro 1e-6 µm); autotest delle regole 10/10; prova a vuoto con (0, 0): 4/4 identiche bit per bit (Yreg0 = Ysub, Vreg0 = V, misure M-1...M-6 comprese). Primo controllo della prova a vuoto falso negativo: `foreign_nuc` e `foreign_exp` valgono NaN nel vero e NaN ≠ NaN; confronto corretto (commit 1690ff3), nessun file diverso |
| G-STAB | PASS | 10 aree di sviluppo di H2: mediana righe −9,57 µm, colonne −5,03 µm; aree del metro −7,97 e −4,01; scarti 1,60 e 1,01 µm (limite 2) |
| G-REC | PASS | scarti delle mediane al più 0,07 µm (polmone Yreg −7,96 e −4,02 contro −8 e −4) |
| G-MD5 | PASS | 799 file identici prima e dopo |
| G-REV | PASS | sotto-agente senza storia, codice proprio: D, differenze di D, 36 voci, CP-REAL entro 4,4e-16[^grev]. Semi-ampiezze: uguali (1,1e-16) con la f esatta del metro, 1,58378; il testo del compito diceva 1,584 (arrotondato da me), scarto 4,6e-6 |

# Numeri (gruppo tumore + stroma, intervallo (ii))

| tessuto | braccio | D | intervallo | differenza da Ysub |
|---|---|---|---|---|
| polmone | Ysub | 0,371 | (−0,426; 1,434) | |
| polmone | Yreg | 0,673 | (0,167; 1,507) | +0,302 (−0,078; 0,682) |
| polmone | Yreg_half | 0,444 | (−0,215; 1,404) | +0,073 (−0,095; 0,240) |
| colon | Ysub | 1,286 | (0,779; 2,308) | |
| colon | Yreg | 1,229 | (0,730; 2,279) | −0,056 (−0,101; −0,012) |

Stroma, M-5: polmone vero 0,567, Ysub 0,840, Yreg_half 0,828, Yreg 0,805 (dose monotona), Vreg 0,597; |s| da 1,58 a 1,35 h, differenza −0,23 (−0,33; −0,13). Colon vero 0,799, Ysub 0,960, Yreg 0,954, Vreg 0,812. CP-REAL: polmone Vreg − V +0,030 (0,010; 0,049); colon +0,014 (−0,020; 0,047), descrittiva.

# Attese registrate contro osservato

- Polmone M-5 di Yreg fra 0,60 e 0,75: smentita (0,805). Vreg sopra 0,65: smentita (0,597). Colon, variazioni sotto 0,03: confermata (0,006). Probabilità di entrata una su due: è entrata.

# Perché D del polmone sale: M-1 e M-2

D del polmone sale di 0,30 h quasi solo per M-1 (quota di UMI assegnati alle cellule): stroma vero 0,537, Ysub 0,516, Yreg 0,457. Calcolo per area[^sens]: lo stesso sfasamento toglie a M-1 del simulato 0,056 (tumore) e 0,059 (stroma), mentre riallineare il vero aggiunge solo 0,017 e 0,033; rapporto 3,2 e 1,8, stesso segno in 5 aree su 5. Per M-2 (UMI per cellula) il rapporto è 4,1 e 1,6. Per M-5 dello stroma i due lati concordano (0,035 contro 0,030, rapporto 1,19). Lettura: il simulato è più sensibile del vero all'allineamento fra nuclei e RNA, cioè la distribuzione dell'RNA attorno ai nuclei è diversa; in Ysub M-1 sembrava vicino al vero per compensazione (vero sfasato, simulato allineato). Non è un errore di uno strumento: è la prossima voce candidata del bilancio.

# Altri fatti

- Lo sfasamento non è perfettamente rigido: l'altra metà di H2 ha circa 1,6 µm in più in riga. In 4 aree di sviluppo il bootstrap a blocchi dà intervalli bimodali (estremo superiore positivo).
- Ysub contro il vero riallineato: D polmone 0,459 (contro V 0,371), colon 1,208 (contro 1,286).
- Il valore delle affermazioni in `results/misura.json` resta quello di sviluppo: `progetto.py` registra C8 con l'intervallo appaiato di M-5 dello stroma del polmone.

[^regola]: [Costruzione 8: sfasamento fra nuclei H&E e RNA nel simulatore, regola scritta prima](/costruzione/REGOLA_C8.md).
[^esiti]: `results/costruzione/C8/esiti.json`.
[^sens]: `results/costruzione/C8/align_sensitivity.csv`.
[^grev]: `/mnt/micron/geo_spatialtrans/C8_run/grev/grev_C8_summary.csv`.
