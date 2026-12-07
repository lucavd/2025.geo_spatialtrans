---
type: Result
title: "Costruzione 10: esito della misura del mescolamento fra cellule"
description: "Esito 2 di REGOLA_C10: la quota di marcatori estranei fuori dal nucleo non distingue il vero dal simulato in nessuno dei due tessuti; niente correzione, si scrive con A′ e S1, S2 spiegano il limite."
status: stable
generated: { by: geo-agent/progetto-master, at: 2026-12-07T21:00:00+01:00 }
sources:
  - id: regola10
    resource: "/costruzione/REGOLA_C10.md"
  - id: summary
    path: results/costruzione/C10/summary.json
  - id: areas
    path: results/costruzione/C10/area_stats.csv
---
# Esito

Corsa del 2026-12-07, `tools/costruzione/C10_mix.py run` (md5 476c7f8e…), 120 aree, pochi secondi. Esito dello script: 2. Check smoke verde prima della corsa (C-3 sul riferimento CPU).

# Controlli

CP-MIX, CN-0, CN-SEED passano. CP-PROF: non torna solo l'anello d10 del tumore del polmone (Δw 0,068; 0,018 a 0,124); entra nel bilancio come voce piccola. S1 identico a C1 su ogni area (asserzione a 1e-12).

# Coppia principale, Vreg contro Ysub, stroma (intervallo (ii), 5 aree)

| tessuto | Δ S2_out | ΔG | Δ S2_nuc | dose equivalente |
|---|---|---|---|---|
| polmone | 0,093 (−0,093; 0,332) | 0,097 (0,052; 0,141) | −0,003 (−0,216; 0,279) | oltre 50 % |
| colon | 0,096 (−0,049; 0,254) | 0,188 (0,012; 0,365) | −0,093 (−0,173; −0,013) | 29,5 % |

Δ a cavallo di 0 in entrambi i tessuti: esito 2. Sensibilità V contro Yreg: stesso segno, Δ ancora a cavallo di 0. Il banale ha lo stesso scarto (colon stroma, Vreg contro B: Δ 0,082, −0,066 a 0,224; ΔG 0,178, 0,006 a 0,348).

# Lettura

Le stime puntuali vanno nella direzione dell'ipotesi, e la quota estranea cresce uscendo dal nucleo più nel vero che nel simulato (ΔG sopra 0 in tutti e quattro i compartimenti). Però il livello fuori dal nucleo non si distingue con 5 aree, e nel colon il vero è più puro del simulato dentro il nucleo. Per la regola scritta prima non si apre la correzione. Lo scarto di stroma M-5 resta un limite comune al simulatore e al banale; S1 e S2 entrano nell'articolo come sua descrizione.

# Che cosa ribalterebbe la lettura

Più aree per tessuto. A parità di dispersione e di stima, perché Δ S2_out esca da 0 servirebbero circa 2,5 volte le aree nel colon (semi-ampiezza 0,151 contro 0,096) e 5,2 volte nel polmone (0,212 contro 0,093). Non è nel budget e non è una regola scritta prima.
