---
type: Result
title: "Costruzione 9: esito della ricetta del polmone a sfasamento fissato"
description: "G-PLAUS fallito di nuovo con lo scarto fissato a (-8, -4) um: la strada della ricetta dei bordi per il polmone e' chiusa, nessun braccio corso; per la regola di Luca lo sfasamento resta."
status: stable
generated: { by: geo-agent/progetto-master, at: 2026-12-06T23:59:00+01:00 }
sources:
  - id: regola9
    resource: "/costruzione/REGOLA_C9.md"
---
# Esito

Per la regola[^regola] G-PLAUS fallisce: la strada della ricetta dei bordi per il polmone è chiusa al secondo tentativo (livello: ipotesi). Nessun braccio è stato corso; lo spostamento dei trascritti resta un limite dichiarato. Regola 2 sui numeri di C8: colon Δ = D(Yreg) − D(Ysub) −0,056 (−0,101; −0,012), tutto sotto 0; polmone +0,302 (−0,078; 0,682), a cavallo. Lo sfasamento resta nel simulatore.

# Cancelli

| id | esito | dettaglio |
|---|---|---|
| G-CODE | PASS | `C9_test.py` 19/19: limiti dello scarto fissati in K1, K2, C0, C2, gli altri invariati; (−8, −4) esatti in K2, PH-5, C2; con lo scarto all'ottimo di C7 NLL di C2 −106436,1624 contro −106436,1633; mutanti M1 (segno) e M2 (R5 libero) rilevati[^gcode] |
| G-PLAUS | FAIL (stop) | mediane di H2 su 24 tessere: σ_e 6,639 µm (inviluppo 3,758-6,418), D 268,5 µm (4,67-67,48), w 0,248 (0,032-0,219) fuori; ℓ 36,5 µm (18,9-75,2) dentro[^plaus] |
| G-MD5 | PASS | 37 file identici prima e dopo |
| G-REV | non eseguito | nessuna differenza appaiata da ricalcolare; mediane ricontrollate dalla tabella delle tessere |

# Fatti

- Rispetto a C7 (scarto libero entro ±6 µm) lo scarto fissato peggiora l'adattamento: somma delle NLL +10 973, mediana per tessera +70,6, meglio in 7 tessere su 24[^desc]. D va al limite superiore in 10 tessere su 24. Coda oltre 10 µm con le mediane: 24,0 % (nota 10x CG000686: meno dell'1,5 %).
- Lettura: sui bordi del polmone lo scarto fra H&E e RNA non è lo sfasamento misurato dentro il tessuto, e i parametri del nucleo assorbono un disaccordo che il modello dei bordi non separa. Sul polmone la ricetta automatica dei bordi non dà parametri plausibili né con lo scarto libero né con lo scarto fissato.
- Attesa registrata «G-PLAUS passa con probabilità circa due su tre»: smentita.

[^regola]: [Costruzione 9: regola scritta prima](/costruzione/REGOLA_C9.md).
[^gcode]: `/mnt/micron/geo_spatialtrans/C9_run/C9_test.log`.
[^plaus]: `results/costruzione/C9/recipe/G-PLAUS.json`, `params_H2.json`, `tiles_recipe.csv`.
[^desc]: `results/costruzione/C9/recipe/descriptive.json`, `nll_vs_C7.csv`.
