---
type: Result
title: "Costruzione 7: la prova dello spostamento dei trascritti non parte, e uno sfasamento fra H&E e RNA nei dati veri"
description: "Esito di REGOLA_C6: due cancelli della ricetta falliti (niente corsa dei bracci); diagnostica che trova nei dati veri uno sfasamento sistematico fra nuclei H&E e RNA, assente nel simulato."
status: draft
generated: { by: geo-agent/progetto-master, at: 2026-12-02T23:30:00+01:00 }
sources:
  - id: regola
    resource: "/costruzione/REGOLA_C6.md"
  - id: recipe
    resource: "results/costruzione/C7/recipe/ (G-REC.json, G-PLAUS.json, kernel_tail.json, diag_bounds.json, params_H2.json, params_P2_SR300.json, tiles_recipe.csv)"
  - id: regdiag
    resource: "results/costruzione/C7/regdiag/ (regdiag_tiles.csv, regdiag_areas.csv, regdiag_ysub.csv, regdiag_summary.csv; tools/costruzione/C7_regdiag*.py)"
  - id: gcode
    resource: "/mnt/micron/geo_spatialtrans/C7_run/gcode/GCODE_summary.json"
  - id: grev
    resource: "results/costruzione/C7/grev/ (revisione indipendente dello sfasamento)"
  - id: dry
    resource: "/mnt/micron/geo_spatialtrans/C7_run/dry/results/ident_lung.json, ident_colon.json"
---
# Esito

Per la regola[^regola] la corsa dei bracci Ysf, Ysf_tr, Ysf_half, Ybg non parte: falliscono G-PLAUS (stop dichiarato) e G-REC. Nessuna misura M-1...M-6 o D dei bracci esiste. L'ipotesi dello spostamento non riceve un colpo: non è stata misurata.

# Cancelli

| id | esito | dettaglio |
|---|---|---|
| G-CODE | PASS | 52/52 asserzioni, 4/4 mutanti; identità bit per bit con w = 0, σ = 0, b = 0; bordo sintetico: mediana di 4 tessere entro 0,01 su w, entro 10 % su ℓ e σ_e[^gcode] |
| G-REC | FAIL | P2 SR 3.0.0 contro S2.0 su P2 SR 4.0.1: w, ℓ, b dentro; σ_e 5,27 µm (S2.0 4,49-4,96) e D 27,5 µm (6,8-12,8) fuori; 18 tessere contro 59[^recipe] |
| G-PLAUS | FAIL (stop) | polmone H2: σ_e 6,55 µm (inviluppo 3,76-6,42), w 0,252 (0,032-0,220) fuori; D 31,8, ℓ 35,8 dentro[^recipe] |
| G-MD5 | PASS | ricetta 20 file, simulatore 206, prova a vuoto 458: identici prima e dopo |
| G-REV | non eseguito | nessun numero di esito da ricalcolare |

Prova a vuoto della catena (braccio copia di Ysub, 1 area per tessuto): misure identiche bit per bit, differenze appaiate 0[^dry]. Driver e metro dei bracci sono pronti (`tools/costruzione/C7_run.sh`, `C7_D.py`).

# Dubbio aperto dalla ricetta e sua spiegazione

Sul polmone l'adattatore C2 porta lo scarto di registrazione righe al limite di −6 µm in 15 tessere su 24 (S2.0: al più 4 su 47). Diagnostica indipendente dal modello (`C7_regdiag.py`): correlazione incrociata fra UMI per quadratino e maschera H&E della tessera, spostamenti fino a ±20 µm[^regdiag].

| insieme | n | picco righe (mediana, µm) | picco colonne | r a 0 | r al picco |
|---|---|---|---|---|---|
| A23 di R5 (P2 SR 4.0.1), controllo | 59 | 0 | 0 | 0,574 | 0,576 |
| P2 SR 3.0.0 | 18 | −2 | 0 | 0,619 | 0,620 |
| polmone H2 | 24 | −12 | −2 | 0,497 | 0,513 |

Sui bordi del polmone i picchi vanno da −20 a +20 µm con correlazione quasi piatta: lo scarto non si separa dal nucleo, e σ_e e w lo assorbono. Il fallimento di G-PLAUS è quindi spiegato da un'identificabilità debole sui bordi del polmone, non da un errore di uno strumento correggibile.

# Fatto nuovo: sfasamento fra nuclei H&E e RNA nelle aree del metro

Stessa correlazione fra UMI per quadratino e indicatore di nucleo StarDist (quadratini in tessuto) nelle 10 + 10 aree V della conferma, controprova sulle stesse aree di Ysub (`C7_regdiag_areas.py`, `C7_regdiag_ysub.py`; descrittiva, nessuna misura M).

| insieme | compartimento | n | picco righe (µm) | picco colonne | righe < 0 | (0, 0) |
|---|---|---|---|---|---|---|
| polmone vero | tumore | 5 | −6 | −4 | 5 | 0 |
| polmone vero | stroma | 5 | −6 | −2 | 5 | 0 |
| colon vero | tumore | 5 | −6 | −2 | 4 | 0 |
| colon vero | stroma | 5 | −4 | −2 | 5 | 0 |
| polmone Ysub | tumore | 5 | 0 | 0 | 0 | 5 |
| polmone Ysub | stroma | 5 | 0 | 0 | 0 | 5 |
| colon Ysub | tumore | 5 | 4 | 2 | 1 | 0 |
| colon Ysub | stroma | 5 | 0 | 0 | 0 | 5 |

Revisione indipendente (sotto-agente senza storia, metodo proprio: centro di simmetria della correlazione incrociata via FFT, UMI normalizzati per la parità di riga e colonna, segno verificato spostando le etichette di ±6 µm; convenzione: posizione dell'RNA meno posizione del nucleo)[^grev]:

| insieme | n | righe (µm), IC 95 % bootstrap sulle aree | colonne (µm) |
|---|---|---|---|
| polmone vero | 10 | −8,19 (−8,64; −7,79) | −4,00 (−4,97; −3,06) |
| colon vero | 10 | −2,04 (−2,41; −1,67) | 0,72 (0,29; 1,17) |
| polmone Ysub | 10 | 0,00 (−0,06; 0,05) | −0,03 |
| colon Ysub | 10 | −0,02 (−0,06; 0,02) | −0,03 |

Lettura: nei dati veri l'RNA sta a righe minori dei nuclei dell'H&E in 20 aree su 20; nel simulato, allineato per costruzione, lo sfasamento è nullo. L'ampiezza dipende dal tessuto: polmone circa 9 µm (righe e colonne), colon circa 2 µm. La mia prima stima (picco su griglia intera, 4-6 µm in tutti e due i tessuti) era sbagliata in ampiezza: valgono i numeri del revisore. Nel polmone lo sfasamento è dell'ordine del diametro di una cellula: nella catena sui dati veri sposta trascritti verso il nucleo vicino e può abbassare la concordanza M-5 del vero; Ysub non lo ha. Nel colon, a 2 µm (un quadratino), l'effetto atteso è piccolo e non spiega lo scarto di M-5 del colon. È un'ipotesi per la voce più grande del bilancio, non un risultato.

Il revisore trova anche nei dati veri il motivo a scacchiera di periodo 2 quadratini già misurato in S2.0 (medie per parità circa 0,57, 0,95, 0,92, 1,55 volte la media), assente in Ysub: non sposta le stime.

# Altri fatti

- Coda oltre 10 µm implicata dalla ricetta: polmone 24 %, colon P2 3,3 %; S2.0 3,7-10,8 % (esclusa A6); nota 10x CG000686 meno dell'1,5 %.
- Errore della pre-registrazione: REGOLA_C6 (fatti, punto 3) riporta per P2 b = 0,197, che è il fondo del vetro lontano di R5; la b della regola C2 di S2.0 è 0,395. G-REC ha usato quella della C2. Non cambia l'esito.
- Scelta tecnica presa prima della corsa, poi non usata: maschera della distanza dal bordo = H&E della sezione vera (la stessa con cui la ricetta stima D).

[^regola]: [Regola di costruzione 6-7](/costruzione/REGOLA_C6.md).
[^recipe]: `results/costruzione/C7/recipe/G-REC.json`, `G-PLAUS.json`, `diag_bounds.json`.
[^gcode]: `/mnt/micron/geo_spatialtrans/C7_run/gcode/GCODE_summary.json`.
[^dry]: `/mnt/micron/geo_spatialtrans/C7_run/dry/results/ident_{lung,colon}.json`.
[^regdiag]: `results/costruzione/C7/regdiag/regdiag_summary.csv`.
[^grev]: `results/costruzione/C7/grev/grev_set_shifts.csv`, `grev_area_shifts.csv` (codice in `/mnt/micron/geo_spatialtrans/C7_run/grev/grev_sym5.py`).
