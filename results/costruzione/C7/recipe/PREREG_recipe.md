---
type: Note
title: "Costruzione 7, binario Ricetta: scelte fissate prima dei calcoli"
description: "Regole tecniche non scritte in REGOLA_C6 e fissate prima di ogni stima su H2 e P2 SR 3.0.0 (esclusione delle tessere per le aree di D, inviluppo di G-PLAUS, criterio dentro/fuori)."
status: draft
generated: { by: geo-agent/skill-v2, at: 2026-12-02T19:50:00+01:00 }
---
# Scelte fissate prima dei conteggi (binario Ricetta di C7)

Scritte il 2026-12-02 prima di produrre la sezione, le tessere e ogni adattamento di H2 e P2 SR 3.0.0. I soli numeri gia' letti sono quelli di S2.0
(results/S2.0/wfix/S2.0_edges_sections.csv, md5 a8f7364d35729aab1d2b0473bffae314) e la tabella dei tempi di R5/S2.0.

1. Esclusione per le aree del metro D. Le aree (quadrati di 750 um in coordinate x = (colonna da 8 um + 0,5) x 8, y idem con la riga) sono
   polmone `results/conferma/areas_H2c.csv` (10 aree H2c), colon `results/generalita/areas/areas_P2.csv` (10 aree). Il bin da 2 um (r, c)
   occupa x in [2c, 2c + 2), y in [2r, 2r + 2). Una tessera ammessa dalla regola di R5 si esclude se la sua REGIONE (tessera di 150 bin piu'
   il margine di 75 bin per lato, 600 x 600 um: anche i conteggi del margine entrano nella densita' della sorgente) ha area di intersezione
   positiva con almeno un'area. Si riporta anche quante tessere toccano un'area con la sola tessera centrale e, per il polmone, con le 10 aree
   di sviluppo di S3 (`results/sonda/S3/areas_H2.csv`, solo informazione). Le tessere escluse non si adattano.
2. Percorso di calcolo. Solo cio' che serve alla regola C2 (zona di bordo): K2 di R5 (C.fit_k2_screened, come R5_fit.run_tile), PH-5 di R5
   (R5_ph5_narrowcore.one, sigma 0,7), C2 di S2.0 (stesse partenze S.starts_for e S.fit_rule di S2.0_edges.one_real), PH-6 sulla sola C2
   (stesse 9 partenze di S2.0_wfix.job, sostituzione se la NLL scende di oltre 1e-6). Le varianti di sensibilita' di R5 (K1 a parte, K3, S-0...S-4,
   CP-3, S-W) e le regole C1, C3 non entrano nella ricetta e non si calcolano.
3. Stima per sezione: mediana delle tessere senza errore e bootstrap delle tessere con S2.0_analysis.boot_med (B = 2000, seme 20261103).
4. G-REC: per sigma_e, D, w, ell, b la mediana di P2 SR 3.0.0 cade nell'intervallo bootstrap al 95 % di S2.0 su A23 (P2 SR 4.0.1, regola C2,
   righe B-380 di BIO_REFERENCES). Si riporta anche se l'intero intervallo di P2 SR 3.0.0 sta dentro.
5. G-PLAUS: i 5 tessuti del pannello sono intestino, tumore e stroma del colon (stessa sezione A23), linfonodo, cervello: sezioni A1, A23, A4,
   A5 di S2.0; il cuore (A6) e' descrittivo (DEC-037) e non entra. Inviluppo = [minimo degli estremi inferiori, massimo degli estremi superiori]
   dei loro intervalli bootstrap. Per sigma_e, D, w, ell la mediana del polmone deve cadere nell'inviluppo; esito per parametro, cancello superato
   se tutti e quattro dentro. Come sensibilita' (non decidono): intervallo delle sole mediane e inviluppo con A6.
6. Coda oltre 10 um: w (1 + 10/ell) exp(-10/ell) (coda radiale Gamma(2, ell)); gaussiane 2D isotrope: P(r > 10) = exp(-100 / (2 sigma^2)),
   pesate (1 - w) e con peso di bordo pi = 1 (limite superiore, sorgente sul bordo) per sigma_e, pi = 0 per sigma_in = 0,7 um.
