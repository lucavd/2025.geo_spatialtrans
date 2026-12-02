---
type: State
title: "Stato di geo_spatialtrans"
description: "Memoria fra le sessioni: fase, dati, numeri, bilancio dell'errore, minacce, strade fallite, prossima mossa."
status: draft
generated: { by: geo-agent/progetto-master, at: 2026-12-02T19:45:00+01:00 }
---
# Fase

Costruzione rientrata dopo la conferma (CF6, Luca): 2 sessioni per la prova su spostamento e fondo. C6 chiusa: diagnostica, esistente, regola `docs/costruzione/REGOLA_C6.md` (pi_approval pending). C7: corsa unica e giudizio, poi decisioni 1-3 di `docs/generalita/G-GEN.md` e `cancello --fase scrittura`. Conferma: polmone A′ (`docs/conferma/G3.md`), colon B (G-GEN).

# Dati

- Polmone 10x (CG000709, 1 donatore): H1, H2, X1 in `/mnt/micron/geo_spatialtrans/data_lung/`; H2 ha matrice grezza 2 µm e H&E (`H2/visium/binned`), ingresso della ricetta di C7.
- Colon 10x: P2 taratura (`data_bridge/CRC_P2_SR300`; SR 4.0.1 in `data_real`, stesso vetrino di R5/S2.0); P1, P5 letti (DEC-093 R-6). Nessun dato nascosto resta.
- Uscite: `CF_run/`, `CG_run/` su micron (in CG_run le aree P2 hanno anche il nome `H2_*`: export.json, section P2); tabelle `results/conferma/`, `results/generalita/`, `results/costruzione/C6/`.

# Numeri dell'articolo (firmati)

Polmone: pavimento′ 2,443, tetto′ 0,760, soglia′ 1,760; A1 D(Ysub′) 0,371 (−0,426; 1,434) regge; A2 incerta; A4 U regge, C non misurabile; A5 −0,400 ± 0,052 non regge.
Colon (`results/generalita/D_generalita.json`): pavimento_c 3,085, tetto_c 0,736, soglia_c 1,736; D(Ysub) 1,286 (0,779; 2,308) incerta; Ysub − B −1,800 batte il banale; Ylung − Ysub −0,012: profilo trasferibile.

# Metro

Congelato: `S3c_D.py`, B = 2000, seme 20261123, (ii), f = 1,584. `results/misura.json` resta quello di sviluppo; `progetto.py` non vede i numeri della conferma (CF3-CF6, C6 chiuse come infrastruttura).

# Bilancio dell'errore

Voce più grande in entrambi i tessuti: stroma M-5. Ysub contro vero (media 5 aree): polmone stroma M-5 0,840 contro 0,567, colon 0,960 contro 0,799. Diagnostica C6 (`tools/costruzione/C6_diag.py`): il disaccordo dipende dai vicini di altro tipo più sul vero che su Ysub in 3 casi su 8, in nessuno meno; non dipende dagli UMI del nucleo: lo spostamento è una spiegazione parziale.

# Minacce alla validità

1. Un donatore sul polmone; sul colon tetto dipendente dal paziente.
2. Scala h: con h di sviluppo A1 sul polmone è incerta (1,118).
3. A4 solo con U: CellTypist non discrimina.
4. C7: lo spostamento abbassa M-4 (polmone già sotto il vero, 0,550 contro 0,671) e alza M-3 (colon stroma già sopra, 0,434 contro 0,395).
5. Pochi punti: 5 aree per tessuto.

# Strade fallite

- Generatore dello strato cellulare: 7,83 contro 7,77 del banale (riesame B). La taratura dello spostamento chiusa lì non fu mai provata da sola (XC, XC2 mai calcolati: XD-23).
- Tetto di S3 su aree non omologhe; A3 su X1; X2 non registrabile.
- A5 con il coseno grezzo (S8); LuCA per i tipi tumorali (S9); nuclei veri per A5 (C4); verità indipendente (C5).
- Rapporto nucleo/resto per M-1 (C1). Miscela dei profili (C2: M-5 giù, M-3 sopra il vero).

# Prossima mossa

C7 (nuova chat), solo dopo l'ok di Luca su REGOLA_C6 (riapertura dello spostamento, margine di G-PLAUS, costo circa 5-6 h a 20 processi). Ordine: (1) ricetta R5/S2.0 con i soli percorsi nuovi su H2 e P2 SR 3.0.0; G-REC, G-PLAUS; (2) simulatore dello spostamento su Ysub (UMI per UMI, nucleo C-2, fondo b) e G-CODE prima di ogni braccio; (3) bracci Ysf, Ysf_tr, Ysf_half, Ybg sulle 10 + 10 aree, catena e metro congelati; (4) G-MD5, G-REV, regole 1-5; (5) pagina di esito, poi decisioni di G-GEN e cancello verso la scrittura. Kernel R5: verificare nel codice se E(ℓ) è radiale e la quota oltre 10 µm (stima a mano 3-4 % sul colon, contro meno dell'1,5 % della nota 10x).

# Aperti

- Budget registrato 7 = 5 + 2 (C6, C7).
- DEC-093 R-8: 18 107 geni comuni dichiarati, 18 024 dai file; fonte non trovata.
- `tools/okf.py check` rosso da SC1.
- `.venv-enact` non ricostruibile da script; modelli CellTypist in `~/.celltypist`.
- Non tracciati: `results/F3.2/sheets/` (PNG 18-19 novembre).
