---
type: Rule
title: "Conferma: una sola corsa del simulatore congelato sui dati tenuti da parte"
description: "Regola scritta e committata prima di leggere l'espressione della metà tenuta da parte di H2 e di X1: catena congelata, aree, bracci, metro, esiti per affermazione e per l'articolo, cancelli, controprove, attese."
status: draft
generated: { by: geo-agent/progetto-master, at: 2026-12-01T14:30:00+01:00 }
pi_approval: { by: human:luca-vedovelli, at: 2026-12-01T17:00:00+01:00, evidence: "conferma 2: ok di Luca sulla riga A con limiti" }
sources:
  - { id: paper, path: docs/PAPER.md }
  - { id: g2, path: docs/costruzione/G2.md }
  - { id: s1, path: docs/sonda/REGOLA_S1.md }
  - { id: s3, path: docs/sonda/REGOLA_S3.md }
  - { id: s3b, path: docs/sonda/REGOLA_S3b.md }
  - { id: s3c, path: docs/sonda/REGOLA_S3c.md }
  - { id: s5, path: docs/sonda/REGOLA_S5.md }
  - { id: s8, path: docs/sonda/REGOLA_S8.md }
  - { id: s9, path: docs/sonda/REGOLA_S9.md }
  - { id: c3, path: docs/costruzione/REGOLA_C3.md }
  - { id: c5, path: docs/costruzione/REGOLA_C5.md }
  - { id: geo, path: results/conferma/geometry.json }
---
# Perché

G2 (2026-12-01, Luca: «va bene procediamo»)[^g2]: conferma in 2 sessioni, simulatore Ysub e metro di C5 congelati, esito A′ nel contratto[^paper]. Questa è l'unica pre-registrazione della conferma. Dopo il commit nessuna parte cambia; un errore trovato dopo si scrive come tale e l'esito si giudica con la regola com'era.

# Già noto prima del commit (nessuna espressione della metà tenuta da parte letta)

- X1 ha lo stesso orientamento di H2 (S5[^s5]): le immagini in X1 delle aree della metà tenuta da parte di H2 cadono, attese, nella metà tenuta da parte di X1. H1 è ruotata di 180° (S3b[^s3b]): le loro omologhe cadono nella metà di H1 letta in S3 (si dichiara, come in S3b).
- X2 è ruotata di circa 5,7° rispetto a H2 e non è stata registrata (S5): non entra nella conferma. Limite dichiarato.
- Fattibilità geometrica (solo maschere in_tissue e registrazioni esistenti)[^geo]: controllo positivo esatto (le 10 aree di V riportate in H1 e X1 ritrovano `areas_H1_hom.csv` e `areas_hom_X1.csv`, scarto 0 µm). La metà tenuta da parte di H2 è una striscia larga circa 2,1 mm (x da 3422 µm). Candidati e massimo insieme disgiunto con scelta in ordine x poi y: (1000, 0,9) 634 e 11; (1000, 0,8) 695 e 12; (750, 0,9) 776 e 14; (750, 0,8) 831 e 14. Con 2000 ordini casuali (seme 20261201) si arriva ad almeno 10 aree disgiunte quasi mai a lato 1000 µm (quota 0,002 a (1000, 0,9)) e nell'89-97 % dei casi a lato 750 µm (minimo 6-7). Tutte le immagini in X1 hanno x0 ≥ 3448 µm > 3350 µm. Le aree di V sono quadrati di 750 µm (la regola di S3 è scesa a (750, 0,9) in sviluppo). Script ed esiti: `/mnt/micron/geo_spatialtrans/CF_explore/`, copia dello script in `tools/conferma/CF_geom_explore.py`.

# Catena congelata

- Codice al commit di questa regola. File congelati: la catena di S3 (`S3_chain.sh` e ciò che chiama: StarDist, esportazione, bin2cell, RCTD con HLCA, misure M-1…M-6), `S3_Bparams.py` (banale B), `S3b_h.py` (h con κ = 1), `C1_params.py` (profilo degli UMI intorno al nucleo), `C3_sim_sub.py` con `S4_sim_arms.py`, `S6_sim_types.py`, `C1_sim_nuc.py` (Ysub), le catene U (RCTD con LuCA) e C (CellTypist) di S9, A5 di S8, S9 e C5 (`S8_b2c.py`, ENACT, `C3_A5.py`, `C5_A5.py`, verità Te), il metro `S3c_D.py` (stimatore appaiato, B = 2000, seme 20261123, metodo (ii), f = 1,584) e `S9_A.py` (A4).
- Cambiano solo: la lista delle aree, le radici di uscita e il verso della guardia della metà (sviluppo x < m − 50 µm diventa tenuta da parte x > m + 50 µm, per H2 e X1). Nessun parametro, seme, soglia o elenco di geni cambia. Dove uno script ha un percorso fisso, lo si rende variabile d'ambiente con il valore di oggi come predefinito (cancello G-FROZEN).

# Aree

- V′ (H2, metà tenuta da parte): regola di S3 «Aree»[^s3] (angolo su reticolo da 100 µm, punteggio r su E e S, 5 di tumore con r massimo togliendo i candidati che intersecano, 5 di stroma con r minimo fra i disgiunti, parità x poi y), con tre scelte tecniche dell'agente decise dai fatti sopra: (a) lato fisso 750 µm, rilassamenti solo (750, 0,9) poi (750, 0,8): è il lato delle aree di V, delle loro omologhe in H1 (S3b) e in X1 (S5), quindi i bracci restano confrontabili con lo sviluppo; (b) sono candidati solo i quadrati interamente in x > m + 50 µm (m = 3372 µm) le cui immagini superano già i criteri di omologia (T′: frazione coperta ≥ 0,95 e copertura in_tissue di H1 ≥ 0,8; X1′: quadrato interamente in x > 3350 µm e copertura in_tissue di X1 ≥ 0,8), calcolati senza espressione; (c) riserva: se a (750, 0,8) la regola non dà 10 aree, si fissa l'insieme disgiunto geometrico (scelta in ordine x poi y fra i candidati di (b) a (750, 0,9)) e dentro di esso si prendono 5 aree di tumore con r massimo e 5 di stroma con r minimo fra le rimanenti; si dichiara. L'espressione si legge solo per i quadratini in tissue dei candidati.
- T′ (H1): omologhe di V′ con il metodo di S3b[^s3b] (registrazione globale `overlap.json` invariata, quadrato di 750 µm allineato agli assi di H1).
- X1′: immagini di V′ in X1 con il metodo di S5[^s5] (`orient.json` invariato, correzione affine locale per area, verità Xenium con qv ≥ 20 sui 284 geni di G_p), tutte in x > 3300 + 50 µm.
- Nomi delle unità: `H2c_<tessuto>_<k>`, `H1c_<tessuto>_<k>`, `X1c_<tessuto>_<k>`; radice `/mnt/micron/geo_spatialtrans/CF_run`; tabelle in `results/conferma/`.

# Bracci

Ognuno con il codice congelato, applicato alle aree nuove come in sviluppo alle aree di V (scelta tecnica dell'agente: la conferma ripete la procedura, compresa la stima dei parametri, su dati nuovi; così mette alla prova le scelte fatte guardando V, cioè la minaccia 1 di STATO):

- V′ (vero), T′ (tetto), P′ (controllo positivo permutato, come S3), B′ (banale, 2 semi, parametri di `S3_Bparams.py` stimati sulle 5 aree di V′ per tessuto), Ysub′ (simulatore: profilo intorno al nucleo da `C1_params.py` su V′; tipi e sottotipi dall'area successiva dello stesso tessuto in V′, k → k mod 5 + 1; semi con la stessa forma, indice i dell'unità 0…9).
- Catene: HLCA (misura principale), U e C (A4) su V′, T′, B′, P′, Ysub′.
- A5: Ysub′ e B′ con verità Te; X1′ con la verità Xenium e l'abbinamento dei nuclei di S8[^s8].

# Metro e soglie

- h′ con `S3b_h.py` sulle 5 aree di V′ per tessuto; per U e C l'h della catena, ricalcolato allo stesso modo.
- Pavimento′ = D(B′), tetto′ = D(T′), soglia′ = tetto′ + 1 h. D, se e intervallo (ii) con `S3c_D.py` invariato.
- Sensibilità, nessuna decisione ne dipende: (a) h e soglia di sviluppo (1,336); (b) δ = 0,5 h, come nel contratto.

# Esiti per affermazione (regole scritte prima)

1. A1: regge se l'estremo superiore dell'intervallo (ii) di D(Ysub′) ≤ soglia′; non regge se l'estremo inferiore > soglia′; altrimenti incerta. Se lo strumento (valore ± 2 se) dà un esito diverso, vale l'intervallo e la differenza si dichiara.
2. A2: codice di C5 (`C1_D.a2` su Ysub′, T_max dalle voci di T′); regola dello strumento, serve 0.
3. A4: per catena X in {U, C}, e_X = D_X(Ysub′) − (D_X(T′) + 1), se = f × deviazione standard bootstrap di D_X(Ysub′) − D_X(T′); regge se e + 2 se ≤ 0, non regge se e − 2 se > 0, altrimenti incerta. A4 regge solo se regge con U e con C (Luca, 2026-11-27). Controprova CP-chain per catena: se D_X(B′) − D_X(T′) non è «diverso» (|Δ| − w > 1 h), A4 con quella catena non è misurabile.
4. A5: verità Te (REGOLA_C5, regola 1)[^c5]; regge se A5 − 2 se ≥ −0,2; non regge se A5 + 2 se < −0,2; altrimenti incerta. Tx e Ti come sensibilità.

# Esiti dell'articolo (livello: obiettivo)

Uscita C prima di tutto: se l'estremo inferiore di D(Ysub′) > pavimento′ − 1 h, esito C. Altrimenti:

| A1 | A5 | A2 e A4 | esito |
|---|---|---|---|
| regge | regge | reggono | A |
| regge | regge | almeno una no | A con limiti: il messaggio resta; A2 o A4 si dichiarano come limiti (da approvare, vedi sotto) |
| regge | incerta o non regge | qualunque | A′: messaggio ristretto (G2) |
| incerta o non regge | qualunque | qualunque | B: si dichiara lo scarto da pavimento′ e tetto′ |

Se pavimento′ − tetto′ ≤ 1 h, la conferma non distingue il simulatore dal banale: si scrive accanto all'esito.

# Cancelli (se uno fallisce i numeri della sua parte non si leggono)

| id | controllo | esito richiesto |
|---|---|---|
| G-FROZEN | `git diff` dei file congelati fra il commit di questa regola e quello della corsa vuoto; il driver della conferma con le aree e le radici di sviluppo rigenera un'unità di C5 (`H2_tumour_1`: file di Ysub, misure, A5) | vuoto; md5 identici, ≤ 1e-12 |
| G-HALF | ogni quadratino di H2 e di X1 letto nella conferma ha centro x > m + 50 µm (x minimo registrato nei JSON); nessun file della metà di sviluppo di H2 o X1 entra nelle tabelle | tutte le unità |
| G-AREAS | 10 aree disgiunte di V′ di 750 µm; T′: frazione coperta ≥ 0,95 e copertura in_tissue ≥ 0,8 (S3b), sotto 0,9 si segnala; X1′: quadrato interamente in x > 3350 µm, copertura ≥ 0,8, cancelli di S5 sulla correzione locale | 10/10 |
| G-MD5 | md5 dei dati reali e dei risultati di sviluppo letti, prima e dopo | identici |
| G-REV | un sotto-agente senza storia ricalcola dalle tabelle per unità D di tutti i bracci, A2, e_U ed e_C, A5 con codice proprio | ≤ 1e-9 |

# Controprove

- C-4: D(P′) − D(T′) «diverso», P′ peggio (il metro vede un difetto noto).
- CP-2 (S3b): punteggio r delle 10 aree di T′ contro V′, Spearman ≥ 0,7 e segno concorde per tessuto in almeno 8 su 10 (le omologhe sono lo stesso tessuto).
- CP-shuf (S8) su X1′: guadagno con la verità permutata, intervallo che contiene 0.
- G-ORACLE (C5): la verità usata come assegnazione batte i 5 metodi su ogni unità simulata.
- CP-BANALE (C5): se A5 regge anche per B′, la classifica non è un merito dei pezzi del simulatore; si dichiara.

# Attese (scritte prima; non decidono nulla)

- Pavimento′ vicino a 3,2 h; tetto′ fra 0 e 1 h.
- D(Ysub′) più grande che in sviluppo (0,20), perché lì il simulatore è stato tarato: fra 0,2 e 1,3 h. Una D(Ysub′) oltre la soglia′ direbbe che la minaccia 1 era reale.
- A4: U regge, C incerta, come in sviluppo. A5: circa −0,4 (le due coppie con bin2cell), non regge: esito atteso A′.

# Calcolo

Driver `tools/conferma/CF_run.sh` (rilanciabile, un file per unità), al più 20 processi a un thread con la guardia termica di C5 (Tctl > 90 °C: −4 processi). Stima dell'agente, da misurare: 2-3 h (il check completo di C5, 61 min con 20 processi, rifaceva solo i bracci simulati; qui si aggiungono V′, T′, P′, B′ e la preparazione di X1′). Una sola corsa. Un errore di software trovato durante la corsa si corregge solo se è un difetto del driver (non del codice congelato), si dichiara, e si riesegue la sola parte colpita prima di aprire le tabelle di riepilogo.

# Approvato (Luca)

1. La riga «A con limiti» della tabella degli esiti, che il contratto non prevede: approvata il 2026-12-01 in conferma 2, prima di leggere l'espressione della metà tenuta da parte, scelta «A con limiti (Recommended)» fra tre opzioni (le altre: A con limiti solo per A2; sempre A′). Il resto della regola è invariato dal commit dfc5fee.

[^paper]: docs/PAPER.md
[^g2]: docs/costruzione/G2.md
[^s1]: docs/sonda/REGOLA_S1.md
[^s3]: docs/sonda/REGOLA_S3.md
[^s3b]: docs/sonda/REGOLA_S3b.md
[^s3c]: docs/sonda/REGOLA_S3c.md
[^s5]: docs/sonda/REGOLA_S5.md
[^s8]: docs/sonda/REGOLA_S8.md
[^s9]: docs/sonda/REGOLA_S9.md
[^c3]: docs/costruzione/REGOLA_C3.md
[^c5]: docs/costruzione/REGOLA_C5.md
[^geo]: results/conferma/geometry.json
