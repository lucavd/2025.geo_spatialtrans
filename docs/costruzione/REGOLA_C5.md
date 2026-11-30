---
type: Rule
title: "C5, ultima sessione della costruzione: A5 con una verità simulata indipendente dai conteggi assegnati, poi il check completo"
description: "Regola scritta e committata prima del calcolo: difetto del metro di A5, verità simulate, cancelli, controprova sul banale, check completo (C3 rifatta, A4 sul simulatore), regole di esito, attese."
status: stable
generated: { by: geo-agent/progetto-master, at: 2026-11-30T13:30:00+01:00 }
sources:
  - id: stato
    path: docs/STATO.md
  - id: c4
    path: docs/costruzione/REGOLA_C4.md
  - id: s8
    path: docs/sonda/REGOLA_S8.md
  - id: s9
    path: docs/sonda/REGOLA_S9.md
  - id: a4u
    path: results/sonda/S9/A4_U.json
  - id: a4c
    path: results/sonda/S9/A4_C.json
---
# Perché

Costruzione 5 di 5, l'ultima. Decisione di Luca, 2026-11-30 in chat: «ok ma fai in modo che sia l'ultima anche se devi prolungarla. Non sprechiamo altre sessioni». Il programma era già scritto in STATO[^stato]: (1) A5 con una verità simulata indipendente dai conteggi assegnati, con il lato X1 invariato e il cambio del metro dichiarato; (2) il check completo, che rifà C3 e misura A4 sul simulatore. Affermazione servita: A5. Il check completo rimisura A1, A2, A4 e A5 sul simulatore di oggi (Ysub).

# Il difetto del metro (bilancio di A5 dopo C4)

C4[^c4] ha dato al simulato la geometria vera dei nuclei, ma la classifica non si è mossa (A5 −0,600 come Ysub). Nel simulato il guadagno segue la quota di UMI che ogni metodo raccoglie (tau fra conteggi e guadagno 0,8 in 20 aree su 20 del banale). La causa probabile sta nel metro, non nel simulatore. Nel simulato la verità di una cellula sono i suoi UMI realizzati (S8[^s8]: somma sul territorio), e i conteggi che un metodo le assegna ne sono in gran parte un sottoinsieme. Il coseno cresce quindi con la quota raccolta, perché assegnato e verità condividono lo stesso rumore di campionamento. In X1 la verità è una misura indipendente (Xenium) e non condivide rumore con il Visium HD.

Descrittivo calcolato prima della regola, senza punteggi (mediane per cellula sulle cellule tenute di S8 e C3, media sulle 5 aree di un tessuto; UMI dei 284 geni di G_p):

| braccio | tessuto | verità | E-naive | E-area | E-gene | E-cluster | b2c | verità / E-area |
|---|---|---|---|---|---|---|---|---|
| X1 | tumore | 155 | 18,7 | 24,5 | 22,9 | 24,7 | 18,2 | 6,40 |
| X1 | stroma | 57 | 8,6 | 13,1 | 11,3 | 13,8 | 10,2 | 4,55 |
| Ysub | tumore | 24 | 14,0 | 17,1 | 15,8 | 17,6 | 12,2 | 1,36 |
| Ysub | stroma | 13 | 8,0 | 9,7 | 8,6 | 9,9 | 6,6 | 1,29 |
| B | tumore | 25 | 13,1 | 15,4 | 14,1 | 15,8 | 10,0 | 1,54 |
| B | stroma | 13 | 6,8 | 7,9 | 7,0 | 8,2 | 5,0 | 1,53 |

In X1 la verità è da 4,6 a 6,4 volte più profonda dei conteggi assegnati; nel simulato da 1,3 a 1,5 volte, e ne contiene la maggior parte.

# Ipotesi (una)

Con una verità simulata che non condivide rumore con i conteggi assegnati, come in X1, la classifica del simulato smette di seguire la sola quota raccolta e si avvicina a quella di X1: A5 sale.

# Parte 1: A5 con quattro verità sugli stessi dati

Codice: `tools/sonda/C5_A5.py` (unità, riepilogo), `tools/sonda/C5_md5.sh`. Uscite: `/mnt/micron/geo_spatialtrans/C5_costr/A5/` (un file per unità, rilanciabile), `results/costruzione/C5/`.

Bracci simulati: Ysub (le 10 aree di C3) e il banale B (10 aree × 2 semi di S3, come in S8). Per ogni unità restano invariati le cellule tenute, le assegnazioni dei 5 metodi (uscite salvate di ENACT in `enact/<regola>/assign` e di bin2cell in `exp_b2c.npy`) e la permutazione di S8 (`default_rng([20261201, i])`). Cambia solo la verità della cellula sui 284 geni di G_p:

- Tr: UMI realizzati nel territorio (la verità di oggi).
- Te (braccio principale): profilo atteso della cellula, cioè il profilo da cui il simulatore ha estratto i suoi geni. Ysub: profilo del sottotipo (`C3_costr/params/sub_i.npz`, sottotipo della cellula in `cell_truth.npz`), oppure il profilo del tipo se il tipo non è diviso. B: profilo del tipo (`S3_sonda/B/params_<tessuto>.npz`). Senza parametri: è il limite di una misura indipendente infinitamente profonda.
- Tx (sensibilità, profondità di X1): Multinomiale(round(k_t × UMI di G_p di Tr), Te), seme `default_rng([20261205, 2, i, s])`; k_t = (verità / E-area di X1) / (verità / E-area del braccio), dalla tabella sopra: Ysub 4,71 (tumore) e 3,53 (stroma); B 4,16 e 2,97.
- Ti (sensibilità, limite inferiore): Multinomiale(UMI di G_p di Tr, Te), seme `default_rng([20261205, 1, i, s])`: stessa profondità della verità di oggi, senza rumore condiviso.

Punteggio, classifica, concordanza, bootstrap: invariati (S8, S9[^s9]): coseno per cellula, guadagno = punteggio − punteggio con la verità permutata, `a5_core` di S9 (B = 2000, `default_rng(20261201)`), X1 come in S8. Differenze appaiate sulle stesse repliche, come in C4: Δ ± 2 se.

# Parte 2: check completo

Codice da scrivere dopo questo commit, senza cambiare le definizioni qui sotto: `tools/sonda/C5_full.sh` (rilanciabile, guardia termica come `S9_U_chain.sh`, al più 20 processi) e i suoi script; uscite in `/mnt/micron/geo_spatialtrans/C5_full/`. Diventa il comando `check full` di `progetto.json`.

- F1, C3 rifatta: sottotipi (`C3_sim_sub.py fit`) e simulazione di Ysub (`C3_sim_sub.py`) dal codice, in una cartella nuova.
- F2, catena di S3 invariata (bin2cell + RCTD con HLCA) sul Ysub rigenerato, tabella, D con il codice di C3: A1 e le sue voci, A2 con la regola di S9.
- F3, A5 sul Ysub rigenerato: bin2cell ed ENACT rieseguiti (catena di `C3_A5.py`), poi `C5_A5.py` con le quattro verità.
- F4, A4 sul simulatore (finora misurata solo sul banale): catena U (stessa catena, riferimento LuCA di S9) e catena C (CellTypist di S9) sulle 10 aree rigenerate. Tabella con V, T, B, P di S9 più Ysub; D_X con le funzioni di `S3c_D.py` (stessi indici bootstrap, seme 20261123, metodo (ii), f = 1,584). e_X(Ysub) = D_X(Ysub) − (D_X(T) + 1); se = f × deviazione standard bootstrap di D_X(Ysub) − D_X(T). Riferimenti di S9: catena U tetto 0,328, banale 4,436, e_U(B) 3,108[^a4u]; catena C tetto 0,186, banale 2,293, e_C(B) 1,107[^a4c].
- F5: `C5_to_misura.py` scrive in `results/misura.json` A1 e voci (F2), A2 (F2), A4 = e_U(Ysub) con l'esito di C (F4), A5 = A5(Ysub, Te) (F3).

# Cancelli (se uno fallisce, i numeri della sua parte non si leggono)

| id | controllo | esito richiesto |
|---|---|---|
| G-REPRO | per unità: cellule tenute uguali a quelle salvate, coseni e coseni permutati con Tr identici a C3 e S8, nessun NaN; A5(Ysub, Tr) = `A5_Ysub.json` di C3 e A5(B, Tr) = `A5_gain.json` di S9; G-PAIR | 30/30 unità; ≤ 1e-12 |
| G-PROF | per unità e gruppo di profilo (tipo, sottotipo) con ≥ 500 UMI: somma di Tr contro Multinomiale(somma, Te), chi quadrato di Pearson (atteso < 5 riunito), nessun rifiuto con soglia 0,001 / numero dei gruppi; mutante (profilo di un altro tipo) rifiutato in ogni gruppo | 30/30 unità |
| G-ORACLE | controllo positivo del metro: Tr usato come assegnazione ha un guadagno maggiore di tutti e 5 i metodi con Te, Tx, Ti | 90/90 |
| G-FULL | F1: sottotipi e file di Ysub identici a C3 (10/10, md5); F2: D, intervalli e voci = `C3/D.json` (≤ 1e-12); F3: punteggi per unità = parte 1; F4: tetti e pavimenti di U e C ricalcolati = S9 (≤ 1e-12), bin2cell di U identico alla catena HLCA, CellTypist rieseguito su un'unità identico | tutti |
| G-MD5 e G-REV | md5 dei file letti prima e dopo (parte 1 e parte 2); un sotto-agente senza storia ricalcola dalle tabelle per unità A5 di ogni braccio e verità, le differenze appaiate, e_U ed e_C di Ysub, con codice proprio | identici; ≤ 1e-9 |

# Controprova CP-BANALE

La stessa verità Te sul banale B. Se il metro nuovo facesse concordare qualunque simulatore, A5 non direbbe nulla dei pezzi del simulatore. Passa se l'intervallo di A5(Ysub, Te) − A5(B, Te) sta tutto sopra 0.

# Regole di esito (scritte prima)

1. Metro di A5 (livello: affermazione). Da questa sessione la verità simulata di A5 è Te, per ogni braccio simulato (banale compreso). La scelta è fatta prima del numero, per la simmetria con X1, ed entra qualunque sia il valore. Tr resta nel registro come la misura di prima. Il cambio si dichiara nell'articolo.
2. A5 sul simulatore (Ysub, Te), regola di S9: regge se A5 − 2 se ≥ −0,2; non regge se A5 + 2 se < −0,2; altrimenti incerta.
3. Sensibilità. Se l'esito con Tx è diverso da quello con Te, è un dubbio per Luca prima della conferma (A5 dipende dalla profondità della verità). Ti è descrittiva.
4. CP-BANALE (livello: lettura di A5). Se non passa e A5 regge, A5 regge anche per il banale. Lo si dichiara: la classifica dei metodi non è un merito dei pezzi del simulatore. Questo non chiude né A5 né l'obiettivo.
5. Registro della sessione: `chiudi --appaiato` con Δ = A5(Ysub, Te) − A5(Ysub, Tr); avanza se l'intervallo sta sopra 0.
6. A1 e A2 dal check completo (F2). Se F2 non è identico a C3, A1 si legge dal nuovo calcolo e la differenza è un dubbio.
7. A4 per catena, regola dello strumento (S9): regge se e + 2 se ≤ 0; non regge se e − 2 se > 0; altrimenti incerta. A4 regge solo se regge con U e con C. Esiti diversi fra U e C: dubbio per Luca.
8. Uscita di G1 (livello: obiettivo): estremo inferiore di D > 2,151.
9. Dopo questa sessione il budget della costruzione è finito (5 di 5): nessuna nuova prova. Il quadro va al cancello G2, poi alla conferma.

# Attese (scritte prima)

| id | attesa | giudizio |
|---|---|---|
| P1 | A5(Ysub, Te) circa −0,4 | numero per il registro (atteso della sessione) |
| P2 | Δ = A5(Ysub, Te) − A5(Ysub, Tr): intervallo tutto sopra 0 | confermata se sopra 0 |
| P3 | tau medio fra conteggi e guadagno per area: Ysub con Te sotto Ysub con Tr, e fra 0,4 e 0,8 (X1 0,64) | confermata se entrambe |
| P4 | ordine delle stime puntuali: A5(Ti) ≤ A5(Tx) ≤ A5(Te) | confermata se l'ordine regge |
| P5 | CP-BANALE: intervallo che contiene 0 (con Tr il banale e Ysub davano lo stesso A5, −0,600) | confermata se contiene 0 |
| P6 | e_U(Ysub) fra −1 e +0,5, esito incerto: con HLCA, D è sceso di 2,95 h dal banale a Ysub; applicato a e_U(B) = 3,11 dà circa +0,16 | confermata se dentro |
| P7 | e_C(Ysub) < 0 (e_C(B) = 1,11) | confermata se la stima è sotto 0 |
| P8 | F1 e F2 identici a C3 | confermata se G-FULL passa |

# Prova del codice prima della regola

Due unità in `/mnt/micron/geo_spatialtrans/C5_costr_dev` (Ysub H2_tumour_1_k0, B H2_stroma_2_k1), nessun punteggio letto: cellule tenute uguali (1.535 e 1.809), coseni con Tr identici a quelli salvati, nessun NaN, G-PROF senza rifiuti (9 e 8 gruppi, p minimo 0,20 e 0,16) e mutante rifiutato in tutti i gruppi; 2,4 s e 0,8 s per unità.

[^stato]: docs/STATO.md
[^c4]: docs/costruzione/REGOLA_C4.md
[^s8]: docs/sonda/REGOLA_S8.md
[^s9]: docs/sonda/REGOLA_S9.md
[^a4u]: results/sonda/S9/A4_U.json
[^a4c]: results/sonda/S9/A4_C.json
