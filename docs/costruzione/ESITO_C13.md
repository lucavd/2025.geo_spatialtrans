---
type: Result
title: "Costruzione 13: esito della prova sigillata di rene umano e fegato di ratto"
description: "Corsa unica CK_run su rene e fegato con la regola di C11: rene esito B (batte il banale, non regge), fegato esito C (peggio del banale); messaggio non allargato; tutti i cancelli passati, C-4 fallisce sul fegato."
status: stable
generated: { by: geo-agent/progetto-master, at: 2026-12-08T11:30:00+01:00 }
sources:
  - id: regola
    resource: "/costruzione/REGOLA_C11.md"
  - id: kidney
    path: "results/generalita/CK/kidney/D_CK.json, esito.json"
  - id: liver
    path: "results/generalita/CK/liver/D_CK.json, esito.json"
---
# Esito

Per la regola[^regola], scritta e approvata prima di aprire i dati (livello: affermazione «generalità», per tessuto):

| tessuto | pavimento_t (B) | tetto_t (T) | soglia_t | D(Yreg) (ii) | D(Yreg) − D(B) | regola 1 | regola 2 | esito |
|---|---|---|---|---|---|---|---|---|
| rene | 7,307 (6,903; 7,860) | −0,760 (−3,354; 1,869) | 0,240 | 3,446 (2,527; 4,729) | −3,861, w 1,185 | non regge | batte | B |
| fegato | 4,877 (4,233; 5,913) | 0,858 (−0,266; 1,674) | 1,858 | 8,933 (7,599; 10,923) | +4,056, w 1,155 | non regge | non batte (B meglio) | C |

Il messaggio non si allarga a «tessuti sani di due specie», perché manca l'esito A su entrambi. Si scrive per tessuto: polmone A′, colon B, rene B, fegato C. Pavimento_t − tetto_t: rene 8,07 h, fegato 4,02 h (la prova distingue il simulatore dal banale). Sensibilità δ = 0,5 h: non regge su entrambi. Ysub: stessi esiti (sotto).

# Cancelli

| id | esito | dettaglio |
|---|---|---|
| G-FROZEN, G-REF, G-AREAS, G-TILE | PASS | in C12, `results/generalita/CK/` |
| G-STAB | PASS | scarto fra le mediane di S 11-13 e 13-15: rene 1,55 e 1,25 µm, fegato 0,007 e 0,237 µm (limite 2) |
| G-REC | PASS | rene −0,055 e 0,057 µm, fegato 0,011 e 0,012 µm (limite 1) |
| G-MD5 | PASS | rene 24 file, fegato 38 file identici prima e dopo |
| G-REV | PASS | sotto-agente senza storia, codice proprio (`tools/generalita/CK_grev_D.py`): 7 valori di D e 7 differenze per tessuto, scarto massimo rene 3,6e-15, fegato 1,8e-15 |

# Controprove

- C-4 (P peggio di T): rene PASS (P − T 27,43, w 4,86); fegato FAIL (2,96, w 3,14, indeterminato: P 3,81 con se 1,80).
- CP-REF: rene PASS (tubulo prossimale, PT, 2288 cellule su 8021 tipizzate nelle aree V); fegato PASS (epatociti 4910 su 6309).
- C5 (B0 contro B1): indeterminato su entrambi, come atteso.

# Fatti

- Sfasamento stimato sulle aree S: rene −0,95 e 0,97 µm, fegato 0,31 e 0,51 µm. Arrotondato al quadratino da 2 µm vale 0, quindi Yreg coincide con Ysub riga per riga: la prova giudica la ricetta senza il pezzo dello sfasamento.
- M-4 esclusa nel fegato (media di V 0,9986), tenuta nel rene (0,9756).
- Voci di D(Yreg), in h: rene M-5 7,36, M-3 2,41, M-6 2,41, gli altri ≤ 1,9; fegato M-6 16,27, M-5 11,25, M-1 2,41, gli altri ≤ 1,3. Banale nel fegato: M-5 9,26, M-6 5,04.
- Lettura descrittiva, dopo l'esito: il simulato è più «pulito» del vero. Medie delle aree: M-5 (concordanza fra tipo di RCTD e nucleo) rene 0,908 contro V 0,811, fegato 0,973 contro 0,882; M-6 (vicini dello stesso tipo) fegato 0,874 contro 0,767. Anche sul colon la voce più grande è M-5 (stroma, 87 % di D, C10); la direzione non è stata confrontata.
- Attese: tetto_t del fegato dentro 0,2-1,5, quello del rene fuori (−0,76); pavimento sopra il tetto di oltre 1 h su entrambi; D(Yreg) più vicina al tetto e «più facile A sul fegato»: smentite; D(Ysub) entro l'incertezza di D(Yreg): sì (identiche).
- Corsa: rene 08:56-11:12, fegato 08:56-10:02, 10 processi ciascuno.

[^regola]: [Costruzione 11: regola scritta prima](/costruzione/REGOLA_C11.md).
