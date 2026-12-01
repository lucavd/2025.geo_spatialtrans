---
type: Rule
title: "Conferma: chiarimenti tecnici alla regola, scritti prima della corsa"
description: "Quattordici punti in cui REGOLA_CF è ambigua o non eseguibile alla lettera con il codice congelato, risolti dall'agente prima di leggere l'espressione della metà tenuta da parte; nessuna soglia, seme, esito o elenco di geni cambia."
status: stable
generated: { by: geo-agent/progetto-master, at: 2026-12-01T17:45:00+01:00 }
decided_by: geo-agent/progetto-master
sources:
  - { id: cf, path: docs/conferma/REGOLA_CF.md }
  - { id: map, path: "artifact CF_chain_map.md (sotto-agente, sola lettura, conferma 2)" }
---
# Perché

La mappa della catena congelata[^map], fatta in sola lettura prima della corsa, ha trovato i punti 1-10; la scrittura del driver i punti 11-14 in cui la regola della conferma[^cf] è ambigua o non si può eseguire alla lettera senza toccare il codice congelato. Sono scelte tecniche: si fissano qui, con la fonte, prima di leggere l'espressione della metà tenuta da parte di H2 e di X1. La regola resta com'è (commit dfc5fee, ok di Luca in adeb83a). Se una scelta qui contraddice la regola, vale la regola e la discrepanza si dichiara.

# Chiarimenti

1. G-FROZEN. La regola chiede sia di rendere variabili i percorsi fissi sia un `git diff` vuoto dei file congelati. Si sceglie il diff vuoto: nessun file congelato cambia; i percorsi, le radici e il verso della guardia si sovrascrivono come attributi di modulo in wrapper nuovi di `tools/conferma/`, come fanno già `C5_full_ct.py`, `C5_full_a5.py`, `C3_A5.py`. Commit di riferimento: dfc5fee. La seconda parte del cancello (lo stesso driver con aree e radici di sviluppo rigenera `H2_tumour_1` di C5) prova che i wrapper sono equivalenti.
2. Nomi delle unità. Le cartelle mantengono i nomi del codice (`H2_tumour_k`, `H1_…`, `X1_…`) sotto la radice della conferma; le etichette `H2c_`, `H1c_`, `X1c_` compaiono nelle liste e nelle tabelle di riepilogo. Il nome `{sezione}_{tessuto}_{k}` è scritto in circa 15 file congelati.
3. Copertura di X1′: soglia 0,8 come scritto nella regola, con la definizione di copertura di S5. Lo script esplorativo di conferma 1 usava 0,9 e non vincola.
4. «`orient.json` invariato» è `S5_sonda/explore/orient_X1.json`, il file che contiene la trasformazione; `results/sonda/S5/orient.json` non la contiene. Non si rilancia la registrazione di S5.
5. Intervallo (ii): si legge sempre `D_ci_ii` con `D_se_i × f`; `S3c_D.py` sceglie altrimenti il metodo dai dati.
6. Nessun diradamento dello Xenium in quadratini: la regola non lo nomina e A5 non lo usa.
7. A5 «non misurabile» (S8, S9: guadagno di X1 con ± 2 se che contiene 0): la regola della conferma non lo prevede e quindi non si applica; il guadagno di X1′ ± 2 se si riporta come sensibilità.
8. I parametri del banale stimati sulle aree nuove (B′) entrano anche nel simulatore Ysub′, come in sviluppo Ysub usava i parametri del banale stimati su V.
9. G-HALF: i JSON di oggi registrano il x massimo; il x minimo di ogni unità si ricava da `bins.parquet`, `vis.parquet` e `crop.json` e si scrive in un JSON del driver.
10. Selezione di V′: geometria della fattibilità di conferma 1 (`CF_geom_explore.py`), espressione letta solo per i quadratini in tissue dei candidati, punteggio e scelta con la regola di S3, riserva (c) della regola. Lo script di S3 (`S3_areas.py`) non si usa: leggerebbe l'espressione di tutta la metà.

11. Controprova con la verità permutata su X1′ (CP-shuf): T5 con la verità permutata calcolato come in S8 (coseno, il banale B′ come braccio simulato). La regola dice «guadagno con la verità permutata»: è un'interpretazione, dichiarata.
12. A4 è «non misurabile» se una delle due catene, U o C, fallisce la sua controprova CP-chain; A2 si giudica con la regola dello strumento (valore ± 2 se contro 0).
13. Il cancello sulla registrazione locale di X1 (G-XR di S5) si giudica dopo la correzione locale ed è separato da G-AREAS. In hold il controllo del codice del simulatore (`S4_test`) legge in sola lettura i parametri del banale di sviluppo, come in C5.
14. G-MD5 copre i 323 file del controllo completo di C5 più 23 file letti solo dalla conferma (matrici h5 di H1, H2 e X1, immagini, trascritti Xenium, `orient_X1.json`, `overlap.json`): 346 file.

# Prova di identità (G-FROZEN, parte 2), eseguita prima della corsa

Driver in modalità sviluppo su `H2_tumour_1`, radice `/mnt/micron/geo_spatialtrans/CF_frozen_dev`: 105 confronti su 105 identici con C5 e con la sonda (sottotipi, Ysub, catene HLCA, U e C, A5, esportazione, braccio permutato, parametri e simulazione del banale, profilo intorno al nucleo); md5 dei 346 file prima e dopo identici; test del driver 31 su 31 (7 mutanti rilevati); `git diff dfc5fee -- tools/sonda` vuoto. Tempo 2077 s con al massimo 5 processi. Nessuna espressione della metà tenuta da parte letta; eseguito solo il controllo geometrico delle aree candidate (750 µm: 776 candidati a copertura 0,9 e 831 a 0,8, insieme disgiunto 14 in entrambi i casi; il criterio di X1 non esclude candidati a 0,9).

# Fuori da questi chiarimenti

Proroga della conferma da 2 a 3 sessioni e corsa fino a circa 5,5 h con 20 processi: Luca, 2026-12-01, in chat («Proroga di 1», «Sì, 20 processi»), registrate in `progetto.json`.

[^cf]: docs/conferma/REGOLA_CF.md
[^map]: mappa della catena congelata, sotto-agente in sola lettura, conferma 2 (artifact CF_chain_map.md)
