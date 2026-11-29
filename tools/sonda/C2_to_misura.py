"""tools/sonda/C2_to_misura.py - costruzione 2 (docs/costruzione/REGOLA_C2.md, regole 1-6): copia in results/misura.json, senza ricalcolo,
A1 = D del simulatore dopo la regola 1 (Ymix se il pezzo entra, altrimenti Ynuc) con le sue voci, A2 e A5 con quel simulatore
(results/costruzione/C2/D.json, A5_Ymix.json); se il pezzo non entra restano i valori di C1. A4 resta quella di S9.
Lo chiama check smoke dopo C1_to_misura.py."""
import json, os, csv
R = os.path.expanduser("~/2025.geo_spatialtrans/results"); C = f"{R}/costruzione/C2"
d = json.load(open(f"{C}/D.json")); m = json.load(open(f"{R}/misura.json")); af = m.setdefault("affermazioni", {})
if d["piece_enters"]:
    a5 = json.load(open(f"{C}/A5_Ymix.json")); ts = d["by"]["tumour+stroma"]; arm = "Ymix"
    per = [r for r in csv.DictReader(open(f"{C}/per_measure.csv")) if r["arm"] == arm]
    m["valore"] = ts["D"][arm]; m["se"] = ts["D_se"][arm]
    m["voci"] = {f"{r['A']} {r['measure']}": round(float(r["d"]), 4) for r in sorted(per, key=lambda r: -float(r["d"]))}
    m["fonte"] = "results/costruzione/C2/D.json"; m["nota"] = "A1 = D(Ymix), simulatore dopo la regola 1 di REGOLA_C2; stimatore appaiato (S3c), intervallo ii"
    af["A2"] = {"valore": d["A2"]["A2"], "se": d["A2"]["A2_se"], "simulatore": arm}
    af["A5"] = {"valore": a5["A5"], "se": a5["A5_se"], "punteggio": "guadagno sulla verita permutata", "simulatore": arm}
    af.setdefault("A4", {})["nota"] = "catene U e C misurate su B in S9; non misurata con il simulatore di C2"
    json.dump(m, open(f"{R}/misura.json", "w"), indent=1)
    print("ok   results/misura.json A1 = D(Ymix) = %.5f se %.4f | A2 %s | A5 %s" % (m["valore"], m["se"], af["A2"]["valore"], af["A5"]["valore"]))
else:
    print("ok   C2: il pezzo non entra, results/misura.json resta quello di C1")
