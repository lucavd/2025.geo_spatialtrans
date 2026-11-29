"""tools/sonda/C3_to_misura.py - costruzione 3 (docs/costruzione/REGOLA_C3.md, regole 1-7): copia in results/misura.json, senza ricalcolo,
A1 = D del simulatore dopo le regole 1 e 2 (Ysub o Yden se il pezzo entra, altrimenti Ynuc) con le sue voci, A2 con quel simulatore e A5
(results/costruzione/C3/A5_Ysub.json, solo se il simulatore e' Ysub); se il pezzo non entra restano i valori di C1. A4 resta quella di S9
con la nota che non e' misurata con il simulatore nuovo. Lo chiama check smoke dopo C2_to_misura.py."""
import json, os, csv
R = os.path.expanduser("~/2025.geo_spatialtrans/results"); C = f"{R}/costruzione/C3"
d = json.load(open(f"{C}/D.json")); m = json.load(open(f"{R}/misura.json")); af = m.setdefault("affermazioni", {}); arm = d["simulator"]
if arm != "Ynuc":
    ts = d["by"]["tumour+stroma"]; per = [r for r in csv.DictReader(open(f"{C}/per_measure.csv")) if r["arm"] == arm]
    m["valore"] = ts["D"][arm]; m["se"] = ts["D_se"][arm]
    m["voci"] = {f"{r['A']} {r['measure']}": round(float(r["d"]), 4) for r in sorted(per, key=lambda r: -float(r["d"]))}
    m["fonte"] = "results/costruzione/C3/D.json"; m["nota"] = f"A1 = D({arm}), simulatore dopo le regole 1 e 2 di REGOLA_C3; stimatore appaiato (S3c), intervallo ii"
    af["A2"] = {"valore": d["A2"]["A2"], "se": d["A2"]["A2_se"], "simulatore": arm}
    if arm == "Ysub":
        a5 = json.load(open(f"{C}/A5_Ysub.json")); af["A5"] = {"valore": a5["A5"], "se": a5["A5_se"], "punteggio": "guadagno sulla verita permutata", "simulatore": arm}
    af.setdefault("A4", {})["nota"] = "catene U e C misurate su B in S9; non misurata con il simulatore di C3"
    json.dump(m, open(f"{R}/misura.json", "w"), indent=1)
    print("ok   results/misura.json A1 = D(%s) = %.5f se %.4f | A2 %s | A5 %s" % (arm, m["valore"], m["se"], af["A2"]["valore"], af["A5"]["valore"]))
else:
    print("ok   C3: il pezzo non entra, results/misura.json resta quello di C1")
