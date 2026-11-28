"""tools/sonda/C1_to_misura.py - costruzione 1 (docs/costruzione/REGOLA_C1.md, regole 1-6): copia in results/misura.json, senza ricalcolo,
A1 = D del simulatore dopo la regola 1 (Ynuc se il pezzo entra, altrimenti Yalt) con le sue voci, A2 e A5 con quel simulatore
(results/costruzione/C1/D.json, A5.json); A4 resta quella di S9 con la nota che non e' misurata con il simulatore nuovo.
Lo chiama check smoke dopo S9_to_misura.py."""
import json, os
R = os.path.expanduser("~/2025.geo_spatialtrans/results"); C = f"{R}/costruzione/C1"
d = json.load(open(f"{C}/D.json")); a5 = json.load(open(f"{C}/A5.json")); m = json.load(open(f"{R}/misura.json")); af = m.setdefault("affermazioni", {})
import csv
arm = "Ynuc" if d["piece_enters"] else "Yalt"; ts = d["by"]["tumour+stroma"]
per = [r for r in csv.DictReader(open(f"{C}/per_measure.csv")) if r["arm"] == arm]
m["valore"] = ts["D"][arm]; m["se"] = ts["D_se"][arm]
m["voci"] = {f"{r['A']} {r['measure']}": round(float(r["d"]), 4) for r in sorted(per, key=lambda r: -float(r["d"]))}
m["fonte"] = "results/costruzione/C1/D.json"; m["nota"] = f"A1 = D({arm}), simulatore dopo la regola 1 di REGOLA_C1; stimatore appaiato (S3c), intervallo ii"
if arm == "Ynuc":
    af["A2"] = {"valore": d["A2"]["A2"], "se": d["A2"]["A2_se"], "simulatore": arm}
    af["A5"] = {"valore": a5["A5"], "se": a5["A5_se"], "punteggio": "guadagno sulla verita permutata", "simulatore": arm}
af.setdefault("A4", {})["nota"] = "catene U e C misurate su B in S9; non misurata con il simulatore di C1"
json.dump(m, open(f"{R}/misura.json", "w"), indent=1)
print("ok   results/misura.json A1 = D(%s) = %.5f se %.4f | A2 %s | A5 %s" % (arm, m["valore"], m["se"], af["A2"]["valore"], af["A5"]["valore"]))
