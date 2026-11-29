"""tools/sonda/C4_to_misura.py - costruzione 4 (docs/costruzione/REGOLA_C4.md, regole 1-7): copia in results/misura.json, senza ricalcolo, A1 = D
del simulatore dopo la regola 1 con le sue voci, A2 e A5 (results/costruzione/C4/), se Ygeo entra; altrimenti resta quello di C3. A4 resta quella di S9
con la nota che non e' misurata con il simulatore nuovo. Lo chiama check smoke dopo C3_to_misura.py."""
import json, os, csv
R = os.path.expanduser("~/2025.geo_spatialtrans/results"); C = f"{R}/costruzione/C4"
d = json.load(open(f"{C}/D.json")); m = json.load(open(f"{R}/misura.json")); af = m.setdefault("affermazioni", {}); arm = d["simulator"]
if arm == "Ygeo":
    ts = d["by"]["tumour+stroma"]; per = [r for r in csv.DictReader(open(f"{C}/per_measure.csv")) if r["arm"] == arm]
    m["valore"] = ts["D"][arm]; m["se"] = ts["D_se"][arm]
    m["voci"] = {f"{r['A']} {r['measure']}": round(float(r["d"]), 4) for r in sorted(per, key=lambda r: -float(r["d"]))}
    m["fonte"] = "results/costruzione/C4/D.json"; m["nota"] = "A1 = D(Ygeo), simulatore dopo la regola 1 di REGOLA_C4; stimatore appaiato (S3c), intervallo ii"
    af["A2"] = {"valore": d["A2"]["A2"], "se": d["A2"]["A2_se"], "simulatore": arm}
    af["A5"] = {"valore": d["A5"]["A5"], "se": d["A5"]["A5_se"], "punteggio": "guadagno sulla verita permutata", "simulatore": arm}
    af.setdefault("A4", {})["nota"] = "catene U e C misurate su B in S9; non misurata con il simulatore di C4"
    json.dump(m, open(f"{R}/misura.json", "w"), indent=1)
    print("ok   results/misura.json A1 = D(%s) = %.5f se %.4f | A2 %s | A5 %s" % (arm, m["valore"], m["se"], af["A2"]["valore"], af["A5"]["valore"]))
else:
    print("ok   C4: il pezzo non entra, results/misura.json resta quello di C3")
