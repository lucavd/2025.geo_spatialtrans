"""tools/sonda/C5_to_misura.py - costruzione 5 (docs/costruzione/REGOLA_C5.md, F5 e regole 6-7): copia in results/misura.json, senza ricalcolo,
A1 = D(Ysub) con le sue voci e A2 (Ysub) dal check completo (results/costruzione/C5/full/D.json, per_measure.csv; F2), A4 = e_U(Ysub) con l'esito
della catena C (A4_U.json, A4_C.json; F4), A5 = A5(Ysub, Te) della parte 1 (results/costruzione/C5/A5.json, arms["Ysub|Te"]). Schema di
tools/sonda/C3_to_misura.py e S9_to_misura.py (letto da tools/progetto.py: valore, se, voci, affermazioni.<id>.valore/se).
Cancelli (testa di «Cancelli»): A4 si scrive solo se G-FULL di F1, F2 (unita') e F4 passa; A5 solo se F3 e i cancelli della parte 1 passano.
A1 e A2 si scrivono comunque (regola 6: se F2 non e' identico a C3, A1 si legge dal nuovo calcolo e la differenza e' un dubbio), con la nota.
Uso: python3 tools/sonda/C5_to_misura.py"""
import json, os, csv
R = os.path.expanduser("~/2025.geo_spatialtrans/results"); C = f"{R}/costruzione/C5"; FU = os.environ.get("C5F_RES", f"{C}/full")
g = json.load(open(f"{FU}/gates_full.json")); gf = g["G-FULL"]; d = json.load(open(f"{FU}/D.json"))
m = json.load(open(f"{R}/misura.json")); af = m.setdefault("affermazioni", {}); ts = d["by"]["tumour+stroma"]; msg = []
f2ok = bool(gf.get("F1") and gf.get("F2_units") and gf.get("F2_table") and gf.get("F2_D_A2"))
per = [r for r in csv.DictReader(open(f"{FU}/per_measure.csv")) if r["arm"] == "Ysub"]
m["valore"] = d["A1_Ysub"]["valore"]; m["se"] = d["A1_Ysub"]["se"]
m["voci"] = {f"{r['A']} {r['measure']}": round(float(r["d"]), 4) for r in sorted(per, key=lambda r: -float(r["d"]))}
m["fonte"] = "results/costruzione/C5/full/D.json"
m["nota"] = "A1 = D(Ysub) del check completo (REGOLA_C5, F2: Ysub rigenerato, catena di S3 invariata, codice di C3_D); stimatore appaiato (S3c), intervallo ii" + \
            ("" if f2ok else "; DUBBIO (regola 6): F2 non identico a C3, vedi results/costruzione/C5/full/gates_full.json")
af["A2"] = {"valore": d["A2_Ysub"]["A2"], "se": d["A2_Ysub"]["A2_se"], "simulatore": "Ysub"}; msg.append(f"A1 {m['valore']:.5f} se {m['se']:.4f} | A2 {af['A2']['valore']}")
if gf.get("F1") and gf.get("F2_units") and gf.get("F4_units") and gf.get("F4_U_tetto_pavimento") and gf.get("F4_C_tetto_pavimento"):
    u = json.load(open(f"{FU}/A4_U.json"))["tumour+stroma"]["Ysub"]; c = json.load(open(f"{FU}/A4_C.json"))["tumour+stroma"]["Ysub"]
    af["A4"] = {"valore": u["e"], "se": u["e_se"], "catena_C": {"valore": c["e"], "se": c["e_se"], "esito": c["esito"]}, "simulatore": "Ysub"}
    msg.append(f"A4 (U) {u['e']:.4f} se {u['e_se']:.4f} | A4 (C) {c['e']:.4f} {c['esito']}")
else:
    msg.append("A4 non scritta: cancello G-FULL di F1/F2/F4 non passato")
a5 = json.load(open(f"{C}/A5.json")); p1ok = all(v for k, v in a5["gates"].items() if k.startswith("G-"))
if gf.get("F3") and p1ok:
    x = a5["arms"]["Ysub|Te"]; af["A5"] = {"valore": x["A5"], "se": x["A5_se"], "punteggio": "guadagno sulla verita permutata", "simulatore": "Ysub", "verita": "Te"}
    msg.append(f"A5 (Ysub, Te) {x['A5']:.4f} se {x['A5_se']:.4f}")
else:
    msg.append("A5 non scritta: cancello F3 o della parte 1 non passato")
json.dump(m, open(f"{R}/misura.json", "w"), indent=1)
print("ok   results/misura.json " + " | ".join(msg))
