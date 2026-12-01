"""tools/conferma/CF_summary.py - conferma: esiti per affermazione e per l'articolo con le regole di REGOLA_CF («Esiti per affermazione»
1-4, «Esiti dell'articolo», tabella approvata con la riga «A con limiti», commit adeb83a), dai file del driver; nessun ricalcolo.
Ingressi in <CF_RES>: D_conferma.json (CF_D), A5/A5.json (CF_a5 summary), S3c_D.json (S3c_D.py invariato: G-ID, C-1p, C-2, C-4, C-5, CP-perm),
gates_areas.json (G-AREAS, CP-2), G-HALF.json, G-MD5.json, gate_xr.json (G-XR); G-FROZEN.json (prova in dev, copiato dal driver se presente).
Uscite: <CF_RES>/esiti.json, <CF_RES>/riepilogo.md. Uso: .venv/bin/python -B tools/conferma/CF_summary.py"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import CF_common as CF
CF.check_layout(); R = CF.RES
def J(n):
    p = f"{R}/{n}"; return json.load(open(p)) if os.path.exists(p) else None
D, A5, S3C, GA, GH, GM, GX, GF = (J(n) for n in ("D_conferma.json", "A5/A5.json", "S3c_D.json", "gates_areas.json", "G-HALF.json", "G-MD5.json", "gate_xr.json", "G-FROZEN.json"))
L = D["L"]; A4 = D["A4"]
cl = {"A1": L["A1"]["esito"], "A2": L["A2"]["esito"], "A4": A4["esito"], "A5": A5["A5"]["esito"]}
uscita_C = L["uscita_C"]
if uscita_C: art = "C"
elif cl["A1"] != "regge": art = "B"
elif cl["A5"] != "regge": art = "A'"
elif cl["A2"] == "regge" and cl["A4"] == "regge": art = "A"
else: art = "A con limiti"
gates = {"G-FROZEN": (GF or {}).get("pass"), "G-HALF": (GH or {}).get("pass"), "G-AREAS": ((GA or {}).get("G-AREAS") or {}).get("pass"),
         "G-XR": (GX or {}).get("pass"), "G-MD5": (GM or {}).get("pass"), "G-REV": None}
cp = {"C-4": L["C4"]["pass"], "C-4 (S3c_D)": (S3C or {}).get("C4_positive", {}).get("pass"), "CP-2": ((GA or {}).get("CP-2") or {}).get("pass"),
      "CP-shuf": (A5.get("CP-shuf") or {}).get("cp_shuf_contains_0"), "G-ORACLE": A5["G-ORACLE"]["pass"], "CP-BANALE (A5 regge anche per B')": A5["CP-BANALE"]["dichiarare"],
      "CP-chain U": A4["U"]["CP_chain_pass"], "CP-chain C": A4["C"]["CP_chain_pass"], "S3c_D gates_pass": (S3C or {}).get("gates_pass")}
res = {"rule": "docs/conferma/REGOLA_CF.md", "affermazioni": cl, "esito_articolo": art, "uscita_C": uscita_C,
       "nota_floor_ceiling": "pavimento' - tetto' <= 1 h: la conferma non distingue il simulatore dal banale" if L["floor_ceiling_le_1h"] else None,
       "numeri": {"pavimento": L["pavimento"], "tetto": L["tetto"], "soglia": L["soglia"], "A1": L["A1"], "A2": {k: L["A2"][k] for k in ("A2", "A2_se", "T_max", "esito")},
                  "A4": {X: {k: A4[X][k] for k in ("e", "e_se", "esito", "CP_chain_pass", "tetto", "pavimento")} for X in ("U", "C")}, "A5": A5["A5"],
                  "A5_sens": A5["sensibilita"], "T5_X1": A5["T5_X1_sens"], "sens_h_dev": L["sens_h_dev"], "sens_delta_0.5": L["sens_delta_0.5"]},
       "cancelli": gates, "controprove": cp,
       "cancelli_non_passati": [k for k, v in gates.items() if v is not True]}
CF.dump(res, f"{R}/esiti.json")
md = ["# Conferma: esiti (generato da tools/conferma/CF_summary.py)", "", f"Esito per l'articolo: **{art}**" + (" (uscita C)" if uscita_C else ""), "",
      "| affermazione | esito |", "|---|---|"] + [f"| {k} | {v} |" for k, v in cl.items()] + ["", "| cancello | passa |", "|---|---|"] + \
     [f"| {k} | {v} |" for k, v in gates.items()] + ["", "| controprova | esito |", "|---|---|"] + [f"| {k} | {v} |" for k, v in cp.items()]
open(CF.out(f"{R}/riepilogo.md"), "w").write("\n".join(md) + "\n"); print(json.dumps({"affermazioni": cl, "articolo": art, "cancelli": gates}, default=str))
