"""Sensibilita' al seme del bootstrap: estremi (ii) del gruppo tumore + stroma e del compito B con 20 semi diversi da 20261123."""
import json, numpy as np, pandas as pd, ricalcolo as R
UL = R.read(f"{R.REPO}/results/conferma/area_values_L.csv"); UC = R.read(f"{R.REPO}/results/generalita/area_values_L.csv")
dL = R.build(UL, f"{R.REPO}/results/conferma/h_L.csv", ["T", "B", "P", "Ysub"]); dC = R.build(UC, f"{R.REPO}/results/generalita/h_L.csv", ["T", "B", "P", "Ysub", "Ylung"])
JL = json.load(open(f"{R.REPO}/results/conferma/D_conferma.json"))["L"]["by"]["tumour+stroma"]; JC = json.load(open(f"{R.REPO}/results/generalita/D_generalita.json"))["by"]["tumour+stroma"]
dev = []
for s in range(1, 21):
    idx = R.boot(s)
    for d, J, arms in ((dL, JL, ["T", "B", "P", "Ysub"]), (dC, JC, ["T", "B", "P", "Ysub", "Ylung"])):
        r, _ = R.summarise(d, arms, idx, ()); r = r["tumour+stroma"]
        dev += [abs(r["ci_ii"][a][i] - J["ci_ii"][a][i]) for a in arms for i in (0, 1)]
print("ts ci: other seeds vs file, max", round(max(dev), 3), "median", round(float(np.median(dev)), 3))
# B: estremo superiore con 20 semi
d8 = {}
for t, (Ub, hp, new) in {"lung": (UL, f"{R.REPO}/results/conferma/h_L.csv", ["Yreg"]), "colon": (UC, f"{R.REPO}/results/generalita/h_L.csv", ["Yreg"])}.items():
    U8 = R.read(f"{R.REPO}/results/costruzione/C8/area_values_{t}.csv"); U = pd.concat([Ub[Ub.arm.isin(["V", "T", "Ysub"])], U8], ignore_index=True)
    d8[t] = R.build(U, hp, ["T", "Ysub", "Yreg"])
cases = {"i": [("stroma", "M-5")], "ii": [(A, m) for A in R.COMP for m in ("M-1", "M-2", "M-5")]}
for t, d in d8.items():
    for base in ("Yreg", "Ysub"):
        for c, cells in cases.items():
            for A in R.COMP: d[A]["X"]["S"] = d[A]["X"][base].copy()
            for A, m in cells: j = d[A]["meas"].index(m); d[A]["X"]["S"][:, j] = d[A]["X"]["V"][:, j]
            his = []; dhi = []
            for s in [R.SEED] + list(range(1, 21)):
                r, _ = R.summarise(d, ["T", "S", "Yreg"], R.boot(s), (("S", "Yreg"),)); r = r["tumour+stroma"]
                his.append(r["ci_ii"]["S"][1]); dhi.append(r["comp"]["S-Yreg"]["hi"])
            thr = r["D"]["T"] + 1
            print(t, base, c, "hi range", round(min(his), 3), round(max(his), 3), "thr", round(thr, 3), "n_regge", sum(h <= thr for h in his), "/", len(his), "| diff hi range", round(min(dhi), 3), round(max(dhi), 3))
    # baseline Yreg
    his = [R.summarise(d, ["T", "Yreg"], R.boot(s), ())[0]["tumour+stroma"]["ci_ii"]["Yreg"][1] for s in [R.SEED] + list(range(1, 21))]
    print(t, "Yreg base hi range", round(min(his), 3), round(max(his), 3))
