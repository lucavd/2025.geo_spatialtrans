"""Quota g dello scarto di stroma M5 (Yreg - V) che una correzione deve chiudere perche' A1 regga: Yreg' = V + (1 - g)(Yreg - V) solo in stroma M5."""
import numpy as np, pandas as pd, ricalcolo as R
def data_for(t):
    Ub = R.read(f"{R.REPO}/results/{'conferma' if t == 'lung' else 'generalita'}/area_values_L.csv")
    hp = f"{R.REPO}/results/{'conferma' if t == 'lung' else 'generalita'}/h_L.csv"
    U8 = R.read(f"{R.REPO}/results/costruzione/C8/area_values_{t}.csv")
    U = pd.concat([Ub[Ub.arm.isin(["V", "T", "B", "Ysub"])], U8], ignore_index=True)
    return R.build(U, hp, ["T", "B", "Ysub", "Yreg", "Vreg"])
def hi_at(d, g, idx):
    j = d["stroma"]["meas"].index("M-5")
    for A in R.COMP: d[A]["X"]["G"] = d[A]["X"]["Yreg"].copy()
    v = d["stroma"]["X"]["V"][:, j]; d["stroma"]["X"]["G"][:, j] = v + (1 - g) * (d["stroma"]["X"]["Yreg"][:, j] - v)
    Do = float(R.Dval(d, "G", R.COMP)); Db = R.Dval(d, "G", R.COMP, idx); To = float(R.Dval(d, "T", R.COMP))
    sh = np.median(Db) - Do; lo, hi = np.percentile(Db, [2.5, 97.5]) - sh
    return Do, Do + R.F * (hi - Do), To + 1.0
def gmin(d, idx, grid):
    ok = [g for g in grid if hi_at(d, g, idx)[1] <= hi_at(d, g, idx)[2]]
    g0 = min(ok) if ok else None
    mono = g0 is not None and all(g in ok for g in grid if g >= g0)
    return g0, mono
idx = R.boot(R.SEED); dc = data_for("colon")
for g in np.round(np.arange(0, 1.01, 0.1), 2):
    D, hi, thr = hi_at(dc, g, idx); print(f"colon g={g:.1f} D={D:.3f} hi={hi:.3f} thr={thr:.4f} A1={'regge' if hi <= thr else 'no'}")
fine = np.round(np.arange(0, 1.0001, 0.01), 2)
print("colon gmin grid0.1", gmin(dc, idx, np.round(np.arange(0, 1.01, 0.1), 2)), "gmin grid0.01", gmin(dc, idx, fine))
alt = [gmin(dc, R.boot(s), fine) for s in range(1, 21)]
gs = [a[0] for a in alt]; print("20 semi gmin(0.01): min", min(gs), "median", float(np.median(gs)), "max", max(gs), "monotone all", all(a[1] for a in alt))
alt1 = [gmin(dc, R.boot(s), np.round(np.arange(0, 1.01, 0.1), 2))[0] for s in range(1, 21)]
print("20 semi gmin(0.1): min", min(alt1), "median", float(np.median(alt1)), "max", max(alt1))
dl = data_for("lung")
for g in (0.0, 0.5, 1.0):
    D, hi, thr = hi_at(dl, g, idx); print(f"lung g={g} D={D:.3f} hi={hi:.3f} thr={thr:.4f} A1={'regge' if hi <= thr else 'no'}")
j = dc["stroma"]["meas"].index("M-5")
print("colon stroma M5 means", {a: round(float(dc["stroma"]["X"][a][:, j].mean()), 4) for a in ("V", "Vreg", "Ysub", "Yreg", "B")})
print("per area", {a: np.round(dc["stroma"]["X"][a][:, j], 3).tolist() for a in ("V", "Vreg", "Ysub", "Yreg", "B")})
jl = dl["stroma"]["meas"].index("M-5"); print("lung stroma M5 means", {a: round(float(dl["stroma"]["X"][a][:, jl].mean()), 4) for a in ("V", "Vreg", "Ysub", "Yreg", "B")})
