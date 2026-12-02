import re, sys, numpy as np, pandas as pd
BASE = "/home/user/2025.geo_spatialtrans/results/generalita/"
OUT = sys.argv[1] if len(sys.argv) > 1 else "/tmp/grev_D/grev_values.csv"
U = pd.read_csv(BASE + "area_values_L.csv")
H = pd.read_csv(BASE + "h_L.csv")
notes = []
dup = H.duplicated(["A", "measure"]).sum()
notes.append("h duplicate (A,measure) rows: %d" % dup)
Hf = H.drop_duplicates(["A", "measure"], keep="first")
h = {(r.A, r.measure): float(r.h) for r in Hf.itertuples()}
def area(u):
    m = re.search(r"_(tumour|stroma)_(\d+)$", u)
    if m is None: raise ValueError(u)
    return int(m.group(2))
U["area"] = U["unit"].map(area)
U["kstr"] = U["k"].astype(str)
ALL = ["M1","M2","M3","M4","M5","M6"]
def sel(sub, a):
    if a in ("V","P","Ysub","Ylung"): return sub[sub.arm == a]
    if a == "B": return sub[sub.arm == "B"]
    if a == "B0": return sub[(sub.arm == "B") & (sub.kstr == "0")]
    if a == "B1": return sub[(sub.arm == "B") & (sub.kstr == "1")]
    if a == "T": return sub[sub.arm == "T"]
    if a == "T1": return sub[(sub.arm == "T") & sub.unit.str.startswith("P1_")]
    if a == "T5": return sub[(sub.arm == "T") & sub.unit.str.startswith("P5_")]
ARMS = ["P","Ysub","Ylung","B","B0","B1","T","T1","T5"]
kept = {}; dropped = {}; q = {}; counts = []
for A in ["tumour","stroma"]:
    sub = U[U.A == A]
    V = sel(sub, "V")
    m4 = V["M4"].mean()
    dropped[A] = bool(m4 >= 0.99)
    notes.append("%s mean M4 over V = %r" % (A, m4))
    kept[A] = [m for m in ALL if not (m == "M4" and dropped[A])]
    XV = V.groupby("area")[kept[A]].mean().sort_index()
    counts.append("%s/V:%d" % (A, len(V)))
    for a in ARMS:
        S = sel(sub, a)
        counts.append("%s/%s:%d" % (A, a, len(S)))
        Xa = S.groupby("area")[kept[A]].mean().sort_index()
        same = list(Xa.index) == list(XV.index) and len(XV) == 5
        if not same: notes.append("AREA MISMATCH %s %s %s vs %s" % (A, a, list(Xa.index), list(XV.index)))
        for j in kept[A]:
            d = Xa[j].values - XV[j].values
            n = len(d)
            q[(A, a, j)] = (d.mean()**2 - d.var(ddof=1)/n) / h[(A, "M-" + j[1])]**2
    notes.append("%s areas V = %s" % (A, list(XV.index)))
groups = {"tumour+stroma": ["tumour","stroma"], "tumour": ["tumour"], "stroma": ["stroma"]}
ssq = lambda x: float(np.sign(x) * np.sqrt(abs(x)))
D = {}; rows = []
for g, tis in groups.items():
    D[g] = {}
    for a in ARMS:
        vals = [q[(A, a, j)] for A in tis for j in kept[A]]
        D[g][a] = ssq(float(np.mean(vals)))
        rows.append((g, a, D[g][a], len(vals)))
pd.DataFrame(rows, columns=["group","arm","D","n_cells"]).to_csv(OUT, index=False, float_format="%.17g")
G = D["tumour+stroma"]
print("DROPPED", dropped)
print("COUNTS", " ".join(counts))
print("NOTES", " | ".join(notes))
for g in D:
    for a in ARMS: print("D", g, a, repr(D[g][a]))
print("delta_Ysub_B", repr(G["Ysub"] - G["B"]))
print("delta_Ylung_Ysub", repr(G["Ylung"] - G["Ysub"]))
print("soglia_c", repr(G["T"] + 1))
print("B_minus_T", repr(G["B"] - G["T"]))
