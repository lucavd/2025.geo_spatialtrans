"""C6, diagnostica descrittiva (nessun esito dipende da qui): il disaccordo fra primo tipo RCTD
del blocco da 8 um e tipo trasferito del suo nucleo (M-5) dipende dai vicini di altro tipo e dagli
UMI del nucleo sul vero (V) piu' che sul simulatore congelato senza spostamento (Ysub)?
Unita' = area; bootstrap per aree B = 2000, seme 20261202. Uscite in results/costruzione/C6/."""
import os, sys, glob, json, re
import numpy as np, pandas as pd
ROOT = "/mnt/micron/geo_spatialtrans"; OUT = "results/costruzione/C6"; os.makedirs(OUT, exist_ok=True)
SETS = [("lung", f"{ROOT}/CF_run/runs/V/H2_*", f"{ROOT}/CF_run/runs/Ysub/H2_*_k0"),
        ("colon", f"{ROOT}/CG_run/runs/V/H2_*", f"{ROOT}/CG_run/runs/Ysub/H2_*_k0")]  # CG_run riusa i nomi H2_ per le aree di P2 (export.json: section P2)
LYM = re.compile(r"lymph|t cell|b cell|plasma|nk|immune", re.I)
rng_seed = 20261202

def blocks_of(d):
    m = pd.read_csv(f"{d}/rctd_blocks.csv")
    lt = pd.read_parquet(f"{d}/labels_transferred.parquet").set_index("label").cell_type
    cl = pd.read_parquet(f"{d}/cells_label.parquet").set_index("label")
    ok = m.spot_class.notna() & (m.spot_class != "reject")
    nt = pd.Series(np.where(m.nuc_bins >= 4, lt.reindex(m.nuc_label).to_numpy(), None), index=m.index)
    m["nt"] = nt; m["ok"] = ok
    key = pd.Series(m.index, index=list(zip(m.r8, m.c8)))
    nbt = []
    for r8, c8 in zip(m.r8, m.c8):
        ts = []
        for dr in (-1, 0, 1):
            for dc in (-1, 0, 1):
                if dr == 0 and dc == 0: continue
                j = key.get((r8 + dr, c8 + dc))
                if j is not None and m.nt.iat[j] is not None and pd.notna(m.nt.iat[j]): ts.append(m.nt.iat[j])
        nbt.append(ts)
    m["nbt"] = nbt
    m["umi_nuc"] = cl.umi_nuc.reindex(m.nuc_label).to_numpy()
    hn = m.ok & m.nt.notna() & (m.nuc_bins >= 4)
    b = m[hn].copy()
    b["agree"] = (b["first"] == b.nt)
    b["n_nb"] = b.nbt.map(len)
    b["f_foreign"] = [np.mean([t != o for t in ts]) if ts else np.nan for ts, o in zip(b.nbt, b.nt)]
    b["first_in_nb"] = [f in set(ts) for f, ts in zip(b["first"], b.nbt)]
    b["lym"] = b.nt.astype(str).str.contains(LYM)
    return b

def area_stats(b, rng):
    s = {}
    for grp, g in (("all", b), ("lym", b[b.lym])):
        if len(g) == 0: continue
        s[f"{grp}_n"] = len(g); s[f"{grp}_agree"] = g.agree.mean()
        gg = g[g.n_nb > 0]
        lo, hi = gg[gg.f_foreign == 0], gg[gg.f_foreign >= 0.5]
        s[f"{grp}_agree_nbsame"] = lo.agree.mean() if len(lo) else np.nan
        s[f"{grp}_agree_nbforeign"] = hi.agree.mean() if len(hi) else np.nan
        s[f"{grp}_gap_nb"] = s[f"{grp}_agree_nbsame"] - s[f"{grp}_agree_nbforeign"]
        q = gg.umi_nuc.rank(pct=True)
        s[f"{grp}_agree_umilow"] = gg.agree[q <= 1/3].mean(); s[f"{grp}_agree_umihigh"] = gg.agree[q > 2/3].mean()
        s[f"{grp}_gap_umi"] = s[f"{grp}_agree_umihigh"] - s[f"{grp}_agree_umilow"]
        dis = gg[~gg.agree]
        if len(dis):
            obs = dis.first_in_nb.mean(); perm = []
            for _ in range(50):
                sh = []
                for o, idx in dis.groupby("nt").groups.items():
                    pool = gg[gg.nt == o].nbt.to_numpy()
                    pick = pool[rng.integers(0, len(pool), len(idx))]
                    sh += [f in set(ts) for f, ts in zip(dis.loc[idx, "first"], pick)]
                perm.append(np.mean(sh))
            s[f"{grp}_firstnb_obs"] = obs; s[f"{grp}_firstnb_perm"] = float(np.mean(perm)); s[f"{grp}_firstnb_excess"] = obs - float(np.mean(perm))
    return s

rows = []
for tissue, pv, py in SETS:
    for arm, pat in (("V", pv), ("Ysub", py)):
        for d in sorted(glob.glob(pat)):
            if not os.path.exists(f"{d}/rctd_blocks.csv"): continue
            b = blocks_of(d); rng = np.random.default_rng([rng_seed, len(rows)])
            name = os.path.basename(d); area = re.sub(r"_k\d+$", "", name)
            s = area_stats(b, rng); s.update(tissue=tissue, arm=arm, area=area, comp=area.split("_")[1])
            if len(rows) == 0 or True:
                s["types_lym"] = ";".join(sorted(b[b.lym].nt.astype(str).unique()))
            rows.append(s)
A = pd.DataFrame(rows); A.to_csv(f"{OUT}/diag_areas.csv", index=False)
stats = [c for c in A.columns if re.match(r"(all|lym)_(agree|gap|firstnb)", c)]
rng = np.random.default_rng(rng_seed); out = []
for (tissue, comp), g in A.groupby(["tissue", "comp"]):
    V = g[g.arm == "V"].set_index("area"); Y = g[g.arm == "Ysub"].set_index("area"); ar = V.index.intersection(Y.index)
    idx = rng.integers(0, len(ar), (2000, len(ar)))
    for c in stats:
        for lab, x in (("V", V.loc[ar, c].to_numpy(float)), ("Ysub", Y.loc[ar, c].to_numpy(float)), ("V-Ysub", (V.loc[ar, c] - Y.loc[ar, c]).to_numpy(float))):
            bs = np.nanmean(x[idx], axis=1)
            out.append(dict(tissue=tissue, comp=comp, stat=c, arm=lab, n_areas=len(ar), mean=np.nanmean(x), lo=np.nanpercentile(bs, 2.5), hi=np.nanpercentile(bs, 97.5)))
S = pd.DataFrame(out); S.to_csv(f"{OUT}/diag_summary.csv", index=False)
k = S[S.stat.isin(["lym_agree", "lym_gap_nb", "lym_gap_umi", "lym_firstnb_excess", "all_agree", "all_gap_nb", "all_firstnb_excess"])]
print(k.round(3).to_string(index=False))
print("types_lym:", A.groupby("tissue").types_lym.first().to_dict())
