"""tools/sonda/C3_diag_confusion.py - C3, diagnostica descrittiva prima della regola: nei quadratini da 8 um con un nucleo
(stessa selezione di M-5 in F3_3_common.measures), tabella tipo trasferito al nucleo x primo tipo di RCTD, per braccio e tessuto.
Controllo: M-5 ricalcolata uguale a quella della catena (measures/<arm>/<unit>.json). Solo lettura delle uscite esistenti.
Uso: .venv/bin/python -B tools/sonda/C3_diag_confusion.py <out_dir>"""
import sys, os, json, glob, numpy as np, pandas as pd
G = "/mnt/micron/geo_spatialtrans"; REF = G + "/S3_sonda/ref"
DIRS = {"V": (G + "/S3_sonda/runs/V/H2_{t}_{k}", G + "/S3_sonda/measures/V/H2_{t}_{k}.json"),
        "Ynuc": (G + "/C1_costr/runs/Ynuc/H2_{t}_{k}_k0", G + "/C1_costr/measures/Ynuc/H2_{t}_{k}.json"),
        "AE": (G + "/S4_sonda/runs/AE/H2_{t}_{k}_k0", G + "/S4_sonda/measures/AE/H2_{t}_{k}.json")}
for a in ["Gm", "Ycp", "Ymix"]: DIRS[a] = (G + "/C2_costr/runs/" + a + "/H2_{t}_{k}_k0", G + "/C2_costr/measures/" + a + "/H2_{t}_{k}.json")
for a in ["Ysub", "Ysp", "Yden"]: DIRS[a] = (G + "/C3_costr/runs/" + a + "/H2_{t}_{k}_k0", G + "/C3_costr/measures/" + a + "/H2_{t}_{k}.json")
out = sys.argv[1]; os.makedirs(out, exist_ok=True)
types = sorted(pd.read_csv(REF + "/markers_L.csv").cell_type.unique())
rows, ctl = [], []
for a, (dp, mp) in DIRS.items():
    for t in ["tumour", "stroma"]:
        for k in range(1, 6):
            d = dp.format(t=t, k=k)
            if not os.path.isdir(d): ctl.append(dict(arm=a, A=t, k=k, status="missing")); continue
            m = pd.read_csv(d + "/rctd_blocks.csv"); tl = pd.read_parquet(d + "/labels_transferred.parquet")
            cts = pd.Series(tl.cell_type.to_numpy(), index=tl.label.to_numpy())
            ok = m.spot_class.notna().to_numpy() & (m.spot_class != "reject").to_numpy()
            nt = pd.Series(np.where(m.nuc_bins.to_numpy() >= 4, cts.reindex(m.nuc_label).to_numpy(), None), index=m.index)
            hn = ok & nt.notna().to_numpy() & nt.isin(types).to_numpy()
            s = m[hn]; ntv = nt[hn].to_numpy()
            m5 = float((s["first"].to_numpy() == ntv).mean())
            mpf = glob.glob(mp.format(t=t, k=k)); m5c = np.nan
            if mpf:
                jj = json.load(open(mpf[0])); jj = jj[0] if isinstance(jj, list) else jj; m5c = jj.get("M5", np.nan)
            ctl.append(dict(arm=a, A=t, k=k, status="ok", M5=m5, M5_chain=m5c, diff=m5 - m5c if m5c == m5c else np.nan, n=int(hn.sum())))
            for nty, fty, sty, sc in zip(ntv, s["first"].to_numpy(), s["second"].to_numpy(), s.spot_class.to_numpy()):
                rows.append((a, t, k, nty, fty, sty, sc))
df = pd.DataFrame(rows, columns=["arm", "A", "k", "nuc_type", "first", "second", "spot_class"])
df.to_parquet(out + "/blocks_nuc.parquet", index=False); pd.DataFrame(ctl).to_csv(out + "/control_M5.csv", index=False)
# riassunti: per braccio e tessuto, media sulle aree
def summ(g):
    agree = g["first"] == g.nuc_type; sec = (~agree) & (g["second"] == g.nuc_type)
    return pd.Series(dict(M5=agree.mean(), dis_second_is_nuc=sec.mean(), singlet=(g.spot_class == "singlet").mean(),
                          singlet_agree=(g.spot_class[agree] == "singlet").mean(), singlet_dis=(g.spot_class[~agree] == "singlet").mean()))
per_area = df.groupby(["arm", "A", "k"]).apply(summ).reset_index()
per_area.to_csv(out + "/summary_area.csv", index=False)
print(per_area.groupby(["A", "arm"]).mean(numeric_only=True).drop(columns="k").round(3).to_string())
# confusione: quota dei quadratini per (tipo nucleo, primo tipo), normalizzata per area e poi mediata
conf = df.groupby(["arm", "A", "k", "nuc_type", "first"]).size().rename("n").reset_index()
conf["share"] = conf.n / conf.groupby(["arm", "A", "k"]).n.transform("sum")
cm = conf.groupby(["arm", "A", "nuc_type", "first"]).share.sum().div(5).reset_index()
cm.to_csv(out + "/confusion.csv", index=False)
for A in ["stroma", "tumour"]:
    dis = cm[(cm.A == A) & (cm.nuc_type != cm["first"])]
    top = dis[dis.arm == "V"].nlargest(8, "share")[["nuc_type", "first"]]
    piv = dis.pivot_table(index=["nuc_type", "first"], columns="arm", values="share", fill_value=0)
    print("\n" + A + ": disaccordi piu' frequenti nel vero (quota dei quadratini con nucleo)")
    print(piv.reindex(pd.MultiIndex.from_frame(top)).round(3).to_string())
    tot = cm[cm.A == A].groupby(["arm", "nuc_type"]).share.sum().unstack(0).fillna(0)
    print(A + ": composizione per tipo del nucleo"); print(tot.round(3).to_string())
c = pd.DataFrame(ctl); print("\ncontrollo M-5: max |diff| =", np.nanmax(np.abs(c["diff"])), " mancanti:", int((c.status != "ok").sum()), " n chain NaN:", int(c.M5_chain.isna().sum()))
