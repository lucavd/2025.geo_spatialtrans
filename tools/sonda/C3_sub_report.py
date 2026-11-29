"""tools/sonda/C3_sub_report.py - C3: tabella dei sottotipi stimati (passo fit di C3_sim_sub.py): per area sorgente e tipo, K, quote, densita'
relativa e quota di immunoglobuline del profilo (simboli dal file di feature 10x di H2); attesa P2 di REGOLA_C3.
Uso: .venv/bin/python -B tools/sonda/C3_sub_report.py"""
import gzip, json, numpy as np, pandas as pd
M = "/mnt/micron/geo_spatialtrans"; PARD = M + "/C3_costr/params"; RES = "results/costruzione/C3"
FD = M + "/data_lung/H2/visium/binned/binned_outputs/square_008um/filtered_feature_bc_matrix/features.tsv.gz"
SYM = dict(l.decode().split("\t")[:2] for l in gzip.open(FD))
IGS = lambda s: (s.startswith(("IGH", "IGK", "IGL")) and not s.startswith(("IGHMBP", "IGLON", "IGFL", "IGLL"))) or s == "JCHAIN"
genes = open(M + "/S3_sonda/runs/V/H2_stroma_1/genes.tsv").read().split(); ig = np.array([IGS(SYM.get(g, "")) for g in genes])
rows = []
for i in range(10):
    z = np.load(f"{PARD}/sub_{i}.npz"); K, off, types = z["K"], z["off"], list(z["types"]); dall = float(z["dens_all"])
    for j, t in enumerate(types):
        for s in range(off[j], off[j + 1]):
            p = z["prof"][s]; rows.append(dict(unit=i, tissue="tumour" if i < 5 else "stroma", type=t, K=int(K[j]), sub=int(s - off[j]), prop=float(z["props"][s]),
                                             dens_rel=float(z["dens"][s] / dall), dens_t_rel=float(z["dens_t"][j] / dall), ig_share=float(p[ig].sum())))
D = pd.DataFrame(rows); D.to_csv(f"{RES}/subtypes.csv", index=False)
L = D[D.type == "Lymphoid"]
print(L.round(3).to_string(index=False))
p2 = L.groupby("unit").apply(lambda g: bool(g.K.iloc[0] >= 2 and g.ig_share.max() > 0.3 and g.ig_share.min() < 0.1))
print("P2 per unita:", p2.to_dict(), " confermate:", int(p2.sum()), "su", len(p2))
print("K>1 per tipo (aree su 10):", D.groupby("type").K.apply(lambda k: 0).to_dict() if False else D.drop_duplicates(["unit", "type"]).assign(m=lambda x: x.K > 1).groupby("type").m.sum().to_dict())
print(D.drop_duplicates(["unit", "type"]).groupby(["tissue", "type"]).dens_t_rel.mean().round(2).to_string())
json.dump(dict(P2_units=int(p2.sum()), P2_n=int(len(p2)), P2_confirmed=bool(p2.all())), open(f"{RES}/P2.json", "w"), indent=1)
