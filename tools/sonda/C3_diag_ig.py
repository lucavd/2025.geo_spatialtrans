"""tools/sonda/C3_diag_ig.py - C3, diagnostica descrittiva prima della regola: quota di immunoglobuline (simboli dal file di feature 10x di H2)
nel profilo linfoide del banale e nelle cellule linfoidi vere di V. Uso: .venv-b2c/bin/python -B tools/sonda/C3_diag_ig.py"""

import sys, os, numpy as np, pandas as pd, scipy.sparse as sp
sys.path.insert(0, os.path.expanduser("~/2025.geo_spatialtrans/tools")); import F3_3_common as L
G="/mnt/micron/geo_spatialtrans"; L.REF=G+"/S3_sonda/ref"
mk=pd.read_csv(L.REF+"/markers_L.csv"); types=sorted(mk.cell_type.unique())
import gzip
FD="/mnt/micron/geo_spatialtrans/data_lung/H2/visium/binned/binned_outputs/square_008um/filtered_feature_bc_matrix/features.tsv.gz"
SYM=dict(l.decode().split("\t")[:2] for l in gzip.open(FD))
IGS=lambda s: s.startswith(("IGH","IGK","IGL")) and not s.startswith(("IGHMBP","IGLON","IGFL","IGLL")) or s in ("JCHAIN",)
IG=lambda g: IGS(SYM.get(g,""))
for t in ["stroma","tumour"]:
    rows=[]; pooled=None
    z=np.load(G+"/S3_sonda/B/params_%s.npz"%t, allow_pickle=True); P=z["profiles"]; ptypes=list(z["types"]); pg=list(z["genes"])
    for k in range(1,6):
        d=G+"/S3_sonda/runs/V/H2_%s_%d"%(t,k); bins,genes,X=L.load_area(d); exp=np.load(d+"/exp_labels_expanded.npy")
        tl=pd.read_parquet(d+"/labels_transferred.parquet"); cts=pd.Series(tl.cell_type.to_numpy(),index=tl.label.to_numpy())
        ids=np.unique(exp[exp>0]); pos=pd.Series(np.arange(len(ids)),index=ids); sel=exp>0
        I=sp.csr_matrix((np.ones(sel.sum()),(pos.reindex(exp[sel]).to_numpy(),np.flatnonzero(sel))),shape=(len(ids),len(bins)))
        C=(I@X).tocsr(); ct=cts.reindex(ids).to_numpy(); w=np.flatnonzero(ct=="Lymphoid"); Cl=C[w]
        ig=np.array([IG(g) for g in genes]); u=np.asarray(Cl.sum(1)).ravel(); igf=np.asarray(Cl[:,ig].sum(1)).ravel()/np.maximum(u,1)
        rows.append(pd.DataFrame(dict(k=k,umi=u,igf=igf)))
        s=np.asarray(Cl.sum(0)).ravel(); pooled=s if pooled is None else pooled+s
    D=pd.concat(rows); D=D[D.umi>=20]
    jl=ptypes.index("Lymphoid"); gl=np.array(pg)
    igP=np.array([IG(g) for g in gl]); print("\n"+t, "| profilo del banale (params): quota Ig nel profilo linfoide = %.3f"%P[jl][igP].sum())
    top=np.argsort(-P[jl])[:8]; print("  geni piu' alti del profilo linfoide:", ", ".join("%s %.3f"%(SYM.get(gl[i],gl[i]),P[jl][i]) for i in top))
    hi=D.igf>0.3
    print("  cellule linfoidi vere: n=%d, quota con Ig>30%%: %.3f; UMI mediani Ig-alte %.0f, Ig-basse %.0f"%(len(D),hi.mean(),D.umi[hi].median(),D.umi[~hi].median()))
    print("  quota degli UMI linfoidi totali dalle cellule Ig-alte: %.3f"%(D.umi[hi].sum()/D.umi.sum()))
    print("  istogramma della quota Ig per cellula (bordi 0,.05,.1,.3,.5,.7,1):", np.histogram(D.igf,[0,.05,.1,.3,.5,.7,1.01])[0].tolist())
