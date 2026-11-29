"""tools/sonda/C3_diag_decomp.py - C3, diagnostica descrittiva prima della regola: scomposizione del divario di M-5 fra braccio e vero in
composizione dei tipi dei nuclei e accordo per tipo (da results/costruzione/C3/diag/confusion.csv). Uso: .venv/bin/python -B tools/sonda/C3_diag_decomp.py"""

import pandas as pd, numpy as np
cm = pd.read_csv("results/costruzione/C3/diag/confusion.csv")
for A in ["stroma","tumour"]:
    x = cm[cm.A==A]
    comp = x.groupby(["arm","nuc_type"]).share.sum().unstack(0).fillna(0)
    agr = x[x.nuc_type==x["first"]].groupby(["arm","nuc_type"]).share.sum().unstack(0).reindex(comp.index).fillna(0)
    cond = (agr/comp.replace(0,np.nan)).fillna(0)
    for a in ["Ynuc","Gm","Ycp","Ymix","AE"]:
        m_a=(comp[a]*cond[a]).sum(); m_v=(comp["V"]*cond["V"]).sum()
        mix=(comp["V"]*cond[a]).sum()   # accordo per tipo del braccio, composizione del vero
        print(A,a,"M5 arm %.3f V %.3f | arm cond x V comp %.3f | gap %.3f: composizione %.3f, accordo per tipo %.3f"%(m_a,m_v,mix,m_a-m_v,m_a-mix,mix-m_v))
    print(A,"accordo per tipo (V, Ynuc, Gm, Ycp):"); print(cond[["V","Ynuc","Gm","Ycp","AE"]].loc[comp["V"]>0.03].round(2).to_string())
