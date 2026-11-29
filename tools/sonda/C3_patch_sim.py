"""tools/sonda/C3_patch_sim.py - C3: aggiunge a S4_sim_arms.simulate l'argomento cell_scale (assente = percorso invariato). Una volta sola.
cell_scale(ctype) -> fattore > 0 per cellula; moltiplica il peso della cellula nell'estrazione del numero dei suoi UMI, con totale atteso invariato;
la ripartizione degli UMI fra i quadratini della cellula resta quella di C1."""
p = "tools/sonda/S4_sim_arms.py"; s = open(p).read()
if "cell_scale" in s: print("already patched"); raise SystemExit(0)
a = "keep_out=None, cell_profile=None):"
b = "keep_out=None, cell_profile=None, cell_scale=None):"
c0 = "    if spec[\"dens\"] == \"B\" and wtb is not None:\n        ncnt = rng.poisson(par[\"rho_per_bin\"] * (Wc / wtb.mean()))"
c1 = ("    if cell_scale is not None:                                           # C3: densita' di RNA per cellula, totale atteso invariato\n"
      "        assert wtb is not None; sc_c = np.asarray(cell_scale(ctype), float); assert sc_c.shape == (n,) and bool((sc_c > 0).all())\n"
      "        Ws = Wc * sc_c; Ws = Ws * (Wc.sum() / Ws.sum())\n"
      "        if keep_out is not None: keep_out[\"scale\"] = sc_c\n"
      "    if spec[\"dens\"] == \"B\" and wtb is not None:\n"
      "        ncnt = rng.poisson(par[\"rho_per_bin\"] * ((Wc if cell_scale is None else Ws) / wtb.mean()))")
for o, n in ((a, b), (c0, c1)):
    assert s.count(o) == 1, o[:60]; s = s.replace(o, n)
s = s.replace("C2: cell_profile(ww, t, n)", "C3: cell_scale(ctype) -> fattore per cellula sul numero dei suoi UMI (totale atteso invariato); assente = invariato.\nC2: cell_profile(ww, t, n)", 1)
open(p, "w").write(s); print("patched")
