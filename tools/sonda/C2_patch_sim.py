"""tools/sonda/C2_patch_sim.py - C2: aggiunge a S4_sim_arms.simulate l'argomento cell_profile (assente = percorso invariato). Una volta sola."""
p = "tools/sonda/S4_sim_arms.py"; s = open(p).read()
if "cell_profile" in s: print("already patched"); raise SystemExit(0)
a = "type_source=None, bin_weight=None, keep_out=None):"
b = "type_source=None, bin_weight=None, keep_out=None, cell_profile=None):"
c0 = "                ww = w[c0:c0 + 200]; Gm = rng.multinomial(ncnt[ww], P[t]); ci, gi = np.nonzero(Gm); mm = Gm[ci, gi]\n                cc = np.repeat(ww[ci], mm); cc_all.append(cc); gi_all.append(np.repeat(gi, mm))"
c1 = ("                ww = w[c0:c0 + 200]; Gm = rng.multinomial(ncnt[ww], P[t]); ci, gi = np.nonzero(Gm); mm = Gm[ci, gi]\n"
      "                cc = np.repeat(ww[ci], mm); cc_all.append(cc)\n"
      "                if cell_profile is None: gi_all.append(np.repeat(gi, mm))\n"
      "                else:                                                    # C2: geni da un profilo per cellula, flusso separato; stesse\n"
      "                    g2 = np.asarray(cell_profile(ww, t, ncnt[ww]), np.int64); assert len(g2) == len(cc); gi_all.append(g2)  # cellule e quadratini")
d0 = "    nb = len(x); tb = np.flatnonzero(in_tissue); ids, cxy, pos = real_cells(x, y, lab_v)"
d1 = d0 + "\n    if cell_profile is not None: assert spec[\"prof\"] == \"B\""
for o, n in ((a, b), (c0, c1), (d0, d1)):
    assert s.count(o) == 1, o[:60]; s = s.replace(o, n)
s = s.replace("Bracci: Y (typ V)", "C2: cell_profile(ww, t, n) -> geni per trascritto delle cellule ww (ordine di ww, n ciascuna), solo con prof B; assente = invariato.\nBracci: Y (typ V)")
open(p, "w").write(s); print("patched")
