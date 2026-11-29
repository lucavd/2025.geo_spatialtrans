"""tools/sonda/C4_patch_sim.py - C4 (docs/costruzione/REGOLA_C4.md): in S4_sim_arms.simulate i pesi per anello (bin_weight, C1) valgono anche con
la geometria vera (geo V). Si toglie solo la condizione geo == B dall'asserzione; il percorso con geo B resta identico. Una volta sola."""
p = "tools/sonda/S4_sim_arms.py"; s = open(p).read()
o = '        assert spec["geo"] == "B" and spec["dens"] == "B" and spec["prof"] == "B"\n        wtb = np.asarray(bin_weight('
n = '        assert spec["dens"] == "B" and spec["prof"] == "B"                     # C4: anche con geo V\n        wtb = np.asarray(bin_weight('
if n in s: print("already patched"); raise SystemExit(0)
assert s.count(o) == 1, "pattern"; s = s.replace(o, n)
s = s.replace("C3: cell_scale(ctype)", "C4: bin_weight anche con geo V (nuclei veri di un'area sorgente, tools/sonda/C4_sim_geo.py).\nC3: cell_scale(ctype)", 1)
open(p, "w").write(s); print("patched")
