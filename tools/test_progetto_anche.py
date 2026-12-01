
import sys, json, os, tempfile
sys.path.insert(0, "tools"); sys.argv = ["x"]
import importlib.util
spec = importlib.util.spec_from_file_location("pg", "tools/progetto.py"); pg = importlib.util.module_from_spec(spec); spec.loader.exec_module(pg)
c = pg.carica(); a4 = [a for a in pg.affermazioni(c) if a["id"] == "A4"][0]
m0 = json.load(open("results/misura.json"))
cases = {"both_hold": ({"valore": -3.0, "se": 0.1}, "regge"), "C_fails": ({"valore": 3.0, "se": 0.1}, "non regge"),
         "C_missing": (None, "incerta"), "C_uncertain": ({"valore": -1.66, "se": 1.06}, "incerta")}
for name, (cv, want) in cases.items():
    m = json.loads(json.dumps(m0)); m["affermazioni"]["A4"]["valore"] = -3.0; m["affermazioni"]["A4"]["se"] = 0.1
    if cv is None: m["affermazioni"]["A4"].pop("catena_C")
    else: m["affermazioni"]["A4"]["catena_C"] = cv
    f = tempfile.NamedTemporaryFile("w", suffix=".json", delete=False); json.dump(m, f); f.close()
    cc = dict(c, file_misura=f.name); got = pg.stato(cc, a4, pg.misure_oggi(cc)); os.unlink(f.name)
    print(("PASS" if got == want else "FAIL"), name, "got", got, "want", want)
# A senza 'anche' invariata
a5 = [a for a in pg.affermazioni(c) if a["id"] == "A5"][0]; print("PASS" if pg.stato(c, a5, pg.misure_oggi(c)) == "non regge" else "FAIL", "A5_unchanged")
a1 = [a for a in pg.affermazioni(c) if a["id"] == "A1"][0]; print("PASS" if pg.stato(c, a1, pg.misure_oggi(c)) == "regge" else "FAIL", "A1_unchanged")
