"""tools/sonda/S3_smoke_check.py - verifiche del check smoke di S3 (tools/sonda/S3_smoke.sh).
  <smoke_dir> [--init]  C-3: misure della catena ridotta (V e B) uguali entro 1e-9 al riferimento del dispositivo che TensorFlow vede
                        (GPU: results/sonda/S3/smoke_ref.json; CPU: results/sonda/S3/smoke_ref_cpu.json); --init scrive quello del dispositivo
  <smoke_dir> meter     metro: controlli C-1, C-2, C-4, C-5 passati e D identico (1e-9) a results/sonda/S3/D.json; results/misura.json presente
C10, 2026-12-07: StarDist gira su CPU (driver NVIDIA 595.99 contro librerie 595.112, nessun riavvio per decisione di Luca) e su CPU
la catena ridotta si scosta dal riferimento GPU di 2,648e-04 (solo SMOKE_V M1, M2, M3; codice della catena invariato dal 2026-12-02).
Il riferimento si sceglie dal dispositivo; la tolleranza 1e-9 non cambia; lo scarto CPU contro GPU e' scritto nel riferimento CPU (_vs_gpu)."""
import os, sys, json, subprocess, numpy as np
os.chdir(os.path.expanduser("~/2025.geo_spatialtrans")); S = sys.argv[1]; mode = sys.argv[2] if len(sys.argv) > 2 else ""
KEYS = ["M1", "M2", "M3", "M4", "M5", "M6", "n_cells", "n_typed", "n_nuc_blocks", "n_pairs", "umi_reg", "rctd_n_blocks", "rctd_n_run"]
ok = True
if mode != "meter":
    q = subprocess.run(["bash", "tools/py_stardist.sh", "-c", "import tensorflow as tf; print('NGPU', len(tf.config.list_physical_devices('GPU')))"],
                       capture_output=True, text=True)
    ngpu = [int(l.split()[1]) for l in q.stdout.splitlines() if l.startswith("NGPU")]
    if not ngpu: print("FAIL C-3 device: TensorFlow non risponde"); sys.exit(1)
    dev_name = "gpu" if ngpu[0] > 0 else "cpu"; REF = "results/sonda/S3/smoke_ref.json" if dev_name == "gpu" else "results/sonda/S3/smoke_ref_cpu.json"
    cur = {}
    for arm, u in (("SMOKE_V", "SMOKE_H2_tumour_1"), ("SMOKE_B", "SMOKE_H2_tumour_1_k0")):
        f = f"{S}/measures/{arm}/{u}.json"
        if not os.path.exists(f): print(f"FAIL chain: {f} missing"); sys.exit(1)
        r = [x for x in json.load(open(f)) if x["labels"] == "tl"][0]; cur[arm] = {k: r[k] for k in KEYS}
    print("ok   chain end to end", {a: {k: round(v, 4) for k, v in d.items() if k.startswith("M")} for a, d in cur.items()})
    if mode == "--init" or not os.path.exists(REF):
        out = dict(cur)
        if dev_name == "cpu":
            g = json.load(open("results/sonda/S3/smoke_ref.json"))
            out["_vs_gpu"] = {"max_rel_dev": max(abs(cur[a][k] - g[a][k]) / max(abs(g[a][k]), 1e-12) for a in cur for k in KEYS),
                              "keys": [f"{a}.{k}" for a in cur for k in KEYS if cur[a][k] != g[a][k]]}
        json.dump(out, open(REF, "w"), indent=1); print(f"init {REF} (StarDist on {dev_name})")
    else:
        ref = json.load(open(REF)); dev = max(abs(cur[a][k] - ref[a][k]) / max(abs(ref[a][k]), 1e-12) for a in cur for k in KEYS)
        if dev <= 1e-9: print(f"ok   C-3 chain identity ({dev_name} ref), max rel dev {dev:.2e}")
        else: print(f"FAIL C-3 chain identity ({dev_name} ref), max rel dev {dev:.3e}"); ok = False
else:
    DREF = os.environ.get("S3_DREF", "results/sonda/S3/D.json"); d = json.load(open(f"{S}/D.json")); r = json.load(open(DREF))  # S3b: S3_DREF
    for c in ("C1_synthetic", "C2_colon_identity", "C4_positive", "C5_negative"):
        p = d.get(c, {}).get("pass"); print(("ok  " if p else "FAIL"), c); ok &= bool(p)
    dev = max(abs(d["by"][g]["D"][k] - r["by"][g]["D"][k]) / max(abs(r["by"][g]["D"][k]), 1e-12) for g in r["by"] for k in r["by"][g]["D"])
    print(("ok  " if dev <= 1e-9 else "FAIL"), f"meter identity vs {DREF}, max rel dev {dev:.2e}"); ok &= dev <= 1e-9
    f = "results/misura.json" if os.path.exists("results/misura.json") else os.environ.get("S3_PROVV", "results/sonda/S3/misura_provvisoria.json")
    m = json.load(open(f)); print("ok  " if f == "results/misura.json" else "FAIL", f, "A1 = D(B) =", m["valore"], "se", m["se"]); ok &= f == "results/misura.json"
sys.exit(0 if ok else 1)
