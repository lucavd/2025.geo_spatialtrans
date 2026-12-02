"""tools/costruzione/C7_shift_stub.py - stub d'identita' del simulatore dello spostamento (stessa interfaccia di tools/costruzione/C7_shift.py):
copia in <dst_dir> i soli file d'uscita del simulatore di Ysub (C7_common.SIM_FILES, md5 controllato), nessun file della catena; --params,
--seed e --mode sono letti e registrati ma non usati. Serve solo alla prova a vuoto (braccio Ycopy).
Uso: .venv/bin/python -B tools/costruzione/C7_shift_stub.py apply <src_dir> <dst_dir> --params <params.json> --seed <int> --mode {shift_bg,bg,shift}"""
import os, sys, shutil, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import C7_common as C7
ap = argparse.ArgumentParser(); ap.add_argument("cmd", choices=["apply"]); ap.add_argument("src"); ap.add_argument("dst")
ap.add_argument("--params", required=True); ap.add_argument("--seed", type=int, required=True); ap.add_argument("--mode", choices=["shift_bg", "bg", "shift"], required=True)
a = ap.parse_args()
C7.check_dir(a.src); assert not os.path.exists(a.dst), a.dst
os.makedirs(C7.out(f"{a.dst}/x").rsplit("/", 1)[0], exist_ok=True)
for f in C7.SIM_FILES:
    s, d = f"{a.src}/{f}", f"{a.dst}/{f}"; shutil.copy2(s, d); assert C7.md5(s) == C7.md5(d), f
print("STUB copy", a.src, "->", a.dst, "seed", a.seed, "mode", a.mode, "params", a.params, len(C7.SIM_FILES), "file")
