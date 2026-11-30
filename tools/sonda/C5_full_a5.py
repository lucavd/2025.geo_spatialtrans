"""tools/sonda/C5_full_a5.py - costruzione 5, parte 2, F3: tools/sonda/C5_A5.py (invariato) sul Ysub rigenerato. C5_A5.my() legge i percorsi di C3
dall'attributo di modulo C3 (runs/Ysub, A5/Ysub, params): qui C3 = $C5F_ROOT e OUT = $C5F_ROOT/A5c5; nient'altro cambia.
Prima: bin2cell (tools/sonda/S8_b2c.py) ed ENACT (tools/sonda/C3_A5.py unit, C3_ROOT = $C5F_ROOT) in $C5F_ROOT/A5/Ysub/<unita'>.
Uso: .venv-enact/bin/python -B tools/sonda/C5_full_a5.py unit <unita'_k0>"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import C5_full_common as F, C5_A5 as X
X.C3 = F.ROOT; X.OUT = f"{F.ROOT}/A5c5"
if __name__ == "__main__" and sys.argv[1] == "unit":
    print(X.run_unit("Ysub", sys.argv[2]))
