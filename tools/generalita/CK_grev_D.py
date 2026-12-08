# tools/generalita/CK_grev_D.py - script del sotto-agente senza storia di G-REV (C13, REGOLA_C11 «Cancelli»), copiato tale e quale; legge solo area_values_L.csv e h_L.csv
#!/usr/bin/env python3
"""Independent recomputation of the distance D from area_values_<X>.csv and h_<X>.csv.

Usage: grev_D.py <data_dir> [out_csv]
  data_dir contains exactly one area_values_*.csv (not *_VTPB*) and one h_*.csv,
  or pass them explicitly with --area FILE --h FILE.

D(a) = sign(m) * sqrt(|m|),  m = mean over cells (compartment A x measure j) of
  q = (mean(d)^2 - var(d, ddof=1)/n) / h(A, "M-j")^2,
  d_i = X_a(i) - X_V(i), areas paired by index i (trailing integer of `unit`).
M4 cell is dropped when the mean of M4 over the V areas is >= 0.99.
"""
import argparse
import glob
import os
import re
import sys

import numpy as np
import pandas as pd

MEASURES = ["M1", "M2", "M3", "M4", "M5", "M6"]
ARMS_OUT = ["T", "P", "B", "B0", "B1", "Yreg", "Ysub"]
DELTAS = [("Yreg", "B"), ("Ysub", "B"), ("Ysub", "Yreg"), ("P", "T"),
          ("B0", "B1"), ("B", "T"), ("Yreg", "T")]
M4_LIMIT = 0.99

warnings = []


def warn(msg):
    warnings.append(msg)
    print("WARNING: " + msg, file=sys.stderr)


def find_one(data_dir, pattern, exclude=None):
    hits = sorted(glob.glob(os.path.join(data_dir, pattern)))
    if exclude:
        hits = [h for h in hits if exclude not in os.path.basename(h)]
    if len(hits) != 1:
        sys.exit(f"expected one file {pattern} in {data_dir}, found {hits}")
    return hits[0]


def area_index(unit):
    m = re.search(r"_(\d+)$", str(unit))
    if m is None:
        sys.exit(f"cannot parse area index from unit {unit!r}")
    return int(m.group(1))


def arm_rows(av, arm):
    """Rows of the derived arm (B0/B1 are seed subsets of B)."""
    if arm == "B0":
        return av[(av["arm"] == "B") & (av["k"] == "0")]
    if arm == "B1":
        return av[(av["arm"] == "B") & (av["k"] == "1")]
    return av[av["arm"] == arm]


def area_means(rows, comp):
    sub = rows[rows["A"] == comp]
    return sub.groupby("area")[MEASURES].mean().sort_index()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("data_dir")
    ap.add_argument("out_csv", nargs="?", default=None)
    ap.add_argument("--area", default=None)
    ap.add_argument("--h", default=None)
    args = ap.parse_args()

    area_file = args.area or find_one(args.data_dir, "area_values_*.csv", exclude="VTPB")
    h_file = args.h or find_one(args.data_dir, "h_*.csv")
    out_csv = args.out_csv or os.path.join(os.path.dirname(os.path.abspath(__file__)), "grev_values.csv")
    print(f"area file: {area_file}")
    print(f"h file:    {h_file}")

    av = pd.read_csv(area_file, dtype={"k": str, "arm": str, "A": str, "unit": str})
    av["k"] = av["k"].str.strip()
    av["area"] = av["unit"].map(area_index)
    hh = pd.read_csv(h_file, dtype={"A": str, "measure": str})

    # --- table checks -------------------------------------------------------
    print("rows per arm:", av.groupby("arm").size().to_dict())
    print("rows per arm x k:", av.groupby(["arm", "k"]).size().to_dict())
    print("compartments:", sorted(av["A"].unique()))
    if av[MEASURES].isna().any().any():
        warn("missing values in M1..M6: " + str(av[MEASURES].isna().sum().to_dict()))
    for _, r in av.iterrows():
        if str(r["A"]) not in str(r["unit"]):
            warn(f"unit {r['unit']} does not contain compartment {r['A']}")
    dup = hh.duplicated(["A", "measure"], keep="first")
    if dup.any():
        warn("duplicated (A, measure) in h file, first row kept: "
             + str(hh.loc[hh.duplicated(["A", "measure"], keep=False), ["A", "measure", "h"]].values.tolist()))
    hh = hh[~dup]
    hmap = {(a, m): float(h) for a, m, h in zip(hh["A"], hh["measure"], hh["h"])}
    # duplicated area rows within a (arm, k, A, area) cell
    dd = av.duplicated(["arm", "k", "A", "area"], keep=False)
    if dd.any():
        warn("duplicated (arm, k, A, area) rows: " + str(av.loc[dd, ["arm", "k", "A", "unit"]].values.tolist()))

    comps = sorted(av["A"].unique())
    v_rows = av[av["arm"] == "V"]

    # --- M4 exclusion, per compartment ---------------------------------------
    m4_excl = {}
    for c in comps:
        vm4 = area_means(v_rows, c)["M4"].mean()
        m4_excl[c] = bool(vm4 >= M4_LIMIT)
        print(f"V mean of M4 over areas [{c}] = {vm4:.17g} -> M4 excluded: {m4_excl[c]}")
    pooled = v_rows["M4"].mean()
    if len(comps) > 1 and len(set(m4_excl.values())) > 1:
        warn(f"M4 rule differs across compartments (pooled V mean {pooled:.17g}); per-compartment rule applied")

    # --- cells q ------------------------------------------------------------
    results = {}
    for arm in ARMS_OUT:
        rows = arm_rows(av, arm)
        if rows.empty:
            warn(f"arm {arm} has no rows")
            results[arm] = np.nan
            continue
        qs = []
        for c in comps:
            xv = area_means(v_rows, c)
            xa = area_means(rows, c)
            if list(xa.index) != list(xv.index):
                warn(f"arm {arm} compartment {c}: area indices {list(xa.index)} != V {list(xv.index)}")
            common = xv.index.intersection(xa.index)
            n = len(common)
            if n != 5:
                warn(f"arm {arm} compartment {c}: n = {n} areas (expected 5)")
            for j, mcol in enumerate(MEASURES, start=1):
                if mcol == "M4" and m4_excl[c]:
                    continue
                key = (c, f"M-{j}")
                if key not in hmap:
                    warn(f"no h for {key}; cell skipped")
                    continue
                d = (xa.loc[common, mcol] - xv.loc[common, mcol]).to_numpy(dtype=float)
                q = (d.mean() ** 2 - d.var(ddof=1) / n) / hmap[key] ** 2
                qs.append(q)
        m = float(np.mean(qs))
        results[arm] = float(np.sign(m) * np.sqrt(abs(m)))
        print(f"arm {arm}: {len(rows)} rows, {len(qs)} cells, m = {m:.17g}")

    out = [(f"D_{a}", results[a]) for a in ARMS_OUT]
    out += [(f"delta_{a}-{b}", results[a] - results[b]) for a, b in DELTAS]
    df = pd.DataFrame(out, columns=["quantity", "value"])
    df.to_csv(out_csv, index=False, float_format="%.17g")
    print(f"written {out_csv}")
    print(df.to_string(index=False, float_format=lambda x: f"{x:.17g}"))
    if warnings:
        print(f"{len(warnings)} warning(s)")


if __name__ == "__main__":
    main()
