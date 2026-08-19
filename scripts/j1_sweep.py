#!/usr/bin/env python3
"""Wave Engine J-1 combination sweep + stability map (NOTES.md §7.3).

The §7.2 one-at-a-time study found the design razor-edged: inlet
De 0.070->0.080 reaches the claimed thrust band, but most other
+-15-25%% changes flip the cycle to a ~175 Hz mode or kill it.  This
sweep crosses the four levers that mattered -- inlet diameter De,
exit diameter, combustion intensity q_boost, burn window tau_g --
to map the stable-fundamental region around the De=0.080 sweet spot
instead of probing one axis at a time.

Grid (static, no resonator, 93 cases):
    De      0.065 / 0.070 / 0.075 / 0.080 / 0.085
    exit_d  0.114 / 0.128
    q_boost 1.5 / 2.0 / 2.5
    tau_g   3 / 4 / 5 ms
plus a De refinement 0.0825 / 0.0875 / 0.090 at the §7.1 combustion
point (q_boost=2, 4 ms, exit 0.114) to find where the De gain ends.

Each case is classified:
    fund   70-115 Hz fundamental holds (BAND if also 178-236 N)
    flip   f > 140 Hz -- the parasitic higher mode took over
    odd    oscillating but off both bands
    dead   no usable cycle / negligible thrust

Usage:
    python3 scripts/j1_sweep.py --jobs 14
    python3 scripts/j1_sweep.py --jobs 14 --out sweep.csv

Prints per-(q_boost, tau_g) De x exit maps plus the full table;
--out also writes every case as CSV.  Reference results: NOTES §7.3.
"""
import argparse
import csv
import itertools
import multiprocessing as mp
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from pulsejet import presets                                  # noqa: E402
from pulsejet.quasi1d import q1d_from_config, performance     # noqa: E402
from j1_study import segs_mod                                 # noqa: E402

OPTS = {"dx": 0.005, "t_end": 0.25}

DE = [0.065, 0.070, 0.075, 0.080, 0.085]
EXIT = [0.114, 0.128]
BOOST = [1.5, 2.0, 2.5]
BT = [0.003, 0.004, 0.005]
DE_FINE = [0.0825, 0.0875, 0.090]     # refinement at B=2, 4 ms, exit .114


def build_grid():
    cases = [dict(De=de, exit_d=ex, boost=b, bt=bt)
             for de, ex, b, bt in itertools.product(DE, EXIT, BOOST, BT)]
    cases += [dict(De=de, exit_d=0.114, boost=2.0, bt=0.004)
              for de in DE_FINE]
    return cases


def classify(p):
    if not p or p.get("F_N", 0.0) < 5.0:
        return "dead"
    f = p["f_Hz"]
    if 70.0 <= f <= 115.0:
        return "BAND" if 178.0 <= p["F_N"] <= 236.0 else "fund"
    if f > 140.0:
        return "flip"
    return "odd"


def run_case(c):
    cfg = presets.wave_j1()
    cfg.q1d_segments = segs_mod(exit_d=c["exit_d"], De=c["De"])
    eng = q1d_from_config(cfg, dx=OPTS["dx"], q_boost=c["boost"],
                          burn_time_s=c["bt"])
    try:
        rec = eng.run(t_end=OPTS["t_end"])
        p = performance(rec, cfg.fuel.lam_c, cfg.fuel.L0)
    except (FloatingPointError, ValueError, RuntimeError):
        p = {}                        # solver blow-up = dead corner
    out = dict(c)
    out["cls"] = classify(p)
    for k in ("f_Hz", "F_N", "F_exhaust_N", "F_inlet_N", "Mf_kg_h",
              "TSFC_kg_daNh", "p_min", "p_max"):
        out[k] = p.get(k, float("nan")) if p else float("nan")
    return out


CELL = {"BAND": "#", "fund": "o", "flip": "x", "odd": "?", "dead": "."}


def print_maps(rows):
    """De x exit_d stability map for each (q_boost, tau_g) slice.
    Cell: class mark + headline thrust [N]."""
    print("\nlegend: # = fundamental AND 178-236 N band   o = fundamental"
          "\n        x = mode flip (>140 Hz)   ? = off-band   . = dead\n")
    for b, bt in itertools.product(BOOST, BT):
        sl = [r for r in rows if r["boost"] == b and r["bt"] == bt
              and r["De"] in DE]
        if not sl:
            continue
        print(f"q_boost={b:.2g}, tau_g={1e3 * bt:.0f} ms")
        print("  De \\ exit " + "".join(f"{e:>12.3f}" for e in EXIT))
        for de in DE:
            cells = []
            for ex in EXIT:
                r = next(x for x in sl
                         if x["De"] == de and x["exit_d"] == ex)
                cells.append(f"{CELL[r['cls']]} {r['F_N']:6.1f}N"
                             if r["cls"] != "dead" else ".      -")
            print(f"    {de:.4f}  " + "  ".join(f"{c:>10}" for c in cells))
        print()


def print_table(rows):
    print("all cases:")
    for r in rows:
        base = (f"De={r['De']:.4f} ex={r['exit_d']:.3f} "
                f"b={r['boost']:.2g} bt={1e3 * r['bt']:.0f}ms  "
                f"[{r['cls']:>4}]")
        if r["cls"] == "dead":
            print(base)
        else:
            print(base + f" f={r['f_Hz']:6.1f} F={r['F_N']:6.1f} "
                  f"TSFC={r['TSFC_kg_daNh']:5.2f} "
                  f"p=[{r['p_min']:.2f},{r['p_max']:.2f}]")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--dx", type=float, default=0.005)
    ap.add_argument("--t-end", type=float, default=0.25)
    ap.add_argument("--out", help="also write full results as CSV")
    a = ap.parse_args()
    OPTS["dx"], OPTS["t_end"] = a.dx, a.t_end

    cases = build_grid()
    print(f"{len(cases)} cases, {a.jobs} in parallel "
          f"(dx={a.dx}, t_end={a.t_end})", flush=True)
    if a.jobs > 1:
        with mp.Pool(a.jobs) as pool:
            rows = pool.map(run_case, cases)
    else:
        rows = [run_case(c) for c in cases]

    print_maps(rows)
    fine = [r for r in rows if r["De"] in DE_FINE]
    if fine:
        print("De refinement (q_boost=2, 4 ms, exit 0.114):")
        for r in fine:
            print(f"  De={r['De']:.4f}  [{r['cls']:>4}]  "
                  f"f={r['f_Hz']:6.1f} F={r['F_N']:6.1f} "
                  f"TSFC={r['TSFC_kg_daNh']:5.2f}")
        print()
    print_table(rows)

    if a.out:
        with open(a.out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print(f"\nwrote {a.out}")


if __name__ == "__main__":
    main()
