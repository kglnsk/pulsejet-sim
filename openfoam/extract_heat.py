#!/usr/bin/env python3
"""Extract the phase-averaged heat-release profile Q(phase) from a
quasi-1D wave-j1 limit cycle, for the Stage-2 prescribed-heat CFD run
(NOTES.md §7.4).  The CFD case replays this exact per-cycle energy
and pulse shape as a volumetric source in the chamber zone, so any
amplitude/thrust difference is attributable to gas dynamics, not
combustion.

Writes JSON: {f_Hz, period_s, E_cycle_J, phase[], Q_W[], meta}.

Usage:  python3 openfoam/extract_heat.py [--De 0.080] [--boost 2.0]
            [--bt 0.004] [--out openfoam/q_profile.json]
"""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..",
                                "scripts"))
from pulsejet import presets                                  # noqa: E402
from pulsejet.quasi1d import q1d_from_config, performance     # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--De", type=float, default=0.080)
    ap.add_argument("--boost", type=float, default=2.0)
    ap.add_argument("--bt", type=float, default=0.004)
    ap.add_argument("--dx", type=float, default=0.005)
    ap.add_argument("--t-end", type=float, default=0.25)
    ap.add_argument("--nbin", type=int, default=64)
    ap.add_argument("--out", default=os.path.join(
        os.path.dirname(__file__), "q_profile.json"))
    a = ap.parse_args()

    from j1_study import segs_mod
    cfg = presets.wave_j1()
    cfg.q1d_segments = segs_mod(De=a.De)
    eng = q1d_from_config(cfg, dx=a.dx, q_boost=a.boost,
                          burn_time_s=a.bt)
    rec = eng.run(t_end=a.t_end)
    p = performance(rec, cfg.fuel.lam_c, cfg.fuel.L0)
    f = p["f_Hz"]
    T = 1.0 / f
    t = rec["t"]
    Q = rec["burn"] * cfg.fuel.Hu * eng.eta      # W, actual released power

    # phase-average over whole cycles, phase 0 = chamber-pressure max
    ip = int(np.argmax(rec["p_ch"][: int(len(t) // 2)]))
    t0 = t[ip]
    ncyc = int((t[-1] - t0) / T)
    ph = ((t - t0) / T) % 1.0
    m = (t >= t0) & (t < t0 + ncyc * T)
    bins = np.linspace(0, 1, a.nbin + 1)
    idx = np.clip(np.digitize(ph[m], bins) - 1, 0, a.nbin - 1)
    Qb = np.zeros(a.nbin)
    for k in range(a.nbin):
        sel = idx == k
        Qb[k] = Q[m][sel].mean() if sel.any() else 0.0
    E_cyc = float(Qb.mean() * T)

    out = {
        "f_Hz": float(f), "period_s": float(T), "E_cycle_J": E_cyc,
        "P_mean_W": float(Qb.mean()),
        "phase": [float(x) for x in 0.5 * (bins[:-1] + bins[1:])],
        "Q_W": [float(x) for x in Qb],
        "meta": {"De": a.De, "q_boost": a.boost, "burn_time_s": a.bt,
                 "dx": a.dx, "t_end": a.t_end, "ncyc_avg": ncyc,
                 "F_N": p["F_N"], "TSFC": p["TSFC_kg_daNh"],
                 "p_min": p["p_min"], "p_max": p["p_max"],
                 "phase0": "chamber-pressure maximum"},
    }
    with open(a.out, "w") as fh:
        json.dump(out, fh, indent=1)
    print(f"f={f:.1f} Hz  E_cycle={E_cyc:.1f} J  <Q>={Qb.mean()/1e3:.1f} kW"
          f"  peak Q={Qb.max()/1e3:.1f} kW  ({ncyc} cycles) -> {a.out}")


if __name__ == "__main__":
    main()
