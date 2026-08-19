#!/usr/bin/env python3
"""Stage-2 analysis: prescribed-heat cycling engine (NOTES.md §7.4).

Reads the OpenFOAM cycle case's probes + per-assembly wall forces and
reports, for the folded (both-apertures-aft) J-1:

  * cycle frequency and chamber p_min/p_max  -> vs quasi-1D
  * CFD-truth thrust from wall-pressure integration with the fold
    map: real +X (forward) = +x_duct on the forward assembly
    (inlet pipe, chamber, cone, forward leg + inlet flange) and
    -x_duct on the return assembly (return leg + exit flange).
    The U-bend's unwrapped-frame axial force is reported as an
    uncertainty band (its real orientation is the fold itself).
  * mean breathing (far-field mass fluxes)

All wedge-slice quantities are scaled by 360/4 = 90 to full annulus.

Usage:  python3 openfoam/analyze_cycle.py [--case ~/pulsejet-of/cycle]
            [--ncyc 8]
"""
import argparse
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from compare_ringdown import peaks                            # noqa: E402

WEDGE = 90.0


def read_dat(path, ncol=None):
    """OpenFOAM .dat with (vector) columns -> (t, array)."""
    t, rows = [], []
    for line in open(path):
        if line.startswith("#"):
            continue
        v = [float(x) for x in re.split(r"[\s()]+", line.strip()) if x]
        t.append(v[0])
        rows.append(v[1:] if ncol is None else v[1:1 + ncol])
    return np.array(t), np.array(rows)


def latest_fo_dir(case, fo):
    d = os.path.join(case, "postProcessing", fo)
    times = sorted(os.listdir(d), key=float)
    return os.path.join(d, times[0])          # times[0] = full history


def mean_last_cycles(t, y, T, ncyc):
    t1 = t[-1]
    t0 = t1 - ncyc * T
    m = t >= t0
    return float(np.trapezoid(y[m], t[m]) / (t[m][-1] - t[m][0]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", default=os.path.expanduser(
        "~/pulsejet-of/cycle"))
    ap.add_argument("--ncyc", type=int, default=8)
    ap.add_argument("--f-forced", type=float, default=79.26)
    a = ap.parse_args()

    # ---- chamber pressure: frequency + amplitude ----
    tp, pp = read_dat(os.path.join(latest_fo_dir(a.case, "probes"), "p"))
    p_ch = pp[:, 0]
    T = 1.0 / a.f_forced
    sel = tp >= tp[-1] - a.ncyc * T
    pk = peaks(tp[sel], p_ch[sel])
    f_resp = max(pk, key=lambda x: x[1])[0] if pk else float("nan")
    p_min = p_ch[sel].min() / 101325.0
    p_max = p_ch[sel].max() / 101325.0
    print(f"chamber:  f_response={f_resp:6.1f} Hz (forcing "
          f"{a.f_forced:.2f})  p=[{p_min:.2f},{p_max:.2f}]·p0")
    for f, amp in pk[:5]:
        print(f"   peak {f:6.1f} Hz  ({amp:.2f})")

    # ---- wall forces, fold map ----
    F = {}
    for fo in ("forcesFwd", "forcesBend", "forcesRet", "forcesBaffles"):
        tf, ff = read_dat(os.path.join(latest_fo_dir(a.case, fo),
                                       "force.dat"))
        fx = ff[:, 0] * WEDGE                 # total (pressure+viscous) x
        F[fo] = (tf, fx)
        print(f"{fo:14s}: <Fx>={mean_last_cycles(tf, fx, T, a.ncyc):8.1f} N"
              f"  (osc ±{np.std(fx[tf >= tf[-1] - a.ncyc * T]):.0f})")

    fwd = mean_last_cycles(*F["forcesFwd"], T, a.ncyc)
    bend = mean_last_cycles(*F["forcesBend"], T, a.ncyc)
    ret = mean_last_cycles(*F["forcesRet"], T, a.ncyc)
    baf = mean_last_cycles(*F["forcesBaffles"], T, a.ncyc)
    thrust = fwd - ret
    print(f"\nfolded-engine thrust (wall integration, +forward):")
    print(f"   F = Fx(fwd) - Fx(ret) = {fwd:.1f} - ({ret:.1f}) "
          f"= {thrust:.1f} N")
    print(f"   U-bend unwrapped Fx = {bend:.1f} N (fold-orientation "
          f"uncertainty band)")
    print(f"   far-baffle Fx = {baf:.1f} N (plenum artefact, should be "
          f"small)")

    # ---- breathing ----
    for fo, label in (("massIn", "inlet-side"), ("massOut", "exit-side")):
        tm, mm = read_dat(os.path.join(latest_fo_dir(a.case, fo),
                                       "surfaceFieldValue.dat"))
        mdot = mm[:, 0] * WEDGE
        print(f"{label:10s} far-field <mdot> = "
              f"{mean_last_cycles(tm, mdot, T, a.ncyc) * 1e3:7.1f} g/s")

    print(f"\nquasi-1D reference (De=0.080, q_boost=2, 4 ms): "
          f"F_jet=207.9 N, f=79.3 Hz, p=[0.77,2.13]")


if __name__ == "__main__":
    main()
