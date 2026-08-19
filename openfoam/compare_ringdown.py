#!/usr/bin/env python3
"""Stage-1 comparison: cold acoustic ring-down, quasi-1D vs OpenFOAM.

Runs the quasi-1D solver COLD (q_mass=0, ambient T, +5 kPa chamber
pulse — the exact counterpart of the CFD's setFields pulse) on the
wave-j1 duct WITH its end-correction segments, and compares the
chamber-pressure mode spectrum against the OpenFOAM wedge case
(openfoam/ringdown), where the physical duct radiates into plenums
and the end effect emerges from the simulation.  This isolates the
duct-acoustics + end-correction closure from everything else.

Usage:  python3 openfoam/compare_ringdown.py [--De 0.070]
            [--case openfoam/ringdown] [--t-end 0.6] [--dx 0.005]
"""
import argparse
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..",
                                "scripts"))
from pulsejet import presets                                  # noqa: E402
from pulsejet.quasi1d import q1d_from_config                  # noqa: E402


def peaks(t, p, fmax=600.0, rel=0.03):
    """FFT peak list [(f, amp_rel)] with parabolic sub-bin refinement."""
    dt = float(np.median(np.diff(t)))
    ts = np.arange(t[0], t[-1], dt)
    ps = np.interp(ts, t, p) - np.mean(np.interp(ts, t, p))
    sp = np.abs(np.fft.rfft(ps * np.hanning(len(ps))))
    fr = np.fft.rfftfreq(len(ps), dt)
    sp[(fr < 10.0) | (fr > fmax)] = 0.0
    out = []
    top = sp.max()
    for k in range(1, len(sp) - 1):
        if sp[k] > sp[k - 1] and sp[k] >= sp[k + 1] and sp[k] > rel * top:
            a, b, c = np.log(sp[k - 1] + 1e-30), np.log(sp[k] + 1e-30), \
                np.log(sp[k + 1] + 1e-30)
            d = 0.5 * (a - c) / (a - 2 * b + c) if (a - 2 * b + c) else 0.0
            out.append((float((k + np.clip(d, -.5, .5)) * (fr[1] - fr[0])),
                        float(sp[k] / top)))
    return out


def q1d_ringdown(De, dx, t_end):
    from j1_study import segs_mod
    cfg = presets.wave_j1()
    cfg.q1d_segments = segs_mod(De=De)
    eng = q1d_from_config(cfg, dx=dx)
    eng.q_mass = 0.0                    # inert: no heat release at all
    eng.Mf_s = None                     # no fuel bookkeeping
    eng.reset(T_init=288.15, p_init=101325.0 + 5000.0)
    rec = eng.run(t_end=t_end, record_from=0.0, forced_ign_until=0.0)
    return rec["t"], rec["p_ch"]


def read_probes(case):
    """postProcessing/probes/0/p -> (t, p[nprobe])."""
    path = os.path.join(case, "postProcessing", "probes", "0", "p")
    t, cols = [], []
    for line in open(path):
        if line.startswith("#"):
            continue
        v = [float(x) for x in re.split(r"\s+", line.strip()) if x]
        t.append(v[0])
        cols.append(v[1:])
    return np.array(t), np.array(cols)


def show(label, pk):
    print(f"{label}: " + "  ".join(f"{f:6.1f} Hz ({a:.2f})"
                                   for f, a in pk[:6]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--De", type=float, default=0.070)
    ap.add_argument("--case",
                    default=os.path.join(os.path.dirname(__file__),
                                         "ringdown"))
    ap.add_argument("--t-end", type=float, default=0.6)
    ap.add_argument("--dx", type=float, default=0.005)
    a = ap.parse_args()

    t, p = q1d_ringdown(a.De, a.dx, a.t_end)
    pk_q = peaks(t, p)
    show("quasi-1D  (chamber)", pk_q)

    try:
        tf, pf = read_probes(a.case)
    except FileNotFoundError:
        print(f"(no OpenFOAM probes yet in {a.case})")
        return
    names = ["chamber", "fwd-leg", "return "]
    pk_f = None
    for j in range(pf.shape[1]):
        pk = peaks(tf, pf[:, j])
        show(f"OpenFOAM ({names[j]})", pk)
        if j == 0:
            pk_f = pk
    if pk_q and pk_f:
        f1q = max(pk_q, key=lambda x: x[1])[0]
        f1f = max(pk_f, key=lambda x: x[1])[0]
        print(f"\nfundamental: quasi-1D {f1q:.1f} Hz, OpenFOAM {f1f:.1f} Hz"
              f"  ({100 * (f1q / f1f - 1):+.1f}%)")


if __name__ == "__main__":
    main()
