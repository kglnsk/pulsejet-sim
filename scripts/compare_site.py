#!/usr/bin/env python3
"""Cross-check this simulator against the authors' own web implementation
(pulsejet-sim.com).

validation/ holds, for each of the site's default engines, the exact
parameter payload its UI sends to the calculation server
(params_*.json), the server's final results (ref_*_final.json) and its
last-cycle traces (ref_*_lastcycle.csv), captured 2026-08 by replaying
the UI's WebSocket request.  The *_site presets mirror those parameters;
this script reruns them here and prints both sets side by side.

Usage:  python3 scripts/compare_site.py [--plot out.png]
"""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from pulsejet import presets                                  # noqa: E402
from pulsejet.engine import simulate                          # noqa: E402

ROOT = os.path.join(os.path.dirname(__file__), "..", "validation")

# (label, preset factory, ref file, gamma0*p0*Fa for Ren conversion)
CASES = [
    ("argus", presets.argus_site, "ref_argus_final.json"),
    ("small", presets.small_valved_site, "ref_small_valved_final.json"),
    ("pj32", presets.solar_pj32_site, "ref_solar_pj32_final.json"),
    ("valveless", presets.valveless_site, "ref_valveless_final.json"),
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--plot", default=None,
                    help="save an Argus one-cycle overlay to this PNG")
    args = ap.parse_args()

    rows = []
    for label, factory, ref_file in CASES:
        ref = json.load(open(os.path.join(ROOT, ref_file)))
        cfg = factory()
        cfg.options.record = bool(args.plot) and label == "argus"
        res = simulate([cfg])
        sm = res.summary

        def g(k):
            return float(np.asarray(sm[k]).reshape(-1)[0])
        mine = {"f": g("f_Hz"), "F": g("thrust_N"), "Me": g("Me_kg_s"),
                "TSFC": g("TSFC_kg_daNh"), "Fs": g("Fs_m_s"),
                "p_min": g("p_min"), "p_max": g("p_max"), "Tw": g("Tw_K")}
        site = {"f": ref["fc"], "F": ref["Ren"], "Me": ref["Gv"],
                "TSFC": ref["Cyd"], "Fs": ref["Ryd"],
                "p_min": ref["рminp0"], "p_max": ref["рmaxp0"],
                "Tw": ref["Tw"]}
        rows.append((label, mine, site))
        if cfg.options.record and args.plot:
            _plot(res, args.plot)

    hdr = f"{'':10s}" + "".join(f"{k:>9s}" for k in
                                ("f_Hz", "F_N", "Me", "TSFC", "Fs",
                                 "p_min", "p_max", "Tw_K"))
    print(hdr)
    for label, mine, site in rows:
        for tag, d in (("this", mine), ("site", site)):
            print(f"{label:>6s}/{tag:4s}"
                  f"{d['f']:9.1f}{d['F']:9.1f}{d['Me']:9.3f}"
                  f"{d['TSFC']:9.2f}{d['Fs']:9.0f}"
                  f"{d['p_min']:9.3f}{d['p_max']:9.3f}{d['Tw']:9.0f}")
        dev = max(abs(mine[k] / site[k] - 1.0)
                  for k in ("f", "F", "Me", "Fs") if site[k])
        print(f"{'':10s}max deviation (f,F,Me,Fs): {100*dev:.0f}%")


def _plot(res, path):
    import csv as _csv
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    se = res.series
    t = np.asarray(se["t"])
    a0, L = 340.3, 3.045
    f = float(np.asarray(res.summary["f_Hz"]).reshape(-1)[0])
    tc = a0 / (L * f)
    m = t > t[-1] - tc * 1.02
    tm = t[m] - t[m][0]

    rows = list(_csv.DictReader(
        open(os.path.join(ROOT, "ref_argus_lastcycle.csv"))))
    rt = np.array([float(r["timeOne_ms"]) for r in rows]) * a0 / L / 1000
    fig, axes = plt.subplots(2, 2, figsize=(12, 7), sharex=True)
    for ax, key, ref_key, name in (
            (axes[0, 0], "p", "pp", "p/p0"),
            (axes[0, 1], "T", "tt", "T/T0"),
            (axes[1, 0], "va", "vv", "va/a0"),
            (axes[1, 1], "dme", "dMej", "dme")):
        ax.plot(tm, se[key][m.nonzero()[0], 0], "b-", label="this impl.")
        ax.plot(rt, [float(r[ref_key]) for r in rows], "r-",
                label="pulsejet-sim.com")
        ax.set_title(name)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
    fig.suptitle("Argus As 014, converged cycle")
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    print(f"plot -> {path}")


if __name__ == "__main__":
    main()
