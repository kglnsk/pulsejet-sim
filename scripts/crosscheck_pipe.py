#!/usr/bin/env python3
"""Cross-check the 0-D piston-analogy pipe model against the independent
1-D finite-difference gas-dynamic model (reproduces paper 1, Figs. 4-5 and
Table 1: ~5 % deviation at f=0.29, growing to ~20 % at f=0.58).

Usage: python3 scripts/crosscheck_pipe.py [--plot out.png]
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from pulsejet import onedim                                  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--plot", default=None)
    args = ap.parse_args()

    print("Sinusoidal inlet pressure p0 = 1.15 - 0.15·cos(2πft), one period")
    print(f"{'f':>6} {'peak dev':>10} {'integral dev':>13} {'max dev':>9}")
    data = {}
    for f in (0.29, 0.58):
        da, di, d = onedim.crosscheck(f_osc=f)
        data[f] = d
        print(f"{f:6.2f} {da:10.1%} {di:13.1%} {d['dev_max']:9.1%}")
    print("(paper 1, Table 1: ~5 % at f=0.29; up to ~20 % at f=0.58)")

    if args.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, axes = plt.subplots(1, 2, figsize=(11, 4))
        for ax, f in zip(axes, (0.29, 0.58)):
            d = data[f]
            o, p = d["oned"], d["piston"]
            ax.plot(o["t"], o["v_mid"], label="1-D model (mid-pipe)")
            ax.plot(p["t"], p["va"], label="piston model")
            ax.plot(p["t"], p["p"] - 1.0, "--", alpha=.5, label="Δp")
            ax.set_title(f"f = {f}")
            ax.set_xlabel("t·a0/L"); ax.grid(alpha=.3); ax.legend()
        fig.tight_layout()
        fig.savefig(args.plot, dpi=130)
        print(f"plot -> {args.plot}")


if __name__ == "__main__":
    main()
