#!/usr/bin/env python3
"""Run a single engine preset and print the summary (optionally plot).

Usage:
    python3 scripts/run_preset.py [preset] [--tau X] [--time T] [--plot out.png]
    presets: small-valved (default) | argus | pj32 | small-valveless
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from pulsejet import presets, simulate                       # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("preset", nargs="?", default="small-valved",
                    choices=sorted(presets.PRESETS))
    ap.add_argument("--tau", type=float, default=None,
                    help="ignition-delay coefficient tau_coeff")
    ap.add_argument("--time", type=float, default=40.0,
                    help="dimensionless simulation time limit")
    ap.add_argument("--cycles", type=int, default=15)
    ap.add_argument("--plot", default=None, help="write a PNG of the cycles")
    args = ap.parse_args()

    cfg = presets.PRESETS[args.preset]()
    cfg.options.max_time = args.time
    cfg.options.n_cycles = args.cycles
    if args.tau is not None:
        cfg.options.tau_coeff = args.tau
    cfg.options.record = bool(args.plot)

    res = simulate(cfg)
    print(f"=== {cfg.name} ===")
    print(res.report())

    if args.plot and res.series:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        s = res.series
        t = s["t"]
        fig, axes = plt.subplots(3, 1, figsize=(11, 8), sharex=True)
        axes[0].plot(t, s["p"][:, 0], label="p/p0")
        axes[0].plot(t, s["T"][:, 0], label="T/T0")
        axes[0].legend(); axes[0].grid(alpha=.3)
        axes[1].plot(t, s["va"][:, 0], label="va/a0 (exhaust)")
        if "ve" in s:
            axes[1].plot(t, s["ve"][:, 0], label="ve/a0 (intake)")
        if "yv" in s:
            axes[1].plot(t, s["yv"][:, 0] * 10, label="petal lift x10")
        axes[1].legend(); axes[1].grid(alpha=.3)
        axes[2].plot(t, s["dme"][:, 0], label="dme/dt")
        axes[2].plot(t, s["dmc"][:, 0], label="dmc/dt")
        axes[2].plot(t, s["dq"][:, 0] / 10, label="dq/dt /10")
        axes[2].legend(); axes[2].grid(alpha=.3)
        axes[2].set_xlabel("t·a0/L")
        fig.suptitle(cfg.name)
        fig.tight_layout()
        fig.savefig(args.plot, dpi=130)
        print(f"plot -> {args.plot}")


if __name__ == "__main__":
    main()
