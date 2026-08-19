#!/usr/bin/env python3
"""Run a valveless preset on the quasi-1D gas-dynamic solver.

Usage:
    python3 scripts/run_q1d.py thesis --config 1
    python3 scripts/run_q1d.py valveless-site
    python3 scripts/run_q1d.py wave-j1 --t-end 0.3 --plot j1_q1d.png

Thesis measured frequencies (Table 2-2): config 1: 160 Hz, 2a: 164,
2b: 168, 3a: 172, 3b: 211.
"""
import argparse
import os
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from pulsejet import presets                                  # noqa: E402
from pulsejet.quasi1d import q1d_from_config, performance     # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("preset", help="valveless preset name (see presets.py)")
    ap.add_argument("--config", default="1",
                    help="thesis geometry variant (1, 2a, 2b, 3a, 3b)")
    ap.add_argument("--t-end", type=float, default=0.20)
    ap.add_argument("--dx", type=float, default=0.004)
    ap.add_argument("--m-frac", type=float, default=None,
                    help="override the q1d ignition-delay coefficient")
    ap.add_argument("--burn", type=float, default=None,
                    help="override burn_time_s")
    ap.add_argument("--plot", default=None)
    args = ap.parse_args()

    if args.preset == "thesis":
        cfg = presets.maqbool_thesis(config=args.config)
    else:
        cfg = presets.PRESETS[args.preset]()
    kw = {}
    if args.m_frac is not None:
        kw["m_frac"] = args.m_frac
    if args.burn is not None:
        kw["burn_time_s"] = args.burn
    eng = q1d_from_config(cfg, dx=args.dx, **kw)
    t0 = time.time()
    rec = eng.run(t_end=args.t_end)
    perf = performance(rec, cfg.fuel.lam_c, cfg.fuel.L0)
    print(f"[{cfg.name}]  N={eng.mesh['N']} cells, "
          f"{time.time()-t0:.1f} s wall")
    for k, v in perf.items():
        print(f"  {k:>14s} : {v:.4g}")

    if args.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(2, 1, figsize=(10, 6))
        ax[0].plot(rec["t"] * 1000, rec["p_ch"] / 101325.0)
        ax[0].set_ylabel("p_chamber / p0"); ax[0].grid(alpha=0.3)
        ax[1].plot(rec["t"] * 1000, rec["phi_R"], label="exhaust flux")
        ax[1].plot(rec["t"] * 1000, rec["phi_L"], label="inlet flux")
        ax[1].set_xlabel("t, ms"); ax[1].set_ylabel("N")
        ax[1].legend(); ax[1].grid(alpha=0.3)
        fig.tight_layout(); fig.savefig(args.plot, dpi=110)
        print(f"plot -> {args.plot}")


if __name__ == "__main__":
    main()
