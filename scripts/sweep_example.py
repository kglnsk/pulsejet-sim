#!/usr/bin/env python3
"""Design-sweep example: resonance-pipe length study of the small valved
engine (analogous to the paper's Fig. 25), vectorised in ONE batched run.

Usage:
    python3 scripts/sweep_example.py [--backend numpy|cupy] [--n 16]

On a GPU (backend=cupy) the same code handles tens of thousands of
designs; the batch dimension is a plain array axis throughout the core.
"""
import argparse
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from pulsejet import presets, sweep                          # noqa: E402
from pulsejet.engine import simulate                         # noqa: E402


def factory(L=0.8, tau=4.0):
    cfg = presets.small_valved()
    cfg.geometry.L = L
    cfg.geometry.V = None       # recompute from chamber dimensions
    cfg.geometry.Lp = None
    cfg.geometry.__post_init__()
    cfg.options.tau_coeff = tau
    cfg.options.record = False
    cfg.options.max_time = 40.0
    cfg.options.n_cycles = 15
    return cfg


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--backend", default="numpy",
                    choices=["numpy", "cupy"])
    ap.add_argument("--n", type=int, default=12,
                    help="number of pipe lengths to sweep")
    args = ap.parse_args()

    lengths = list(np.linspace(0.5, 1.4, args.n).round(3))
    grid, cfgs = sweep.make_batch(factory, L=lengths)
    t0 = time.time()
    res = simulate(cfgs, backend=args.backend)
    dt = time.time() - t0
    print(f"{len(cfgs)} designs in {dt:.1f} s ({args.backend})\n")
    sweep.print_table(sweep.as_table(grid, res))


if __name__ == "__main__":
    main()
