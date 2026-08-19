#!/usr/bin/env python3
"""Wave Engine J-1 quasi-1D studies (NOTES.md §7.1-7.2).

Reproduces the thrust-gap experiment and the three follow-up studies
on the `wave-j1` preset's unwrapped duct (`cfg.q1d_segments`):

    baseline    plain closures + the best stable combustion point
    boost       §7.1 combustion-intensity sweep (q_boost × burn window)
    geometry    §7.2 one-at-a-time geometry sweep at q_boost=2/4 ms
    resonator   §7.2 Helmholtz side-branch study (patent US10473058)
    flight      §7.2 flight speeds, bare inlet vs ram plenum (US11867138)
    all         everything above

Usage:
    python3 scripts/j1_study.py baseline
    python3 scripts/j1_study.py geometry --jobs 8
    python3 scripts/j1_study.py all --dx 0.005 --t-end 0.25

Each case is a single-core run (~2.5-3 min at dx=5 mm, 0.25 s);
--jobs N runs N cases in parallel.  Reference results are tabulated
in NOTES.md §7.1-7.2; headline: q_boost=2, τg=4 ms → 147.3 N at
TSFC 1.84, and inlet De 0.070→0.080 → 207.9 N (inside the J-1's
claimed 178-236 N band).  The follow-up combination sweep around
that point lives in scripts/j1_sweep.py (NOTES.md §7.3).
"""
import argparse
import math
import multiprocessing as mp
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from pulsejet import presets                                  # noqa: E402
from pulsejet.quasi1d import q1d_from_config, performance     # noqa: E402

# module-level run options (set once in main; workers inherit via fork
# or re-read the parsed defaults on spawn platforms)
OPTS = {"dx": 0.005, "t_end": 0.25}


def segs_mod(exit_d=0.114, De=0.070, le=0.280, ret_len=1.520):
    """The wave-j1 duct with one (or more) geometry knobs changed."""
    return [
        (0.65 * De, De, De),              # inlet end correction
        (le, De, De),                     # inlet pipe
        (0.340, 0.134, 0.134),            # chamber
        (0.165, 0.134, 0.081),            # cone
        (0.580, 0.081, 0.081),            # forward leg
        (0.230, 0.081, 0.099),            # U-bend region (as duct)
        (ret_len, 0.099, exit_d),         # return leg
        (0.5 * exit_d, exit_d, exit_d),   # exit end correction
    ]


def res_for(f_target, x, d_neck=0.012, l_neck=0.04, T_cav=800.0):
    """Helmholtz side branch sized to resonate at f_target [Hz].

    Neck 12 mm (≈1.4%% of local duct area — a 35 mm neck acts as an
    open leak and kills the cycle outright, see NOTES §7.2)."""
    A_n = math.pi / 4 * d_neck ** 2
    l_eff = l_neck + 0.85 * d_neck
    c = math.sqrt(1.35 * 287.3 * T_cav)
    V = A_n * c * c / (l_eff * (2 * math.pi * f_target) ** 2)
    return dict(x=x, d_neck=d_neck, l_neck=l_neck, V=V, T_cav=T_cav)


def run_case(args):
    """(tag, q_boost, burn_time_s, extra_kwargs [, segments]) -> result."""
    tag, boost, bt, kw = args[:4]
    cfg = presets.wave_j1()
    if len(args) > 4:
        cfg.q1d_segments = args[4]
    eng = q1d_from_config(cfg, dx=OPTS["dx"], q_boost=boost,
                          burn_time_s=bt, **kw)
    fres = eng.res["f_res"] if eng.res else 0.0
    rec = eng.run(t_end=OPTS["t_end"])
    p = performance(rec, cfg.fuel.lam_c, cfg.fuel.L0)
    p["f_res"] = fres
    return tag, p


def show(tag, p):
    if not p:
        print(f"{tag}: DEAD (no cycle detected)")
        return
    extra = f" Fnet={p['F_net_flight_N']:6.1f}" if "F_net_flight_N" in p \
        else ""
    print(f"{tag}: f={p['f_Hz']:6.1f} F={p['F_N']:6.1f} "
          f"(ex {p['F_exhaust_N']:5.1f}/in {p['F_inlet_N']:5.1f}) "
          f"Mf={p['Mf_kg_h']:5.1f} TSFC={p['TSFC_kg_daNh']:5.2f} "
          f"p=[{p['p_min']:.2f},{p['p_max']:.2f}]{extra}")


B, BT = 2.0, 0.004        # best stable combustion point (NOTES §7.1)

STUDIES = {
    "baseline": [
        ("plain closures (q_boost=1)", 1.0, 0.003, dict()),
        ("best stable (q_boost=2/4ms)", B, BT, dict()),
    ],
    "boost": [
        ("b=1.0 bt=3ms", 1.0, 0.003, dict()),
        ("b=2.0 bt=3ms", 2.0, 0.003, dict()),
        ("b=2.0 bt=4ms", 2.0, 0.004, dict()),
        ("b=2.25 bt=3ms", 2.25, 0.003, dict()),
        ("b=2.5 bt=3ms", 2.5, 0.003, dict()),
        ("b=2.5 bt=4ms", 2.5, 0.004, dict()),
        ("b=3.0 bt=4ms", 3.0, 0.004, dict()),
    ],
    "geometry": [
        ("G exit=0.099 (straight)", B, BT, dict(), segs_mod(exit_d=0.099)),
        ("G exit=0.128           ", B, BT, dict(), segs_mod(exit_d=0.128)),
        ("G exit=0.145           ", B, BT, dict(), segs_mod(exit_d=0.145)),
        ("G De=0.060             ", B, BT, dict(), segs_mod(De=0.060)),
        ("G De=0.080             ", B, BT, dict(), segs_mod(De=0.080)),
        ("G le=0.20              ", B, BT, dict(), segs_mod(le=0.20)),
        ("G le=0.36              ", B, BT, dict(), segs_mod(le=0.36)),
        ("G ret=1.22 (tail 2.03m)", B, BT, dict(), segs_mod(ret_len=1.22)),
        ("G ret=1.82 (tail 2.63m)", B, BT, dict(), segs_mod(ret_len=1.82)),
    ],
    "resonator": [
        # branch on the return leg at x=2.4 m, low neck loss (hi-Q try)
        ("R b2.5/3ms tune175", 2.5, 0.003,
         dict(resonator={**res_for(175, 2.4), "K_n": 0.2})),
        ("R b2.5/3ms tune100", 2.5, 0.003,             # detuned control
         dict(resonator={**res_for(100, 2.4), "K_n": 0.2})),
        ("R b2.0/4ms tune175", B, BT,
         dict(resonator={**res_for(175, 2.4), "K_n": 0.2})),
    ],
    "flight": [
        ("F V0=45  bare        ", B, BT, dict(V0=45.0)),
        ("F V0=89  bare        ", B, BT, dict(V0=89.0)),
        ("F V0=134 bare        ", B, BT, dict(V0=134.0)),
        ("F V0=89  plenum s=0.8", B, BT, dict(V0=89.0, ram_sigma=0.8)),
        ("F V0=134 plenum s=0.8", B, BT, dict(V0=134.0, ram_sigma=0.8)),
    ],
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("study", choices=sorted(STUDIES) + ["all"])
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--dx", type=float, default=0.005)
    ap.add_argument("--t-end", type=float, default=0.25)
    a = ap.parse_args()
    OPTS["dx"], OPTS["t_end"] = a.dx, a.t_end

    names = sorted(STUDIES) if a.study == "all" else [a.study]
    cases = [c for n in names for c in STUDIES[n]]
    print(f"{len(cases)} cases, {a.jobs} in parallel "
          f"(dx={a.dx}, t_end={a.t_end})")
    if a.jobs > 1:
        with mp.Pool(a.jobs) as pool:
            results = pool.map(run_case, cases)
    else:
        results = [run_case(c) for c in cases]
    print("ref base (b=2, bt=4ms, static, no res): F=147.3 ex103/in44 "
          "f=88.2 TSFC=1.84 p=[0.74,1.73]")
    for tag, p in results:
        show(tag, p)


if __name__ == "__main__":
    main()
