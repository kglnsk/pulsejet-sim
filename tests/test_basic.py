"""Fast verification suite: run with  python3 -m pytest tests/ -v
(or plainly:  python3 tests/test_basic.py)
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from pulsejet import gas, onedim, presets, simulate           # noqa: E402


def test_gas_properties():
    xp = np
    # γ of cold air = 1.4 within the vibrational correction (~2%)
    g300 = float(gas.gamma_of_T(300.0, xp))
    assert 1.38 < g300 <= 1.401
    # hot combustion products
    g2000 = float(gas.gamma_of_T(2000.0, xp))
    assert 1.24 < g2000 < 1.31
    # R: air below 700 K, fuel-dependent above
    assert float(gas.R_of_T(500.0, 0.95, 14.7, 1.219, xp)) == 1.0
    assert float(gas.R_of_T(1500.0, 0.95, 14.7, 1.219, xp)) > 1.0
    # Cp consistency at ambient
    assert abs(float(gas.Cp_dimensionless(1.4, 1.0)) - 1.0) < 1e-12
    # η(λ) peaks at λ≈1.1 and stays within [0, η0]
    lam = np.linspace(0.7, 2.2, 100)
    eta = gas.combustion_efficiency(lam, 0.72, xp)
    assert np.all(eta <= 0.72 + 1e-12) and np.all(eta >= 0.0)
    assert abs(lam[np.argmax(eta)] - 1.1) < 0.1
    # ISA sanity
    p0, T0 = gas.isa_atmosphere(0.0)
    assert abs(p0 - 101325) < 1 and abs(T0 - 288.15) < 0.01


def test_gasdynamic_functions():
    assert gas.tau_M(0.0) == 1.0 and gas.pi_M(0.0) == 1.0
    assert abs(gas.pi_M(1.0) - 1.8929) < 1e-3   # standard π(M=1) for γ=1.4


def test_piston_vs_1d_crosscheck():
    """Paper 1, Table 1: piston model within ~5% of the 1-D model at
    f=0.29 and degrading (~20%+) at f=0.58."""
    da1, di1, d1 = onedim.crosscheck(f_osc=0.29)
    assert da1 < 0.10, f"amplitude dev {da1:.2%} at f=0.29"
    assert di1 < 0.15, f"integral dev {di1:.2%} at f=0.29"
    da2, di2, d2 = onedim.crosscheck(f_osc=0.58)
    assert d2["dev_max"] > d1["dev_max"], "error should grow with frequency"


def test_valved_self_oscillation():
    cfg = presets.small_valved()
    cfg.options.record = False
    cfg.options.max_time = 30.0
    cfg.options.tau_coeff = 4.0
    r = simulate(cfg).summary
    assert bool(r["started"][0]), "small valved engine must self-oscillate"
    assert 80 < r["f_Hz"][0] < 400
    assert r["p_max"][0] > 1.2 and r["p_min"][0] < 0.9
    assert r["thrust_N"][0] > 1.0
    assert 800 < r["Tw_K"][0] < 1600


def test_dead_engine_detected():
    """Unrealistic geometry -> no self-oscillation, flagged not-started
    (paper: 'such an engine does not start ... oscillations fade')."""
    cfg = presets.small_valved()
    cfg.options.record = False
    cfg.options.max_time = 25.0
    cfg.geometry.L = 0.25                # far too short a resonator
    cfg.geometry.Lp = None
    cfg.geometry.__post_init__()
    r = simulate(cfg).summary
    assert not bool(r["started"][0])


def test_valveless_runs():
    cfg = presets.small_valveless()
    cfg.options.record = False
    cfg.options.max_time = 25.0
    r = simulate(cfg).summary
    assert bool(r["started"][0])
    assert r["thrust_N"][0] > 0.0
    assert r["f_Hz"][0] > 30


def test_batch_matches_single():
    """B=2 identical designs must reproduce the B=1 result exactly --
    guarantees the vectorised/GPU path computes the same physics."""
    def mk():
        c = presets.small_valved()
        c.options.record = False
        c.options.max_time = 12.0
        return c
    r1 = simulate(mk()).summary
    r2 = simulate([mk(), mk()]).summary
    for k in ("f_Hz", "thrust_N", "Me_kg_s", "p_max", "p_min", "Tw_K"):
        assert np.allclose(r1[k][0], r2[k][0], rtol=1e-12), k
        assert np.allclose(r2[k][0], r2[k][1], rtol=1e-12), k


def test_energy_mode_flag():
    """Both chamber energy-equation modes must run (paper γ-sections vs
    thermodynamically consistent form)."""
    for flag in (True, False):
        cfg = presets.small_valved()
        cfg.options.record = False
        cfg.options.max_time = 8.0
        cfg.options.paper_gamma_sections = flag
        r = simulate(cfg).summary
        assert np.isfinite(r["p_max"][0])


def _load_ref(name):
    import json
    return json.load(open(os.path.join(os.path.dirname(__file__), "..",
                                       "validation", name)))


def test_site_reference_argus():
    """The argus-site preset must stay close to the authors' own web
    implementation (validation/ref_argus_final.json, captured from
    pulsejet-sim.com; see NOTES.md §6).  Tolerances reflect the honest
    residuals of the trace-faithful model (§6.4): f −10%, F −12%."""
    ref = _load_ref("ref_argus_final.json")
    cfg = presets.argus_site()
    cfg.options.record = False
    r = simulate(cfg).summary
    f, F, Me = r["f_Hz"][0], r["thrust_N"][0], r["Me_kg_s"][0]
    assert abs(f / ref["fc"] - 1) < 0.12, f"f={f:.1f} vs {ref['fc']:.1f}"
    assert abs(F / ref["Ren"] - 1) < 0.15, f"F={F:.0f} vs {ref['Ren']:.0f}"
    assert abs(Me / ref["Gv"] - 1) < 0.10, f"Me={Me:.2f} vs {ref['Gv']:.2f}"


def test_site_reference_valveless():
    """The valveless-site preset (reverse-engineered 'site' intake model,
    NOTES.md §6.4) must reproduce the captured valveless reference:
    f within 8%, thrust within 15% (session residuals: +3%, −6%)."""
    ref = _load_ref("ref_valveless_final.json")
    cfg = presets.valveless_site()
    cfg.options.record = False
    r = simulate(cfg).summary
    f, F = r["f_Hz"][0], r["thrust_N"][0]
    assert abs(f / ref["fc"] - 1) < 0.08, f"f={f:.1f} vs {ref['fc']:.1f}"
    assert abs(F / ref["Ren"] - 1) < 0.15, f"F={F:.1f} vs {ref['Ren']:.1f}"
    assert r["p_min"][0] < 0.78 and r["p_max"][0] > 1.6


def test_q1d_thesis_frequency():
    """Quasi-1D solver (pulsejet/quasi1d.py) vs the Maqbool-thesis
    research engine, configuration 1 (measured 160 Hz, chamber pressure
    ~[0.79, 1.28]·p0).  Session validation: f=165.4 (+3.4%), grid-
    converged to <0.4% over dx 3-5 mm; all five configs within +14%."""
    from pulsejet.quasi1d import q1d_from_config, performance
    cfg = presets.maqbool_thesis(config="1")
    eng = q1d_from_config(cfg, dx=0.005)
    rec = eng.run(t_end=0.10)
    p = performance(rec, cfg.fuel.lam_c, cfg.fuel.L0)
    assert 140.0 < p["f_Hz"] < 185.0, f"f={p['f_Hz']:.1f} vs 160 meas"
    assert 1.10 < p["p_max"] < 1.45, f"p_max={p['p_max']:.2f}"
    assert p["p_min"] < 0.90


def test_q1d_j1_regression():
    """Wave-j1 preset on the quasi-1D solver at the §7.1 best stable
    combustion point (q_boost=2, τg=4 ms): must hold the FUNDAMENTAL
    (~88 Hz — not the ~175 Hz parasitic mode) with thrust of the right
    magnitude.  Reference at t_end=0.25: F=147.3 N, f=88.2, TSFC=1.84;
    the short window here reads f=89.2, F=172.9 (startup-biased high).
    Guards the preset's q1d_segments/q1d_kwargs wiring, q_boost, and
    the §7.1-7.2 study baseline (scripts/j1_study.py)."""
    from pulsejet.quasi1d import q1d_from_config, performance
    cfg = presets.wave_j1()
    eng = q1d_from_config(cfg, dx=0.005, q_boost=2.0, burn_time_s=0.004)
    rec = eng.run(t_end=0.12)
    p = performance(rec, cfg.fuel.lam_c, cfg.fuel.L0)
    assert 80.0 < p["f_Hz"] < 100.0, \
        f"f={p['f_Hz']:.1f} (fundamental ~88; ~175 = mode flip)"
    assert 120.0 < p["F_N"] < 215.0, f"F={p['F_N']:.1f} vs ~173 short-run"
    assert p["TSFC_kg_daNh"] < 2.2, f"TSFC={p['TSFC_kg_daNh']:.2f}"
    assert 1.6 < p["p_max"] < 2.3, f"p_max={p['p_max']:.2f}"


def _main():
    fails = 0
    for name, fn in sorted(globals().items()):
        if name.startswith("test_"):
            try:
                fn()
                print(f"PASS {name}")
            except AssertionError as e:
                print(f"FAIL {name}: {e}")
                fails += 1
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    _main()
