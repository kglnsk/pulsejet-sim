# pulsejet-sim

Python implementation of the pulsejet working-cycle simulator described in
Khrulev & Muntyan (2026), *Drone Syst. Appl.* 14:1-32 (the "Pulsejet-Sim"
thermogasdynamic model), with the piston-analogy resonance-pipe model and
its independent 1-D cross-check from Khrulev (2023), *EEJET* 5/7(125).

Simulation core only — no web/UI/DB layers.  See **NOTES.md** for the full
equation map, the list of misprints found in the papers (each with
evidence), verification status, and the closures chosen here.

## Layout

    pulsejet/
      gas.py      gas properties, ISA, gas-dynamic functions, η(λ)
      config.py   dataclass configuration (SI units in, dimensionless inside)
      chamber.py  0-D chamber ODEs, heat release + ignition delay, heat loss
      valve.py    petal-valve dynamics (eq. 48), areas, intake flow
      pipes.py    exhaust "liquid piston" pipe, valveless intake pipe
      engine.py   RK2 integrator, cycle detection, performance metrics
      onedim.py   independent 1-D MacCormack pipe model (cross-check)
      quasi1d.py  quasi-1D variable-area full-engine solver (valveless;
                  validated on the Maqbool-thesis engine, NOTES.md §7)
      presets.py  small-valved, Argus As 014, Solar PJ32, small-valveless
      sweep.py    batched design-sweep helpers
    scripts/
      run_preset.py       run one engine, print/plot the cycle
      crosscheck_pipe.py  piston model vs 1-D model (paper-1 Table 1)
      sweep_example.py    vectorised pipe-length study (paper Fig. 25)
      run_q1d.py          run a valveless preset on the quasi-1D solver
      j1_study.py         Wave Engine J-1 studies: combustion intensity,
                          geometry, mode-control resonator, flight
                          (NOTES.md §7.1-7.2)
      j1_sweep.py         J-1 combination sweep / stability map:
                          De x exit x q_boost x burn window (NOTES.md §7.3)
      compare_site.py     side-by-side vs the authors' web implementation
    tests/test_basic.py   verification suite
    validation/           captured pulsejet-sim.com reference runs: exact
                          input payloads, final results, cycle traces
                          (see NOTES.md §6)
    papers/               source PDFs (not tracked in git — see
                          papers/README.md)

## Quick start

    python3 tests/test_basic.py                 # verification suite
    python3 scripts/run_preset.py argus-site --plot argus.png
    python3 scripts/compare_site.py             # vs pulsejet-sim.com refs
    python3 scripts/crosscheck_pipe.py
    python3 scripts/sweep_example.py --n 16     # add --backend cupy on GPU
    python3 scripts/run_q1d.py thesis --config 1   # quasi-1D, validated case
    python3 scripts/j1_study.py baseline --jobs 2  # J-1 studies (§7.1-7.2)

The `*-site` presets (argus-site, small-site, pj32-site,
valveless-site) mirror the authors' own online implementation
parameter-for-parameter and are calibrated against its captured
reference runs (NOTES.md §6; thrust within ~6-13%, frequency within
~3-15%).  The valveless intake model was reverse-engineered from the
site's cycle traces (`ModelOptions.valveless_model="site"`, NOTES.md
§6.4) — use it for any real valveless design; the printed-paper
formulation remains available as `valveless_model="paper"`.

The `wave-j1` preset is a reconstruction of the Wave Engine Corp J-1
UAV engine (geometry estimated from public data), usable on both the
0-D model and the quasi-1D solver (`cfg.q1d_segments`).  The J-1
studies in `scripts/j1_study.py` (NOTES.md §7.1-7.2) show the claimed
178-236 N is reached in the model with ~2× combustion intensity plus
the upper end of the inlet-size uncertainty; they also reproduce the
higher-mode instability targeted by Wave Engine's resonator patent
US10473058 and the ram-plenum thrust recovery of US11867138.  The
93-case combination sweep in `scripts/j1_sweep.py` (NOTES.md §7.3)
maps the surrounding stability region: the claimed-thrust cells form
a connected pocket along the inlet-size axis (up to ~213 N at TSFC
1.58) with cliffs along exit size, combustion intensity and burn
window.

Requires numpy (matplotlib optional for plots; cupy optional for GPU).

## Massive design sweeps / GPU

The core is batch-first: `simulate([cfg1, cfg2, ...])` integrates all
designs in lock-step as `(B,)` array operations and
`simulate(cfgs, backend="cupy")` runs identically on a GPU.  A batch of
identical designs is verified to be bit-identical to a single run.
