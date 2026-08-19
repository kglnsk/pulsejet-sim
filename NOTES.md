# Pulsejet-Sim core: model documentation and fidelity notes

Implementation of the pulsejet working-cycle model of:

* **Main paper** — Khrulev & Muntyan (2026), *Mathematical model and computer
  program development for online modeling of pulse jet engine working cycle,
  parameters, and characteristics*, Drone Syst. Appl. 14:1-32,
  doi:10.1139/dsa-2025-0027.
* **Paper 1** — Khrulev (2023), *Determination of gas parameters in resonant
  pipes and channels of engines with a periodic workflow using the piston
  analogy method*, EEJET 5/7(125):50-59, doi:10.15587/1729-4061.2023.288520.

Equation numbers below refer to the main paper unless prefixed "P1".

---

## 1. Model structure and equation map

Dimensionless variables: `p=p̄/p̄0, T=T̄/T̄0, v=v̄/ā0, t=t̄·ā0/L, x=x̄/L`,
`ā0=√(γ0R̄0T̄0)`, `Λ=F̄a·L/V` (complex pulsejet parameter).

| Physics | Equations | Module |
|---|---|---|
| Gas properties γ(T), R(T), Cp, λ, μ; ISA; τ(M), π(M); η(λ) | p. 8, eq. 12 | `gas.py` |
| Chamber energy + state ODEs (all cycle sections) | 1-8, 16-18, 21-25 | `chamber.py` |
| Heat release (Schetinkov delayed-flow), ignition delay, startup sinusoid | 9-11 + p. 6 | `chamber.py` |
| Wall heat exchange, wall temperature | 15, 84-87 | `chamber.py` |
| Petal valve dynamics, rebound, quasi-static lift, areas, ξΣ | 38-48 | `valve.py` |
| Quasi-stationary intake flow (valved) | 13, 31-37 | `valve.py` |
| Exhaust resonance pipe ("liquid piston") + nozzle flow + boundary x | 14, 19-20, 49-71 | `pipes.py` |
| Valveless intake pipe + boundary y | 72-83 | `pipes.py` |
| Integration (RK2/Heun, fixed step), cycle detection, performance | 88-101, p. 18 | `engine.py` |
| Independent 1-D pipe model (cross-check) | P1 26-27 | `onedim.py` |

### Chamber equations — one generic form

The paper writes a separate ODE pair for each cycle section (eqs. 16, 18,
22, 24, 25).  All of them are instances of (derived from eqs. 4-5; the
derivation was re-done from the first law and verified against every
printed section):

    dT/dt = (g/Cp)·dq/dt + Λ·(RT/p)·Σi [ g·(Cpi/Cp)·Ti* − T ]·dmi/dt
            − 4·g·(RT/(Cp·p))·θ
    dp/dt = Λ·R·T·Σ dmi/dt + (p/T)·dT/dt                       (eq. 5)

* inflowing stream: `Cpi, Ti*` = heat capacity and stagnation temperature
  of that stream (fresh air: `1, τ(M)`; return from exhaust pipe:
  `CpT, T_T` frozen at flow reversal — "the stagnation temperature does not
  change", p. 9; valveless return gas: frozen chamber state at reversal);
* outflowing stream: chamber gas, the bracket reduces to `(g−1)·T`;
* `g` is the *section factor*: the paper's printed equations correspond to
  `g = γ` for p ≥ 1 (eqs. 16/24/25) and `g = 1` for p < 1 (eqs. 18/22 —
  written from an energy equation without the `dp/dt` work term, eqs.
  17/21).  `ModelOptions.paper_gamma_sections=True` (default) reproduces
  this exactly; `False` uses `g = γ` everywhere (thermodynamically
  consistent form).  The difference is small (the sections with g=1 have
  p ≈ 1).

### Exhaust pipe — signed piston equation

    dva/dt = (1 − 0.05/Λ)·[ P − Kξ·va·|va|/2 ],   Kξ = 1 + ξT + 0.25ξc/Λ

with the pressure drive `P` per section (direct/adiabatic eq. 62/69,
direct/incompressible eq. 65, reverse/frozen eq. 67) — see `pipes.py`
docstrings for the exact denominators.  `P` is implemented *signed*
(`1 − pa/p` etc.) and friction always opposes the motion; see §2 "pipe
signs" for why the printed sections cannot be taken literally.

### Performance

Gross thrust `F̄ = γ0·p̄0·F̄a·(1/tc)·∫ρa·va²dt` over va>0 (eqs. 96-98)
[+ the analogous inlet-jet term for a valveless engine], ram drag
`V̄n·M̄e`, drag `Cx·ρ̄0V̄n²/2·Sref`, TSFC and specific thrust per eqs.
100-101.  The exit density ρa: compressed air `p^(1/γ0)` while the pipe
still holds air (x<1), expanded products otherwise — the printed eq. 99 is
typographically cut off in the journal PDF (the formula after "it is
accepted: ρa =" is missing); this reconstruction follows the densities of
eqs. 59/66 that the sentence references.

---

## 2. Misprints and defects found in the papers (with evidence)

These were found by re-deriving every equation and by numerical
experiment.  "Literal" = what the journal text prints.

1. **Eq. 3 sign** — prints `(CpT·Σdmi − ΣCpiTi·dmi)`, the negative of the
   stream-enthalpy term; its own application (eq. 6) and the first law give
   `Σ(CpiTi*)dmi − CpT·Σdmi`.  Implemented correctly.

2. **Eq. 8 / eq. 16 factors** — eq. 8 drops the `RT/p` factor on the
   `dmc` term that eq. 16 (the "final" form of the same equation) carries;
   eq. 16's `dp/dt` misses `R` on the `dme` term.  Both are avoided by
   always computing `dp/dt` from eq. 5 (state equation), never from the
   printed "solved" forms.

3. **Eq. 18, dp/dt** — prints `−T·dmc/dt`; substituting eq. 18's own
   `dT/dt` into eq. 17's second line gives `+T·dmc/dt`.  Taken literally,
   outflow would *raise* chamber pressure.  Avoided as in (2).

4. **Pipe signs (eqs. 65, 67, 70; P1 eq. 24)** — the p<pa sections print
   the drive `(pa/p − 1)` (positive) together with `−Kξva²/2`: literally,
   outflow into a vacuum would accelerate and reverse flow would never be
   damped by friction.  The text itself says "the signs of the
   corresponding terms will change" without printing the changed signs.
   Implemented as a signed drive + friction opposing motion, which
   reproduces the printed formulas in the sections where they are physical.

5. **Eq. 11 (ignition delay)** — prints
   `τ = 0.01·m·(L/(a0·p))·θ^{1.16(1−1/T)}` with `m = 0.30` described as
   "the fraction of the cycle occupied by the ignition delay at ambient
   temperature".  Literally this gives τ = 0.003 t.u. ≈ 0: **numerical
   experiment shows the engine then cannot self-oscillate at all** (heat
   release is in phase with intake, i.e. released at the pressure minimum,
   which damps the oscillation — Rayleigh criterion).  The published
   figures (14, 18, 19) show sustained oscillation, so the authors'
   program cannot be running the printed formula.  Default here:
   `tau_coeff = 1.0`, i.e. `τ = m·θ^{1.16(1−1/T)}/p` (the "m is a cycle
   fraction" reading), with the θ-exponent evaluated at the *fresh-charge*
   temperature (`tau_at_charge_temp=True`; the delay of the charge, not of
   the hot mean gas — with chamber-mean T the delay is again ~0).  All
   knobs are in `ModelOptions`; oscillation amplitude and frequency depend
   noticeably on `tau_coeff` (3-6 reproduces the published cycle shapes
   best; see §3).

6. **Eq. 12 (η(λ)) out of range** — the polynomial returns to η0 at λ=2
   and exceeds it beyond; frozen at its λ=1.707 branch point for leaner
   mixtures and clamped to [0, η0].

7. **Valve limiter rebound (p. 12)** — prints "if y > ymax then
   y = 2·ymax − β·y" which for β<1 has a fixed point *above* ymax (lift
   sticks ~40 % beyond the limiter — observed numerically).  The
   consistent reflection `y = ymax − β(y − ymax)` is used.

8. **Eq. 77 / eq. 83 (valveless intake pipe)** — printed
   `ρpr = ρ0'(1−y) + ρ'y` contradicts the stated y-semantics ("y ≥ 1: air
   completely fills the pipe") — at y=1 it weighs the *hot gas* fully.
   Printed eq. 83 `y = 1 + ∫ve dt` omits the `L/le` factor required by the
   nondimensionalisation (y is normalised by le, t by L/a0).  Numerical
   experiment: with the *printed* ρpr the model reproduces the tame cycles
   of Fig. 19, while the "corrected" weights make the purged hot column so
   light that the cycle runs away to nonphysical amplitudes (p→6); with
   the *printed* eq. 83 rate, however, cold air can never reach the
   chamber and the engine dies.  Defaults (validated against Fig. 19
   behaviour): keep printed eq. 77 (`correct_rho_pr=False`), fix eq. 83
   (`correct_y_rate=True`).

9. **P1 eq. 26** — prints `dv/dt = −v·dv/dx − (1/ρ)·dp/dx`; the
   nondimensionalisation (and P1's own eq. 6) require `1/(k0·ρ)`.
   Implemented with `1/(k0ρ)` (linearised sound speed = 1, consistent with
   the wave arrival times in P1 Fig. 3).

10. **P1 eq. 27 (scheme)** — the printed per-variable Lax-Wendroff update
    uses `v²Δt/2` as the artificial-viscosity coefficient.  At the near
    zero Mach numbers of the problem that term vanishes, the update
    degenerates to forward-time/central-space and the fields odd-even
    decouple — **reproduced numerically** (checkerboard `p = 1.30, 1.02,
    1.30, ...`).  The printed scheme cannot produce P1's own smooth
    Figs. 3-5.  `onedim.py` integrates the same PDEs with MacCormack
    (the standard Lax-Wendroff-family predictor-corrector) instead.

11. **P1 1-D boundary conditions** — "at the left end p=p0, T=T0, *v=0*":
    a literal v=0 inflow wall cannot sustain the steady inlet flow shown
    in P1 Fig. 4 (it only appeared to work in the odd-even-decoupled
    scheme).  A subsonic total-pressure reservoir inflow is used, matching
    the piston model's stagnant-chamber assumption.

12. Minor: Stefan-Boltzmann printed as 5.64e-8 (5.67e-8 used); ISA lapse
    printed 0.00649 (0.0065 used); σ·π(M) as the valve's upstream total
    pressure is floored at 1 (total pressure of still air is p0; the σ
    loss applies to the ram increment only).

---

## 3. Verification status

Run `python3 tests/test_basic.py` (or pytest).  All pass:

* **Piston vs 1-D cross-check** (`scripts/crosscheck_pipe.py`) reproduces
  P1 Table 1: 5.6 % peak / 7.5 % max deviation at f=0.29 (paper: 5 %);
  growing to ~25 % max at f=0.58 (paper: ~20 %).
* **Valved engine** (small-valved preset): self-oscillates from the
  startup pulse into a stable limit cycle with the correct cycle anatomy
  (deep intake vacuum → delayed volumetric burn → pressure spike →
  expulsion; valve fully opens/closes each cycle with a short backflow
  phase at late closing, as described on p. 27).
* **Argus As 014 preset** (Table 4 targets: 2900 N, 50 Hz, TSFC 3.3
  kg/(daN·h), Fs 710 m/s): with V=0.22 m³ (Λ=1.71) and tau_coeff 4-5 the
  *specific* metrics land on target (Fs ≈ 690-750, TSFC ≈ 3.4-3.7,
  f ≈ 42-52 Hz, p ∈ [0.71, 1.92] vs measured [0.65, 2.14] in Fig. 20b);
  the *absolute* thrust and air flow are ~2× low (≈1.3 kN, ≈2 kg/s).  The
  gap correlates with the near-absence of the exhaust-column reversal
  phase (va only grazes 0 instead of reaching −0.4 as in Fig. 18), i.e.
  no dense air slug re-enters the pipe to be expelled on the next pulse —
  sensitive to the intake/valve closures (ξΣ, μe) and τ, for which the
  paper gives no final values (and its printed τ formula is inoperable,
  see §2.5).  Treated as a calibration item, not a structural gap: all
  the mechanisms are present and switch on when the loss closures are
  relaxed.
* **Valveless engine**: self-sustains with the §2.8 defaults; no
  quantitative validation data exists in the paper ("preliminary").
* **Batch = single**: `simulate([cfg, cfg])` is bit-identical per row to
  `simulate(cfg)` — guarantees the vectorised/GPU path computes the same
  physics.

## 4. Parallel / GPU design sweeps

The core is *batch-first*: every state variable and parameter is a
`(B,)`-shaped array, all section logic is `xp.where` masks, the ignition
delay uses a fixed-step ring buffer (integer lags, `take_along_axis`), and
integration is fixed-step RK2 in lock-step — no per-design control flow.
`simulate(configs, backend="cupy")` runs the identical code on GPU.
On CPU, a 12-design batch costs about the same wall time as one design
(array-op overhead dominates at small B); large B amortises it.

* `pulsejet/sweep.py` — grid helpers (`make_batch`, `as_table`).
* `scripts/sweep_example.py` — pipe-length study (cf. paper Fig. 25).
* Sweepable per-design today: all geometry, fuel, valve, inlet, operating
  fields, and `tau_coeff`/`m_frac`/`theta_ign`/`dt_comb_start`/`mu_c`/
  `lambda_T`/`Kw`/`emissivity`/wall properties.  Shared per batch:
  `dt`, `n_cycles`, `max_time`, engine kind and boolean model flags.

## 5. Known deviations / closures chosen here (beyond §2)

* Choking guards on the quasi-stationary valve flow (pressure ratios
  clamped at critical) — the paper assumes subsonic flow throughout.
* Valve reverse flow (late closing) uses the same isentropic orifice
  expressions with chamber gas properties.
* Heat-transfer statistics (v̄am, pulsation amplitude, f̄c for the Arpaci
  Ka factor) are running EMAs over ~2 time units; Ka's bracket is clamped
  ≥ 0.  Emissivity default 0.8 (not given in the paper).
* Wall: single-node heat balance (eq. 86), steel properties by default.
* `dx/dt = va·L/Lp` for the exhaust boundary (the paper uses `≈ va`).
* Startup charge: chamber filled with stoichiometric-λc mixture,
  `mT/m0 = 1/(1+λc·L0)`, sinusoid duration `dt_comb_start=0.25` t.u.
  (value not given in the paper).
* Cycle boundary = first positive intake flow (valved) / y reaching 1
  (valveless), debounced 0.3 t.u.; engines with no boundary for 8 t.u.
  are declared dead ("does not start").

## 6. Cross-check against the authors' web implementation (pulsejet-sim.com)

Captured 2026-08-16.  The site is the authors' own "Pulsejet-Sim" service
(Django + WebSocket calculation server; the UI's initialisation logic is
client-side JavaScript with the original program's Russian comments).  We
reconstructed the exact `engine_simulation` payload each default-engine
button sends (by executing the site's own JS in Node with a DOM stub) and
replayed it against their server, recording the full per-step traces and
final results.  Everything captured lives in `validation/`:
`params_*.json` (their exact inputs), `ref_*_final.json` (their results),
`ref_*_lastcycle.csv` (their converged-cycle traces).
`scripts/compare_site.py` reruns the mirrored `*_site` presets here and
prints both side by side.

### 6.1 What the site revealed about the real model (vs. the papers)

1. **Eq. 11 "0.01" coefficient confirmed as misprint** (dossier item 5).
   Their calibration module computes the ignition-delay coefficient
   `m0z = 0.6·(1.1 − 0.2778·Da)·m0z1` (≈0.60-0.65; ×0.8 valveless) with
   θ = `tet` = 0.48, commented "very important for the big pulsejet".
   The measured intake→heat-release lag in their Argus traces is
   0.90-0.96 t.u. ≈ m0z/p at admission pressure — i.e. τ = m0z·θ^…/p
   with NO 0.01, and the θ-exponent ≈ 0 (evaluated at charge
   temperature), exactly this repo's `tau_at_charge_temp=True` reading.
2. **L and Λ are defined differently than the paper suggests.**
   L = Lre + Lk + Lc/2 (resonant pipe + cone + half the chamber), and
   Λ = Fa·L/Vc uses the CYLINDRICAL chamber volume only (`Vc = Fc·Lc`),
   not the full chamber+cone volume.  For Argus this gives Λ = 2.42
   (we had used 1.71) — a much stiffer Helmholtz spring.
3. **Combustion is spread over a finite burn time** taug = tstr/fc0 =
   0.2/(20 Hz) = 10 ms (hardcoded; confirmed in their Solar preset,
   `taug: 0.010`).  Their heat release rises in an avalanche when the
   accumulated charge's age exceeds τ and then decays LINEARLY to zero
   ~10 ms later — not the paper's instantaneous eq. 10 burst.  Here:
   the delayed-charge queue releases by age into a pool `U` that burns
   out linearly by a deadline (`burn_time_s`); `burn_time_s=0`
   reproduces printed eq. 10.
4. **The valved intake duct has its own momentum equation.**  Their
   valved branch defines duct constants (`kse1 = 1/μv²−1`,
   `ksev1 = 1.5·kse1`) and duct geometry (Argus: De=320 mm, Le=280 mm);
   the traces show a flat inertia-driven intake plateau that keeps
   charging against rising chamber pressure and snaps to zero when the
   petals close.  Implemented as `inlet_channel_valved=True`
   (`pipes.valved_channel_derivs`).  This supercharging is what closes
   the ~2× air-flow gap we had (§3).
5. **Valve closures.**  Fixed discharge coefficient μv (0.38 small
   grate; wedge grate μv = 0.06667·Da+0.46333 for Da>0.1 → 0.489
   Argus); reverse-flow resistance = Kmu×forward, Kmu = 1.5; wedge
   grate area F0 = N0·ymax·(b2−2·deL) (linear in lift, capped at Fe);
   small-grate round holes open by the cylinder side π·D0·ȳ
   (`area_model="round_holes"`); petal rebound COR = 0.5 (paper: 0.4).
6. **Other constants**: max combustion completeness nug0 = 0.9·0.6 =
   0.54 valved / 1.72·0.6 = 1.032 valveless (we had 0.72); η(λ)
   polynomial identical to eq. here; pipe flow coefficients μ = 0.98
   (chamber end, both directions) and 0.82 (free end, no cone) /0.95
   (with cone) → ξc = 0.53; heat-loss correction ×0.8 (×0.4 for
   Da<0.1); startup = real air nozzle (dstr, 0.15 MPa, 0.3 of a cycle)
   with ×0.25 heat-release factor; steel ρ=8000/Cw=500; dt = 25 µs,
   10 cycles.
7. **Their valveless intake pipe** — fully reverse-engineered from the
   captured cycle trace in §6.4 (the payload's `Lame/Lame1/Lame2` piston
   constants turn out to be precomputed but UNUSED; the real equation is
   the paper's suction form with corrected mixture weights).
   Implemented as `ModelOptions.valveless_model="site"`.

### 6.2 Agreement after mirroring their parameters (converged cycles)

Values after the §6.4 structural fixes (chamber volume Vkc, burn shape
c≈1.5, burning-pool joining, site valveless intake model):

| quantity | Argus this/site | small this/site | PJ32 this/site | valveless this/site |
|---|---|---|---|---|
| f, Hz | 45.4 / 50.5 | 125.3 / 148.1 | 77.6 / 75.9 | 105.0 / 102.0 |
| F, N | 2728 / 3118 | 26.1 / 27.6 | 381 / 438 | 19.8 / 21.0 |
| Me, kg/s | 4.00 / 3.89 | 0.029 / 0.037 | 0.80 / 0.57 | 0.039 / 0.030 |
| TSFC | 3.72 / 3.15 | 2.82 / 3.36 | 5.32 / 3.27 | 4.97 / 3.58 |
| p range | [0.61,2.14] / [0.58,2.23] | [0.53,1.90] / [0.62,2.18] | [0.64,1.93] / [0.64,2.00] | [0.72,1.82] / [0.75,1.80] |

Real-engine targets (Table 4): Argus 2900 N / 50 Hz / TSFC 3.3 / Fs 710;
PJ32 450 N / 76 Hz / 3.2 / 735.  Known residuals: Argus f −10% / F −12%
(T_max still ~20% cool — the site's T-equation couples the flows with an
effective Λ we could not pin from the trace, §6.4); small f −15%; PJ32
and valveless air flow +30–40% (over-ingestion — same class of residual
in both intake models); everything else within ~±6%.  Note an earlier
calibration matched Argus f exactly (50.5) with Λch = Λ(Vc) and a 12 ms
linear burn — the trace analysis of §6.4 proved that internal structure
wrong (compensating errors), and the trace-faithful structure is kept
even though its Argus f drifts −10%.

### 6.3 Two attractors — why the misprinted eq. 10/11 "works" anyway

With instantaneous burn-on-arrival the limit cycle settles into a WEAK
attractor: shallow vacuum → short delay → heat lands during the intake
(anti-Rayleigh) → stays shallow.  The site's model reaches the STRONG
attractor because (a) the age-release avalanche puts all heat into the
compression stroke and (b) the burn-out tail sustains pressure through
the blowdown.  Implementation detail that mattered: releasing the delay
queue by AGE (cumulative-integral ring buffer, `engine.py`) — sampling
`dme(t−τ(t))` silently skips parcels whenever τ shrinks faster than one
step per step (which is exactly what happens during the avalanche), and
that lost heat is why earlier runs capped at ~40% of the reference
amplitude.

### 6.4 Reverse-engineering the valveless model from the reference trace

The site's last-cycle trace (`validation/ref_valveless_lastcycle.csv`)
samples p, T, va, ve, the pipe boundaries and all flows at 25 µs — dense
enough to identify the actual ODEs by numerically differentiating the
state variables and regressing against candidate formulations.  Findings
(each "fit" below is a least-squares identification on the trace):

1. **Intake-pipe mass flow** (exact to 4 digits): dme = μ·(p/(R·T))·ve·
   (Fe/Fa), with μ = 0.98 (`muv1`, flow into the chamber) / 0.90
   (`muve1`, flow out).  CHAMBER-side static density in *both*
   directions — implied μ from the trace: 0.9800±0.0000 / 0.9000±0.0001.
   Because the chamber is hot this admits ~6× less mass per unit ve than
   the paper's ambient-density eq. 13 — the single biggest cause of the
   old 10× over-ingestion.  Fresh (combustible) charge and the reported
   Gv count only the y=1 inflow (fit: Gv 0.0295 vs their 0.0297).
2. **Intake-pipe momentum**: ONE equation for the whole cycle,
   `dve/dt = (L/le)·[H/ρmix − Kξe·ve|ve|/2]` with the *ambient-air*
   drive H = (1/(γ0−1))·(1−p^((γ0−1)/γ0)) (signed) and the mixture
   density ρmix = y·ρa + (1−y)·ρ′ with the CONSISTENT weights (y = air
   fraction weights the air density) — i.e. the paper's suction eqs.
   72-77 applied in both directions with eq. 77's misprinted weights
   corrected.  Suction-phase fit: relRMS 0.9–2%, and the fitted
   Kξe = 1.296 exactly equals 1 + (1/0.98²−1) + (1/0.95²−1) +
   λ·le/De with their λ = 0.0244.  Expulsion fits best with
   Kξe ≈ 1.0–1.15 (theory 1 + (1/0.9²−1) + (1/0.95²−1) + λle/De
   = 1.49 over-damps; `Inlet.K_xi_out` overrides).  The payload's
   Λe = Fe·Le/Vk piston constants (`Lame1/Lame2`) fit far worse
   (relRMS 23–75%) — precomputed but evidently unused.  Boundary rate
   dy/dt = (L/le)·ve confirmed (fit 4.34–4.37 vs L/le = 4.33).
   Implemented in `pipes.intake_pipe_derivs_site/intake_pipe_flow_site`.
3. **Chamber volume**: the pressure-equation identity dp − (p/T)dT =
   Λch·R·T·Σdḿ fitted pointwise on the pre-burn suction phase gives
   Λch = Fa·L/Vkc with Vkc = Vc + Lk·(Fc+Fa)/2 (payload `Vkc`) — for
   ALL FOUR engines (fits 0.77/1.17/1.26/1.09 vs Λkc
   0.83/1.21/1.29/1.11; the payload's Vc-based Λ, 1.08/2.42/2.50/2.23,
   is excluded).  The Vc-based Λ is used ONLY in the exhaust-pipe piston
   equation (trace fit of dva/dt: A = 1.03 ≈ 1−0.05/Λ, Kξ = 1.77 ≈
   theory 1.73 with 1/Λ(Vc) in the D denominators).  Implemented as
   `Geometry.V_ch` → `prm.Lam_ch` for the chamber ODEs and the heat
   release (the valveless dq/dme = 33.35 with Λkc·(1/ρM) matches the
   trace's 33.0; their nug = 0.9778 equals our η(0.95) with η0 = 1.032
   to 4 digits).  This is why the old valveless ran 2× their frequency:
   with Λch(Vc) the linear resonance sits at ~205 Hz and the weak
   attractor is stable; with Λch(Vkc) it sits at ~100 Hz where the
   delay lands mid-compression and weak cycles amplify (§6.3).
4. **Burn-out law**: dq jumps to its maximum at the ignition avalanche
   and decays like (tend−t)^(c−1) with c ≈ 1.4–1.6 on every engine
   (log-log fit of the decay tail) — i.e. pool rate c·U/(tend−t), not
   the constant U/(tend−t).  `ModelOptions.burn_shape_c` (site presets
   1.5; small 1.8).  While the chamber is pressurised (p ≥ π(M)),
   freshly admitted charge JOINS the burning pool immediately (their
   traces show no re-releases after the avalanche; PJ32's dq rising
   from onset at p = 0.78 to its peak near p = 1 shows the p-gate);
   during the vacuum intake stroke charge must keep its own delay or
   the heat leaks into the intake and the oscillation collapses.
   Effective burn windows differ from the payload's taug = 10 ms:
   Argus 10.6 ms (✓), PJ32 7.0 ms, valveless 4.2 ms, small continuous
   (>cycle); per-preset `burn_time_s` carries the difference.
5. **Thrust**: the intake-jet term is ∫dme·ve over the expulsion
   (their `Reej = dme·ve`, fit 1.4063 = (Fe/Fa)·0.90 exactly), scaled
   by γ0·p̄0·Fa — reconstructing their Ren = 20.96 N as 12.7 (exhaust)
   + 8.0 (inlet jet) = 20.7 N.
6. **Unresolved**: the valveless ignition-delay coefficient — the
   avalanche fires when the oldest parcel's age reaches ≈1.15/p t.u.,
   2.2× the m0z = 0.523 in the payload (valved engines need no such
   factor); `m_frac` in the preset is empirical (1.25 after loop
   feedback).  The T-equation's flow coupling could not be pinned
   (collinear regressors at trace resolution); valved T_max stays ~20%
   cool.

**Verdict — paper vs website valveless formulation.**  The website's
(as identified above) is better on every count and is the default for
site presets (`valveless_model="site"`): (a) it reproduces the authors'
own reference cycle, which the printed eqs. 72-83 cannot (with the
printed ρpr weights the trace regression rejects the form outright —
LSQ scale 0.06, relRMS 7.5); (b) it is self-consistent where eq. 77
contradicts its own y-semantics (the site's code uses the weights the
paper *meant*); (c) its chamber-density mass flow keeps the admitted
charge physical (the paper's eq. 13 form over-ingests ~10× on the
site's geometry and runs away to p̄ ≈ 5.8).  The printed formulation
survives as `valveless_model="paper"` for reproducing the paper's own
small-valveless figures (13/19/26).

## 7. Quasi-1D gas-dynamic solver (`pulsejet/quasi1d.py`)

The "1-dimensional representation of gas flow in a resonant pipe" the
site names as the known higher-fidelity alternative, built out from the
paper-1 cross-check solver (`onedim.py`) into a full-engine model:
quasi-1D Euler (MUSCL+Rusanov, SSP-RK2) over the ENTIRE valveless duct
with variable area (steps, cones, flares, divergent tailpipes), Borda
junction losses, wall friction/heat loss, and the §6.4 combustion
closure applied per cell (charge scalar Y ages while convecting;
ignition at age = m_frac·(L/a0)/p̄, burn c·U/(tend−t)).  A metered fuel
inventory (supply rate + chamber-pressure cutoff) replaces the 0-D
"all air carbureted" assumption — without it the gas runs 2× too hot
and the frequency +25%.  Thrust: outflow-phase jet momentum of both
apertures (site convention; the conservative CV sum, which fully
charges sink-like suction drag, is reported as F_net_cv_N).

Validation (Maqbool UMD thesis research engine, papers/, presets
`maqbool_thesis(config=...)`, `scripts/run_q1d.py`):

| config | f sim | f meas | err | (Maqbool's own acoustic calc) |
|---|---|---|---|---|
| 1 (6"/30") | 165.4 | 160 | +3.4% | −2.5..+1.3% |
| 2a (6"/27") | 173.6 | 164 | +5.9% | −1.8..+1.8% |
| 2b (6"/24") | 175.7 | 168 | +4.6% | −0.6..+3.6% |
| 3a (4"/30") | 191.1 | 172 | +11% | +5.8..+12.2% |
| 3b (2"/30") | 239.5 | 211 | +14% | +3.3..+13.7% |

Grid-converged (<0.4% over dx 3-5 mm); chamber p [0.83,1.25] vs
measured ~[0.79,1.28]; mean sound speeds within ~8-10% (646 vs 599
chamber).  Same error pattern as the thesis's own 0.3d-correction
column (short inlets overshoot).

Wave Engine J-1 on the real unwrapped diverging duct (3.2"→4.5"
tailpipe): f = 93.4 Hz (claimed ~100), TSFC = 2.28 kg/(daN·h)
(claimed 1.9-2.4!), thrust split 72/28 exhaust/inlet (patent: ~60/40)
— but F ≈ 50 N vs claimed 178-236 N with the burn charge-limited at
11.3 kg/h fuel vs their 46: with geometry now represented, the
remaining gap is combustion intensity per cycle (mixing/injection),
consistent with §6.2's conclusion about their proprietary margin.

### 7.1 J-1 thrust-gap experiment (fixed geometry, combustion intensity)

Question: what combustion intensity would the J-1's estimated duct need
to reach its claimed 178-236 N?  Method: multiply the energy released
per kg of ingested charge (q_boost — locally richer/more complete burn,
i.e. the injection-technology lever) with the fuel inventory capped at
the datasheet's 46 kg/h so TSFC stays honest; sweep the burn window.

| q_boost | τg | F, N (ex/in) | Mf kg/h | TSFC | f, Hz | mode |
|---|---|---|---|---|---|---|
| 1.0 | 3 ms | 49.6 (36/14) | 11.3 | 2.28 | 93.4 | fundamental |
| 2.0 | 3 ms | 128.0 (90/38) | 25.8 | 2.02 | 89.8 | fundamental |
| **2.0** | **4 ms** | **147.3 (103/44)** | **27.0** | **1.84** | **88.2** | fundamental |
| 2.25 | 3 ms | 101.3 | 23.2 | 2.29 | 89.4 | fundamental |
| 2.5 | 4 ms | 99.3 | 23.2 | 2.34 | 91.1 | fundamental |
| ≥2.5 (3 ms), ≥3 | — | ~16 | ~6 | >3 | ~175 | FLIPPED to 2nd mode |

Findings: (a) ~2× the naive metered-fuel heat release, burned over
~35% of the cycle, takes the fixed geometry to 147 N at TSFC 1.84 —
~80% of the claimed thrust at better-than-claimed efficiency, with the
70/30 exhaust/inlet split holding; (b) pushing intensity further
DESTABILISES the fundamental into a ~175 Hz higher mode where thrust
collapses — a real phenomenon Wave Engine's own patent US10473058B2
addresses (quarter-wave/Helmholtz resonators tuned to kill unwanted
modes), i.e. their mode-control IP is plausibly what lets them run
hotter than this model can while staying on the fundamental; (c) the
remaining ~20-30% gap is within the geometry-estimate uncertainty
(±15-20% on areas) plus the unmodelled U-bend loss and ram-plenum
inlet.  Fuel at the optimum is 27 kg/h vs their 46 — consistent with
the real engine burning still more, in a mode this model cannot hold
stable.

### 7.2 Mode-control resonator, geometry OAT, flight conditions

Three follow-up studies on the J-1 quasi-1D model (17 cases,
`multiprocessing.Pool(8)`, dx = 5 mm, 0.25 s simulated each; all
§7.1-7.2 cases are reproducible via `scripts/j1_study.py`, which is
the promoted experiment harness — the J-1 duct is `wave_j1()`'s
`cfg.q1d_segments`, combustion intensity is the solver's `q_boost`).  Two new
solver features back them: (i) a lumped Helmholtz side branch
(`Q1DEngine(resonator=dict(x=..., d_neck=..., l_neck=..., V=...))`,
operator-split neck ODE + isentropic cavity, per patent US10473058B2);
(ii) flight boundary conditions (`V0`, `ram_sigma`) — bare inlet sits
in an aft-facing base region (p0 = p∞ − 0.15 q), a ram plenum
(US11867138B1) gives p0 = p∞ + σ·q; full temperature recovery;
`F_net_flight_N = F_jet − Me·V0`.  Defaults (`resonator=None, V0=0`)
leave all previous results bit-identical.

**Resonator (item 1).**  Baseline b=2.0/τg=4 ms, static: 147.3 N
(103 ex / 44 in), 88.2 Hz, TSFC 1.84, p [0.74, 1.73] bar-rel.
Findings, in the order they were learned:

- Sizing dominates everything: a 35 mm neck (~12% of local duct area)
  acts as an open leak and kills even the healthy baseline (147 → 3 N).
  Realistic sizing is 12 mm neck, 40 mm long (1.4% area); the branch
  sits at x = 2.4 m, on the diverging return leg.
- A tuned-to-175-Hz branch on the b=2.5–4 unstable cases DOES prevent
  the 175 Hz mode flip — frequency holds 88-94 Hz where the bare duct
  flips — qualitatively confirming the patent's mechanism.  But thrust
  stays collapsed (10-32 N): the mode is suppressed, the good limit
  cycle is not recovered.
- Control experiment: a branch tuned to 100 Hz (wrong frequency)
  behaves identically to the 175 Hz one (10.3 vs 9.8 N on b=2.5/3 ms).
  At engine amplitudes the neck's u|u| damping flattens the resonance
  curve — the branch is a broadband damper, not a notch filter, even
  at K_n = 0.2.  And on the healthy baseline it just costs thrust
  (147 → 103 N).  Verdict: in this model the resonator can stabilise
  frequency but cannot unlock the >147 N regime; whatever Wave Engine's
  resonators do at full scale needs physics (acoustic radiation,
  linear-regime Q) this lumped closure doesn't carry.

**Geometry one-at-a-time (item 2), all at b=2.0/τg=4 ms:**

| change (base value) | F, N (ex/in) | f, Hz | TSFC | note |
|---|---|---|---|---|
| — baseline | 147.3 (103/44) | 88.2 | 1.84 | fundamental |
| exit D 0.114→0.099 (straight return) | 156.5 | 83.3 | 2.02 | fundamental |
| exit D →0.128 | 31.5 | 97.0 | — | degraded |
| exit D →0.145 | 67.0 | 106.8 | — | degraded |
| inlet De 0.070→0.060 | 17.5 | 180.9 | — | FLIPPED |
| **inlet De →0.080** | **207.9 (131/77)** | **79.3** | **1.60** | **fundamental; p [0.77, 2.13]** |
| inlet le 0.28→0.20 | 36.7 | 193.7 | — | FLIPPED |
| inlet le →0.36 | 5.5 | 159 | — | flipped/dead |
| return leg 1.52→1.22 | 26.0 | — | — | degraded |
| return leg →1.82 | 18.4 | 158.6 | — | flipped |

The inlet diameter is the dominant lever: +14% De (within the ±15-20%
photo-estimate uncertainty) admits enough extra charge to reach
**207.9 N at TSFC 1.60 — inside the J-1's claimed 178-236 N band** with
the claimed ~100 Hz still plausible (79 Hz here; f was already −6% low
at baseline).  So claimed thrust needs NO exotic physics beyond §7.1's
2× burn intensity — just the upper end of the geometry uncertainty.
Equally notable: the design space is razor-edged — most single changes
of ±15-25% either flip the mode or collapse thrust, consistent with
Wave Engine describing extensive proprietary optimisation.

**Flight (item 3), b=2.0/τg=4 ms:**

| inlet | V0, m/s | F_jet, N | F_net = F−Me·V0, N | note |
|---|---|---|---|---|
| bare (base region) | 45 | 152.9 | 140.8 | −4% vs static |
| bare | 89 (200 mph) | 154.8 | 130.2 | −12% |
| bare | 134 (300 mph) | 148.0 | 109.1 | −26% |
| ram plenum σ=0.8 | 89 | 182.5 | 163.3 | **+25% over bare** |
| ram plenum σ=0.8 | 134 | 153.1 | 112.6 | TSFC 3.22, f→107, p_min 0.58 — over-driven |

Pulsejets' classic gentle thrust lapse reproduces (net −12% at
200 mph).  The ram plenum recovers it and more at cruise — net thrust
at 200 mph exceeds the static bare value, validating the intent of
US11867138B1.  At 300 mph the plenum over-pressurises the intake
(p_min drops to 0.58, cycle degrades toward the high mode, TSFC
doubles): σ needs to be scheduled with speed, which is presumably why
the patent describes a *valved/adjustable* plenum.

### 7.3 Combination sweep: the stable pocket around De=0.080

The §7.2 one-at-a-time view left open whether the 207.9 N point is a
lucky spike or part of a region.  `scripts/j1_sweep.py` crosses the
four levers that mattered (93 cases, dx 5 mm, 0.25 s, ~25 min at 14
cores): inlet De {0.065..0.085 step 0.005}, exit D {0.114, 0.128},
q_boost {1.5, 2, 2.5}, τg {3, 4, 5 ms}, plus a De refinement
{0.0825, 0.0875, 0.090} at the §7.1 point.  Every case is classified:
fundamental (70-115 Hz; "BAND" if also 178-236 N), flipped (>140 Hz),
or dead.  Outcome: 56 fundamental / 32 flipped / 5 in-band / 0 dead.

**The claimed band is a connected pocket, not a point** — all in-band
cells lie in {exit 0.114, q_boost=2, τg 3-4 ms, De ≥ 0.080}.  The De
ridge at the §7.1 combustion point (b=2, τg=4 ms, exit 0.114):

| De | f, Hz | F, N | TSFC | class |
|---|---|---|---|---|
| 0.065 | 90.2 | 80.6 | 2.19 | fundamental |
| 0.070 (baseline) | 88.2 | 147.3 | 1.84 | fundamental |
| 0.075 | 82.0 | 176.2 | 1.68 | fundamental |
| **0.080** | **79.3** | **207.9** | **1.60** | **in band** |
| 0.0825 | 80.7 | 196.5 | 1.61 | in band |
| 0.085 | 83.4 | 171.5 | 1.56 | fundamental (local dip) |
| 0.0875 | 80.1 | 205.9 | 1.59 | in band |
| 0.090 | 80.1 | 212.6 | 1.58 | in band |

The De gain saturates at ~210 N by De 0.0875-0.090 (TSFC settles at
1.58); the dip at exactly 0.085 (−35 N, f up 3 Hz) shows ±20 N of
timing-interference wiggle along the ridge.  The sweep's peak is
215.6 N / TSFC 1.50 at De=0.085, τg=3 ms — and all 5 of its grid
neighbours keep the fundamental, but two of them lose >80% of the
thrust (De→0.080 at 3 ms: 40.9 N; b→1.5: 22.6 N), so the 4 ms column
is the ridge to operate on.

**Margins around the 207.9 N cell** (one grid step each way): mode is
fairly robust — 6 of 7 neighbours hold the fundamental (only
b→1.5 flips) — but performance is not: b→2.5 gives 102.9 N,
τg→5 ms gives 115.3 N, exit→0.128 gives 28.4 N, τg→3 ms gives
40.9 N.  Only the De direction keeps thrust (171-213 N).  So the
§7.2 "razor-edged" verdict refines to: *anisotropic* — a wide, flat
ridge along inlet size, cliffs along exit size, intensity and burn
time.

**Mode selection is non-monotonic in combustion intensity.**  §7.1
found flips *above* the best point; the sweep shows b=1.5 at exit
0.114 flips to ~165-180 Hz almost everywhere too — too little heat
per cycle and the fundamental also loses to the parasitic mode.  The
fundamental owns only a b≈2±0.25 window (De-dependent).

**Exit size trades mode stability against amplitude.**  At exit 0.128
(+12%) the b=1.5 rows hold the fundamental where 0.114 flips (the
larger opening damps the higher mode), but at b≥2 the pressure ratio
is dumped (p_max 1.2-1.5) and thrust collapses to 10-30 N — the same
broadband-damping trade as the §7.2 resonator, made of duct area
instead of a side branch.

**Frequency caveat**: every in-band cell sits at 79-81 Hz vs the
J-1's claimed ~100 Hz — in this model the thrust is bought with a
deeper-breathing, lower-frequency cycle.  Matching 200 N *and*
100 Hz simultaneously would need a different duct (shorter tail
and/or faster combustion than τg=4 ms), which is the natural next
question for the mixing-limited combustion closure.

Recommended model operating point: **De 0.0875-0.090, exit 0.114,
q_boost 2, τg 4 ms → 206-213 N, TSFC 1.58, f 80 Hz**, with
first-neighbour mode stability in every direction except b→1.5.

### 7.4 OpenFOAM cross-check (axisymmetric CFD, `openfoam/`)

Are the §7.3 numbers feasible under more rigorous modelling?  Staged
protocol against OpenFOAM v2606 (rhoPimpleFoam, 4° axisymmetric
wedge, ~10k cells, the unwrapped duct radiating into plenums at both
apertures so end effects/jets EMERGE instead of being closures; mesh
generated from the `wave_j1()` preset itself by `openfoam/genmesh.py`).

**Stage 1 — cold acoustic ring-down** (`openfoam/ringdown`,
`compare_ringdown.py`): +5 kPa chamber pulse, chamber-probe spectra,
quasi-1D run inert (q_mass=0) with the same pulse.  Result:

| mode | quasi-1D, Hz | OpenFOAM, Hz | Δ |
|---|---|---|---|
| 1 | 55.5 | 52.8 | +5.1% |
| 2 | 94.6 | 89.2 | +6.1% |
| 3 (the "flip" mode) | 159.5 | 147.7 | +8.0% |
| 4 | 226.0 | 210.8 | +7.2% |
| 5 | 289.6 | 270.4 | +7.1% |

The non-harmonic mode ladder matches structurally (spacing ratios
1:1.70:2.87:4.07 vs 1:1.69:2.80:3.99 — the resonator-stack physics
of the quasi-1D model is right), but every mode sits **5-8% high**:
the 2-D duct is acoustically slower than the 0.65·De/0.5·D_exit
end-correction closure + 1-D area-change treatment assumes.  Note
the sign: the quasi-1D end corrections are already LARGER than
flanged-piston theory, so the residual is genuinely
multidimensional (added inertance at the cone/steps), not a bad end
correction.  Implication: quasi-1D frequencies for this engine
family carry a systematic +5-8%; the §7.3 in-band pocket's 79-81 Hz
maps to ~74-76 Hz under CFD acoustics — further from, not closer
to, the J-1's claimed ~100 Hz.

**Stage 2 — prescribed-heat cycling engine** (`openfoam/cycle`,
`extract_heat.py` → `gen_heat_fvoptions.py`, `analyze_cycle.py`):
the De=0.080/q_boost=2/τg=4 ms limit cycle's phase-averaged heat
release (412.5 kW mean, 5.2 kJ/cycle) replayed as a volumetric
chamber source in CFD (JANAF air, kOmegaSST, Tw=900 K), run twice —
forced at the quasi-1D 79.26 Hz (strict same-input) and at the
ring-down-corrected 74.75 Hz (resonance-matched, mean power held).
Wall forces integrated per assembly and fold-mapped
(F = Fx_fwd − Fx_ret, U-bend reported as an uncertainty band) give
the CFD-truth thrust that adjudicates the jet vs conservative-CV
bookkeeping (§7).  [results follow]
