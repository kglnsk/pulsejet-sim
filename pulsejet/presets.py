"""Engine presets.

Geometry of the historical engines is approximate (assembled from the
validation sources cited by the paper: Manganiello 1945 / Litke 2005 /
Simpson 2004); the paper itself publishes only the small-valved UI example
(Fig. 12).  Table 4 of the paper gives the validation targets:

    Argus As 109-014 : thrust ≈ 2900 N, f ≈ 50 Hz, TSFC ≈ 3.3 kg/(daN h),
                       specific thrust ≈ 710 m/s
    Solar PJ32       : thrust ≈ 450 N,  f ≈ 76 Hz, TSFC ≈ 3.2 kg/(daN h)
"""
from .config import (EngineConfig, Geometry, Fuel, Valve, Inlet, Operating,
                     ModelOptions)


def small_valved(**opt):
    """The paper's UI default 'Small valved' engine (Fig. 12)."""
    return EngineConfig(
        name="small-valved",
        geometry=Geometry(L=0.800, Da=0.040, Dc=0.080, Lc=0.100, Lk=0.150),
        fuel=Fuel(Hu=44.0e6, L0=14.9, r_f=1.219, lam_c=0.95, eta0=0.72),
        # compliant petal: opens fully at Δp ≈ 0.05·p0 (quasistatic lift
        # 1.5Δp/S reaches ymax/l); stiffer petals fail to bootstrap the
        # weak early cycles and the oscillation dies (see NOTES.md)
        valve=Valve(N0=8, l=0.030, delta=0.0002, b1=0.006, b2=0.010,
                    deL=0.0008, y_max=0.0035, d_hole=0.008),
        inlet=Inlet(kind="valved", entry="direct", sigma=0.9),
        operating=Operating(H=0.0, M0=0.0),
        options=ModelOptions(**opt),
    )


def argus_as014(**opt):
    """Argus As 109-014 (V-1 engine), test-bench conditions (M0=0).

    Table-4 targets: 2900 N, 50 Hz, TSFC 3.3 kg/(daN h), Fs 710 m/s.
    With this calibration (V=0.22 m³ -> Λ=1.71, tau_coeff=4) the model
    gives f≈44 Hz, p∈[0.71,1.75], Fs≈690, TSFC≈3.7 — specific metrics on
    target, absolute thrust/air flow ~2x low (see NOTES.md §3).
    """
    opt.setdefault("tau_coeff", 4.0)
    return EngineConfig(
        name="argus-as014",
        geometry=Geometry(L=3.00, Da=0.400, Dc=0.560, Lc=0.900, Lk=0.600,
                          V=0.22),
        fuel=Fuel(Hu=43.5e6, L0=14.7, r_f=1.219, lam_c=0.95, eta0=0.72),
        valve=Valve(N0=80, l=0.050, delta=0.00025, b1=0.020, b2=0.030,
                    deL=0.002, y_max=0.007, d_hole=0.025, b_over_d=0.12),
        inlet=Inlet(kind="valved", entry="direct", sigma=0.9),
        operating=Operating(H=0.0, M0=0.0, Cx=0.045),
        options=ModelOptions(**opt),
    )


def solar_pj32(**opt):
    """Solar PJ32 (KD2G-2 Firefly target-drone engine), test bench."""
    return EngineConfig(
        name="solar-pj32",
        geometry=Geometry(L=1.60, Da=0.130, Dc=0.190, Lc=0.350, Lk=0.250),
        fuel=Fuel(Hu=43.5e6, L0=14.7, r_f=1.219, lam_c=0.95, eta0=0.72),
        valve=Valve(N0=20, l=0.035, delta=0.0002, b1=0.012, b2=0.018,
                    deL=0.0012, y_max=0.004, d_hole=0.014),
        inlet=Inlet(kind="valved", entry="direct", sigma=0.9),
        operating=Operating(H=0.0, M0=0.0, Cx=0.05),
        options=ModelOptions(**opt),
    )


def small_valveless(**opt):
    """Small valveless engine (paper Figs. 13/19/26 test case)."""
    return EngineConfig(
        name="small-valveless",
        geometry=Geometry(L=0.700, Da=0.045, Dc=0.100, Lc=0.120, Lk=0.120),
        fuel=Fuel(Hu=46.0e6, L0=15.7, r_f=1.317, lam_c=0.95, eta0=0.72),
        inlet=Inlet(kind="valveless", le=0.300, De=0.050, Ne=1,
                    delta_c=0.2, xi_c=0.5),
        operating=Operating(H=0.0, M0=0.0, Cx=0.2),
        options=ModelOptions(**opt),
    )


# ---------------------------------------------------------------------------
# Presets mirroring the authors' own web implementation (pulsejet-sim.com).
# Parameters were extracted from the site's client-side initialisation code
# and are byte-exact to what its "default engine" buttons send to the
# calculation server (captured payloads in validation/params_*.json).
# Key differences from the paper-based presets above:
#   * L = Lre + Lk + Lc/2 (pipe + cone + half chamber), NOT the pipe alone;
#   * Λ uses the CYLINDRICAL chamber volume only:  Λ = Fa·L/(Fc·Lc);
#   * fixed valve discharge coefficient μv (0.38 small / 0.489 Argus wedge
#     grate, Da-dependent), reverse resistance = Kmu·forward (Kmu=1.5);
#   * wedge-grate valve area F0 = N0·ymax·(b2−2·deL), linear in lift;
#   * max combustion completeness nug0 = 0.9·0.6 = 0.54 (valved),
#     1.72·0.6 = 1.032 (valveless);
#   * ignition delay τ = m0z·θ^{1.16(1−1/T)}/p with m0z = 0.6(1.1−0.278·Da)
#     and θ = 0.48  ->  confirms the paper's eq. 11 "0.01" is a misprint;
#   * petal rebound (COR) = 0.5;  pipe μ: 0.98 chamber end, 0.82 free end.
# Site reference results (validation/ref_*.json, their server, defaults):
#   Argus:     Ren=3117.8 N, fc=50.5 Hz, Gv=3.89 kg/s, TSFC=3.15, Ryd=749,
#              p/p0 in [0.580, 2.231], Tw=1402 K
#   small:     Ren=27.6 N, fc=148.1 Hz, TSFC=3.36, p in [0.621, 2.181]
#   valveless: Ren=21.0 N, fc=102.0 Hz, TSFC=3.58, p in [0.749, 1.802]
# ---------------------------------------------------------------------------

def _m0z(Da):
    """The authors' ignition-delay coefficient m0z = 0.6·(1.1 − 0.2778·Da)."""
    return 0.6 * (1.1 - 0.2777778 * Da)


def argus_site(**opt):
    """Argus As 014 exactly as pulsejet-sim.com's 'Argus-014 V-1' default."""
    opt.setdefault("m_frac", _m0z(0.39))          # 0.595
    opt.setdefault("tau_coeff", 1.0)
    opt.setdefault("burn_time_s", 0.010)          # their taug = tstr/fc0
    opt.setdefault("burn_shape_c", 1.5)           # trace decay exponent
    opt.setdefault("theta_ign", 0.48)
    opt.setdefault("mu_c", 0.98)
    opt.setdefault("mu_c_rev", 0.98)
    opt.setdefault("xi_c_nozzle", 1.0 / 0.98 ** 2 - 1.0
                   + 1.0 / 0.82 ** 2 - 1.0)       # 0.528
    opt.setdefault("inlet_channel_valved", True)
    opt.setdefault("n_cycles", 10)
    return EngineConfig(
        name="argus-site",
        geometry=Geometry(L=3.045, Da=0.390, Dc=0.570, Lc=0.590, Lk=0.800,
                          V=0.15055375933982024,   # Vc (pipe Λ)
                          V_ch=0.3004077289160534,  # Vkc (chamber Λch)
                          Lp=1.950),
        fuel=Fuel(Hu=44.0e6, L0=14.9, r_f=1.219, lam_c=0.95, eta0=0.54),
        valve=Valve(N0=270, l=0.035, delta=0.00025, b1=0.038, b2=0.038,
                    deL=0.002, y_max=0.008, beta=0.5,
                    area_model="linear", F0=0.07344, mu_v=0.4893313),
        inlet=Inlet(kind="valved", entry="direct", sigma=0.9,
                    Fe=0.0804247719318987, le=0.280, De=0.320),
        operating=Operating(H=0.0, M0=0.0, Cx=0.045),
        options=ModelOptions(**opt),
    )


def small_valved_site(**opt):
    """Small valved engine exactly as pulsejet-sim.com's default."""
    opt.setdefault("m_frac", _m0z(0.04))          # 0.653
    opt.setdefault("tau_coeff", 1.0)
    # their taug = 10 ms exceeds this engine's ~7 ms cycle: the reference
    # trace burns CONTINUOUSLY (dq never reaches zero, peak mid-cycle);
    # 7 ms with a steeper burn-out (c=1.8, from the trace) matches best
    opt.setdefault("burn_time_s", 0.007)
    opt.setdefault("burn_shape_c", 1.8)
    opt.setdefault("theta_ign", 0.48)
    opt.setdefault("mu_c", 0.98)
    opt.setdefault("mu_c_rev", 0.98)
    opt.setdefault("xi_c_nozzle", 1.0 / 0.98 ** 2 - 1.0
                   + 1.0 / 0.82 ** 2 - 1.0)
    opt.setdefault("inlet_channel_valved", True)
    opt.setdefault("n_cycles", 10)
    return EngineConfig(
        name="small-valved-site",
        geometry=Geometry(L=1.000, Da=0.040, Dc=0.080, Lc=0.100, Lk=0.150,
                          V=5.02654824574367e-4,     # Vc (pipe Λ)
                          V_ch=9.738942261302156e-4,  # Vkc (chamber Λch)
                          Lp=0.800),
        fuel=Fuel(Hu=44.0e6, L0=14.9, r_f=1.219, lam_c=0.95, eta0=0.54),
        # flat grate with 12 round holes D0=10.04 mm auto-derived by the
        # site from Dc; petal l=23.0 mm, b1=5.85, b2=14.04 mm
        valve=Valve(N0=12, l=0.0230, delta=0.0002,
                    b1=0.005853981633974482, b2=0.01403716244724632,
                    deL=0.002, y_max=0.006, beta=0.5,
                    area_model="round_holes", d_hole=0.010040,
                    F0=9.494957684183479e-4, mu_v=0.38),
        inlet=Inlet(kind="valved", entry="direct", sigma=0.9,
                    Fe=9.621127501618742e-4, le=0.100, De=0.035),
        operating=Operating(H=0.0, M0=0.0, Cx=0.045),
        options=ModelOptions(**opt),
    )


def valveless_site(**opt):
    """Valveless engine with pulsejet-sim.com's default parameters, run
    with the intake-pipe formulation reverse-engineered from the site's
    own reference trace (options.valveless_model="site", NOTES.md §6.4):
    one air-drive momentum equation with the consistent-weight mixture
    density, chamber-side density in the inlet mass flow (μ 0.98/0.90),
    Kξe = 1 + ξends + λT·le/De.  Site reference (validation/):
    Ren=21.0 N, fc=102.0 Hz, Gv=0.0297 kg/s, TSFC=3.58, p in
    [0.749, 1.802], Tw=1393 K.

    m_frac is empirical: the trace's ignition avalanche fires when the
    oldest parcel's age reaches ~1.15/p t.u. -- 2.2× the m0z=0.523 the
    payload carries (the site's valveless delay clearly gets an extra
    factor we could not identify; m_frac here reproduces the observed
    avalanche phase after loop feedback).  burn_time matches the trace's
    observed burn window (4.2 ms; the payload's taug=10 ms is NOT what
    its valveless trace shows), Kw the trace's kqw=0.5 wall-loss cut.
    """
    opt.setdefault("valveless_model", "site")
    opt.setdefault("m_frac", 1.25)                # trace: avalanche at t·p≈1.15
    opt.setdefault("tau_coeff", 1.0)
    opt.setdefault("burn_time_s", 0.003)          # trace burn window ~4 ms
    opt.setdefault("burn_shape_c", 1.5)           # trace decay exponent
    opt.setdefault("Kw", 1.0)                     # their kqw=0.5 valveless cut
    opt.setdefault("q_start_mult", 3.0)           # startup air-jet kick
    opt.setdefault("theta_ign", 0.48)
    opt.setdefault("lambda_T", 0.0244)            # their Lamb0
    opt.setdefault("mu_c", 0.98)
    opt.setdefault("mu_c_rev", 0.98)
    opt.setdefault("xi_c_nozzle", 1.0 / 0.98 ** 2 - 1.0
                   + 1.0 / 0.82 ** 2 - 1.0)
    opt.setdefault("n_cycles", 10)
    return EngineConfig(
        name="valveless-site",
        geometry=Geometry(L=1.300, Da=0.040, Dc=0.080, Lc=0.300, Lk=0.150,
                          V=1.5079644737231006e-3,   # Vc (pipe Λ)
                          V_ch=0.0019792033717615696,  # Vkc
                          Lp=1.000),
        fuel=Fuel(Hu=44.0e6, L0=15.0, r_f=1.219, lam_c=0.95, eta0=1.032),
        inlet=Inlet(kind="valveless", le=0.300, De=0.050, Ne=1,
                    delta_c=0.2, xi_c=0.5,
                    mu_in=0.98, mu_out=0.90, mu_free=0.95),
        operating=Operating(H=0.0, M0=0.0, Cx=0.2),
        options=ModelOptions(**opt),
    )


def wave_j1(**opt):
    """Wave Engine Corp J-1 (UAV valveless pulsejet) — reconstruction.

    Public data (Aug 2026): J-1-3 datasheet — max static thrust
    178-236 N, 7.5 kg, SFC 1.9-2.4 lb/(lbf·h) ≈ 1.9-2.4 kg/(daN·h),
    ~100 Hz operating frequency, envelope 14×32×163 cm, gasoline
    (Jet-A optional); U-folded Lockwood-style layout, both apertures
    aft (company renders); founder's UMD thesis in papers/
    (Maqbool_umd_0117E_16866.pdf) gives the acoustic design method.
    Exact duct dimensions are proprietary; the geometry here is
    photo/acoustics-estimated (chamber ID ~13.4 cm × 34 cm, cone
    ~17 cm to a ~10 cm-mean diverging tailpipe ~2.3 m unwrapped,
    inlet ~7.5 cm × 28 cm) and the U-fold is modelled unwrapped
    (straight).  Runs on the "site" valveless model (NOTES.md §6.4)
    with the valveless-site combustion/wall closures.  Exploratory —
    NOT calibrated against any J-1 test data.

    Result with these closures: ~70 N at ~78 Hz, TSFC ≈ 3.9, p in
    [0.75, 2.19] — a classic Lockwood-type engine of this size.  The
    real J-1 claims 178-236 N at TSFC ≈ 2 (specific thrust ~1275 m/s
    vs the classic ~700): the model quantifies how far Wave Engine's
    proprietary acoustic optimisation sits beyond classic-pulsejet
    closures (~2.5-3× on thrust, ~40%% on TSFC).  NOTE: this geometry
    family is near a stability edge of the model — several nearby
    parameter corners (e.g. Da ≤ 0.105 m with le = 0.22 m) blow up
    during startup and are flagged started=False.

    Quasi-1D (`cfg.q1d_segments`, scripts/j1_study.py, NOTES §7-7.2):
    the unwrapped U-folded duct with the diverging return leg.  Plain
    closures give 49.6 N / 93.4 Hz / TSFC 2.28 / split 72:28; with
    q_boost=2, burn_time_s=0.004 (best stable combustion intensity):
    147.3 N / 88.2 Hz / TSFC 1.84, and inlet De 0.070→0.080 (inside
    the photo-estimate error) reaches 207.9 N / TSFC 1.60 — inside
    the claimed band.  Higher intensity flips to a ~175 Hz mode.
    The combination sweep (scripts/j1_sweep.py, NOTES §7.3) maps a
    connected in-band pocket along De 0.080-0.090 (up to ~213 N,
    TSFC 1.58) with cliffs along exit size, q_boost and burn window.
    """
    opt.setdefault("valveless_model", "site")
    opt.setdefault("m_frac", 1.0)                 # valveless empirical class
    opt.setdefault("tau_coeff", 1.0)
    opt.setdefault("burn_time_s", 0.003)          # ~30% of the ~11 ms cycle
    opt.setdefault("burn_shape_c", 1.5)
    opt.setdefault("Kw", 1.0)
    opt.setdefault("q_start_mult", 3.0)
    opt.setdefault("theta_ign", 0.48)
    opt.setdefault("lambda_T", 0.0244)
    opt.setdefault("mu_c", 0.98)
    opt.setdefault("mu_c_rev", 0.98)
    opt.setdefault("xi_c_nozzle", 1.0 / 0.98 ** 2 - 1.0
                   + 1.0 / 0.82 ** 2 - 1.0)
    opt.setdefault("n_cycles", 12)
    opt.setdefault("max_time", 80.0)
    cfg = EngineConfig(
        name="wave-j1",
        geometry=Geometry(L=2.675, Da=0.110, Dc=0.134, Lc=0.340, Lk=0.165,
                          V=4.79489e-3,            # Vc (pipe Λ)
                          V_ch=6.74238e-3,          # Vc + Lk·(Fc+Fa)/2
                          Lp=2.340),
        fuel=Fuel(Hu=44.0e6, L0=14.7, r_f=1.219, lam_c=0.95, eta0=1.032),
        inlet=Inlet(kind="valveless", le=0.280, De=0.075, Ne=1,
                    delta_c=0.2, xi_c=0.5,
                    mu_in=0.98, mu_out=0.90, mu_free=0.95),
        operating=Operating(H=0.0, M0=0.0, Cx=0.2),
        options=ModelOptions(**opt),
    )
    # quasi-1D duct: the U-fold unwrapped straight, both apertures aft.
    # Datasheet fuel rate 46 kg/h; inlet 0.070 here (independent duct
    # estimate; the 0-D Inlet.De=0.075 sits mid-uncertainty).
    cfg.q1d_kwargs = dict(Mf_kg_h=46.0, kq=1.0, Tw=900.0)
    cfg.q1d_segments = [
        (0.65 * 0.070, 0.070, 0.070),     # inlet end correction
        (0.280, 0.070, 0.070),            # inlet pipe
        (0.340, 0.134, 0.134),            # chamber
        (0.165, 0.134, 0.081),            # cone to 3.2"
        (0.580, 0.081, 0.081),            # forward leg
        (0.230, 0.081, 0.099),            # U-bend region (as duct)
        (1.520, 0.099, 0.114),            # diverging return leg
        (0.5 * 0.114, 0.114, 0.114),      # exit end correction
    ]
    return cfg


def maqbool_thesis(config="1", **opt):
    """Maqbool's UMD-thesis research valveless pulsejet (papers/
    Maqbool_umd_0117E_16866.pdf, ch. 2) — the validation case for the
    quasi-1D solver (`pulsejet/quasi1d.py`, scripts/run_q1d.py).

    Chamber ID 3.07"×6.9", taper 2" to 1.38", tailpipe 1.38"×18.5" +
    telescoping 1.61" section, 1" flare to 2.25"; inlet ID 1.05".
    Five tested configurations (Table 2-1) with measured frequencies
    (Table 2-2): "1" 6"/30" 160 Hz, "2a" 6"/27" 164 Hz, "2b" 6"/24"
    168 Hz, "3a" 4"/30" 172 Hz, "3b" 2"/30" 211 Hz.  Propane.
    The exact duct profile (steps + flare the generic mesh builder
    cannot express) is attached as `cfg.q1d_segments`.
    """
    inlet_len = {"1": 0.1524, "2a": 0.1524, "2b": 0.1524,
                 "3a": 0.1016, "3b": 0.0508}[config]
    tail_tot = {"1": 0.762, "2a": 0.6858, "2b": 0.6096,
                "3a": 0.762, "3b": 0.762}[config]
    De, Dc, Da = 0.0267, 0.078, 0.0351
    D2, Dfl = 0.0409, 0.0572
    Lc, Lk, Lfl = 0.175, 0.051, 0.0254
    l2 = tail_tot - 0.470 - Lfl              # telescoping-section length
    L_site = tail_tot + Lk + Lc / 2.0        # site L convention (for τ)
    opt.setdefault("valveless_model", "site")
    opt.setdefault("m_frac", 1.0)            # q1d uses 0.5× this
    opt.setdefault("burn_time_s", 0.002)
    opt.setdefault("burn_shape_c", 1.5)
    opt.setdefault("lambda_T", 0.0244)
    cfg = EngineConfig(
        name=f"maqbool-thesis-{config}",
        geometry=Geometry(L=L_site, Da=Da, Dc=Dc, Lc=Lc, Lk=Lk,
                          Lp=tail_tot),
        fuel=Fuel(Hu=46.35e6, L0=15.67, r_f=1.317, lam_c=0.95,
                  eta0=1.032),
        inlet=Inlet(kind="valveless", le=inlet_len, De=De, Ne=1,
                    mu_in=0.98, mu_out=0.90, mu_free=0.95),
        operating=Operating(H=0.0, M0=0.0, Cx=0.2),
        options=ModelOptions(**opt),
    )
    # quasi-1D closures validated against the thesis measurements
    # (frequency +3..+14% over the 5 configs, amplitude and mean sound
    # speeds within ~10%; see NOTES.md §7): metered propane with the
    # 6 psig supply-pressure cutoff, wall at ~700 K
    cfg.q1d_kwargs = dict(Mf_kg_h=1.5, p_fuel_cutoff=101325.0 + 41368.0,
                          kq=1.0, Tw=700.0)
    ec_in, ec_out = 0.65 * De, 0.5 * Dfl     # thesis end corrections
    cfg.q1d_segments = [
        (ec_in, De, De),
        (inlet_len, De, De),
        (Lc, Dc, Dc),
        (Lk, Dc, Da),
        (0.470, Da, Da),
        (l2, D2, D2),
        (Lfl, D2, Dfl),
        (ec_out, Dfl, Dfl),
    ]
    return cfg


def solar_pj32_site(**opt):
    """Solar PJ32 exactly as pulsejet-sim.com's hidden 'Solar' preset
    (complete parameter object hardcoded in the site's JS, including
    taug=10 ms).  Site reference run: Ren=438.3 N, fc=75.9 Hz, TSFC=3.27,
    Ryd=721, p in [0.636, 2.003] — right on the real engine's 450 N /
    76 Hz / 3.2 / 735 (Table 4)."""
    opt.setdefault("m_frac", 0.6324999978)        # _m0z(0.165)
    opt.setdefault("tau_coeff", 1.0)
    opt.setdefault("burn_time_s", 0.0065)         # trace burn window 7 ms
    opt.setdefault("burn_shape_c", 1.5)           # trace decay exponent
    opt.setdefault("theta_ign", 0.48)
    opt.setdefault("mu_c", 0.98)
    opt.setdefault("mu_c_rev", 0.98)
    opt.setdefault("xi_c_nozzle", 1.0 / 0.98 ** 2 - 1.0
                   + 1.0 / 0.82 ** 2 - 1.0)
    opt.setdefault("inlet_channel_valved", True)
    opt.setdefault("n_cycles", 12)
    opt.setdefault("max_time", 80.0)
    return EngineConfig(
        name="solar-pj32-site",
        geometry=Geometry(L=1.8425, Da=0.165, Dc=0.216, Lc=0.483,
                          Lk=0.610, V=0.017698828231640658,  # Vc
                          V_ch=0.03539681294394271,  # Vkc
                          Lp=0.991),
        fuel=Fuel(Hu=44.0e6, L0=15.0, r_f=1.219, lam_c=0.95, eta0=0.54),
        valve=Valve(N0=16, l=0.035, delta=0.0002, b1=0.137, b2=0.137,
                    deL=0.016, y_max=0.0075, beta=0.5,
                    area_model="linear", F0=0.01176, mu_v=0.49),
        inlet=Inlet(kind="valved", entry="direct", sigma=0.9,
                    Fe=0.016741547250980007, le=0.180, De=0.146),
        operating=Operating(H=0.0, M0=0.0, Cx=0.045),
        options=ModelOptions(**opt),
    )


PRESETS = {
    "small-valved": small_valved,
    "argus": argus_as014,
    "pj32": solar_pj32,
    "small-valveless": small_valveless,
    "argus-site": argus_site,
    "small-site": small_valved_site,
    "valveless-site": valveless_site,
    "pj32-site": solar_pj32_site,
    "wave-j1": wave_j1,
    "thesis": maqbool_thesis,
}
