"""Pulsejet working-cycle integrator (main computation core).

Assembles the 0-D chamber model (chamber.py), the 'liquid piston' pipe
models (pipes.py) and the petal-valve model (valve.py) into the complete
cycle described by the main paper, and integrates it with the 2nd-order
Runge-Kutta (Heun) method at a fixed dimensionless step (paper, p.18).

Batch-first design: every state variable is an array of shape (B,); a
single engine is simply B=1.  Passing `backend="cupy"` runs the identical
code on GPU for large design sweeps.
"""
import math
import numpy as np

from . import gas, chamber, pipes, valve
from .config import EngineConfig


# ----------------------------------------------------------------------
# Parameter bundle
# ----------------------------------------------------------------------

class Params:
    """Dimensionless parameter arrays (B,) + shared scalars."""
    pass


def _stack(vals, xp):
    return xp.asarray(np.asarray(vals, dtype=float))


def build_params(configs, xp=np):
    if isinstance(configs, EngineConfig):
        configs = [configs]
    kinds = {c.inlet.kind for c in configs}
    if len(kinds) != 1:
        raise ValueError("all configs in a batch must share inlet.kind")
    o0 = configs[0].options
    prm = Params()
    prm.xp = xp
    prm.B = len(configs)
    prm.kind = kinds.pop()
    prm.gamma0 = gas.GAMMA0
    prm.cp0 = gas.cp0_bar()

    # ambient / flight ------------------------------------------------
    p0, T0 = zip(*(gas.isa_atmosphere(c.operating.H) for c in configs))
    prm.p0_bar = _stack(p0, xp)
    prm.T0_bar = _stack(T0, xp)
    prm.a0_bar = xp.sqrt(gas.GAMMA0 * gas.R0_BAR * prm.T0_bar)
    prm.rho0_bar = prm.p0_bar / (gas.R0_BAR * prm.T0_bar)
    prm.M0 = _stack([c.operating.M0 for c in configs], xp)
    prm.Vn_bar = prm.M0 * prm.a0_bar
    prm.tauM = gas.tau_M(prm.M0)
    prm.piM = gas.pi_M(prm.M0)
    prm.Cx = _stack([c.operating.Cx for c in configs], xp)
    prm.Ra = 1.0
    prm.Ta = 1.0

    # geometry --------------------------------------------------------
    g = [c.geometry for c in configs]
    prm.L = _stack([x.L for x in g], xp)
    prm.Da = _stack([x.Da for x in g], xp)
    prm.DK = _stack([x.Dc for x in g], xp)
    prm.LK = _stack([x.Lc + x.Lk for x in g], xp)
    prm.Fa = _stack([x.Fa for x in g], xp)
    prm.FK = _stack([x.Fk for x in g], xp)
    prm.V = _stack([x.V for x in g], xp)
    prm.Lam = prm.Fa * prm.L / prm.V                    # Λ = Fa·L/V (pipes)
    V_ch = _stack([x.V_ch for x in g], xp)
    prm.Lam_ch = prm.Fa * prm.L / V_ch                  # Λch (chamber ODEs)
    prm.L_over_Lp = prm.L / _stack([x.Lp for x in g], xp)
    prm.Sref = _stack([(c.options.Sref_drag if c.options.Sref_drag
                        else c.geometry.Fk) for c in configs], xp)

    # exhaust pipe friction (eq. 56): Kξ = 1 + ξT + 0.25·ξc/Λ ---------
    lamT = _stack([c.options.lambda_T for c in configs], xp)
    xi_c = _stack([c.options.xi_c_nozzle for c in configs], xp)
    Lp = _stack([x.Lp for x in g], xp)
    prm.K_xi = 1.0 + lamT * Lp / prm.Da + 0.25 * xi_c / prm.Lam
    prm.mu_c = _stack([c.options.mu_c for c in configs], xp)
    prm.mu_c_rev = _stack([c.options.mu_c_rev for c in configs], xp)
    prm.p_a = o0.p_a

    # fuel ------------------------------------------------------------
    f = [c.fuel for c in configs]
    prm.Hu_nd = _stack([x.Hu for x in f], xp) / (prm.cp0 * prm.T0_bar)
    prm.L0 = _stack([x.L0 for x in f], xp)
    prm.r_f = _stack([x.r_f for x in f], xp)
    prm.lam_c = _stack([x.lam_c for x in f], xp)
    prm.eta = gas.combustion_efficiency(
        prm.lam_c, _stack([x.eta0 for x in f], xp), xp)
    prm.mT_m0 = 1.0 / (1.0 + prm.lam_c * prm.L0) \
        * _stack([c.options.q_start_mult for c in configs], xp)

    # combustion timing (per-design, sweepable) -----------------------
    prm.tau_coeff = _stack([c.options.tau_coeff for c in configs], xp)
    prm.m_frac = _stack([c.options.m_frac for c in configs], xp)
    prm.theta_ign = _stack([c.options.theta_ign for c in configs], xp)
    prm.tau_at_charge_temp = o0.tau_at_charge_temp
    prm.tau_g = _stack([c.options.burn_time_s for c in configs], xp) \
        * prm.a0_bar / prm.L                       # burn time in t.u.
    prm.burn_c = _stack([c.options.burn_shape_c for c in configs], xp)
    prm.dt_comb = _stack([c.options.dt_comb_start for c in configs], xp)

    # intake ----------------------------------------------------------
    inl = [c.inlet for c in configs]
    prm.sigma = _stack([x.sigma for x in inl], xp)
    prm.entry = inl[0].entry
    if prm.kind == "valved":
        v = [c.valve for c in configs]
        prm.valve_model = v[0].model
        prm.valve_area_model = v[0].area_model
        prm.valve_N0 = _stack([x.N0 for x in v], xp)
        prm.valve_l = _stack([x.l for x in v], xp)
        prm.valve_b2 = _stack([x.b2 for x in v], xp)
        prm.valve_F0 = _stack([x.F0 for x in v], xp)
        prm.valve_ymax_bar = _stack([x.y_max for x in v], xp)
        prm.valve_b_over_d = _stack([x.b_over_d for x in v], xp)
        prm.valve_d_hole = _stack([x.d_hole for x in v], xp)
        prm.beta = _stack([x.beta for x in v], xp)
        prm.y_min_dyn = _stack([x.y_min_dyn for x in v], xp)
        prm.valve_mu_v = _stack(
            [float("nan") if x.mu_v is None else x.mu_v for x in v], xp)
        prm.Kmu = _stack([c.options.Kmu for c in configs], xp)
        prm.inlet_channel = o0.inlet_channel_valved
        if prm.inlet_channel:
            prm.le_v = _stack([x.le for x in inl], xp)
            prm.L_over_le_v = prm.L / prm.le_v
            prm.Fe_v = _stack(
                [inl[i].Fe if inl[i].Fe is not None else v[i].F0
                 for i in range(len(inl))], xp)
            prm.Fe_v_over_Fa = prm.Fe_v / prm.Fa
            mu_v = xp.where(xp.isnan(prm.valve_mu_v), 0.5, prm.valve_mu_v)
            kse1 = 1.0 / mu_v ** 2 - 1.0
            prm.K_xi_ev_f = 1.0 + kse1
            prm.K_xi_ev_r = 1.0 + prm.Kmu * kse1
        dl = _stack([x.delta for x in v], xp) / prm.valve_l
        prm.S_petal = _stack([x.E for x in v], xp) / prm.p0_bar * dl ** 3
        prm.theta_d = gas.GAMMA0 * (_stack([x.rho_m for x in v], xp)
                                    / prm.rho0_bar) * dl \
            * (prm.valve_l / prm.L)                     # θd (eq. 48)
        prm.lam_r = prm.valve_l / prm.L                 # λ = l/L
        prm.ymax_rel = prm.valve_ymax_bar / prm.valve_l
    else:  # valveless intake pipe
        prm.le = _stack([x.le for x in inl], xp)
        prm.De = _stack([x.De for x in inl], xp)
        prm.Ne = _stack([x.Ne for x in inl], xp)
        prm.Fe = prm.Ne * math.pi / 4.0 * prm.De ** 2
        prm.Fe_over_Fa = prm.Fe / prm.Fa
        prm.L_over_le = prm.L / prm.le
        xi_cin = _stack([x.xi_c for x in inl], xp)
        d_c = _stack([x.delta_c for x in inl], xp)
        xi_f = lamT * prm.le / prm.De
        prm.K_xi_e = 1.0 + xi_cin * d_c + xi_f          # Kξe (eq. 82)
        prm.mu_e_vl = _stack([x.mu_e for x in inl], xp)
        prm.correct_y_rate = o0.correct_y_rate
        prm.correct_rho_pr = o0.correct_rho_pr
        prm.vl_site = o0.valveless_model == "site"
        if prm.vl_site:
            mu_in = _stack([x.mu_in for x in inl], xp)
            mu_out = _stack([x.mu_out for x in inl], xp)
            mu_free = _stack([x.mu_free for x in inl], xp)
            fric = lamT * prm.le / prm.De
            prm.K_xi_e_in = 1.0 + (1.0 / mu_in ** 2 - 1.0) \
                + (1.0 / mu_free ** 2 - 1.0) + fric
            K_out = 1.0 + (1.0 / mu_out ** 2 - 1.0) \
                + (1.0 / mu_free ** 2 - 1.0) + fric
            ovr = _stack([(x.K_xi_out if x.K_xi_out is not None else -1.0)
                          for x in inl], xp)
            prm.K_xi_e_out = xp.where(ovr > 0.0, ovr, K_out)
            prm.mu_e_in = mu_in
            prm.mu_e_out = mu_out

    # chamber energy-equation mode / heat loss ------------------------
    prm.paper_sections = o0.paper_gamma_sections
    prm.heat_loss = o0.heat_loss
    prm.Kw = _stack([c.options.Kw for c in configs], xp)
    prm.emissivity = _stack([c.options.emissivity for c in configs], xp)
    prm.use_Ka = o0.use_Ka
    prm.LDK = prm.L / prm.DK
    prm.wall_cap = (_stack([c.options.wall_Cw for c in configs], xp)
                    / prm.cp0) \
        * (_stack([c.options.wall_rho for c in configs], xp) / prm.rho0_bar) \
        * (_stack([c.options.wall_delta for c in configs], xp) / prm.L)
    prm.include_inlet_thrust = o0.include_inlet_thrust

    # numerics --------------------------------------------------------
    prm.dt = o0.dt
    prm.n_cycles = o0.n_cycles
    prm.max_time = o0.max_time
    prm.record = o0.record and prm.B <= 64
    prm.record_stride = o0.record_stride
    prm.NH = 4096                                       # delay ring size
    return prm


# ----------------------------------------------------------------------
# State
# ----------------------------------------------------------------------

def init_state(prm):
    xp = prm.xp
    B = prm.B
    z = lambda v=0.0: xp.full(B, float(v))
    # initial wall temperature, eq. 87: T̄w = 650(1 + 1.167·e^(−1.64·M0))
    Tw0 = 650.0 * (1.0 + 1.167 * xp.exp(-1.64 * prm.M0)) / prm.T0_bar
    s = {
        "p": z(1.0), "T": z(1.0),          # chamber
        "va": z(), "x": z(),               # exhaust pipe (x=0: full of air)
        "Tw": Tw0 + z(),
        # frozen reversal values (exhaust)
        "p_T": z(1.0), "T_T": z(1.0), "R_T": z(1.0), "CpT_": z(1.0),
        "rho_M": z(1.0),
        "U": z(),                          # unburned-charge pool (τg>0)
        "tend": z(-1.0),                   # pool burn-out deadline (τg>0)
        # heat-transfer running stats (dimensional)
        "va_mean": z(5.0), "va_var": z(),
        "fc_bar": prm.a0_bar / (3.0 * prm.L) + z(),   # first-cycle guess
    }
    if prm.kind == "valved":
        s["yv"] = z()                       # relative petal lift ȳ/l
        s["uv"] = z()                       # petal lift velocity
        if prm.inlet_channel:
            s["ve"] = z()                   # intake-duct column velocity
    else:
        s["ve"] = z()                       # intake-pipe velocity (+: in)
        s["y"] = z(1.0)                     # air fraction (starts air-full)
        s["T_E"] = z(1.0)
        s["Cp_E"] = z(1.0)
    return s


# ----------------------------------------------------------------------
# Right-hand side
# ----------------------------------------------------------------------

def derivs(s, t, prm, dme_delayed, cycle_idx):
    """Returns (ds: dict of rates, aux: dict of diagnostics/flows)."""
    xp = prm.xp
    p, T = s["p"], s["T"]
    T_bar = T * prm.T0_bar
    gamma = gas.gamma_of_T(T_bar, xp)
    R = gas.R_of_T(T_bar, prm.lam_c, prm.L0, prm.r_f, xp)
    Cp = gas.Cp_dimensionless(gamma, R)

    # ---- exhaust resonance pipe (eqs. 56-71) ----
    dva, dx = pipes.exhaust_derivs(s["va"], s["x"], p, T, gamma, R,
                                   s["p_T"], s["T_T"], s["R_T"], prm, xp)
    dmc = pipes.nozzle_flow(s["va"], p, T, R, gamma, prm, xp)
    Cp_in_c, Tstar_c = s["CpT_"], s["T_T"]

    ds = {"va": dva, "x": dx}

    # ---- intake ----
    if prm.kind == "valved":
        # upstream total pressure: max(σ·π(M), 1) for direct entry (static
        # total pressure of still air is p0 -- see NOTES.md), static for side
        if prm.entry == "side":
            pe_star = xp.ones_like(p)
        else:
            pe_star = xp.maximum(prm.sigma * prm.piM, 1.0)
        Te_star = prm.tauM
        dp_valve = pe_star - p
        if prm.valve_model == "dynamic":
            y_rel = s["yv"]
            du, dyv = valve.petal_derivs(y_rel, s["uv"], dp_valve,
                                         prm.S_petal, prm.theta_d, prm.lam_r)
            ds["yv"], ds["uv"] = dyv, du
        else:
            y_rel = valve.quasistatic_lift(dp_valve, prm.S_petal,
                                           prm.ymax_rel, xp)
        y_bar = y_rel * prm.valve_l
        if prm.inlet_channel:
            open_frac = valve.valve_area(y_bar, prm, xp) / prm.valve_F0
            dve, dme = pipes.valved_channel_derivs(
                s["ve"], p, T, gamma, R, pe_star, Te_star,
                open_frac, prm, xp)
            ds["ve"] = dve
        else:
            dme = valve.intake_flow(p, T, gamma, R, y_bar, pe_star,
                                    Te_star, prm.Fa, prm, xp)
        Cp_in_e = xp.ones_like(p)
        Tstar_e = Te_star + 0.0 * p
        aux_valve = {"y_rel": y_rel, "dp_valve": dp_valve}
        dme_inlet_jet = None
    else:
        if prm.vl_site:
            dve, dy, rho_hot = pipes.intake_pipe_derivs_site(
                s["ve"], s["y"], p, T, gamma, R, prm, xp)
            dme, Cp_in_e, Tstar_e = pipes.intake_pipe_flow_site(
                s["ve"], s["y"], p, T, R, s["T_E"], s["Cp_E"], prm, xp)
            # inlet-jet momentum: the expelled jet carries dme·ve (the
            # site's Reej; per unit Fa, so _finalize scales by Fa)
            dme_inlet_jet = xp.where(s["ve"] < 0.0, dme * s["ve"], 0.0)
        else:
            dve, dy, rho_hot, rho_air = pipes.intake_pipe_derivs(
                s["ve"], s["y"], p, T, gamma, R, prm, xp)
            dme, Cp_in_e, Tstar_e = pipes.intake_pipe_flow(
                s["ve"], s["y"], p, T, gamma, R, rho_hot, rho_air,
                s["T_E"], s["Cp_E"], prm, xp)
            # inlet-jet momentum for thrust (outward flow, ve<0)
            dme_inlet_jet = xp.where(s["ve"] < 0.0,
                                     rho_hot * s["ve"] ** 2
                                     * prm.Fe_over_Fa, 0.0)
        ds["ve"], ds["y"] = dve, dy
        aux_valve = {}

    # ---- heat release (eqs. 9-11 + startup sinusoid) ----
    # finite burn time (authors' program): ignited charge accumulates in
    # the pool U (fed discretely in the main loop) and burns out at rate
    # c·U/(tend−t) toward the deadline tend = t_ignition + τg, giving
    # dq ∝ (tend−t)^(c−1) -- the reference traces' decay shape (c ≈ 1.5),
    # reaching exactly zero at the deadline.  τg=0: eq. 10 burn-on-arrival.
    intake_open = p < prm.piM
    finite = prm.tau_g > 0.0
    remaining = xp.clip(s["tend"] - t, prm.dt, None)
    burn_rate = xp.where(finite, prm.burn_c * s["U"] / remaining,
                         dme_delayed)
    ds["U"] = xp.where(finite, -burn_rate, 0.0)
    dq = chamber.heat_release_running(burn_rate, p, T, R, s["rho_M"],
                                      intake_open, prm.Lam_ch, prm.Hu_nd,
                                      prm.eta, prm.lam_c, prm.L0, xp)
    startup = cycle_idx == 0
    if bool(xp.any(startup)):
        dq_s = chamber.heat_release_startup(t, prm.dt_comb, prm.Hu_nd,
                                            prm.eta, prm.mT_m0, xp)
        dq = dq + xp.where(startup, dq_s, 0.0)

    # ---- heat losses (eqs. 15, 84-86) ----
    if prm.heat_loss:
        qwK, qwe = chamber.heat_fluxes(T, p, R, s["Tw"], s["va_mean"],
                                       xp.sqrt(2.0 * s["va_var"]),
                                       s["fc_bar"], prm, xp)
        theta_w = prm.LDK * qwK * prm.Kw            # θ (eq. 15)
        ds["Tw"] = (qwK - qwe) / prm.wall_cap       # eq. 86
    else:
        theta_w = 0.0 * p
        ds["Tw"] = 0.0 * p

    # ---- chamber ODEs ----
    g = chamber.section_factor(p, gamma, prm.paper_sections, xp)
    dT, dp = chamber.chamber_derivs(p, T, gamma, R, Cp, g, dq,
                                    dme, Cp_in_e, Tstar_e,
                                    dmc, Cp_in_c, Tstar_c,
                                    theta_w, prm.Lam_ch, xp)
    ds["p"], ds["T"] = dp, dT

    # heat-transfer statistics (EMA over ~2 time units, dimensional)
    va_bar = xp.abs(s["va"]) * prm.a0_bar
    ds["va_mean"] = (va_bar - s["va_mean"]) / 2.0
    ds["va_var"] = ((va_bar - s["va_mean"]) ** 2 - s["va_var"]) / 2.0
    ds["fc_bar"] = 0.0 * p

    rho_exit = pipes.exit_density(s["va"], s["x"], p, T, gamma, R, prm, xp)
    aux = {"dme": dme, "dmc": dmc, "dq": dq, "gamma": gamma, "R": R,
           "Cp": Cp, "rho_exit": rho_exit, "theta_w": theta_w,
           "dme_inlet_jet": dme_inlet_jet}
    aux.update(aux_valve)
    return ds, aux


# ----------------------------------------------------------------------
# Events: clamps, freezes, rebounds (applied after each full RK2 step)
# ----------------------------------------------------------------------

def apply_events(s, s_old, prm, aux):
    xp = prm.xp
    p, T = s["p"], s["T"]
    s["p"] = xp.maximum(p, 0.05)
    s["T"] = xp.maximum(T, 0.2)
    s["x"] = xp.clip(s["x"], 0.0, 1.0)
    s["U"] = xp.maximum(s["U"], 0.0)

    # exhaust flow reversal (va: + -> -): freeze chamber state (p.9):
    # "with reverse flow the stagnation temperature does not change,
    #  T_T = const = T at vc=0"; also ρM refreeze (note after eq. 25)
    rev = (s_old["va"] > 0.0) & (s["va"] <= 0.0)
    fwd = (s_old["va"] <= 0.0) & (s["va"] > 0.0)
    cross = rev | fwd
    T_bar = s["T"] * prm.T0_bar
    gam = gas.gamma_of_T(T_bar, xp)
    Rn = gas.R_of_T(T_bar, prm.lam_c, prm.L0, prm.r_f, xp)
    Cpn = gas.Cp_dimensionless(gam, Rn)
    s["p_T"] = xp.where(cross, s["p"], s["p_T"])
    s["T_T"] = xp.where(cross, s["T"], s["T_T"])
    s["R_T"] = xp.where(cross, Rn, s["R_T"])
    s["CpT_"] = xp.where(cross, Cpn, s["CpT_"])
    s["rho_M"] = xp.where(cross, s["p"] / (Rn * s["T"]), s["rho_M"])
    # ρM freeze when p crosses π(M) upward (intake closes, eq. 10 note)
    closed = (s_old["p"] < prm.piM) & (s["p"] >= prm.piM)
    s["rho_M"] = xp.where(closed, s["p"] / (Rn * s["T"]), s["rho_M"])

    if prm.kind == "valved":
        if prm.valve_model == "dynamic":
            s["yv"], s["uv"] = valve.petal_events(
                s["yv"], s["uv"], aux["dp_valve"], prm.ymax_rel,
                prm.beta, prm.y_min_dyn, xp)
        if prm.inlet_channel:
            # petals closed -> the duct column stops instantly (the
            # authors' traces show ve snapping to 0 at valve closure)
            s["ve"] = xp.where(s["yv"] < prm.y_min_dyn, 0.0, s["ve"])
    else:
        s["y"] = xp.clip(s["y"], 0.0, 1.0)
        # intake-pipe reversal (expulsion -> suction): freeze chamber
        # enthalpy carried by returning residual gas
        rev_e = (s_old["ve"] < 0.0) & (s["ve"] >= 0.0)
        s["T_E"] = xp.where(rev_e, s["T"], s["T_E"])
        s["Cp_E"] = xp.where(rev_e, Cpn, s["Cp_E"])
    return s


# ----------------------------------------------------------------------
# Main loop
# ----------------------------------------------------------------------

class Result:
    """summary: dict of per-design arrays; series: dict of time series."""
    def __init__(self, summary, series, cycles):
        self.summary = summary
        self.series = series
        self.cycles = cycles

    def report(self, i=0):
        sm = self.summary
        lines = []
        for k in ("started", "converged", "f_Hz", "thrust_N", "thrust_net_N",
                  "Me_kg_s", "Mf_kg_h", "TSFC_kg_Nh", "TSFC_kg_daNh",
                  "Fs_m_s", "Tw_K", "p_max", "p_min", "T_max"):
            v = np.asarray(sm[k]).reshape(-1)[i]
            lines.append(f"{k:>14s} : {v:.4g}" if not isinstance(v, (bool, np.bool_))
                         else f"{k:>14s} : {bool(v)}")
        return "\n".join(lines)


def simulate(configs, backend="numpy"):
    xp = np
    if backend == "cupy":
        import cupy
        xp = cupy
    prm = build_params(configs, xp)
    s = init_state(prm)
    B, dt = prm.B, prm.dt
    z = lambda v=0.0: xp.full(B, float(v))

    # delayed-intake history ring (only fresh, positive flow burns).
    # The ring stores the CUMULATIVE fresh-charge integral I(t)=∫dme⁺dt;
    # a parcel admitted at ta ignites once its age exceeds τ(t), i.e. the
    # release this step is I(t−τ) − (already-released level).  The level is
    # monotone, so a parcel ignites exactly once: nothing is skipped when
    # τ shrinks rapidly (ignition avalanche during the pressure rise) and
    # nothing re-burns when τ grows during the intake.
    hist = xp.zeros((B, prm.NH))
    cum_fresh = xp.zeros(B)
    rel_level = xp.zeros(B)
    head = 0

    # cycle bookkeeping
    cycle_idx = xp.zeros(B, dtype=int)
    t_cycle = z()
    acc_me = z(); acc_thr = z(); acc_thr_in = z()
    p_max_c = z(1.0); p_min_c = z(1.0); T_max_c = z(1.0)
    last = {k: z() for k in ("tc", "me", "thr", "thr_in", "p_max", "p_min",
                             "T_max")}
    prev_p_max = z(); done = xp.zeros(B, dtype=bool)
    amp_hist = []          # (cycle p_max arrays) for convergence check

    rec = {k: [] for k in ("t", "p", "T", "va", "x", "dme", "dmc", "dq",
                           "ve", "y", "yv", "Tw")} if prm.record else None

    t = 0.0
    n_steps = int(prm.max_time / dt)
    lag_max = prm.NH - 1
    was_flowing = xp.zeros(B, dtype=bool)
    for istep in range(n_steps):
        # -- delayed dme lookup (eq. 11 delay, ring buffer) --
        T_ign = (prm.tauM + 0.0 * s["T"]) if prm.tau_at_charge_temp \
            else s["T"]
        tau = chamber.ignition_delay(s["p"], T_ign, prm.tau_coeff,
                                     prm.m_frac, prm.theta_ign, xp)
        lag = xp.clip((tau / dt).astype(int) + 1, 1, lag_max)
        idx = (head - lag) % prm.NH
        I_target = xp.take_along_axis(hist, idx[:, None], axis=1)[:, 0]
        released = xp.maximum(I_target - rel_level, 0.0)
        rel_level = xp.maximum(rel_level, I_target)
        dme_del = released / dt                     # rate over this step
        # finite-burn pool: an aged release into an empty pool IGNITES the
        # chamber and anchors a burn-out deadline tend = t + τg.  While
        # the pool burns, freshly admitted charge joins it IMMEDIATELY
        # (no further delay): the reference traces show dq jumping to its
        # maximum at the avalanche instant and decaying monotonically —
        # nothing re-releases later.  The c·U/(tend−t) rate then gives
        # dq ∝ (tend−t)^(c−1), zero exactly at the deadline, after which
        # the queue delays charge again until the next avalanche.
        finite = prm.tau_g > 0.0
        if bool(xp.any(finite)):
            # join only while the chamber is pressurised (p ≥ π(M)): a
            # charge admitted during the vacuum intake stroke layers in
            # cold and must wait out its own delay (else the heat leaks
            # into the intake and the oscillation collapses, §6.3)
            burning = finite & (s["U"] > 1e-12) & (s["p"] >= prm.piM)
            released = xp.where(burning, cum_fresh - rel_level, released)
            rel_level = xp.where(burning, cum_fresh, rel_level)
            ignite = finite & (s["U"] <= 1e-12) & (released > 0.0)
            s["tend"] = xp.where(ignite, t + prm.tau_g, s["tend"])
            s["U"] = s["U"] + xp.where(finite, released, 0.0)

        # -- RK2 (Heun) --
        k1, aux = derivs(s, t, prm, dme_del, cycle_idx)
        s1 = {k: (s[k] + dt * k1[k] if k in k1 else s[k]) for k in s}
        k2, _ = derivs(s1, t + dt, prm, dme_del, cycle_idx)
        s_new = {k: (s[k] + 0.5 * dt * (k1[k] + k2[k]) if k in k1 else s[k])
                 for k in s}
        s_new = apply_events(s_new, s, prm, aux)

        # -- push history, accumulate cycle integrals (k1 flows) --
        # only fresh combustible mixture burns: positive intake flow, and
        # for a valveless engine only once cold air reaches the chamber
        fresh = xp.maximum(aux["dme"], 0.0)
        if prm.kind == "valveless":
            fresh = xp.where(s["y"] >= 1.0 - 1e-9, fresh, 0.0)
        cum_fresh = cum_fresh + fresh * dt
        hist[:, head] = cum_fresh
        head = (head + 1) % prm.NH
        acc_me = acc_me + xp.maximum(aux["dme"], 0.0) * dt
        thr = xp.where(s["va"] > 0.0, aux["rho_exit"] * s["va"] ** 2, 0.0)
        acc_thr = acc_thr + thr * dt
        if prm.kind == "valveless" and prm.include_inlet_thrust:
            acc_thr_in = acc_thr_in + aux["dme_inlet_jet"] * dt
        p_max_c = xp.maximum(p_max_c, s_new["p"])
        p_min_c = xp.minimum(p_min_c, s_new["p"])
        T_max_c = xp.maximum(T_max_c, s_new["T"])

        # -- cycle boundary: "air begins to enter the chamber" (p.18) --
        if prm.kind == "valved":
            opening = aux["dme"] > 0.0
            boundary = opening & ~was_flowing
            was_flowing = opening
        else:
            boundary = (s["y"] < 1.0) & (s_new["y"] >= 1.0 - 1e-12) \
                & (s_new["ve"] > 0.0)
        boundary = boundary & ((t - t_cycle) > 0.3) & ~done

        if bool(xp.any(boundary)):
            tc = t + dt - t_cycle
            for k, v in (("tc", tc), ("me", acc_me), ("thr", acc_thr),
                         ("thr_in", acc_thr_in), ("p_max", p_max_c),
                         ("p_min", p_min_c), ("T_max", T_max_c)):
                last[k] = xp.where(boundary, v, last[k])
            s_new["fc_bar"] = xp.where(boundary, prm.a0_bar / (prm.L * tc),
                                       s_new["fc_bar"])
            prev_p_max = xp.where(boundary, p_max_c, prev_p_max)
            cycle_idx = cycle_idx + boundary.astype(int)
            t_cycle = xp.where(boundary, t + dt, t_cycle)
            acc_me = xp.where(boundary, 0.0, acc_me)
            acc_thr = xp.where(boundary, 0.0, acc_thr)
            acc_thr_in = xp.where(boundary, 0.0, acc_thr_in)
            p_max_c = xp.where(boundary, s_new["p"], p_max_c)
            p_min_c = xp.where(boundary, s_new["p"], p_min_c)
            T_max_c = xp.where(boundary, s_new["T"], T_max_c)
            done = done | (cycle_idx >= prm.n_cycles)

        s = s_new
        t += dt

        if rec is not None and istep % prm.record_stride == 0:
            rec["t"].append(t)
            for k in ("p", "T", "va", "x", "Tw"):
                rec[k].append(np.asarray(s[k]).copy())
            rec["dme"].append(np.asarray(aux["dme"]).copy())
            rec["dmc"].append(np.asarray(aux["dmc"]).copy())
            rec["dq"].append(np.asarray(aux["dq"]).copy())
            if "ve" in s:
                rec["ve"].append(np.asarray(s["ve"]).copy())
            if prm.kind == "valveless":
                rec["y"].append(np.asarray(s["y"]).copy())
            else:
                rec["yv"].append(np.asarray(aux["y_rel"]).copy())

        # engines whose oscillation died never trigger a boundary again:
        # give up on them after 8 time units of silence (paper: oscillations
        # that "fade into a line after 5-10 cycles" mean no self-oscillation)
        dead = (t - t_cycle) > 8.0
        done = done | dead
        if bool(xp.all(done)):
            break

    return _finalize(prm, s, last, cycle_idx, rec)


def _finalize(prm, s, last, cycle_idx, rec):
    xp = prm.xp
    ran = last["tc"] > 1e-9          # at least one complete cycle measured
    tc = xp.maximum(last["tc"], 1e-9)
    f_Hz = xp.where(ran, prm.a0_bar / (prm.L * tc), 0.0)
    me_cycle = last["me"] * prm.rho0_bar * prm.Fa * prm.L       # kg
    Me = me_cycle * f_Hz                                        # kg/s
    Mf = Me / (prm.lam_c * prm.L0)                              # kg/s
    # gross thrust (eqs. 96-98): F = γ0·p̄0·Fa·(1/tc)·∫ρa·va²dt  [+ inlet]
    F = prm.gamma0 * prm.p0_bar * prm.Fa * last["thr"] / tc
    if prm.kind == "valveless" and prm.include_inlet_thrust:
        # thr_in integrand is per unit Fa (dme·ve or ρ·ve²·Fe/Fa)
        F = F + prm.gamma0 * prm.p0_bar * prm.Fa * last["thr_in"] / tc
    ram = prm.Vn_bar * Me
    drag = prm.Cx * prm.rho0_bar * prm.Vn_bar ** 2 / 2.0 * prm.Sref
    F_net = F - ram - drag
    started = (cycle_idx >= min(prm.n_cycles, 3)) \
        & ((last["p_max"] - last["p_min"]) > 0.05)
    TSFC = xp.where(F > 1e-9, 3600.0 * Mf / xp.maximum(F, 1e-9), 0.0)
    summary = {
        "started": np.asarray(started),
        "converged": np.asarray(cycle_idx >= prm.n_cycles),
        "n_cycles": np.asarray(cycle_idx),
        "f_Hz": np.asarray(f_Hz),
        "thrust_N": np.asarray(F),
        "thrust_net_N": np.asarray(F_net),
        "Me_kg_s": np.asarray(Me),
        "Mf_kg_h": np.asarray(Mf * 3600.0),
        "TSFC_kg_Nh": np.asarray(TSFC),
        "TSFC_kg_daNh": np.asarray(TSFC * 10.0),
        "Fs_m_s": np.asarray(xp.where(Me > 1e-12, F / xp.maximum(Me, 1e-12),
                                      0.0)),
        "Tw_K": np.asarray(s["Tw"] * prm.T0_bar),
        "p_max": np.asarray(last["p_max"]),
        "p_min": np.asarray(last["p_min"]),
        "T_max": np.asarray(last["T_max"]),
        "Lam": np.asarray(prm.Lam),
    }
    series = None
    if rec is not None:
        series = {k: np.asarray(v) for k, v in rec.items() if len(v)}
    return Result(summary, series, None)
