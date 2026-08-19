"""Petal (reed) valve model of a valved pulsejet: eqs. 33-48 of the paper.

Petal dynamics (spring-mass analogy, Fig. 7, eqs. 46-48), dimensionless:

    θd·du/dt = Δp − (2/3)·S·y ,      λr·dy/dt = u
    S  = (Ē/p̄0)·(δ/l)³                       (eq. 43)
    θd = γ0·(ρ̄M/ρ̄0)·(δ/l)·(l/L)              (below eq. 48)
    λr = l/L
with y = ȳ/l the relative lift.  Rebound (restitution β≈0.4):
    y<0     -> y := −β·y, u := −β·u        (landing on the grate)
    y>ymax  -> y := 2·ymax − β·y, u := −β·u  (hitting the limiter)
plus the stabilisation rule u:=0 at Δp<0 and y<0.002.

Air flow through the valve (eqs. 33-39):
    dme/dt = μe·ρe·ve·Fy/Fa,  μe = 1/sqrt(1+ξΣ),
    ξΣ = 0.55 + 4(b/d − 0.1) + 0.155/(ȳ/d)²   (plate valve, Idelchik)
"""
from . import gas


def petal_derivs(y, u, dp_valve, S, theta_d, lam_r):
    """Eq. 48 right-hand sides (du/dt, dy/dt)."""
    du = (dp_valve - (2.0 / 3.0) * S * y) / theta_d
    dy = u / lam_r
    return du, dy


def petal_events(y, u, dp_valve, ymax_rel, beta, y_min_dyn, xp):
    """Post-step rebound / limiter / stabilisation rules (paper p.12)."""
    # rebound from the grate (y<0)
    hit_seat = y < 0.0
    y = xp.where(hit_seat, -beta * y, y)
    u = xp.where(hit_seat, -beta * u, u)
    # rebound from the limiter (y>ymax).  The paper prints
    # "y = 2·ymax − β·y", which for β<1 has a fixed point *above* ymax
    # (lift would stick beyond the limiter); the consistent reflection of
    # the overshoot is y = ymax − β(y−ymax) (NOTES.md).
    hit_lim = y > ymax_rel
    y = xp.where(hit_lim, (1.0 + beta) * ymax_rel - beta * y, y)
    u = xp.where(hit_lim, -beta * u, u)
    # closed-valve stabilisation: u=0 at Δp<0 and y<y_min_dyn
    hold = (dp_valve < 0.0) & (y < y_min_dyn)
    u = xp.where(hold, 0.0, u)
    y = xp.where(hold & (y < 0.0), 0.0, y)
    return y, u


def quasistatic_lift(dp_valve, S, ymax_rel, xp):
    """Quasi-stationary petal lift, eq. 42: y = 1.5·Δp/S, clamped."""
    return xp.clip(1.5 * dp_valve / S, 0.0, ymax_rel)


def valve_area(y_bar, prm, xp):
    """Flow area opened by the petals as a function of lift ȳ [m].

    'flat_grate' (Figs. 8a/8c): end slot + two side slots.  The side-slot
    area uses the cantilever elastic line (eq. 41), whose integral is
    ∫y(x)dx = 0.4·ȳend·l, so per petal  Fy1 = b2·ȳ + 2·0.4·ȳ·l.
    'linear': Fy = F0·(ȳ/ȳmax).
    Both are capped at the geometric grate area F0.
    """
    if prm.valve_area_model == "linear":
        F = prm.valve_F0 * y_bar / prm.valve_ymax_bar
    elif prm.valve_area_model == "round_holes":
        # N0 round holes of diameter d: the opening is the cylinder side
        # π·d·ȳ per hole until it reaches the hole area (authors' small
        # valved grate, Nf=2)
        F = prm.valve_N0 * 3.141592653589793 * prm.valve_d_hole * y_bar
    else:
        F = prm.valve_N0 * (prm.valve_b2 * y_bar + 0.8 * y_bar * prm.valve_l)
    return xp.clip(F, 0.0, prm.valve_F0)


def xi_sigma(y_bar, b_over_d, d_hole, xp):
    """Plate-valve hydraulic resistance, eq. 39 (Idelchik 1966)."""
    yr = xp.maximum(y_bar / d_hole, 1e-4)
    return 0.55 + 4.0 * (b_over_d - 0.1) + 0.155 / (yr * yr)


def _crit_ratio(gamma):
    return (2.0 / (gamma + 1.0)) ** (gamma / (gamma - 1.0))


def intake_flow(p, T, gamma, R, y_bar, pe_star, Te_star, Fa, prm, xp):
    """Signed valve mass flow dme/dt (dimensionless), eqs. 33-38.

    Forward (pe_star > p): quasi-stationary compressible inflow of air,
        ve = sqrt{ 2·τ(M)/(γ0−1) · [1 − (p/pe*)^((γ0−1)/γ0)] }   (eqs. 33/35)
        ρe = σ·π(M)/τ(M)·[1 − (γ0−1)/τ(M)·ve²/2]^{1/(γ0−1)}      (eq. 37)
    Reverse (p > pe_star, dynamic valve still open): chamber gas escapes,
        analogous isentropic expansion with chamber γ, R, T (see NOTES.md).
    Pressure ratios are clamped at the critical value (choking guard).
    """
    g0 = gas.GAMMA0
    Fy = valve_area(y_bar, prm, xp)
    xs = xi_sigma(y_bar, prm.valve_b_over_d, prm.valve_d_hole, xp)
    mu_lift = 1.0 / xp.sqrt(1.0 + xs)
    # fixed discharge coefficient (authors' program): μ_fwd = μv and the
    # reverse flow sees Kmu-times the forward resistance,
    # ξrev = Kmu·(1/μv²−1)  ->  μ_rev = 1/sqrt(1+ξrev)
    fixed = ~xp.isnan(prm.valve_mu_v)
    mu_v = xp.where(fixed, prm.valve_mu_v, mu_lift)
    mu_e = xp.where(fixed, mu_v, mu_lift)
    mu_rev = xp.where(
        fixed,
        1.0 / xp.sqrt(1.0 + prm.Kmu * (1.0 / xp.maximum(mu_v, 1e-9) ** 2
                                       - 1.0)),
        mu_lift)

    # ---- forward: ambient/ram air -> chamber -------------------------
    ratio_f = xp.clip(p / xp.maximum(pe_star, 1e-9), _crit_ratio(g0), 1.0)
    ve_f = xp.sqrt(xp.maximum(
        2.0 * Te_star / (g0 - 1.0) * (1.0 - ratio_f ** ((g0 - 1.0) / g0)),
        0.0))
    rho_f = (pe_star / Te_star) * (
        xp.maximum(1.0 - (g0 - 1.0) / Te_star * ve_f * ve_f / 2.0, 1e-6)
        ** (1.0 / (g0 - 1.0)))
    dme_f = mu_e * rho_f * ve_f * Fy / Fa

    # ---- reverse: chamber gas -> inlet (late valve closing) ----------
    ratio_r = xp.clip(pe_star / xp.maximum(p, 1e-9), _crit_ratio(gamma), 1.0)
    ve_r = xp.sqrt(xp.maximum(
        (2.0 / g0) * (gamma / (gamma - 1.0)) * R * T
        * (1.0 - ratio_r ** ((gamma - 1.0) / gamma)), 0.0))
    rho_r = (p / (R * T)) * ratio_r ** (1.0 / gamma)
    dme_r = -mu_rev * rho_r * ve_r * Fy / Fa

    dme = xp.where(pe_star >= p, dme_f, dme_r)
    return xp.where(Fy > 0.0, dme, 0.0)
