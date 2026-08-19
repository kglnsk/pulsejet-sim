"""1-D finite-difference pipe model from Khrulev (2023), EEJET 5/7(125)
("paper 1", eqs. 26-27) -- used as an *independent* cross-check of the
0-D piston-analogy pipe model, exactly as done in that paper.

System (dimensionless, non-conservative; friction & heat loss omitted):

    dv/dt = -v·dv/dx - (1/(k0·ρ))·dp/dx        (eq. 26; the printed form
                                                lacks 1/k0, but eq. 6 of the
                                                same paper and the p0/(ρ0·a0²)
                                                scaling require it -- NOTES.md)
    dp/dt = -v·dp/dx - k0·p·dv/dx
    dT/dt = -v·dT/dx - (k0-1)·T·dv/dx
    ρ = p/T   (ideal gas, R=1)

Scheme: the paper prints (eq. 27) a per-variable Lax-Wendroff-type update
whose artificial-viscosity coefficient is v²Δt/2.  At the near-zero Mach
numbers of this problem that term vanishes, the update degenerates to
forward-time/central-space and the fields odd-even decouple (checkerboard)
-- verified numerically here; the printed scheme cannot reproduce the
paper's own smooth Figs. 3-5 (NOTES.md, item "eq. 27").  This module
therefore integrates the same PDE system with MacCormack's predictor-
corrector -- the standard member of the Lax-Wendroff family (identical to
LW for linear systems, 2nd order, stable for acoustic CFL < 1) -- which is
what the figures are consistent with.

Boundary conditions (paper 1, p.55, Fig. 2):
    left  (i=0):    p = p0(t), T = T0, v = 0
    right (i=N+1):  p = 1;  T = T_N, v = v_N   if v_N > 0  (outflow)
                            T = 1,  v = 0      if v_N <= 0 (inflow/closed)
Stability: Courant number C = max|v|·Δt/Δx < 0.4 (paper 1).
"""
import numpy as np

K0 = 1.4


def _rhs(v, p, T, dx, forward):
    """Non-conservative RHS with one-sided differences (MacCormack sweeps).

    Interior nodes 1..N; `forward=True` uses (i+1)-(i), else (i)-(i-1).
    """
    if forward:
        Dv = (v[2:] - v[1:-1]) / dx
        Dp = (p[2:] - p[1:-1]) / dx
        DT = (T[2:] - T[1:-1]) / dx
    else:
        Dv = (v[1:-1] - v[:-2]) / dx
        Dp = (p[1:-1] - p[:-2]) / dx
        DT = (T[1:-1] - T[:-2]) / dx
    vi = v[1:-1]
    rho = p[1:-1] / T[1:-1]
    dv = -vi * Dv - Dp / (K0 * rho)
    dp = -vi * Dp - K0 * p[1:-1] * Dv
    dT = -vi * DT - (K0 - 1.0) * T[1:-1] * Dv
    return dv, dp, dT


def step_1d(v, p, T, dx, dt, set_bc):
    """One MacCormack step (predictor forward / corrector backward)."""
    dv, dp, dT = _rhs(v, p, T, dx, forward=True)
    vs, ps, Ts = v.copy(), p.copy(), T.copy()
    vs[1:-1] += dt * dv; ps[1:-1] += dt * dp; Ts[1:-1] += dt * dT
    vs, ps, Ts = set_bc(vs, ps, Ts)
    dv2, dp2, dT2 = _rhs(vs, ps, Ts, dx, forward=False)
    v2, p2, T2 = v.copy(), p.copy(), T.copy()
    v2[1:-1] = 0.5 * (v[1:-1] + vs[1:-1] + dt * dv2)
    p2[1:-1] = 0.5 * (p[1:-1] + ps[1:-1] + dt * dp2)
    T2[1:-1] = 0.5 * (T[1:-1] + Ts[1:-1] + dt * dT2)
    return v2, p2, T2


def run_1d(p_left_fn, t_end, N=20, dt=0.0125, T_left=1.0):
    """Integrate the 1-D pipe with a prescribed left-end pressure p0(t).

    Returns dict with time histories of v and p at inlet (i=1), middle and
    exit (i=N), plus the full final fields.
    """
    dx = 1.0 / N
    v = np.zeros(N + 2); p = np.ones(N + 2); T = np.ones(N + 2)
    nt = int(round(t_end / dt))
    mid = N // 2 + 1
    out = {"t": np.zeros(nt), "v_in": np.zeros(nt), "v_mid": np.zeros(nt),
           "v_exit": np.zeros(nt), "p_mid": np.zeros(nt),
           "flow_mid": np.zeros(nt)}
    t = 0.0

    def set_bc(v, p, T, t_now=None):
        tn = t if t_now is None else t_now
        p0 = p_left_fn(tn)
        # Left end: reservoir with stagnation state (p0, T0).  The paper
        # prints "p=p0, T=T0, v=0"; a literal v=0 inflow wall cannot sustain
        # the steady inlet flow its own Fig. 4 shows (it only appeared to in
        # the odd-even-decoupled scheme).  A subsonic total-pressure inflow
        # is used instead, which matches the piston model's assumption of
        # stagnant chamber gas (NOTES.md, item "1-D BCs").
        if v[1] > 0.0:
            v[0] = v[1]
            rho1 = p[1] / T[1]
            p[0] = max(p0 - K0 * rho1 * v[1] * v[1] / 2.0, 0.2)
            T[0] = T_left * (p[0] / p0) ** ((K0 - 1.0) / K0)
        else:
            p[0] = p0; T[0] = T_left; v[0] = v[1]
        # Right end: open to the atmosphere
        p[-1] = 1.0
        if v[-2] > 0.0:
            T[-1] = T[-2]; v[-1] = v[-2]
        else:
            T[-1] = 1.0; v[-1] = 0.0
        return v, p, T

    for n in range(nt):
        v, p, T = set_bc(v, p, T)
        C = (np.max(np.abs(v)) + np.sqrt(np.max(T))) * dt / dx
        if C > 1.0:      # acoustic CFL guard for MacCormack
            raise RuntimeError(f"CFL blowup, C={C:.2f} at t={t:.3f}")
        v, p, T = step_1d(v, p, T, dx, dt, set_bc)
        t += dt
        out["t"][n] = t
        out["v_in"][n] = v[1]; out["v_mid"][n] = v[mid]
        out["v_exit"][n] = v[N]; out["p_mid"][n] = p[mid]
        out["flow_mid"][n] = p[mid] / T[mid] * v[mid]
    out["v"] = v; out["p"] = p; out["T"] = T
    return out


# ----------------------------------------------------------------------
# 0-D piston model of the same air-filled pipe (paper 1, eqs. 23-24)
# ----------------------------------------------------------------------

def run_piston(p_left_fn, t_end, Lam=1.5, K_xi=1.0, dt=0.0025):
    """Piston-analogy velocity for the same test: air (γ=γ0, R=T=1),
    boundary x fixed at 1 (paper 1, section 5.1 test setup):

        dva/dt = (1-0.05/Λ)·[ P - Kξ·va·|va|/2 ]
        p>=pa: P = (k0/(k0-1))·(1/k0)·(1+1/Λ)·[1-(pa/p)^((k0-1)/k0)]/D,
               D = 1/Λ + (pa/p)^(1/k0)
        p<pa : P = (1/k0)·(1+1/Λ)·(1-pa/p)/D,  D = 1/Λ + 1
    (signed driving term; see NOTES.md on the printed signs).
    """
    pref = 1.0 - 0.05 / Lam
    onep = 1.0 + 1.0 / Lam
    va = 0.0
    nt = int(round(t_end / dt))
    out = {"t": np.zeros(nt), "va": np.zeros(nt), "p": np.zeros(nt)}
    t = 0.0

    def rhs(va, p):
        pa = 1.0
        if p >= pa:
            D = 1.0 / Lam + (pa / p) ** (1.0 / K0)
            P = (K0 / (K0 - 1.0)) / K0 * onep \
                * (1.0 - (pa / p) ** ((K0 - 1.0) / K0)) / D
        else:
            D = 1.0 / Lam + 1.0
            P = onep / K0 * (1.0 - pa / p) / D
        return pref * (P - K_xi * va * abs(va) / 2.0)

    for n in range(nt):
        p = p_left_fn(t)
        k1 = rhs(va, p)
        k2 = rhs(va + dt * k1, p_left_fn(t + dt))
        va += 0.5 * dt * (k1 + k2)
        t += dt
        out["t"][n] = t; out["va"][n] = va; out["p"][n] = p
    return out


def crosscheck(f_osc=0.29, t_end=None, Lam=1.5):
    """Paper-1 test No. 2: sinusoidal pressure at the pipe inlet,
    p0(t) = 1.15 - 0.15·cos(2π f t) (min -> max), compare the piston-model
    velocity with the mid-pipe velocity of the 1-D model over one period.

    Returns (rel_dev_amplitude, rel_dev_integral, data dict).
    Paper 1 (Table 1): ~5 % at f=0.29, ~20 % at f=0.58 for the velocity.
    """
    if t_end is None:
        t_end = 1.0 / f_osc
    p_fn = lambda t: 1.15 - 0.15 * np.cos(2.0 * np.pi * f_osc * t)
    oned = run_1d(p_fn, t_end)
    pist = run_piston(p_fn, t_end, Lam=Lam)
    # interpolate the piston velocity onto the 1-D time base
    v1 = oned["v_mid"]
    v0 = np.interp(oned["t"], pist["t"], pist["va"])
    vmax = max(np.max(np.abs(v1)), 1e-9)
    dev_amp = abs(np.max(v0) - np.max(v1)) / vmax
    I1 = np.trapz(v1, oned["t"]); I0 = np.trapz(v0, oned["t"])
    dev_int = abs(I0 - I1) / max(abs(I1), 1e-9)
    dev_max = np.max(np.abs(v0 - v1)) / vmax
    return dev_amp, dev_int, {"oned": oned, "piston": pist,
                              "dev_max": dev_max}
