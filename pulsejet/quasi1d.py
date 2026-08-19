"""Quasi-1D unsteady engine solver (variable-area gas dynamics).

Upgrade path of the 1-D pipe model of Khrulev (2023, paper 1, eqs. 26-27,
`onedim.py`): where that module integrates a single constant-area pipe as
a cross-check of the piston analogy, this one solves the ENTIRE valveless
engine — inlet pipe, chamber, cone, (possibly stepped/flared) tailpipe —
as one variable-area gas-dynamic duct, which is the "1-dimensional
representation of gas flow in a resonant pipe" the pulsejet-sim site
names as the known higher-fidelity alternative to the piston analogy.
Geometry effects the 0-D model cannot represent (tailpipe divergence,
flares, area steps, transit times) are first-class here.

Physics — quasi-1D Euler in conservation form (SI units):

    ∂t(ρA)   + ∂x(ρuA)        = 0
    ∂t(ρuA)  + ∂x((ρu²+p)A)   = p·dA/dx − [λf/D + ζ'(x)]·(ρu|u|/2)·A
    ∂t(ρEA)  + ∂x((ρE+p)uA)   = q̇c·A − q̇w·(4/D)·A
    ∂t(ρYA)  + ∂x(ρuYA)       = −ω̇                (Y: combustible charge)
    ∂t(ρYGA) + ∂x(ρuYGA)      = ρYA − G·ω̇         (G: charge age, s)

with γ(T), R(T) from `gas.py` (same closures as the 0-D core), wall
friction λf, concentrated junction losses ζ (Borda-Carnot at area
changes), and wall heat loss via a Reynolds-analogy Stanton number.

Combustion reuses the closure calibrated against the authors' web
implementation (NOTES.md §6.4), applied per cell: charge Y entering
through the INTAKE end is carbureted (Y=1; air entering the exhaust end
is not) and ages while it convects; a cell ignites when its charge age
reaches the delay τ = m_frac·(L/a0)/p̄ and then burns at the rate
c·(ρYA)/(tend−t) toward the anchored deadline tend = t_ign + τg
(dq ∝ (tend−t)^(c−1)).  In 1-D part of the 0-D model's empirical delay
is replaced by the physical transit time through the inlet, so m_frac
here is smaller than the 0-D valveless value.

Scheme: MUSCL (minmod on primitives) + Rusanov flux, SSP-RK2, CFL≈0.35.
Open ends carry acoustic end-correction extensions (Maqbool's thesis
values: 0.65·d inlet, 0.5·d exit) and reservoir/ambient characteristic
boundary conditions.

Validation: `presets.maqbool_thesis()` + `tests/test_basic.py`
(`test_q1d_thesis_frequency`) against the measured frequencies of the
five thesis engine configurations (160-211 Hz, Table 2-2) and the
cycle-mean gas states of Table 3-1; `scripts/run_q1d.py` runs any
valveless preset.
"""
import math

import numpy as np

from . import gas

R0 = 287.3
P0 = 101325.0
T0 = 288.0
A0_SOUND = math.sqrt(1.4 * R0 * T0)


# ----------------------------------------------------------------------
# Mesh
# ----------------------------------------------------------------------

def build_mesh(segments, dx=0.004, ramp=0.02):
    """segments: list of (length_m, D_start_m, D_end_m); x=0 = intake end.

    Abrupt diameter changes between consecutive segments are smoothed
    over `ramp` metres (jet spreading; also required by quasi-1D).
    Returns dict with cell centres x, areas A, diameters D, and the
    per-metre concentrated-loss density zeta_pm (Borda-Carnot at each
    smoothed junction, referenced to the local velocity)."""
    # build a piecewise-linear D(x) profile with ramps at joints
    xs, Ds = [0.0], [segments[0][1]]
    x = 0.0
    for i, (Ls, D1, D2) in enumerate(segments):
        if abs(Ds[-1] - D1) > 1e-12:      # abrupt joint -> insert ramp
            xr = min(ramp, 0.5 * Ls)
            xs.append(x + xr); Ds.append(D1)
            x += xr
            Ls = Ls - xr
        x += Ls
        xs.append(x); Ds.append(D2)
    L_tot = x
    N = max(int(round(L_tot / dx)), 8)
    dx = L_tot / N
    xc = (np.arange(N) + 0.5) * dx
    D = np.interp(xc, xs, Ds)
    A = math.pi / 4.0 * D ** 2
    # concentrated losses: for every interval where D changes, Borda
    # ζ = (1 − A_small/A_big)² spread over the cells of that interval
    zeta_pm = np.zeros(N)
    for j in range(len(xs) - 1):
        if abs(Ds[j + 1] - Ds[j]) < 1e-12:
            continue
        a1 = math.pi / 4 * min(Ds[j], Ds[j + 1]) ** 2
        a2 = math.pi / 4 * max(Ds[j], Ds[j + 1]) ** 2
        zeta = (1.0 - a1 / a2) ** 2
        m = (xc >= xs[j]) & (xc < xs[j + 1])
        if m.any():
            zeta_pm[m] += zeta / (m.sum() * dx)
    return {"x": xc, "A": A, "D": D, "dx": dx, "N": N, "zeta_pm": zeta_pm,
            "L_tot": L_tot}


def segments_from_config(cfg, ec_in=None, ec_out=None):
    """Generic valveless engine -> segment list (with end corrections).

    Uses Geometry (Dc, Lc, Lk, Da, Lp) + Inlet (De, le); optional
    `Geometry.Da_exit` makes the tailpipe taper linearly from Da to
    Da_exit (divergent tailpipe, e.g. Lockwood/J-1 style)."""
    g, inl = cfg.geometry, cfg.inlet
    Da_exit = getattr(g, "Da_exit", None) or g.Da
    if ec_in is None:
        ec_in = 0.65 * inl.De
    if ec_out is None:
        ec_out = 0.5 * Da_exit
    return [
        (ec_in, inl.De, inl.De),          # inlet end correction
        (inl.le, inl.De, inl.De),         # inlet pipe
        (g.Lc, g.Dc, g.Dc),               # chamber
        (g.Lk, g.Dc, g.Da),               # cone
        (g.Lp, g.Da, Da_exit),            # tailpipe
        (ec_out, Da_exit, Da_exit),       # exit end correction
    ]


# ----------------------------------------------------------------------
# Thermodynamics helpers
# ----------------------------------------------------------------------

def _gamma_R(T, lam_c, L0, r_f):
    gam = np.asarray(gas.gamma_of_T(T, np))
    R = np.asarray(gas.R_of_T(T, lam_c, L0, r_f, np)) * R0
    return gam, R


def _cons2prim(U, A, T_prev, lam_c, L0, r_f):
    rho = np.maximum(U[0] / A, 1e-3)
    u = U[1] / np.maximum(U[0], 1e-12)
    E = U[2] / np.maximum(U[0], 1e-12)
    e = np.maximum(E - 0.5 * u * u, 2000.0)
    T = T_prev.copy()
    for _ in range(3):                     # e = R(T)·T/(γ(T)−1)
        gam, R = _gamma_R(T, lam_c, L0, r_f)
        T = np.clip(e * (gam - 1.0) / R, 150.0, 4000.0)
    gam, R = _gamma_R(T, lam_c, L0, r_f)
    p = rho * R * T
    Y = np.clip(U[3] / np.maximum(U[0], 1e-12), 0.0, 1.2)
    G = np.where(U[3] > 1e-10, U[4] / np.maximum(U[3], 1e-12), 0.0)
    G = np.clip(G, 0.0, 1.0)
    return rho, u, p, T, Y, G, gam, R


def _prim2cons(rho, u, p, Y, G, A, gam, R):
    e = p / np.maximum((gam - 1.0) * rho, 1e-12)
    E = e + 0.5 * u * u
    return np.stack([rho * A, rho * u * A, rho * E * A,
                     rho * Y * A, rho * Y * G * A])


# ----------------------------------------------------------------------
# Solver
# ----------------------------------------------------------------------

def _minmod(a, b):
    return np.where(a * b > 0.0, np.where(np.abs(a) < np.abs(b), a, b), 0.0)


class Q1DEngine:
    def __init__(self, segments, fuel, comb, amb=None, lam_f=0.0244,
                 Tw=900.0, kq=1.0, dx=0.004, cfl=0.35,
                 Mf_kg_h=None, p_fuel_cutoff=None, q_boost=1.0,
                 resonator=None, V0=0.0, ram_sigma=None):
        """fuel: dict(Hu, L0, r_f, lam_c, eta0); comb: dict(m_frac,
        L_ref, burn_time_s, burn_shape_c).

        q_boost: multiplier on the heat released per kg of ingested
        charge (locally richer / more complete combustion — the
        injection-technology lever of the J-1 thrust-gap experiment,
        NOTES.md §7.1).  Fuel metering still caps total energy, so
        TSFC stays honest; 1.0 = the plain 0-D closure.

        Mf_kg_h: fixed fuel-supply rate (real engines meter fuel with an
        orifice, they do not carburet every kg of ingested air).  Fuel
        accumulates in an inventory while the chamber pressure is below
        p_fuel_cutoff (Pa abs; the thesis engine's 6 psig supply stops
        feeding when the chamber is above it) and the energy released by
        a burning charge is capped by the inventory.  None = unlimited
        (premixed-at-λc, the 0-D closure's assumption).

        resonator: dict(x [m from intake end], d_neck, l_neck, V
        [m³], K_n=1.5, T_cav=800) — lumped Helmholtz side branch (the
        mode-suppression device of Wave Engine patent US10473058);
        tuned to f = (c_cav/2π)·√(A_n/(V·l_eff)), l_eff = l_neck +
        0.85·d_neck.  Integrated by operator splitting; the duct cell
        exchanges mass at cell-average properties, cavity isentropic.

        V0 [m/s], ram_sigma: flight speed and inlet recovery for the
        folded (both apertures AFT) layout.  ram_sigma=None: the inlet
        aspirates from the base region, total pressure p_amb − 0.15·q;
        ram_sigma=σ: patent US11867138 ram plenum, p_amb + σ·q.
        Temperature recovery always full.  performance() then reports
        F_net_flight_N = jet thrust − ṁ_ingested·V0 (ram drag)."""
        self.mesh = build_mesh(segments, dx=dx)
        self.fuel = fuel
        self.comb = comb
        self.lam_f = lam_f
        self.Tw = Tw
        self.kq = kq
        self.cfl = cfl
        self.p_amb = P0 if amb is None else amb.get("p", P0)
        self.T_amb = T0 if amb is None else amb.get("T", T0)
        eta = float(gas.combustion_efficiency(
            np.array([fuel["lam_c"]]), fuel["eta0"], np)[0])
        self.eta = eta
        # heat per kg of charge AIR (as in the 0-D closure)
        self.q_mass = fuel["Hu"] * eta / (fuel["lam_c"] * fuel["L0"]) \
            * q_boost
        self.Mf_s = None if Mf_kg_h is None else Mf_kg_h / 3600.0
        self.p_fuel_cutoff = p_fuel_cutoff
        # flight condition: aft-facing apertures (folded layout)
        self.V0 = V0
        q_dyn = 0.5 * (self.p_amb / (R0 * self.T_amb)) * V0 * V0
        cp0 = 1.4 * R0 / 0.4
        rec_coeff = -0.15 if ram_sigma is None else ram_sigma
        self.p0_in = self.p_amb + rec_coeff * q_dyn
        self.T0_in = self.T_amb + V0 * V0 / (2.0 * cp0)
        # lumped Helmholtz side-branch resonator
        self.res = None
        if resonator is not None:
            r = dict(resonator)
            r.setdefault("K_n", 1.5)
            r.setdefault("T_cav", 800.0)
            r["A_n"] = math.pi / 4.0 * r["d_neck"] ** 2
            r["l_eff"] = r["l_neck"] + 0.85 * r["d_neck"]
            r["i"] = int(np.clip(r["x"] / self.mesh["dx"], 1,
                                 self.mesh["N"] - 2))
            c_cav = math.sqrt(1.35 * R0 * r["T_cav"])
            r["f_res"] = c_cav / (2.0 * math.pi) * math.sqrt(
                r["A_n"] / (r["V"] * r["l_eff"]))
            self.res = r
        m = self.mesh
        # chamber index = widest region centre (for p(t) recording)
        self.i_ch = int(np.argmax(m["A"]))
        # combustion is confined to the chamber zone (charge that
        # short-circuits into the pipes unburned is simply lost)
        self.ch_mask = m["A"] > 0.6 * m["A"].max()
        self.reset()

    def reset(self, T_init=None, p_init=None):
        m = self.mesh
        N = m["N"]
        self.T = np.full(N, self.T_amb)
        p = np.full(N, self.p_amb)
        # startup: hot pressurised chamber region kicks the first cycle
        wide = m["A"] > 0.6 * m["A"].max()
        self.T[wide] = T_init if T_init else 1500.0
        p[wide] = p_init if p_init else 1.6 * self.p_amb
        gam, R = _gamma_R(self.T, self.fuel["lam_c"], self.fuel["L0"],
                          self.fuel["r_f"])
        rho = p / (R * self.T)
        self.U = _prim2cons(rho, np.zeros(N), p, np.zeros(N),
                            np.zeros(N), m["A"], gam, R)
        self.tend = np.full(N, -1.0)
        self.m_fuel = 0.0 if self.Mf_s is None else self.Mf_s * 0.02
        self.q_scale = 1.0
        if self.res is not None:
            self.res["u_n"] = 0.0
            self.res["m_c"] = self.p_amb * self.res["V"] \
                / (R0 * self.res["T_cav"])
            self.res["m_c0"] = self.res["m_c"]
            self.res["p_c"] = self.p_amb
        self.t = 0.0

    # -- boundary ghost states (2 cells each side) --
    def _ghosts(self, rho, u, p, T, Y, G, gam, R):
        fl = self.fuel
        out = {}
        for side in ("L", "R"):
            i = 0 if side == "L" else -1
            sgn = 1.0 if side == "L" else -1.0   # inflow direction sign
            ui = u[i]
            inflow = (sgn * ui) > 0.0
            if inflow:
                cp = gam[i] * R[i] / (gam[i] - 1.0)
                # inlet end draws from the (possibly ram-recovered)
                # reservoir; exhaust end re-ingests still ambient air
                p_res = self.p0_in if side == "L" else self.p_amb
                T_res = self.T0_in if side == "L" else self.T_amb
                Tg = np.clip(T_res - ui * ui / (2.0 * cp), 150.0, None)
                pg = p_res * (Tg / T_res) ** (gam[i] / (gam[i] - 1.0))
                rg = pg / (R[i] * Tg)
                Yg = 1.0 if side == "L" else 0.0   # only inlet air carbureted
                Gg = 0.0
            else:
                pg = self.p_amb
                Tg = T[i]
                rg = pg / (R[i] * Tg)
                Yg, Gg = Y[i], G[i]
            out[side] = (rg, ui, pg, Tg, Yg, Gg, gam[i], R[i])
        return out

    def _rhs(self, U):
        m = self.mesh
        A, D, dx = m["A"], m["D"], m["dx"]
        fl, cb = self.fuel, self.comb
        rho, u, p, T, Y, G, gam, R = _cons2prim(
            U, A, self.T, fl["lam_c"], fl["L0"], fl["r_f"])
        self.T = T                          # warm start for next call
        gh = self._ghosts(rho, u, p, T, Y, G, gam, R)

        # extended arrays with 2 ghost cells each side
        def ext(q, qL, qR):
            return np.concatenate(([qL, qL], q, [qR, qR]))
        rL, uL_, pL, TL, YL, GL, gL, RL = gh["L"]
        rR, uR_, pR, TR, YR, GR, gR, RR = gh["R"]
        re = ext(rho, rL, rR); ue = ext(u, uL_, uR_); pe = ext(p, pL, pR)
        Ye = ext(Y, YL, YR); Ge = ext(G, GL, GR)
        ge = ext(gam, gL, gR); Re = ext(R, RL, RR)
        Ae = np.concatenate(([A[0], A[0]], A, [A[-1], A[-1]]))

        # MUSCL reconstruction (minmod) of primitives at faces
        W = np.stack([re, ue, pe, Ye, Ge])
        dW = W[:, 1:] - W[:, :-1]
        slope = _minmod(dW[:, :-1], dW[:, 1:])       # slopes for cells 1..-2
        WL = W[:, 1:-1] + 0.5 * slope                # right face of cell
        WR = W[:, 1:-1] - 0.5 * slope                # left face of cell
        # faces j between cells (j) and (j+1) of the extended-1 array
        wl = WL[:, :-1]                              # left state of face
        wr = WR[:, 1:]                               # right state of face
        gf = 0.5 * (ge[1:-2] + ge[2:-1])
        Af = 0.5 * (Ae[1:-2] + Ae[2:-1])

        def flux(w, gamf, Aface):
            r_, u_, p_, Y_, G_ = w
            r_ = np.maximum(r_, 1e-3); p_ = np.maximum(p_, 2000.0)
            e_ = p_ / ((gamf - 1.0) * r_)
            E_ = e_ + 0.5 * u_ * u_
            F = np.stack([r_ * u_ * Aface,
                          (r_ * u_ * u_ + p_) * Aface,
                          (r_ * E_ + p_) * u_ * Aface,
                          r_ * u_ * Y_ * Aface,
                          r_ * u_ * Y_ * G_ * Aface])
            Uc = np.stack([r_ * Aface, r_ * u_ * Aface, r_ * E_ * Aface,
                           r_ * Y_ * Aface, r_ * Y_ * G_ * Aface])
            a_ = np.sqrt(gamf * p_ / r_)
            return F, Uc, np.abs(u_) + a_

        FL_, UL_c, sL = flux(wl, gf, Af)
        FR_, UR_c, sR = flux(wr, gf, Af)
        smax = np.maximum(sL, sR)
        Fh = 0.5 * (FL_ + FR_) - 0.5 * smax * (UR_c - UL_c)

        dUdt = -(Fh[:, 1:] - Fh[:, :-1]) / dx

        # sources ------------------------------------------------------
        dAdx = np.gradient(A, dx)
        dUdt[1] += p * dAdx
        # friction + junction losses (Borda applies to flow INTO an
        # expansion, u·dA/dx > 0; contractions lose ~10% of that)
        zeta = m["zeta_pm"] * np.where(u * dAdx > 0.0, 1.0, 0.1)
        fr = (self.lam_f / D + zeta) * rho * u * np.abs(u) / 2.0 * A
        dUdt[1] -= fr
        # (momentum sink at unchanged total E dissipates into heat)
        # wall heat loss (Reynolds analogy)
        cp = gam * R / (gam - 1.0)
        St = self.kq * self.lam_f / 8.0
        qw = St * rho * np.maximum(np.abs(u), 3.0) * cp * (T - self.Tw)
        dUdt[2] -= qw * 4.0 / D * A
        # combustion: burn active cells toward their deadline
        burn = (self.tend > self.t) & (U[3] > 1e-8) & self.ch_mask
        remain = np.maximum(self.tend - self.t, 5e-6)
        wdot = np.where(burn, cb["burn_shape_c"] * U[3] / remain, 0.0)
        dUdt[2] += wdot * self.q_mass * self.q_scale
        dUdt[3] -= wdot
        dUdt[4] -= wdot * G
        dUdt[4] += U[3]                    # ageing: d(ρYGA)/dt += ρYA
        self._last = (rho, u, p, T, Y, G, gam, R, wdot)
        return dUdt

    def _events(self, dt):
        """Per-step (non-RK) updates: ignition anchors, rearm, fuel."""
        rho, u, p, T, Y, G, gam, R, wdot = self._last
        if self.Mf_s is not None:
            # fuel inventory: metered supply (stops above the cutoff
            # pressure), depleted by the energy actually released
            feeding = (self.p_fuel_cutoff is None
                       or p[self.i_ch] < self.p_fuel_cutoff)
            self.m_fuel += self.Mf_s * dt * (1.0 if feeding else 0.0)
            E_req = float(np.sum(wdot)) * self.mesh["dx"] \
                * self.q_mass * dt
            E_avail = self.m_fuel * self.fuel["Hu"] * self.eta
            self.q_scale = min(1.0, E_avail / max(E_req, 1e-12))
            self.m_fuel = max(self.m_fuel - self.q_scale * E_req
                              / (self.fuel["Hu"] * self.eta), 0.0)
        cb = self.comb
        tau = cb["m_frac"] * (cb["L_ref"] / A0_SOUND) / (p / self.p_amb)
        ignite = (self.tend < 0.0) & (Y > 1e-4) & (G >= tau) & self.ch_mask
        self.tend = np.where(ignite, self.t + cb["burn_time_s"], self.tend)
        # rearm when burned out or expired with nothing left
        expired = (self.tend > 0.0) & (self.t > self.tend)
        self.tend = np.where(expired, -1.0, self.tend)

    def run(self, t_end=0.20, record_from=0.4, forced_ign_until=0.02):
        """Integrate to t_end [s].  Records p(chamber), thrust flux at
        both open ends, fresh influx and burned mass from
        record_from·t_end on.  forced_ign_until: early phase where the
        ignition delay is bypassed (spark/starting jet)."""
        m = self.mesh
        i_tp = int(0.75 * m["N"])           # mid-tailpipe probe
        rec = {"t": [], "p_ch": [], "phi_L": [], "phi_R": [],
               "jet_L": [], "jet_R": [],
               "me_in": [], "burn": [], "T_ch": [], "T_tp": []}
        guard = 0
        while self.t < t_end:
            # step size from CFL
            rho, u, p, T, Y, G, gam, R = _cons2prim(
                self.U, m["A"], self.T, self.fuel["lam_c"],
                self.fuel["L0"], self.fuel["r_f"])
            a = np.sqrt(gam * p / rho)
            dt = self.cfl * m["dx"] / float(np.max(np.abs(u) + a))
            # SSP-RK2
            k1 = self._rhs(self.U)
            U1 = self.U + dt * k1
            k2 = self._rhs(U1)
            self.U = 0.5 * (self.U + U1 + dt * k2)
            self.U[0] = np.maximum(self.U[0], 1e-3 * m["A"])
            self.U[3] = np.clip(self.U[3], 0.0, self.U[0])
            self.U[4] = np.maximum(self.U[4], 0.0)
            self.t += dt
            if self.t < forced_ign_until:   # spark phase: no delay
                self.tend = np.where((self._last[4] > 1e-3)
                                     & (self.tend < 0.0),
                                     self.t + self.comb["burn_time_s"],
                                     self.tend)
            self._events(dt)
            if self.res is not None:
                r = self.res
                i = r["i"]
                rho_i, p_i = self._last[0][i], self._last[2][i]
                rho_c = r["m_c"] / r["V"]
                rho_n = 0.5 * (rho_i + rho_c)
                du = (p_i - r["p_c"]) / (rho_n * r["l_eff"]) \
                    - r["K_n"] * r["u_n"] * abs(r["u_n"]) \
                    / (2.0 * r["l_eff"])
                r["u_n"] = float(np.clip(r["u_n"] + dt * du,
                                         -250.0, 250.0))
                rho_f = rho_i if r["u_n"] > 0.0 else rho_c
                dm = rho_f * r["u_n"] * r["A_n"] * dt
                cell_m = float(self.U[0, i]) * m["dx"]
                dm = float(np.clip(dm, -0.2 * cell_m, 0.2 * cell_m))
                r["m_c"] = max(r["m_c"] + dm, 0.1 * r["m_c0"])
                r["p_c"] = self.p_amb * (r["m_c"] / r["m_c0"]) ** 1.35
                self.U[:, i] *= 1.0 - dm / cell_m
            if self.t >= record_from * t_end:
                rho, u, p, T, Y, G, gam, R, wdot = self._last
                rec["t"].append(self.t)
                rec["p_ch"].append(p[self.i_ch])
                # signed momentum+pressure flux at the outer faces
                A_ = m["A"]
                rec["phi_L"].append(rho[0] * u[0] * abs(u[0]) * A_[0] * -1.0
                                    + (p[0] - self.p_amb) * A_[0])
                rec["phi_R"].append(rho[-1] * u[-1] * abs(u[-1]) * A_[-1]
                                    + (p[-1] - self.p_amb) * A_[-1])
                # outflow-phase-only jet momentum (site/0-D convention:
                # sink-like suction is not charged as momentum drag)
                rec["jet_L"].append(max(-u[0], 0.0) ** 2 * rho[0] * A_[0])
                rec["jet_R"].append(max(u[-1], 0.0) ** 2 * rho[-1] * A_[-1])
                rec["me_in"].append(max(rho[0] * u[0] * A_[0] * Y[0], 0.0))
                # actual fuel burn rate, kg/s (cap-scaled energy / Hu·η)
                rec["burn"].append(float(np.sum(wdot)) * m["dx"]
                                   * self.q_scale
                                   * self.q_mass
                                   / (self.fuel["Hu"] * self.eta))
                rec["T_ch"].append(T[self.i_ch])
                rec["T_tp"].append(T[i_tp])
            guard += 1
            if guard > 3_000_000:
                break
        out = {k: np.asarray(v) for k, v in rec.items()}
        out["V0"] = self.V0
        return out


def performance(rec, lam_c, L0):
    """Frequency (FFT of chamber p), mean thrust of a folded (both-aft)
    engine = <phi_R> + <phi_L>, fresh air flow, fuel flow, TSFC."""
    t, p = rec["t"], rec["p_ch"]
    if len(t) < 32:
        return {}
    dt = np.median(np.diff(t))
    ts = np.arange(t[0], t[-1], dt)
    ps = np.interp(ts, t, p)
    ps = ps - ps.mean()
    # FFT peak with parabolic (sub-bin) interpolation -- the pressure
    # signal carries strong harmonics, so zero-crossing counting fails
    win = np.hanning(len(ps))
    sp = np.abs(np.fft.rfft(ps * win))
    fr = np.fft.rfftfreq(len(ps), dt)
    sp[fr < 20.0] = 0.0
    k = int(np.argmax(sp))
    if 1 <= k < len(sp) - 1 and sp[k] > 0:
        a, b, c = np.log(sp[k - 1] + 1e-30), np.log(sp[k] + 1e-30), \
            np.log(sp[k + 1] + 1e-30)
        delta = 0.5 * (a - c) / (a - 2.0 * b + c) if (a - 2 * b + c) != 0 \
            else 0.0
        f = float((k + np.clip(delta, -0.5, 0.5)) * (fr[1] - fr[0]))
    else:
        f = float(fr[k])
    F_R = float(np.mean(rec["phi_R"]))
    F_L = float(np.mean(rec["phi_L"]))
    Me = float(np.mean(rec["me_in"]))
    Mf = float(np.mean(rec["burn"]))          # kg/s of fuel
    # jet bookkeeping (site/0-D convention, folded both-aft engine):
    # outflow-phase momentum of both apertures, no suction drag charge
    F_jet_R = float(np.mean(rec["jet_R"])) if len(rec.get("jet_R", []))\
        else 0.0
    F_jet_L = float(np.mean(rec["jet_L"])) if len(rec.get("jet_L", []))\
        else 0.0
    F = F_jet_R + F_jet_L
    out = {"f_Hz": f, "F_N": F,
           "F_exhaust_N": F_jet_R, "F_inlet_N": F_jet_L,
           "F_net_cv_N": F_R + F_L,          # conservative CV (lower bd.)
           "Me_kg_s": Me, "Mf_kg_h": Mf * 3600.0,
           "TSFC_kg_daNh": (Mf * 3600.0) / max(F / 10.0, 1e-9),
           "p_min": float(np.min(p) / P0), "p_max": float(np.max(p) / P0)}
    V0 = float(rec.get("V0", 0.0))
    if V0 > 0.0:
        out["F_net_flight_N"] = F - Me * V0     # jet − ram drag
    for k in ("T_ch", "T_tp"):
        if k in rec and len(rec[k]):
            Tm = float(np.mean(rec[k]))
            gm = float(gas.gamma_of_T(np.array([Tm]), np)[0])
            out[k + "_K"] = Tm
            out["c_" + k[2:] + "_m_s"] = math.sqrt(gm * R0 * Tm)
    return out


def q1d_from_config(cfg, dx=0.004, **kw):
    """Build a Q1DEngine from a valveless EngineConfig (site presets)."""
    if cfg.inlet.kind != "valveless":
        raise ValueError("quasi-1D solver: valveless engines only")
    f = cfg.fuel
    o = cfg.options
    fuel = {"Hu": f.Hu, "L0": f.L0, "r_f": f.r_f, "lam_c": f.lam_c,
            "eta0": f.eta0}
    comb = {"m_frac": kw.pop("m_frac", 0.5 * o.m_frac),
            "L_ref": cfg.geometry.L,
            "burn_time_s": kw.pop("burn_time_s", o.burn_time_s),
            "burn_shape_c": o.burn_shape_c}
    segs = getattr(cfg, "q1d_segments", None) or segments_from_config(cfg)
    for k, v in getattr(cfg, "q1d_kwargs", {}).items():
        kw.setdefault(k, v)
    return Q1DEngine(segs, fuel, comb, lam_f=o.lambda_T, dx=dx, **kw)
