"""'Liquid piston' pipe models: exhaust resonance pipe (eqs. 49-71) and the
valveless-engine intake pipe (eqs. 72-83).

General signed form of the pipe momentum equation (eq. 56):

    dva/dt = (1 − 0.05/Λ)·[ P − Kξ·va·|va|/2 ]

with the pressure driving term P per cycle section:
  direct flow, p ≥ pa (eqs. 61-62/69, adiabatic chamber density):
      P = (γ/(γ−1))·(RT/γ0)·(1+1/Λ)·[1 − (pa/p)^((γ−1)/γ)] / D1
      D1 = 1/Λ + x·(pa/p)^(1/γ) + (1−x)·R·T·(1/p)^((γ0−1)/γ0)
  direct flow, p < pa (eqs. 63-65, incompressible chamber density):
      P = (RT/γ0)·(1+1/Λ)·(1 − pa/p) / D2
      D2 = 1/Λ + x + (1−x)·R·T·(1/p)^((γ0−1)/γ0)
  reverse flow (eqs. 66-67, densities frozen at the reversal moment):
      P = (RT/γ0)·(1+1/Λ)·(1 − pa/p) / D3
      D3 = 1/Λ + x·(pT/p)·(R·T/(RT_T·T_T)) + (1−x)·R·T·(pa/p)^((γ0−1)/γ0)

Signs: the papers print the p<pa sections with "(pa/p − 1)" and a
"−Kξ·va²/2" friction term; taken literally that accelerates outflow into a
vacuum and never damps reverse flow.  Here the driving term is written
*signed* -- (1 − pa/p) is negative for p<pa -- and friction always opposes
the motion (−Kξ·va·|va|/2), which reproduces the printed equations in the
sections where the printed signs are physical and corrects them elsewhere
(see NOTES.md, item "pipe signs").

Air/gas boundary (eqs. 25/71): dx/dt = va, x∈[0,1]; x is the fraction of
the pipe occupied by combustion products (x=0: pipe full of air).
"""


def exhaust_derivs(va, x, p, T, gamma, R, p_T, T_T, R_T, prm, xp):
    """dva/dt of the resonance pipe and the exit-gas density for thrust."""
    g0 = prm.gamma0
    pa = prm.p_a
    Lam = prm.Lam
    pref = 1.0 - 0.05 / Lam
    one_p = 1.0 + 1.0 / Lam
    p = xp.maximum(p, 1e-6)
    ratio = pa / p

    # air density term (ρ0'/ρ), same in D1/D2 (eqs. 59/63, pa=Ra=Ta=1)
    air_term = R * T * (1.0 / p) ** ((g0 - 1.0) / g0) \
        * pa ** ((g0 - 1.0) / g0) / (prm.Ra * prm.Ta)

    # --- direct outflow, p >= pa: adiabatic (eqs. 62/69) ---
    D1 = 1.0 / Lam + x * ratio ** (1.0 / gamma) + (1.0 - x) * air_term
    P1 = (gamma / (gamma - 1.0)) * (R * T / g0) * one_p \
        * (1.0 - ratio ** ((gamma - 1.0) / gamma)) / D1

    # --- direct outflow, p < pa: incompressible (eq. 65, signed) ---
    D2 = 1.0 / Lam + x + (1.0 - x) * air_term
    P2 = (R * T / g0) * one_p * (1.0 - ratio) / D2

    # --- reverse flow: frozen densities (eq. 67, signed) ---
    D3 = 1.0 / Lam \
        + x * (p_T / p) * (R * T / (R_T * T_T)) \
        + (1.0 - x) * (R * T / (prm.Ra * prm.Ta)) \
        * ratio ** ((g0 - 1.0) / g0)
    P3 = (R * T / g0) * one_p * (1.0 - ratio) / D3

    P = xp.where(va >= 0.0, xp.where(p >= pa, P1, P2), P3)
    dva = pref * (P - prm.K_xi * va * xp.abs(va) / 2.0)
    dx = va * prm.L_over_Lp
    return dva, dx


def nozzle_flow(va, p, T, R, gamma, prm, xp):
    """Nozzle mass flow dmc/dt (eqs. 14, 19, 20), vc = va (piston analogy).

        p ≥ 1:  dmc/dt = −μc·(p/(RT))·(pa/p)^(1/γ)·vc  (complete expansion)
        p < 1:  dmc/dt = −μc·(p/(RT))·vc
    Reverse flow (vc<0): same expressions with μc' ≈ 1 (paper p.9).
    """
    rho = p / (R * T)
    expand = (prm.p_a / xp.maximum(p, 1e-6)) ** (1.0 / gamma)
    rho_eff = xp.where(p >= 1.0, rho * expand, rho)
    mu = xp.where(va >= 0.0, prm.mu_c, prm.mu_c_rev)
    return -mu * rho_eff * va


def exit_density(va, x, p, T, gamma, R, prm, xp):
    """Density of the gas at the resonance-pipe exit, for thrust (eq. 98-99).

    While air remains in the pipe (x<1) the expelled gas is compressed air,
    ρ0' = p^(1/γ0) (eq. 59); after that, expanded combustion products,
    ρx = (p/(RT))·(pa/p)^(1/γ).  The printed eq. 99 is typographically cut
    off in the journal PDF; this reconstruction follows the densities of
    eqs. 59/66 it references (NOTES.md).
    """
    g0 = prm.gamma0
    rho_air = xp.maximum(p, 1e-6) ** (1.0 / g0)
    rho_prod = (p / (R * T)) * (prm.p_a / xp.maximum(p, 1e-6)) ** (1.0 / gamma)
    return xp.where(x < 1.0, rho_air, rho_prod)


def valved_channel_derivs(ve, p, T, gamma, R, pe_star, Te_star,
                          open_frac, prm, xp):
    """Valved-engine intake duct as an air 'liquid piston' column
    (authors' program; see ModelOptions.inlet_channel_valved).

        dve/dt = (L/le)·[ Pin − Kξe·ve·|ve|/2 ]
        pe* ≥ p: Pin = +(γ0/(γ0−1))·(Te*/γ0)·[1 − (p/pe*)^((γ0−1)/γ0)]
        pe* < p: Pin = −(γ/(γ−1))·(R·T/γ0)·[1 − (pe*/p)^((γ−1)/γ)]
    Kξe = 1 + (1/μv²−1) forward, 1 + Kmu·(1/μv²−1) reverse (the valve
    grate is the dominant resistance of the duct).  Mass flow into the
    chamber, gated by the petal opening fraction:
        dme = ρ_face·ve·(Fe/Fa)·(Fy/F0)
        forward: ρ_face = p^(1/γ0) (air compressed to chamber pressure)
        reverse: ρ_face = (p/(R·T))·(pe*/p)^(1/γ) (expanded chamber gas)
    """
    g0 = prm.gamma0
    p = xp.maximum(p, 1e-6)
    pe = xp.maximum(pe_star, 1e-6)
    br_in = xp.maximum(1.0 - (p / pe) ** ((g0 - 1.0) / g0), 0.0)
    P_in = (g0 / (g0 - 1.0)) * (Te_star / g0) * br_in
    br_out = xp.maximum(1.0 - (pe / p) ** ((gamma - 1.0) / gamma), 0.0)
    P_out = (gamma / (gamma - 1.0)) * (R * T / g0) * br_out
    Pin = xp.where(pe >= p, P_in, -P_out)
    Kxe = xp.where(ve >= 0.0, prm.K_xi_ev_f, prm.K_xi_ev_r)
    dve = prm.L_over_le_v * (Pin - Kxe * ve * xp.abs(ve) / 2.0)
    dve = xp.where(open_frac > 0.0, dve, 0.0)

    rho_fwd = p ** (1.0 / g0)
    rho_rev = (p / (R * T)) * (pe / p) ** (1.0 / gamma)
    rho = xp.where(ve >= 0.0, rho_fwd, rho_rev)
    dme = rho * ve * prm.Fe_v_over_Fa * open_frac
    return dve, dme


# ----------------------------------------------------------------------
# Valveless intake pipe (eqs. 72-83)
# ----------------------------------------------------------------------

def intake_pipe_derivs(ve, y, p, T, gamma, R, prm, xp):
    """dve/dt and dy/dt of the valveless intake pipe.

    Convention: ve > 0 flows TOWARD the chamber (fills it); the paper's
    expulsion equations then enter with opposite sign.  y is the air-filled
    fraction of the pipe measured from the outer cutoff: y=1 pipe full of
    air (intake into the chamber possible), y=0 air fully expelled.
    Eq. 77 prints ρpr = ρ0'(1−y) + ρ'y, which contradicts its own y
    semantics (y=1 means "pipe full of air" yet weights ρ' fully).  The
    printed weights are nevertheless the default: with the physically
    consistent weights the hot purged column (y→0) is so light that the
    model runs away to nonphysical amplitudes, while the printed form
    reproduces the tame cycles of the paper's Fig. 19 -- it is evidently
    what the authors' program computes (NOTES.md).  Same for the printed
    eq. 83 rate dy/dt = ve (no L/le factor).

        dve/dt = (L/le)·[ Pin − Kξe·ve·|ve|/2 ]                    (eq. 82)
        Pin = −(γ/(γ−1))·(R·T/γ0)·[1 − (pa/p)^((γ−1)/γ)]/ρpr   (signed)
    with ρ' = (p/(RT))·(pa/p)^(1/γ),  ρ0' = (pa/(Ra·Ta))·(p/pa)^(1/γ0).
    """
    g0 = prm.gamma0
    pa = prm.p_a
    p = xp.maximum(p, 1e-6)
    rho_hot = (p / (R * T)) * (pa / p) ** (1.0 / gamma)          # eq. 80
    rho_air = (pa / (prm.Ra * prm.Ta)) * (p / pa) ** (1.0 / g0)  # eq. 80
    if prm.correct_rho_pr:
        rho_pr = rho_air * y + rho_hot * (1.0 - y)   # consistent weights
    else:
        rho_pr = rho_air * (1.0 - y) + rho_hot * y   # eq. 77 as printed

    # signed driving term: paper reverses the pressure ratio for p<pa;
    # both branches implemented literally (they agree to 1st order).
    br_out = 1.0 - (pa / p) ** ((gamma - 1.0) / gamma)   # >0 for p>pa
    br_in = 1.0 - (p / pa) ** ((gamma - 1.0) / gamma)    # >0 for p<pa
    P_out = -(gamma / (gamma - 1.0)) * (R * T / g0) * br_out / rho_pr
    P_in = (gamma / (gamma - 1.0)) * (R * T / g0) * br_in / rho_pr
    Pin = xp.where(p >= pa, P_out, P_in)

    dve = prm.L_over_le * (Pin - prm.K_xi_e * ve * xp.abs(ve) / 2.0)
    dy = ve * (prm.L_over_le if prm.correct_y_rate else 1.0)
    return dve, dy, rho_hot, rho_air


def intake_pipe_derivs_site(ve, y, p, T, gamma, R, prm, xp):
    """Valveless intake pipe -- the formulation the authors' own web
    implementation (pulsejet-sim.com) actually integrates, identified by
    regression on its captured reference trace (NOTES.md §6.4): ONE
    air-drive momentum equation for the entire cycle,

        dve/dt = (L/le)·[ H/ρmix − Kξe·ve·|ve|/2 ]
        H      = (1/(γ0−1))·(1 − p^((γ0−1)/γ0))            (signed)
        ρmix   = y·ρa + (1−y)·ρ'      (ρa = 1; ρ' = chamber gas expanded
                                       to ambient, eq. 80)
        dy/dt  = (L/le)·ve

    with Kξe = 1 + ξchamber-end + ξfree-end + λT·le/De switching on the
    flow direction.  This is the paper's *suction* equation (eqs. 72-77)
    applied in both directions, with eq. 77's mixture weights corrected to
    match its own y-semantics.  The suction branches fit the reference at
    relRMS < 2%; the exhaust-style Λe piston form (the site precomputes
    Lame1/Lame2 but evidently never uses them here) and the printed eq. 77
    weights are both firmly excluded by the trace.
    """
    g0 = prm.gamma0
    pc = xp.maximum(p, 1e-6)
    rho_hot = (pc / (R * T)) * (prm.p_a / pc) ** (1.0 / gamma)
    rho_mix = y * 1.0 + (1.0 - y) * rho_hot
    H = (1.0 / (g0 - 1.0)) * (1.0 - pc ** ((g0 - 1.0) / g0))
    Kx = xp.where(ve >= 0.0, prm.K_xi_e_in, prm.K_xi_e_out)
    dve = prm.L_over_le * (H / rho_mix - Kx * ve * xp.abs(ve) / 2.0)
    dy = prm.L_over_le * ve
    return dve, dy, rho_hot


def intake_pipe_flow_site(ve, y, p, T, R, T_E, Cp_E, prm, xp):
    """Chamber mass flow of the "site" valveless model:

        dme = μ·(p/(R·T))·ve·Fe/Fa,   μ = mu_in (ve>0) / mu_out (ve<0)

    -- CHAMBER-side static density in BOTH directions (implied μ from the
    reference trace: 0.9800/0.9000 ± 0.0002).  Because the chamber is hot,
    this admits ~6× less mass per unit ve than the paper's ambient-density
    closure (eq. 13) and is what keeps the site's valveless cycle tame.
    Fresh combustible charge is only the y=1 inflow (as in the paper)."""
    rho_ch = p / (R * T)
    mu = xp.where(ve >= 0.0, prm.mu_e_in, prm.mu_e_out)
    dme = mu * rho_ch * ve * prm.Fe_over_Fa
    fresh = y >= 1.0 - 1e-9
    Cp_in = xp.where(fresh, 1.0, Cp_E)
    Tstar = xp.where(fresh, prm.Ta, T_E)
    return dme, Cp_in, Tstar


def intake_pipe_flow(ve, y, p, T, gamma, R, rho_hot, rho_air,
                     T_E, Cp_E, prm, xp):
    """Chamber mass flow through the valveless inlet, dme/dt = μe·ρ·ve·Fe/Fa
    (eq. 13), with the medium selected by the flow direction and boundary:

      ve>0, y≥1 : fresh air enters       (ρ = ρ0', T* = 1, Cp = 1)
      ve>0, y<1 : residual gas returns   (ρ = ρ',  T* = T_E frozen, Cp_E)
      ve<0      : chamber gas expelled   (ρ = ρ',  carries chamber enthalpy)
    Returns (dme, Cp_in, Tstar_in).
    """
    fresh = y >= 1.0 - 1e-9
    rho = xp.where(ve >= 0.0, xp.where(fresh, rho_air, rho_hot), rho_hot)
    dme = prm.mu_e_vl * rho * ve * prm.Fe_over_Fa
    Cp_in = xp.where(fresh, 1.0, Cp_E)
    Tstar = xp.where(fresh, prm.Ta, T_E)
    return dme, Cp_in, Tstar
