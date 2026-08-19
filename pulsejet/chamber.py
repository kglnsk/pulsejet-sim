"""0-D combustion-chamber model: energy/state ODEs, heat release, heat loss.

Implements eqs. 4-25 of the main paper in a single generic form (derived in
NOTES.md and verified against the printed section equations):

    dT/dt = (g/Cp)·dq/dt
            + Λ·(R·T/p)·Σi [ g·(Cpi/Cp)·Ti* − T ]·dmi/dt
            − 4·g·(R·T/(Cp·p))·θ                                   (E*)
    dp/dt = Λ·R·T·Σi dmi/dt + (p/T)·dT/dt                          (eq. 5)

where the section factor g reproduces the paper's equation sections:
    g = γ  -> eqs. 16 / 24 / 25   (used when p ≥ 1)
    g = 1  -> eqs. 18 / 22        (printed by the paper for the p < 1
                                   filling / early-reversal sections)
Stream enthalpies Σi: an *inflowing* stream carries g·(Cpi/Cp)·Ti* − T
(Ti* = stagnation temperature of that stream); an *outflowing* stream
carries chamber gas, i.e. the factor reduces to (g−1)·T.

The paper's printed eq. 18 (dp/dt with "−T·dmc") is inconsistent with its
own eq. 5/17; dp/dt is therefore always computed from eq. 5 here.
"""
from . import gas


def section_factor(p, gamma, paper_sections, xp):
    """g = 1 for p<1, γ for p>=1 (paper mode) or γ everywhere."""
    if paper_sections:
        return xp.where(p < 1.0, 1.0, gamma)
    return gamma


def chamber_derivs(p, T, gamma, R, Cp, g, dq, dme, Cp_in_e, Tstar_e,
                   dmc, Cp_in_c, Tstar_c, theta_w, Lam, xp):
    """Right-hand sides dT/dt, dp/dt of the chamber (eqs. E*, 5).

    dme, dmc      : dimensionless mass-flow rates (signed; inflow > 0)
    Cp_in_e/Tstar_e : heat capacity / stagnation temperature of the medium
                    that would flow IN through the intake (used when dme>0)
    Cp_in_c/Tstar_c : same for reverse flow from the exhaust pipe (dmc>0)
    theta_w       : heat-loss parameter θ (eq. 15), instantaneous
    """
    # intake stream (valve or inlet pipe)
    term_e = xp.where(dme >= 0.0,
                      g * (Cp_in_e / Cp) * Tstar_e - T,   # inflow
                      (g - 1.0) * T) * dme                # outflow (backflow)
    # nozzle / resonance-pipe stream
    term_c = xp.where(dmc >= 0.0,
                      g * (Cp_in_c / Cp) * Tstar_c - T,   # reverse inflow
                      (g - 1.0) * T) * dmc                # direct outflow
    dT = (g / Cp) * dq \
        + Lam * (R * T / p) * (term_e + term_c) \
        - 4.0 * g * (R * T / (Cp * p)) * theta_w
    dp = Lam * R * T * (dme + dmc) + (p / T) * dT
    return dT, dp


def heat_release_running(dme_delayed, p, T, R, rho_M, intake_open,
                         Lam, Hu_nd, eta, lam_c, L0, xp):
    """Schetinkov heat release, eq. 10 and its p≥π(M) variant.

        p < π(M):  dq/dt = Λ·(R·T/p)·(Hu·η/(λc·L0))·(dme/dt)|t−τ
        p ≥ π(M):  dq/dt = Λ·(1/ρM)  ·(Hu·η/(λc·L0))·(dme/dt)|t−τ
    ρM is the chamber density frozen at the moment p crossed π(M) (or at
    flow reversal vc=0, per the note after eq. 25).
    Only positive (fresh-mixture) intake flow burns.
    """
    dme_pos = xp.maximum(dme_delayed, 0.0)
    inv_rho = xp.where(intake_open, R * T / p, 1.0 / xp.maximum(rho_M, 1e-9))
    return Lam * inv_rho * (Hu_nd * eta / (lam_c * L0)) * dme_pos


def heat_release_startup(t, dtc, Hu_nd, eta, mT_m0, xp):
    """First-cycle sinusoidal heat release (paper p.6):

        dq/dt = (Hu·η·mT/(m0·Δtc))·{1 + sin[(π/2)(4t/Δtc − 1)]},  0≤t≤Δtc
    Zero at t=0 and t=Δtc, max in the middle; its integral equals
    Hu·η·mT/m0 (energy balance, eq. 9).
    """
    import math
    phase = (math.pi / 2.0) * (4.0 * t / dtc - 1.0)
    dq = (Hu_nd * eta * mT_m0 / dtc) * (1.0 + xp.sin(phase))
    return xp.where((t >= 0.0) & (t <= dtc), dq, 0.0)


def ignition_delay(p, T, tau_coeff, m_frac, theta_ign, xp):
    """Dimensionless ignition delay, eq. 11:

        τ̄ = 0.01·m·(L/(ā0·p))·θ^{1.16(1−1/T)}
    -> τ (in t̄·ā0/L units) = 0.01·m·θ^{1.16(1−1/T)}/p.
    """
    expo = 1.16 * (1.0 - 1.0 / xp.maximum(T, 1e-6))
    return tau_coeff * m_frac * theta_ign ** expo / xp.maximum(p, 1e-6)


def heat_fluxes(T, p, R, Tw, va_mean_bar, va_amp_bar, fc_bar, prm, xp):
    """Internal & external wall heat fluxes (eqs. 84-85), dimensionless.

    Internal (eq. 84): q̄wK = Nu·λ̄g/D̄a·(T̄−T̄w) + ε·σ·(T̄⁴−T̄w⁴),
      Nu = Num·Ka, Num = 0.0243·Re^0.75, Re = v̄am·D̄a/ν̄  (Arpaci 1993)
      Ka = [1 + 0.21(v̄0/v̄am)(1 + 7.36(f̄c−46)·D̄a/v̄am)]^0.75
    External (eq. 85): q̄we = Nu_e·λ̄0/D̄a·(T̄w−T̄0) + ε·σ·(T̄w⁴−T̄0⁴),
      Nu_e = 0.036·Re^0.8·Pr^0.33 with the flight speed.
    Returns (qwK, qwe) scaled by ρ̄0·ā0·C̄p0·T̄0.
    """
    T_bar = T * prm.T0_bar
    Tw_bar = Tw * prm.T0_bar
    rho_bar = (p / (R * T)) * prm.rho0_bar
    nu = gas.mu_gas(T_bar) / xp.maximum(rho_bar, 1e-9)
    vam = xp.maximum(va_mean_bar, 0.5)          # m/s floor to avoid Re=0
    Re = vam * prm.Da / nu
    Num = 0.0243 * Re ** 0.75
    if prm.use_Ka:
        bracket = 1.0 + 0.21 * (va_amp_bar / vam) * (
            1.0 + 7.36 * (fc_bar - 46.0) * prm.Da / vam)
        Ka = xp.maximum(bracket, 1e-6) ** 0.75
    else:
        Ka = 1.0
    alpha_i = Num * Ka * gas.lambda_gas(T_bar) / prm.Da
    qwK_bar = alpha_i * (T_bar - Tw_bar) \
        + prm.emissivity * gas.SIGMA_SB * (T_bar ** 4 - Tw_bar ** 4)

    # external: forced convection by flight speed + radiation to ambient
    nu0 = gas.mu_gas(prm.T0_bar) / prm.rho0_bar
    Re_e = xp.maximum(prm.Vn_bar, 0.0) * prm.Da / nu0
    Nu_e = 0.036 * Re_e ** 0.8 * 0.7 ** 0.33
    alpha_e = Nu_e * gas.lambda_gas(prm.T0_bar) / prm.Da
    qwe_bar = alpha_e * (Tw_bar - prm.T0_bar) \
        + prm.emissivity * gas.SIGMA_SB * (Tw_bar ** 4 - prm.T0_bar ** 4)

    scale = 1.0 / (prm.rho0_bar * prm.a0_bar * prm.cp0 * prm.T0_bar)
    return qwK_bar * scale, qwe_bar * scale


def wall_temperature_init(M0):
    """Initial wall temperature estimate, eq. 87 (Kelvin)."""
    import math
    return 650.0 * (1.0 + 1.167 * math.exp(-1.64 * M0))
