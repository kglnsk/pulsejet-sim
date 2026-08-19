"""Gas properties, atmosphere and gas-dynamic functions.

All formulas follow Khrulev & Muntyan (2026), Drone Syst. Appl. 14:1-32
("main paper"), section "Model for describing processes in the combustion
chamber".  Equation numbers in comments refer to that paper unless prefixed
with "P1" (Khrulev 2023, EEJET 5/7(125), the piston-analogy paper).

Dimensionless conventions (main paper, "Materials and methods"):
    p = p̄/p̄0,  T = T̄/T̄0,  v = v̄/ā0,  t = t̄·ā0/L,  x = x̄/L,
    ā0 = sqrt(γ0·R̄0·T̄0),  Cp = C̄p/C̄p0,  R = R̄/R̄0,  ρ = ρ̄/ρ̄0.

Every function takes `xp` (numpy or cupy) so the same code runs scalar,
vectorised on CPU, or on GPU.
"""

GAMMA0 = 1.4           # air adiabatic index (k0 in P1)
R0_BAR = 287.3         # J/(kg K), gas constant of air as used by the paper
SIGMA_SB = 5.67e-8     # W/(m^2 K^4) Stefan-Boltzmann.  NOTE: the paper prints
                       # 5.64e-8 -- treated as a misprint (see NOTES.md).
LAMBDA0_AIR = 0.0244   # W/(m K)  thermal conductivity of air at 273 K
MU0_AIR = 1.72e-5      # Pa s     dynamic viscosity of air at 273 K


def isa_atmosphere(H):
    """International Standard Atmosphere (paper, Cavcar ref).

    p̄0 = 101325·(1 - 0.0065·H/288.15)^5.2561 ;  T̄0 = 288.15 - 0.0065·H.
    (The paper prints "288,15 - 0.00649H"; 0.0065 K/m is the ISA lapse rate
    and is used here -- difference is negligible.)
    """
    T0 = 288.15 - 0.0065 * H
    p0 = 101325.0 * (1.0 - 0.0065 * H / 288.15) ** 5.2561
    return p0, T0


def sound_speed(T0_bar):
    """ā0 = sqrt(γ0 R̄0 T̄0)."""
    return (GAMMA0 * R0_BAR * T0_bar) ** 0.5


def tau_M(M):
    """Gas-dynamic temperature function τ(M) = 1 + 0.5(γ0-1)M²."""
    return 1.0 + 0.5 * (GAMMA0 - 1.0) * M * M


def pi_M(M):
    """Gas-dynamic pressure function π(M) = τ(M)^(γ0/(γ0-1))."""
    return tau_M(M) ** (GAMMA0 / (GAMMA0 - 1.0))


def gamma_of_T(T_bar, xp):
    """Heat-capacity ratio γ(T̄) of the working gas (paper p.8, Guha 2001).

    T̄ < 700 K :  γ = 1 + 0.40/(1 + 0.40·Ax),
                  Ax = tr²·e^tr/(e^tr-1)²,  tr = 3055.55/T̄
    T̄ ≥ 700 K :  γ = γ0 - 0.20/e^tr,       tr = 900/T̄
    (The two branches do not meet exactly at 700 K -- reproduced as printed.)
    """
    T_bar = xp.asarray(T_bar, dtype=float)
    # cold branch (vibrational-mode correction of diatomic air)
    tr_c = 3055.55 / xp.maximum(T_bar, 1.0)
    tr_c = xp.minimum(tr_c, 60.0)                    # avoid exp overflow
    e = xp.exp(tr_c)
    Ax = tr_c * tr_c * e / (e - 1.0) ** 2
    g_cold = 1.0 + 0.40 / (1.0 + 0.40 * Ax)
    # hot branch (combustion products)
    tr_h = 900.0 / xp.maximum(T_bar, 1.0)
    g_hot = GAMMA0 - 0.20 / xp.exp(tr_h)
    return xp.where(T_bar < 700.0, g_cold, g_hot)


def R_of_T(T_bar, lam_c, L0, r_f, xp):
    """Dimensionless gas constant R = R̄/R̄0 of the chamber gas (paper p.8).

    T̄ < 700 K : R = 1 (fresh air / cool mixture),
    T̄ ≥ 700 K : R̄ = R̄0·(1 + r_f/(λc·L0)) / (1 + 1/(λc·L0))
    with r_f the fuel characteristic number (gasoline 1.219, kerosene 1.016,
    propane 1.317).
    """
    T_bar = xp.asarray(T_bar, dtype=float)
    inv = 1.0 / (lam_c * L0)
    R_hot = (1.0 + r_f * inv) / (1.0 + inv)
    return xp.where(T_bar < 700.0, 1.0, R_hot)


def Cp_dimensionless(gamma, R):
    """Cp = C̄p/C̄p0 with C̄p = γ/(γ-1)·R̄ and C̄p0 = γ0/(γ0-1)·R̄0."""
    return R * (gamma / (gamma - 1.0)) / (GAMMA0 / (GAMMA0 - 1.0))


def cp0_bar(T0_bar=None):
    """C̄p0 = γ0/(γ0-1)·R̄0  [J/(kg K)] -- ambient-air heat capacity."""
    return GAMMA0 / (GAMMA0 - 1.0) * R0_BAR


def lambda_gas(T_bar):
    """Thermal conductivity λ̄ = λ̄0 (T̄/273)^0.82 (paper p.8)."""
    return LAMBDA0_AIR * (T_bar / 273.0) ** 0.82


def mu_gas(T_bar):
    """Dynamic viscosity μ̄ = μ̄0 (T̄/273)^0.683 (paper p.8)."""
    return MU0_AIR * (T_bar / 273.0) ** 0.683


def combustion_efficiency(lam_c, eta0, xp):
    """η(λ) = η0·[1 - 1.73(2-λ)(λ-1.12)²]  (eq. 12, Schetinkov curve).

    Maximum η ≈ η0 at λ ≈ 1.1.  The printed polynomial is a local fit: it
    turns back up beyond its minimum at λ ≈ 1.707 and returns to η0 at
    λ = 2 (the (2−λ) factor), which is nonphysical for lean mixtures, so
    the evaluation is frozen at λ = 1.707 for leaner mixtures and clamped
    to [0, η0] (see NOTES.md).
    """
    lam = xp.minimum(xp.asarray(lam_c, dtype=float), 1.707)
    eta = eta0 * (1.0 - 1.73 * (2.0 - lam) * (lam - 1.12) ** 2)
    return xp.clip(eta, 0.0, eta0)
