"""Engine configuration dataclasses (all inputs dimensional, SI units).

The Engine converts these to the dimensionless groups of the paper:
    Λ  = F̄a·L/V          "complex pulsejet parameter"
    S  = (Ē/p̄0)(δ/l)³    petal stiffness            (eq. 43)
    θd = γ0·(ρ̄M/ρ̄0)(δ/l)(l/L)  petal dynamic coeff. (eq. 48)
    θ  = (L/DK)·qwK·Kw    heat-loss parameter        (eq. 15)
"""
from dataclasses import dataclass, field
import math


@dataclass
class Geometry:
    """Engine flow-path geometry (Fig. 12 of the paper).

    L is *the* characteristic size: distance from the combustion-chamber
    center to the exit edge of the resonance pipe.
    """
    L: float = 0.800          # m, chamber center -> resonance-pipe exit
    Da: float = 0.040         # m, resonance (exhaust) pipe diameter
    Dc: float = 0.080         # m, combustion chamber diameter
    Lc: float = 0.100         # m, cylindrical chamber length
    Lk: float = 0.150         # m, chamber->pipe cone (nozzle) length
    V: float = None           # m^3, chamber volume; computed if None
    V_ch: float = None        # m^3, volume for the CHAMBER ODEs (state
                              # equation Λch = Fa·L/V_ch); None -> V.  The
                              # authors' program couples the pipe piston
                              # equations to Λ = Fa·L/Vc (cylinder only)
                              # but balances the chamber over the full
                              # Vkc = Vc + Lk·(Fc+Fa)/2 (NOTES.md §6.4);
                              # site presets set both explicitly.
    Lp: float = None          # m, resonance pipe length; ~L if None

    def __post_init__(self):
        if self.V is None:
            # cylinder + full transition cone volume (frustum Dc -> Da)
            cyl = math.pi / 4.0 * self.Dc ** 2 * self.Lc
            cone = (math.pi / 12.0 * self.Lk
                    * (self.Dc ** 2 + self.Dc * self.Da + self.Da ** 2))
            self.V = cyl + cone
        if self.V_ch is None:
            self.V_ch = self.V
        if self.Lp is None:
            # pipe length = L minus chamber half + cone (measured from center)
            self.Lp = max(self.L - (0.5 * self.Lc + self.Lk), 0.5 * self.L)

    @property
    def Fa(self):
        return math.pi / 4.0 * self.Da ** 2

    @property
    def Fk(self):
        return math.pi / 4.0 * self.Dc ** 2


@dataclass
class Fuel:
    """Fuel data. r_f: gasoline 1.219, kerosene 1.016, propane 1.317."""
    Hu: float = 43.0e6        # J/kg lower calorific value
    L0: float = 14.7          # stoichiometric air/fuel mass ratio
    r_f: float = 1.219        # fuel characteristic number (paper p.8)
    lam_c: float = 0.95       # operating excess-air (air-fuel) ratio λc
    eta0: float = 0.72        # max combustion completeness (0.70-0.75)


@dataclass
class Valve:
    """Petal (reed) valve of a valved engine (Figs. 4-9, eqs. 38-48)."""
    model: str = "dynamic"    # "dynamic" (eq. 48) | "quasistatic" (eq. 42)
    N0: int = 8               # number of petals / grate openings
    l: float = 0.030          # m, petal (free) length
    delta: float = 0.0002     # m, petal thickness
    b1: float = 0.008         # m, opening width at petal base
    b2: float = 0.012         # m, opening width at petal free end
    deL: float = 0.001        # m, petal overlap of the opening edge
    E: float = 2.0e11         # Pa, petal material elastic modulus (steel)
    rho_m: float = 7800.0     # kg/m^3, petal material density
    y_max: float = 0.004      # m, maximum petal lift (limiter)
    beta: float = 0.4         # restitution coefficient at grate/limiter
    b_over_d: float = 0.15    # b/d in the plate-valve ξΣ formula (eq. 39)
    d_hole: float = 0.010     # m, characteristic opening diameter d (eq. 39)
    area_model: str = "flat_grate"   # "flat_grate" | "linear"
    F0: float = None          # m^2, fully-open flow area; computed if None
    y_min_dyn: float = 0.002  # rel. lift below which u:=0 at Δp<0 (paper)
    mu_v: float = None        # fixed valve discharge coefficient; if set it
                              # replaces the ξΣ(ȳ) closure (the authors'
                              # program uses μv=0.38 small / ≈0.49 Argus,
                              # with reverse resistance ξrev = Kmu·ξfwd)

    def __post_init__(self):
        if self.F0 is None:
            # flat straight grate with rectangular openings (paper p.12):
            # F0 = 0.5·N0·Lr·(b1 + b2 - 2·deL),  petal length Lr = l
            self.F0 = 0.5 * self.N0 * self.l * (self.b1 + self.b2
                                                - 2.0 * self.deL)


@dataclass
class Inlet:
    """Intake system.  For a valved engine: the inlet device upstream of the
    valve grid.  For a valveless engine: the intake pipe (eqs. 72-83)."""
    kind: str = "valved"      # "valved" | "valveless"
    Fe: float = None          # m^2, inlet device flow area (valved); if None
                              # taken equal to the valve F0
    entry: str = "direct"     # "direct" (ram, σ<1) | "side" (static, σ=1)
    sigma: float = 0.9        # total-pressure recovery of the inlet channel
    # --- valveless intake pipe ---
    le: float = 0.300         # m, intake pipe length
    De: float = 0.050         # m, intake pipe diameter
    Ne: int = 1               # number of intake pipes
    delta_c: float = 0.2      # δ = yc/le, relative narrowing-section length
    xi_c: float = 0.5         # local resistance chamber->pipe (eq. 75)
    mu_e: float = 1.0         # extra flow coefficient (losses are in Kξe)
    # coefficients of the "site" valveless model (see
    # ModelOptions.valveless_model; the authors' program values):
    mu_in: float = 0.98       # chamber-end μ, flow INTO the chamber (muv1)
    mu_out: float = 0.90      # chamber-end μ, flow OUT of the chamber (muve1)
    mu_free: float = 0.95     # free-end μ (muve2)
    K_xi_out: float = None    # override the computed expulsion Kξe
                              # (trace-fitted; None -> 1 + ξout + ξfree + ξT)


@dataclass
class Operating:
    H: float = 0.0            # m, altitude (ISA)
    M0: float = 0.0           # flight Mach number
    Cx: float = 0.045         # engine external drag coefficient (paper p.18)


@dataclass
class ModelOptions:
    """Numerical and closure options."""
    dt: float = 1.0e-3        # dimensionless time step (t̄·ā0/L units)
    n_cycles: int = 12        # cycles to simulate (paper runs 7-12)
    max_time: float = 60.0    # dimensionless hard time limit
    record: bool = True       # store time series (turn off for big sweeps)
    record_stride: int = 5    # store every k-th step

    # --- combustion / ignition delay (eqs. 10-11) ---
    # Eq. 11 prints τ = 0.01·m·(L/(a0·p))·θ^{1.16(1−1/T)} with m=0.30 "the
    # fraction of the cycle occupied by the ignition delay".  Taken
    # literally (0.01·0.30 = 0.003 t.u.) the delay is ~zero, heat release
    # is in anti-phase with pressure and the engine cannot self-oscillate
    # (verified numerically; see NOTES.md).  Default here: tau_coeff=1.0
    # (i.e. τ = m·θ^{...}/p, the "m is a cycle fraction" reading) and the
    # θ-exponent evaluated at the fresh-charge temperature.
    tau_coeff: float = 1.0    # multiplies m_frac (paper literal: 0.01)
    m_frac: float = 0.30      # m, cycle fraction of ignition delay at T0
    theta_ign: float = 0.10   # θ in eq. 11 (temperature effect)
    tau_at_charge_temp: bool = True   # evaluate θ-exponent at charge T (=τM)
                                      # False: at chamber-average T (literal)
    dt_comb_start: float = 0.25  # Δtc, dimensionless startup combustion time
    q_start_mult: float = 1.0    # multiplier on startup heat (mT/m0 scaling)
    burn_time_s: float = 0.0     # combustion (burn-out) time constant, s.
    # 0 -> the paper's eq. 10 burn-on-arrival (dq ∝ dme(t−τz)).  >0 -> the
    # delayed charge first fills an unburned pool U which burns at rate
    # U/τg (τg = burn_time_s·ā0/L t.u.).  The authors' program uses
    # τg = tstr·(1/fc0) = 0.2/20 Hz = 10 ms: its reference traces show the
    # heat release spread over ~1 t.u., not the eq. 10 instantaneous burst
    # (see NOTES.md §6 and validation/).

    burn_shape_c: float = 1.0    # burn-out rate exponent: dU/dt =
    # −c·U/(tend−t), i.e. dq ∝ (tend−t)^(c−1).  c=1 -> constant-rate
    # (linear U).  The site's reference traces show c ≈ 1.5 on every
    # engine (dq jumps to c·U0/τg at the avalanche and decays like
    # √(tend−t) to exactly zero at the deadline); NOTES.md §6.4.

    Kmu: float = 1.5          # reverse-flow hydraulic resistance factor for
                              # a fixed-μv valve: ξrev = Kmu·(1/μv²−1)
                              # (authors' program default 1.5)

    # --- pipes ---
    lambda_T: float = 0.025   # friction factor λT (ξT = λT·Lp/Da)
    xi_c_nozzle: float = 0.5  # nozzle local-resistance coefficient ξc
    mu_c: float = 0.90        # nozzle flow coefficient (direct flow)
    mu_c_rev: float = 1.0     # nozzle flow coefficient, reverse flow (paper)
    p_a: float = 1.0          # dimensionless static pressure at pipe exit
    # Valveless intake-pipe closures (see NOTES.md, "valveless closures"):
    #   correct_y_rate=True : dy/dt = ve·L/le (printed eq. 83 omits L/le;
    #       without the factor cold air never reaches the chamber and the
    #       engine cannot run -- their Fig. 19 needs it too)
    #   correct_rho_pr=False: keep eq. 77 exactly as printed; the printed
    #       weights contradict the y-semantics but act as a stabiliser --
    #       with "fixed" weights the purged hot column is so light that
    #       the cycle runs away to nonphysical amplitudes.
    correct_y_rate: bool = True
    correct_rho_pr: bool = False
    valveless_model: str = "paper"
    # "paper": eqs. 72-83 as printed (with the sign/weight fixes above).
    # "site":  the formulation the authors' own web implementation
    #   integrates, reverse-engineered from its reference trace
    #   (NOTES.md §6.4): one air-drive momentum equation for the whole
    #   cycle with the consistent-weight mixture density, and chamber-side
    #   density in the inlet mass flow (μ = Inlet.mu_in / mu_out).
    inlet_channel_valved: bool = False
    # True: the valved engine's intake duct (Inlet.le, Inlet.De) is a
    # "liquid piston" air column with its own momentum equation feeding the
    # valve grate (velocity state ve; valve resistance ξ = 1/μv²−1 forward,
    # ×Kmu reverse, folded into Kξe).  The authors' program does this: its
    # traces show a flat inertia-driven intake plateau that keeps charging
    # against rising chamber pressure (ram supercharge) and an
    # instantaneous stop when the petals close.  False: quasi-stationary
    # valve flow (eqs. 33-38), the paper's printed model.

    # --- chamber energy equation ---
    paper_gamma_sections: bool = True
    # True  -> reproduce the paper exactly: eqs. 18/22 (γ->1) when p<1,
    #          eqs. 16/24/25 (with γ) when p>=1.
    # False -> thermodynamically consistent γ form everywhere (see NOTES.md).

    # --- heat exchange (eqs. 15, 84-87) ---
    heat_loss: bool = True
    Kw: float = 3.7           # wall-area factor (paper: Kw ≈ 3.7)
    emissivity: float = 0.8
    use_Ka: bool = True       # Arpaci pulsation factor on Nu
    wall_Cw: float = 500.0    # J/(kg K) wall specific heat (steel)
    wall_rho: float = 7800.0  # kg/m^3 wall density
    wall_delta: float = 0.001 # m, wall thickness

    # --- thrust ---
    include_inlet_thrust: bool = True   # valveless: momentum of inlet jet
    Sref_drag: float = None   # m^2 reference area for Cx drag (None -> Fk)


@dataclass
class EngineConfig:
    geometry: Geometry = field(default_factory=Geometry)
    fuel: Fuel = field(default_factory=Fuel)
    valve: Valve = field(default_factory=Valve)
    inlet: Inlet = field(default_factory=Inlet)
    operating: Operating = field(default_factory=Operating)
    options: ModelOptions = field(default_factory=ModelOptions)
    name: str = "engine"
