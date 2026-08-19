# OpenFOAM cross-check of the quasi-1D J-1 model (NOTES.md §7.4)

Axisymmetric-wedge rhoPimpleFoam (OpenFOAM v2606) cases that test
whether the quasi-1D solver's §7.3 numbers survive fuller physics.
Staged protocol:

1. **ringdown/** — Stage 1: cold acoustic ring-down.  Physical duct
   (NO end-correction segments) radiating into plenums at both
   apertures; +5 kPa chamber pulse; probes give the duct mode
   spectrum with the end effect *emerging* from the simulation.
   Compared against the quasi-1D duct (which carries the 0.65·De /
   0.5·D_exit end-correction segments) by `compare_ringdown.py`.
   Validates the duct acoustics + end-correction closure in
   isolation.

2. **cycle/** — Stage 2: prescribed-heat cycling engine at the §7.3
   recommended point (De=0.080, q_boost=2, τg=4 ms).  The quasi-1D
   limit cycle's phase-averaged heat release (`extract_heat.py` →
   `q_profile.json` → `gen_heat_fvoptions.py` → coded fvOptions
   source, ramped over 4 cycles) drives the CFD duct; combustion is
   identical by construction, so amplitude/thrust differences are
   attributable to gas dynamics.  Wall forces are integrated per
   assembly (forward / U-bend / return + flanges) and fold-mapped to
   folded-engine thrust by `analyze_cycle.py` — the CFD-truth number
   that adjudicates the jet vs conservative-CV thrust bookkeeping.

Shared machinery:

    genmesh.py            blockMeshDict generator; geometry imported
                          from the wave_j1() preset / segs_mod so CFD
                          and quasi-1D can never drift apart
    compare_ringdown.py   quasi-1D cold ring-down + spectra comparison
    extract_heat.py       phase-averaged Q(t) from a quasi-1D limit cycle
    gen_heat_fvoptions.py q_profile.json -> coded heat source
    analyze_cycle.py      Stage-2 report (f, p ratio, fold-mapped thrust)

Modelling choices (kept deliberately aligned with the quasi-1D
idealisation): U-fold unwrapped straight; flanged apertures (plenum
walls at the aperture planes, engine-base ring to r=0.10 m separated
from the far baffle); single-species air (JANAF cp(T)); kOmegaSST +
wall functions with fixed 900 K duct wall in stage 2; wedge 4°.

Run on the Linux filesystem (WSL2 note: `/mnt/c` I/O throttles the
solver ~4x) — copy a case to e.g. `~/pulsejet-of/`, run `./Allrun`
there, then point the analysis scripts at it with `--case`.
Regenerate the mesh first if you change geometry:

    python3 openfoam/genmesh.py <casedir> [--De 0.080]

Run products (`0/`, `constant/polyMesh/`, `postProcessing/`, logs,
`dynamicCode/`, generated `constant/fvOptions`, `q_profile.json`) are
not tracked in git.
