# Source documents (not tracked in git)

The simulator implements and cross-checks the models described in
these documents.  The PDFs are copyrighted and therefore excluded
from the repository — place them here locally:

1. **Khrulev & Muntyan (2026)** — the "Pulsejet-Sim" thermogasdynamic
   model, *Drone Systems and Applications* 14:1-32.  The "main paper";
   equation numbers in NOTES.md refer to it.
   (`mathematical-model-and-computer-program-development-for-online-
   modeling-of-pulse-jet-engine-working-cycle-parameters-1.pdf`)

2. **Khrulev (2023)** — piston-analogy resonance-pipe model and its
   1-D cross-check, *EEJET* 5/7(125).  Open access via the journal
   site.  Referred to as "paper 1" in NOTES.md.
   (`288520-Article Text-669910-1-10-20231031.pdf`)

3. **Maqbool, D.** — Ph.D. dissertation, University of Maryland
   (DRUM id `umd_0117E_16866`); the valveless research pulsejet used
   as the quasi-1D solver's validation case (NOTES.md §7) and the
   acoustic design method behind the Wave Engine J-1 preset.
   (`Maqbool_umd_0117E_16866.pdf`)

Nothing in the code imports these files; they are needed only to
verify the implementation against the sources.
