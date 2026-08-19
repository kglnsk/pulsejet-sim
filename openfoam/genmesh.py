#!/usr/bin/env python3
"""blockMeshDict generator: axisymmetric wedge of the wave-j1 duct.

Geometry comes from the SAME source as the quasi-1D solver — the
`wave_j1()` preset's `cfg.q1d_segments` (or scripts/j1_study.segs_mod
for De/exit variants) — so CFD and quasi-1D can never drift apart.
Differences from the quasi-1D mesh, by design (NOTES.md §7.4):

  * the two end-correction segments are NOT meshed: each aperture
    opens into an external plenum (flanged opening) and the end
    effect / radiation impedance emerges from the simulation;
  * the U-bend is kept unwrapped (straight), same idealisation as
    the quasi-1D solver;
  * abrupt joints get the same 0.02 m conical ramp build_mesh uses.

Mesh: single-cell 4-degree wedge, collapsed-hex blocks on the axis,
one radial layer of NR cells in the duct, plenum = matching core +
graded annulus.  Writes system/blockMeshDict of the case dir.

Usage:  python3 openfoam/genmesh.py CASEDIR [--De 0.070]
            [--exit-d 0.114] [--dx 0.005] [--nr 12]
"""
import argparse
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..",
                                "scripts"))

RAMP = 0.02          # m, joint smoothing — same as quasi1d.build_mesh
HALF_DEG = 2.0       # wedge half-angle


def stations(segments):
    """(x, R) breakpoints of the piecewise-conical duct, ramps at
    abrupt joints — mirrors quasi1d.build_mesh's profile logic."""
    xs, Ds = [0.0], [segments[0][1]]
    x = 0.0
    for Ls, D1, D2 in segments:
        if abs(Ds[-1] - D1) > 1e-12:
            xr = min(RAMP, 0.5 * Ls)
            xs.append(x + xr); Ds.append(D1)
            x += xr
            Ls -= xr
        x += Ls
        xs.append(x); Ds.append(D2)
    # merge zero-length repeats
    out = [(xs[0], Ds[0] / 2)]
    for xi, Di in zip(xs[1:], Ds[1:]):
        if xi - out[-1][0] > 1e-9:
            out.append((xi, Di / 2))
    return out


class Dict:
    def __init__(self):
        self.v = []          # vertices [(x,y,z)]
        self.blocks = []
        self.faces = {}      # patch -> [face vertex tuples]

    def vert(self, x, y, z):
        self.v.append((x, y, z))
        return len(self.v) - 1

    def station(self, x, R, cs, sn):
        """axis vertex + front/back rim vertices at radius R."""
        a = self.vert(x, 0.0, 0.0)
        f = self.vert(x, R * cs, +R * sn)
        b = self.vert(x, R * cs, -R * sn)
        return a, f, b

    def ring(self, x, R, cs, sn):
        f = self.vert(x, R * cs, +R * sn)
        b = self.vert(x, R * cs, -R * sn)
        return f, b

    def add(self, patch, *face):
        self.faces.setdefault(patch, []).append(face)


def build(segments, dx, nr, plen_in=0.45, plen_out=0.60, r_plen=0.30,
          nr_ann=16, nax_p=40):
    st = stations(segments)
    cs = math.cos(math.radians(HALF_DEG))
    sn = math.sin(math.radians(HALF_DEG))
    d = Dict()

    S = [d.station(x, R, cs, sn) for x, R in st]

    # ---- duct blocks (collapsed hexes on the axis) ----
    # wall patch split for the folded-engine thrust decomposition
    # (NOTES.md §7.4): fwd = inlet..U-bend start (real +X = duct +x),
    # ret = U-bend end..exit (real +X = duct -x), bend = the fold.
    x_bend0, x_bend1 = 1.36, 1.60
    for i in range(len(st) - 1):
        (a0, f0, b0), (a1, f1, b1) = S[i], S[i + 1]
        nx = max(int(round((st[i + 1][0] - st[i][0]) / dx)), 3)
        d.blocks.append(((a0, a1, b1, b0, a0, a1, f1, f0),
                         (nx, nr, 1), (1, 1, 1)))
        xm = 0.5 * (st[i][0] + st[i + 1][0])
        wall = "ductWallFwd" if xm < x_bend0 else \
            ("ductWallBend" if xm < x_bend1 else "ductWallRet")
        d.add(wall, b0, b1, f1, f0)
        d.add("wedgeBack", a0, b0, b1, a1)
        d.add("wedgeFront", a0, a1, f1, f0)

    # ---- plenums ----
    # flange annulus split at r_base: [R_ap, r_base] = the engine base
    # ring (patch flange*), [r_base, r_plen] = far baffle (patch
    # baffle*) so base suction isn't smeared over a nonphysical disc.
    r_base = 0.10
    nr_a1, nr_a2 = 8, 10

    def plenum(i_st, x_far, tag):
        """Attach a plenum at station i_st (0 or -1).  Local axial
        direction = aperture -> far plane; axial grading 7 coarsens
        away from the aperture.  For the inlet plenum that direction
        is -x, so the front/back planes swap in the hex ordering to
        keep the blocks right-handed."""
        x0, R0 = st[i_st]
        a0, f0, b0 = S[i_st]
        aF, fF, bF = d.station(x_far, R0, cs, sn)   # far plane, duct radius
        fmF, bmF = d.ring(x_far, r_base, cs, sn)
        FoF, BoF = d.ring(x_far, r_plen, cs, sn)
        fm0, bm0 = d.ring(x0, r_base, cs, sn)
        Fo0, Bo0 = d.ring(x0, r_plen, cs, sn)
        flip = x_far < x0

        def hexb(lower4, upper4, nrad, grad):
            # lower4/upper4: (in_A, in_F, out_F, out_A) rings on the
            # back/front planes; A = aperture, F = far
            if flip:
                lower4, upper4 = upper4, lower4
            d.blocks.append((tuple(lower4) + tuple(upper4),
                             (nax_p, nrad, 1), (7, grad, 1)))
        # core (axis .. duct radius)
        hexb((a0, aF, bF, b0), (a0, aF, fF, f0), nr, 1)
        d.add("wedgeBack", a0, b0, bF, aF)
        d.add("wedgeFront", a0, aF, fF, f0)
        d.add("farfield" + tag, aF, bF, fF, aF)
        # inner annulus (R0 .. r_base)
        hexb((b0, bF, bmF, bm0), (f0, fF, fmF, fm0), nr_a1, 2)
        d.add("wedgeBack", b0, bm0, bmF, bF)
        d.add("wedgeFront", f0, fF, fmF, fm0)
        d.add("farfield" + tag, bF, bmF, fmF, fF)
        d.add("flange" + tag, b0, bm0, fm0, f0)
        # outer annulus (r_base .. r_plen)
        hexb((bm0, bmF, BoF, Bo0), (fm0, fmF, FoF, Fo0), nr_a2, 5)
        d.add("wedgeBack", bm0, Bo0, BoF, bmF)
        d.add("wedgeFront", fm0, fmF, FoF, Fo0)
        d.add("farfield" + tag, bmF, BoF, FoF, fmF)
        d.add("farfield" + tag, Bo0, BoF, FoF, Fo0)  # lateral r = r_plen
        d.add("baffle" + tag, bm0, Bo0, Fo0, fm0)

    plenum(0, st[0][0] - plen_in, "In")
    plenum(-1, st[-1][0] + plen_out, "Out")
    return d, st


PATCH_TYPES = {"wedgeFront": "wedge", "wedgeBack": "wedge",
               "ductWallFwd": "wall", "ductWallBend": "wall",
               "ductWallRet": "wall",
               "flangeIn": "wall", "flangeOut": "wall",
               "baffleIn": "wall", "baffleOut": "wall",
               "farfieldIn": "patch", "farfieldOut": "patch"}


def write_dict(d, path):
    L = ["FoamFile { version 2.0; format ascii; class dictionary;"
         " object blockMeshDict; }",
         "scale 1;", "vertices ("]
    L += [f"    ({x:.7g} {y:.7g} {z:.7g})" for x, y, z in d.v]
    L += [");", "blocks ("]
    for verts, n, g in d.blocks:
        L.append(f"    hex ({' '.join(map(str, verts))}) "
                 f"({n[0]} {n[1]} {n[2]}) "
                 f"simpleGrading ({g[0]} {g[1]} {g[2]})")
    L += [");", "boundary ("]
    for patch, faces in d.faces.items():
        L.append(f"    {patch} {{ type {PATCH_TYPES[patch]}; faces (")
        L += [f"        ({' '.join(map(str, f))})" for f in faces]
        L.append("    ); }")
    L += [");", "mergePatchPairs ();"]
    with open(path, "w") as fh:
        fh.write("\n".join(L) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("case")
    ap.add_argument("--De", type=float, default=0.070)
    ap.add_argument("--exit-d", type=float, default=0.114)
    ap.add_argument("--dx", type=float, default=0.005)
    ap.add_argument("--nr", type=int, default=12)
    a = ap.parse_args()

    from j1_study import segs_mod
    segs = segs_mod(De=a.De, exit_d=a.exit_d)[1:-1]   # drop end corrections
    d, st = build(segs, a.dx, a.nr)
    os.makedirs(os.path.join(a.case, "system"), exist_ok=True)
    write_dict(d, os.path.join(a.case, "system", "blockMeshDict"))
    ncells = sum(n[0] * n[1] for _, n, _ in d.blocks)
    print(f"duct x 0..{st[-1][0]:.3f} m, {len(st)} stations, "
          f"{len(d.blocks)} blocks, ~{ncells} cells (wedge)")
    print("stations: " + " ".join(f"({x:.3f},R{r:.4f})" for x, r in st))


if __name__ == "__main__":
    main()
