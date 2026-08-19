"""Design-sweep helpers for massive parameter studies.

The engine core is batch-first: `simulate([cfg1, cfg2, ...])` integrates
all designs in lock-step as (B,)-shaped array operations, so a sweep costs
little more wall time than a single design on CPU, and scales to tens of
thousands of designs with `backend="cupy"` on a GPU.

Typical use:

    from pulsejet import presets, sweep
    def factory(L=0.8, Da=0.04, tau=1.0):
        cfg = presets.small_valved()
        cfg.geometry.L = L; cfg.geometry.Da = Da
        cfg.geometry.V = None; cfg.geometry.Lp = None
        cfg.geometry.__post_init__()
        cfg.options.tau_coeff = tau
        cfg.options.record = False
        return cfg
    grid, cfgs = sweep.make_batch(factory, L=[0.6,0.8,1.0], tau=[1,2,3])
    res = simulate(cfgs)              # or backend="cupy"
    table = sweep.as_table(grid, res)
"""
import itertools

from .engine import simulate  # noqa: F401  (re-export for convenience)


def make_batch(factory, **grid_axes):
    """Cartesian product of the given axes -> (grid_records, configs)."""
    keys = list(grid_axes)
    grid, cfgs = [], []
    for values in itertools.product(*(grid_axes[k] for k in keys)):
        rec = dict(zip(keys, values))
        grid.append(rec)
        cfgs.append(factory(**rec))
    return grid, cfgs


def as_table(grid, result, keys=("started", "f_Hz", "thrust_N", "Me_kg_s",
                                 "TSFC_kg_daNh", "Fs_m_s", "p_min",
                                 "p_max")):
    """Merge grid coordinates with summary columns into a list of dicts."""
    rows = []
    for i, rec in enumerate(grid):
        row = dict(rec)
        for k in keys:
            v = result.summary[k][i]
            row[k] = bool(v) if v.dtype == bool else float(v)
        rows.append(row)
    return rows


def print_table(rows):
    if not rows:
        return
    keys = list(rows[0])
    print("  ".join(f"{k:>10s}" for k in keys))
    for r in rows:
        cells = []
        for k in keys:
            v = r[k]
            cells.append(f"{v:>10.3g}" if not isinstance(v, bool)
                         else f"{str(v):>10s}")
        print("  ".join(cells))
