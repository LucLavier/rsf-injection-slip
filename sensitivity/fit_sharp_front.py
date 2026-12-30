"""Fit the hydraulic parameters of the sharp-front test (Text S5, Figure S16).

Usage:
    python fit_sharp_front.py            # fit (differential evolution), then export
    python fit_sharp_front.py --export   # only export the saved fit (fit4_best.npy)

The fit uses the pressure-only solver of pressure_replica.py on a 1000-cell
grid (front converged). Fitted parameters: closed-fault diffusivity D0 (bounded
below by the lowest value measured in the experiment, 1.6e-6 m^2/s), the
advection speed and the leak-off rate at five nodes along the fault, D_OPEN,
P_ON, TAU_PW and H_WELL. The misfit combines the 1% arrival times and pressure
plateaus at the four wells, with a penalty that keeps the low-amplitude foot of
the front narrower than 2 cm and its steep part wider than 1 cm.

The export writes the profiles on the 250-cell friction grid of rsf_scout.m
(prof4_Dp.txt, prof4_lam.txt, prof4_V.txt) and the scalar parameters
(prof4_scalars.m), which run_sharp_front.m reads. The fit starts from an
earlier, coarser fit (fitx3_best.npy).
"""
import multiprocessing as mp
import os
import sys

import numpy as np
from scipy.optimize import differential_evolution

import pressure_replica as pr

HERE = os.path.dirname(os.path.abspath(__file__))
NFIT = 1000                   # cells of the pressure grid used in the fit
N_MODEL = 250                 # cells of the friction grid in rsf_scout.m

# parameter vector: log10 D0, V at 5 nodes, log10 lam at 5 nodes,
# log10 D_OPEN, P_ON, TAU_PW, H_WELL
BOUNDS = ([(np.log10(1.6e-6), -4.0)] + [(0, 4e-2)] * 5 + [(-3.5, -1.3)] * 5
          + [(-4.3, -2.5), (0.005, 0.3), (5, 90), (2, 40)])


def unpack(v):
    return dict(D0=10 ** v[0], Vv=np.array(v[1:6]), lamv=10 ** np.array(v[6:11]),
                D_OPEN=10 ** v[11], P_ON=v[12], TAU_PW=v[13], H_WELL=v[14])


def misfit(v, N=NFIT):
    try:
        tt, tap, S, xc = pr.run(N, **unpack(v))
        a, pl, foot, steep = pr.score(tt, tap, S, xc)
        if np.any(~np.isfinite(a)) or np.any(~np.isfinite(pl)):
            return 50
        return (np.mean(np.log(a / pr.LAB_ARRIVAL) ** 2) / 0.08 ** 2      # arrivals, ~8%
                + np.mean((pl - pr.LAB_PLATEAU) ** 2) / 0.04 ** 2         # plateaus, ~0.04 MPa
                + (max(foot - 2.0, 0) / 0.5) ** 2                         # foot < 2 cm
                + (max(1.0 - steep, 0) / 0.3) ** 2)                       # steep part > 1 cm
    except Exception:
        return 99


def export(v):
    """Write the fitted profiles on the rsf_scout grid and the scalar parameters."""
    q = unpack(v)
    _, xc = pr.grid(N_MODEL)
    np.savetxt(os.path.join(HERE, 'prof4_Dp.txt'), np.full(N_MODEL, q['D0']))
    np.savetxt(os.path.join(HERE, 'prof4_lam.txt'), pr.profile(q['lamv'], xc))
    np.savetxt(os.path.join(HERE, 'prof4_V.txt'), pr.profile(q['Vv'], xc))
    with open(os.path.join(HERE, 'prof4_scalars.m'), 'w') as f:
        f.write(f"c.D_OPEN = {float(q['D_OPEN'])!r}; c.P_ON = {float(q['P_ON'])!r}; "
                f"c.TAU_PW = {float(q['TAU_PW'])!r}; c.H_WELL = {float(q['H_WELL'])!r};\n")


def fit():
    x0 = np.load(os.path.join(HERE, 'fitx3_best.npy'))
    x0 = np.array([np.clip(xi, b[0], b[1]) for xi, b in zip(x0, BOUNDS)])
    pool = mp.get_context('fork').Pool(2)
    r = differential_evolution(misfit, BOUNDS, x0=x0, maxiter=20, popsize=5, seed=4,
                               workers=pool.map, updating='deferred', polish=False, tol=1e-4)
    np.save(os.path.join(HERE, 'fit4_best.npy'), r.x)
    print('best', r.x.tolist(), r.fun)
    return r.x


def report(v):
    """Grid-convergence check of the fit."""
    for N in (500, 1000, 2000):
        tt, tap, S, xc = pr.run(N, **unpack(v))
        a, pl, foot, steep = pr.score(tt, tap, S, xc)
        print(N, 'arrivals', a.round(0), 'plateaus', pl.round(2),
              f'foot {foot:.2f} cm, steep width {steep:.2f} cm', 'misfit', round(misfit(v, N), 2))


if __name__ == '__main__':
    if '--export' in sys.argv:
        v = np.load(os.path.join(HERE, 'fit4_best.npy'))
    else:
        v = fit()
        report(v)
    export(v)
