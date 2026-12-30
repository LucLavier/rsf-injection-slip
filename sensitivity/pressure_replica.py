"""Pressure-only replica of the pore-pressure solver in model/rsf_scout.m.

The same implicit finite-volume scheme (diffusion with an opening-dependent
diffusivity, upwind advection toward x = 0, leak-off, Robin injector source
driven by the measured well pressure, drained ends, pressure cap), but on any
grid size N and without the friction model. It is used by fit_sharp_front.py
to fit the along-fault hydraulic profiles on a grid fine enough for the sharp
front to be converged.

Along-fault profiles (leak-off, advection) are given at the nodes XN =
[0, PT1, PT2, PT3, injector] and interpolated linearly; they are flat between
the injector and the end of the fault.
"""
import os

import numpy as np
from scipy.linalg import solve_banded

HERE = os.path.dirname(os.path.abspath(__file__))

# geometry and stress (as in rsf_scout.m)
L = 0.86                 # fault length, m
X_INJ = 0.723            # injector position, m
PAMB = 1e5               # initial pore pressure, Pa
SN_MEAN = 2.0e6          # mean normal stress, Pa
SIGMA_TILT = 0.30        # normal-stress tilt along the fault
TAPS = np.array([0.698, 0.520, 0.340, 0.164])   # PT4, PT3, PT2, PT1, m

# laboratory targets: 1% arrival times (s after injection) and plateaus (MPa)
LAB_ARRIVAL = np.array([30, 55, 146, 282.])
LAB_PLATEAU = np.array([1.42, 1.14, 0.91, 0.62])

# nodes of the along-fault profiles: x = 0, PT1, PT2, PT3, injector, end
XN = np.array([0.0, 0.164, 0.34, 0.52, 0.723, 0.86])

# measured injection-well pressure, time shifted to injection onset
_M = np.genfromtxt(os.path.join(HERE, '..', 'data', 'InjectionPressureMaster.csv'),
                   delimiter=',', skip_header=1)
_M = _M[~np.isnan(_M[:, 0])]
T_CSV = _M[:, 0] - 873.3
P_CSV = _M[:, 1] * 1e6


def grid(N):
    """Cell size and cell centres for N cells."""
    dx = L / N
    return dx, (np.arange(N) + 0.5) * dx


def profile(vals, xc):
    """Interpolate values given at [0, PT1, PT2, PT3, injector] to the cells."""
    return np.interp(xc, XN, np.r_[vals, vals[-1]])


def run(N, D0, lamv, Vv, D_OPEN, P_ON, TAU_PW=45., H_WELL=15., N_OPEN=3, W_INJ=0.004,
        P_CAP=0.78, T=900., dt=0.05, snaps=(100, 150, 200, 250, 300)):
    """Solve for the pore pressure on N cells for T seconds after injection.

    D0      closed-fault diffusivity (m^2/s): a scalar, or 5 node values
    lamv    leak-off rate (1/s) at the 5 nodes
    Vv      advection speed of the fully open fault (m/s) at the 5 nodes
    D_OPEN  diffusivity added when fully open, D = D0 + D_OPEN * w^N_OPEN
    P_ON    opening threshold, as a fraction of the way from pamb to the cap
    Returns times, pressures at the four wells (Pa), profiles at the snapshot
    times (dict), and the cell centres.
    """
    dx, xc = grid(N)
    sn = SN_MEAN * (1 - SIGMA_TILT * (xc / L - 0.5))
    D0 = np.broadcast_to(D0, (N,)) if np.ndim(D0) == 0 else profile(D0, xc)
    lam = profile(lamv, xc)
    V = profile(Vv, xc)
    Vf = 0.5 * (V[:-1] + V[1:])                          # at cell faces

    w_inj = np.exp(-((xc - X_INJ) / W_INJ) ** 2)         # injector source weight
    w_inj[[0, -1]] = 0
    w_inj /= w_inj.max()
    ti = np.maximum(np.round(TAPS / dx).astype(int) - 1, 0)   # same cells as rsf_scout (1-based round)

    p = np.full(N, PAMB)
    Pw = PAMB                                            # well pressure seen by the fault
    PREF = P_CAP * sn                                    # pressure cap
    PON = PAMB + P_ON * (PREF - PAMB)                    # opening threshold
    nt = int(T / dt)
    tap = np.zeros((nt, 4))
    tt = np.arange(nt) * dt + dt
    S = {}
    for k in range(nt):
        t = k * dt
        pwv = np.interp(t, T_CSV, P_CSV, left=PAMB, right=P_CSV[-1])
        Pw = pwv + (Pw - pwv) * np.exp(-dt / TAU_PW)     # lag of the well pressure

        w = np.clip((p - PON) / (PREF - PON), 0, 1)      # opening, 0 to 1
        D = D0 + D_OPEN * w ** N_OPEN
        Df = 0.5 * (D[:-1] + D[1:])
        wf = 0.5 * (w[:-1] + w[1:])

        # tridiagonal implicit step: diffusion, upwind advection toward x = 0, leak-off
        rlo = np.zeros(N); rup = np.zeros(N)
        rlo[1:] = Df * dt / dx ** 2
        rup[:-1] = Df * dt / dx ** 2
        rA = np.zeros(N)
        rA[:-1] = Vf * wf * dt / dx
        lo = -rlo
        up = -rup - rA
        ma = 1 + rlo + rup + rA + lam * dt
        rhs = p + lam * dt * PAMB
        lo[0] = 0; ma[0] = 1; up[0] = 0; rhs[0] = PAMB          # drained ends
        lo[-1] = 0; ma[-1] = 1; up[-1] = 0; rhs[-1] = PAMB
        ma = ma + H_WELL * dt * w_inj                           # injector (Robin) source
        rhs = rhs + H_WELL * dt * w_inj * Pw

        ab = np.zeros((3, N))
        ab[0, 1:] = up[:-1]
        ab[1] = ma
        ab[2, :-1] = lo[1:]
        p = np.minimum(solve_banded((1, 1), ab, rhs), PREF)
        tap[k] = p[ti]
        for s in snaps:
            if abs(tt[k] - s) < dt / 2:
                S[s] = p.copy()
    return tt, tap, S, xc


def front_left(p, xc, thr):
    """Leftmost x where p - pamb exceeds thr."""
    k = np.where(p - PAMB > thr)[0]
    return xc[k[0]] if len(k) else np.nan


def score(tt, tap, S, xc):
    """Arrival times (1 kPa), plateaus (MPa), width of the low-amplitude foot
    of the front (1 to 30 kPa, cm) and width of its steep part (50 to 500 kPa, cm)."""
    arr = []
    for j in range(4):
        i = np.where(tap[:, j] - PAMB > 1e3)[0]
        arr.append(tt[i[0]] if len(i) else np.nan)
    pl = np.array([tap[(tt > 400) & (tt < 600), j].mean() / 1e6 for j in range(3)]
                  + [tap[(tt > 700) & (tt < 900), 3].mean() / 1e6])
    foot = -100 * np.nanmean([front_left(p, xc, 1e3) - front_left(p, xc, 3e4) for p in S.values()])
    steep = -100 * np.nanmean([front_left(p, xc, 5e4) - front_left(p, xc, 5e5) for p in S.values()])
    return np.array(arr), pl, foot, steep
