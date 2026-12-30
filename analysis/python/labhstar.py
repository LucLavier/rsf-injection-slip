"""Nucleation size measured from the model's synthetic strain gauges, as in the
laboratory analysis.

Usage:  python labhstar.py scout_gauges.mat [window_s]

For each fluid-induced event, a gauge "participates" if its shear stress falls
by more than 1 kPa from its peak within the window (default 0.7 s) before the
onset. h* is the distance from the first participating gauge to the midpoint
between the farthest participating gauge and its next neighbour outward (the
laboratory definition). Because it depends on the gauge spacing, this h* is a
measure comparable with the laboratory value, not the theoretical nucleation
length.
"""
import sys

import numpy as np
import scipy.io as sio

DROP_MIN = 1.0      # kPa, minimum stress drop for a gauge to participate
FRONT = 1e3         # Pa, overpressure that defines the pressure front


def main(fn, window=0.7):
    R = sio.loadmat(fn, squeeze_me=True, struct_as_record=False)['R']
    t = R.t
    G = R.gauges * 1e3                  # kPa; the first len(gauge_x) columns are the gauges
                                        # at the first distance in gauge_y (15 mm by default)
    gx = np.atleast_1d(R.gauge_x)
    dp = R.p - R.cfg.pamb
    x = R.x
    print(f'{fn}  window {window} s before onset; gauges at', gx)

    for e in np.atleast_1d(R.events):
        if not e.fluid:
            continue
        m = (t >= e.t0 - window) & (t <= e.t0)
        if m.sum() < 3:
            continue
        g, tt = G[m], t[m]
        ipk = np.argmax(g, 0)                                  # time of each gauge's peak
        drop = g[ipk, np.arange(g.shape[1])] - g[-1]
        part = [k for k in range(len(gx)) if drop[k] > DROP_MIN and ipk[k] < len(tt) - 1]
        if not part:
            print(f'{e.t0-R.t_inj:7.1f}  no gauge drops before onset')
            continue

        first = min(part, key=lambda k: tt[ipk[k]])            # earliest to peak
        pos = sorted(part, key=lambda k: gx[k])
        far = max(pos, key=lambda k: abs(gx[k] - gx[first]))
        s = np.sign(gx[far] - gx[first]) or -1                 # direction of growth
        outward = [gx[k] for k in range(len(gx)) if (gx[k] - gx[far]) * s > 1e-9]
        nxt = min(outward, key=lambda v: abs(v - gx[far])) if outward else gx[far]
        hstar = abs(0.5 * (gx[far] + nxt) - gx[first])

        i = np.searchsorted(t, e.t0) - 1
        k = np.where(dp[i] > FRONT)[0]
        front = x[k[0]] if len(k) else np.nan
        Lp = (x[k[-1]] - x[k[0]]) if len(k) else 0
        print(f'{e.t0-R.t_inj:7.1f}  first {gx[first]:.3f}  participating '
              f'{", ".join(f"{gx[k]:.3f}" for k in pos)}  -> lab-style h* = {100*hstar:.0f} cm;'
              f'  1 kPa front at {front:.3f} (pressurized length {100*Lp:.0f} cm)')


if __name__ == '__main__':
    main(sys.argv[1], float(sys.argv[2]) if len(sys.argv) > 2 else 0.7)
