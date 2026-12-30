"""Extent of the "past-peak" region before each fluid-induced event.

Usage:  python stressdrop2.py scout_gauges.mat

Following the laboratory analysis (paper Figure 5), a point is past its peak
when its shear stress has fallen by more than 1 kPa below the highest value it
reached since the previous event (or since injection). At 700, 200, 50 and 0 ms
before each onset, the script prints the left edge of the past-peak region
connected to the fastest-slipping point and how far it lies ahead of the
pressure front (1 kPa overpressure).
"""
import sys

import numpy as np
import scipy.io as sio

FRONT = 1e3        # Pa, overpressure that defines the pressure front
PAST_PEAK = 1.0    # kPa below the running peak
LAGS = (0.7, 0.2, 0.05, 0.0)   # s before onset


def main(fn):
    R = sio.loadmat(fn, squeeze_me=True, struct_as_record=False)['R']
    t, x = R.t, R.x
    tau = R.tau * 1e3                  # kPa
    dp = R.p - R.cfg.pamb
    lv, tinj = R.logV, R.t_inj
    events = np.atleast_1d(R.events)

    def left_front(i):
        k = np.where(dp[i] > FRONT)[0]
        return x[k[0]] if len(k) else np.nan

    def zone_left(mask, j0):
        """Left edge of the contiguous region of mask that contains cell j0."""
        if not mask[j0]:
            return np.nan
        a = j0
        while a > 0 and mask[a - 1]:
            a -= 1
        return x[a]

    print(fn)
    print(' event   lag-before-onset  front   stress below its pre-injection-to-now peak (>1 kPa)'
          ' leftmost connected to hypocenter side')
    for e in events:
        if not e.fluid:
            continue
        # running peak from the end of the previous event (or injection) onward
        prev = [q.t1 for q in events if q.t1 < e.t0]
        ts = max(max(prev) if prev else tinj, tinj)
        k0 = np.searchsorted(t, ts + 0.5)
        for lag in LAGS:
            i = np.searchsorted(t, e.t0 - lag) - 1
            if i <= k0:
                continue
            peak = tau[k0:i + 1].max(0)
            past = (peak - tau[i]) > PAST_PEAK
            jh = int(np.argmax(lv[i]))                 # fastest point, close to the hypocenter
            s = zone_left(past, jh)
            f = left_front(i)
            ahead = 100 * (f - s) if np.isfinite(s) else np.nan
            print(f'{e.t0-tinj:7.1f}   {1e3*lag:5.0f} ms  front {f:6.3f}  past-peak zone left edge'
                  f' {s:6.3f}  ahead {ahead:+6.1f} cm   hypo-ish {x[jh]:.3f}')


if __name__ == '__main__':
    main(sys.argv[1])
