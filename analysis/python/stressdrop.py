"""Where does shear stress decrease relative to the pressure front?

Usage:  python stressdrop.py scout_gauges.mat

The laboratory identifies slip before failure from shear stress falling at the
strain gauges. This script applies the same idea to the model and compares the
region of falling shear stress with the creeping region (V > 1e-8 m/s) and the
pressure front (1 kPa overpressure):
  * at ~0.5 s before each fluid-induced event: left edge of the front, of the
    creeping zone, and of the zone where dtau/dt < -0.05 and < -0.005 kPa/s
    (all contiguous with the injector), plus the gauges whose stress is falling
    (* = ahead of the front);
  * between events: how often, and how far, the stress-falling zone and the
    creeping zone extend ahead of the front.
"""
import sys

import numpy as np
import scipy.io as sio

FRONT = 1e3          # Pa, overpressure that defines the pressure front
RATE_FALL = -0.05    # kPa/s, "stress decreasing"
RATE_FALL2 = -0.005  # kPa/s, a looser threshold
LOGV_CREEP = -8      # log10 m/s, creeping
AHEAD_MIN = 0.005    # m, counted as "ahead of the front"


def main(fn):
    R = sio.loadmat(fn, squeeze_me=True, struct_as_record=False)['R']
    t, x = R.t, R.x
    tau = R.tau * 1e3                  # kPa
    dp = R.p - R.cfg.pamb              # Pa
    lv, tinj = R.logV, R.t_inj
    G = R.gauges * 1e3
    gx = np.atleast_1d(R.gauge_x)
    ji = int(np.argmin(abs(x - R.cfg.x0)))       # injector cell
    events = np.atleast_1d(R.events)

    def left_front(i):
        k = np.where(dp[i] > FRONT)[0]
        return x[k[0]] if len(k) else np.nan

    def zone_left(mask):
        """Left edge of the contiguous region of mask that contains the injector."""
        if not mask[ji]:
            return np.nan
        a = ji
        while a > 0 and mask[a - 1]:
            a -= 1
        return x[a]

    # ------------------------------------------------- just before each event
    print(f'{fn}: at onset of each fluid event (record ~0.5 s before)')
    print(' t-tinj  front  creep(V>1e-8)  tau-falling(<-0.05kPa/s)  tau-falling(<-0.005)'
          '   gauges falling (x, ahead of front?)')
    for e in events:
        if not e.fluid:
            continue
        i = np.searchsorted(t, e.t0) - 1
        while i > 0 and t[i] > e.t0 - 0.5:
            i -= 1
        j = max(i - 5, 0)                              # rate over the previous few records
        rate = (tau[i] - tau[j]) / (t[i] - t[j])
        grate = (G[i] - G[j]) / (t[i] - t[j])
        f = left_front(i)
        c = zone_left(lv[i] > LOGV_CREEP)
        s1 = zone_left(rate < RATE_FALL)
        s2 = zone_left(rate < RATE_FALL2)
        gs = [f'{gx[k]:.2f}{"*" if gx[k] < f else ""}' for k in range(len(gx)) if grate[k] < RATE_FALL]
        print(f'{e.t0-tinj:7.1f} {f:6.3f}  {c:6.3f}        {s1:6.3f}                {s2:6.3f}'
              f'             {" ".join(gs)}')

    # ---------------------------------------------------------- between events
    ok = np.ones(len(t), bool)
    for e in events:
        ok &= ~((t >= e.t0 - 0.5) & (t <= e.t1 + 0.5))
    idx = np.where(ok & (t > tinj + 2))[0]
    ahead_s, ahead_c = [], []
    for n in range(1, len(idx)):
        i, j = idx[n], idx[n - 1]
        if t[i] - t[j] > 1.0 or t[i] - t[j] <= 0:
            continue
        rate = (tau[i] - tau[j]) / (t[i] - t[j])
        f = left_front(i)
        s = zone_left(rate < RATE_FALL)
        c = zone_left(lv[i] > LOGV_CREEP)
        if np.isfinite(s) and np.isfinite(f):
            ahead_s.append(f - s)
        if np.isfinite(c) and np.isfinite(f):
            ahead_c.append(f - c)
    ahead_s, ahead_c = np.array(ahead_s), np.array(ahead_c)
    print(f'between events: stress-falling zone ahead of 1 kPa front '
          f'{100*np.mean(ahead_s>AHEAD_MIN):.0f}% of time (median {100*np.median(ahead_s):+.1f} cm,'
          f' max {100*ahead_s.max():.0f} cm);'
          f' creep zone ahead {100*np.mean(ahead_c>AHEAD_MIN):.0f}% (median {100*np.median(ahead_c):+.1f} cm)')


if __name__ == '__main__':
    main(sys.argv[1])
