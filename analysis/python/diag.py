"""Nucleation diagnostics for one rsf_scout run.

Usage:  python diag.py scout_gauges.mat

For every fluid-induced event, at the moment the hypocenter first reaches
10 x the loading rate (the laboratory definition of the hypocenter):
  * the hypocenter and the creeping zone that contains it (V > 1e-8 m/s);
  * how far the creeping zone reaches beyond the pressure front (1 kPa);
  * the overpressure at the edge of the creeping zone;
  * the Coulomb balance at the hypocenter and averaged over the creeping zone:
    change in shear stress since injection (elastic stress transfer) versus
    the strength lost to pore pressure (f * dp).
Between events it also reports which overpressure contour the edge of the
creeping region follows.

The .mat file must be saved with save('-v7', ...). The event table is also
written to <file>_diag.npy.
"""
import sys

import numpy as np
import scipy.io as sio

F_REF = 0.38      # friction coefficient used for the pressure term (peak mu_p = 0.3835)
V_CREEP = 1e-8    # m/s, edge of the creeping region
FRONT = 1e3       # Pa, overpressure that defines the pressure front


def load_run(fn):
    """Return the run structure R saved by rsf_scout."""
    return sio.loadmat(fn, squeeze_me=True, struct_as_record=False)['R']


def front_left(x, dp_row, thr):
    """Leftmost x where the overpressure exceeds thr (the front moves toward x = 0)."""
    k = np.where(dp_row > thr)[0]
    return x[k[0]] if len(k) else np.nan


def creeping_zone(logv_row, j):
    """First and last index of the contiguous creeping cells that contain cell j."""
    c = logv_row > np.log10(V_CREEP)
    if not c[j]:
        return j, j
    a = j
    while a > 0 and c[a - 1]:
        a -= 1
    b = j
    while b < len(c) - 1 and c[b + 1]:
        b += 1
    return a, b


def main(fn):
    R = load_run(fn)
    t = np.asarray(R.t, float)
    x = np.asarray(R.x, float)
    lv = np.asarray(R.logV, float)        # log10 slip rate (time x space)
    tau = np.asarray(R.tau, float)        # shear stress, MPa
    p = np.asarray(R.p, float)            # pore pressure, Pa
    cfg = R.cfg
    pamb, v0, L = float(cfg.pamb), float(cfg.v0), float(cfg.L)
    sn = float(cfg.sn_mean) * (1 - float(cfg.SIGMA_TILT) * (x / L - 0.5))   # normal stress, Pa
    tinj = float(R.t_inj)
    events = np.atleast_1d(R.events)
    dp = p - pamb
    i_inj = np.searchsorted(t, tinj)
    j_inj = int(np.argmin(abs(x - float(cfg.x0))))

    # ---------------------------------------------------------------- events
    print(f'file {fn}  t_inj = {tinj:.1f} s')
    print(' ev  t-tinj  hypo_x  front1k  zone[x1,x2]   beyond  dp@edge  |'
          ' hypo: dtau  f*dp  margin0 |  zone mean: dtau  f*dp')
    rows = []
    lv_seis = np.log10(10 * v0)
    for k, e in enumerate(events):
        if not e.fluid:
            continue
        # step back from the catalogued onset to the first record above 10*v0
        i0 = np.searchsorted(t, e.t0)
        i = i0
        while i > i_inj and lv[i - 1].max() >= lv_seis:
            i -= 1
        j = int(np.argmax(lv[i])) if lv[i].max() >= lv_seis else int(np.argmax(lv[i0]))
        a, b = creeping_zone(lv[i], j)
        f1 = front_left(x, dp[i], FRONT)
        beyond = max(0.0, f1 - x[a]) if np.isfinite(f1) else np.nan
        dtau_h = tau[i, j] - tau[i_inj, j]                       # MPa, since injection
        fdp_h = F_REF * dp[i, j] / 1e6                           # MPa
        margin0 = F_REF * (sn[j] - pamb) / 1e6 - tau[i_inj, j]   # strength - stress at injection, MPa
        zone = slice(a, b + 1)
        dtau_z = np.mean(tau[i, zone] - tau[i_inj, zone])
        fdp_z = np.mean(F_REF * dp[i, zone] / 1e6)
        rows.append((k + 1, t[i] - tinj, x[j], f1, x[a], x[b], beyond, dp[i, a] / 1e3,
                     dtau_h, fdp_h, margin0, dtau_z, fdp_z))
        print(f'{k+1:3d} {t[i]-tinj:7.1f} {x[j]:7.3f} {f1:7.3f}  [{x[a]:.3f},{x[b]:.3f}] '
              f'{100*beyond:6.1f}cm {dp[i,a]/1e3:7.1f}kPa |'
              f' {1e3*dtau_h:6.0f} {1e3*fdp_h:6.0f} {1e3*margin0:6.0f} kPa |'
              f' {1e3*dtau_z:6.0f} {1e3*fdp_z:6.0f} kPa')

    # ------------------------------------------------------- between events
    # records after injection, outside events, while the injector cell creeps
    in_event = np.zeros(len(t), bool)
    for e in events:
        in_event |= (t >= e.t0 - 0.5) & (t <= e.t1 + 0.5)
    recs = [i for i in range(i_inj, len(t))
            if not in_event[i] and lv[i, j_inj] > np.log10(V_CREEP)]

    edge_dp, lag = [], []
    for i in recs:
        a, _ = creeping_zone(lv[i], j_inj)
        edge_dp.append(dp[i, a] / 1e3)
        f1 = front_left(x, dp[i], FRONT)
        if np.isfinite(f1):
            lag.append(x[a] - f1)
    edge_dp, lag = np.array(edge_dp), np.array(lag)
    print(f'\n(creep zone = the one containing the injector)\n'
          f'between events ({len(edge_dp)} records): overpressure at the left creep edge, kPa:'
          f' median {np.median(edge_dp):.0f}, 25-75% {np.percentile(edge_dp,25):.0f}-'
          f'{np.percentile(edge_dp,75):.0f};'
          f' creep edge ahead of 1 kPa front in {100*np.mean(lag<0):.0f}% of records;'
          f' median distance behind front {100*np.median(lag):.1f} cm')

    # which overpressure contour does the creep edge follow?
    for thr in (1, 10, 30, 100, 300):                         # kPa
        d = []
        for i in recs:
            a, _ = creeping_zone(lv[i], j_inj)
            fl = front_left(x, dp[i], thr * 1e3)
            if np.isfinite(fl):
                d.append(x[a] - fl)
        d = np.array(d)
        print(f'  creep edge minus {thr:4d} kPa contour: median {100*np.median(d):6.1f} cm,'
              f' |median abs| {100*np.median(np.abs(d)):5.1f} cm')

    np.save(fn.replace('.mat', '_diag.npy'), np.array(rows, dtype=object), allow_pickle=True)


if __name__ == '__main__':
    main(sys.argv[1])
