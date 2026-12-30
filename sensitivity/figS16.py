"""Figure S16: calibrated model versus sharp-front test (Text S5).
Usage: python figS16.py scout_gauges.mat scout_sharpfront.mat
Writes FigureS16.png (600 dpi), .pdf and .eps in the current folder."""
import sys, numpy as np, scipy.io as sio, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 8, 'axes.titlesize': 9, 'legend.fontsize': 7,
                     'axes.linewidth': 0.6, 'pdf.fonttype': 42, 'ps.fonttype': 42})
load = lambda f: sio.loadmat(f, squeeze_me=True, struct_as_record=False)['R']
runs = [(sys.argv[1], '(a)  Calibrated model (Figures 9–10)'), (sys.argv[2], '(b)  Sharp-front test')]
fig = plt.figure(figsize=(7.0, 5.6), constrained_layout=True); gs = fig.add_gridspec(2, 2, height_ratios=[1.35, 1])
for k, (fn, ttl) in enumerate(runs):
    R = load(fn); a = fig.add_subplot(gs[0, k]); t = R.t - R.t_inj; x = R.x
    dp = np.asarray(R.p, float) - R.cfg.pamb; m = (t > -5) & (t < 650); tm = t[m]
    im = a.pcolormesh(x, tm, R.logV[m], cmap='jet', vmin=-9, vmax=-1, shading='nearest', rasterized=True)
    a.contour(x, tm, dp[m], levels=[0.01 * R.cfg.pamb], colors='orange', linewidths=1.4)
    a.contour(x, tm, R.logV[m], levels=[-8], colors='lime', linewidths=0.7, linestyles='solid')
    rate = np.gradient(R.tau[m] * 1e3, tm, axis=0)
    a.contour(x, tm, (rate < -0.05).astype(float), levels=[0.5], colors='magenta', linewidths=0.6)
    a.set_xlim(0, R.cfg.L); a.set_ylim(-5, 650); a.set_xlabel('x (m)'); a.set_ylabel('Time since injection (s)')
    a.set_title(ttl, fontweight='bold')
cb = fig.colorbar(im, ax=fig.axes[1], pad=0.02, fraction=0.06); cb.set_label('log$_{10}$ V (m/s)')
fig.axes[1].legend([Line2D([], [], color='orange', lw=1.4), Line2D([], [], color='lime'), Line2D([], [], color='magenta')],
                   ['pressure front (+1%)', 'creep edge (V = 10$^{-8}$ m/s)', 'shear stress decreasing'],
                   loc='upper right', fontsize=6.5, facecolor='0.3', labelcolor='w', framealpha=0.9)
c = fig.add_subplot(gs[1, :]); cols = [(0.84, 0.15, 0.16), (0.87, 0.49, 0), (0.17, 0.51, 0.73), (0.33, 0.66, 0.41)]
for fn, ls in ((sys.argv[1], '-'), (sys.argv[2], ':')):
    R = load(fn); t = R.t - R.t_inj
    for j in range(4): c.plot(t, R.taps[:, j] / 1e6, ls, color=cols[j], lw=1.1)
lab = [30, 55, 146, 282]; labp = [1.42, 1.14, 0.91, 0.62]          # laboratory 1% arrivals (s) and plateaus (MPa)
for j in range(4):
    c.plot(lab[j], 0.1, 'v', color=cols[j], ms=6, mec='k', mew=0.5, clip_on=False, zorder=5)
    c.plot(640, labp[j], '<', color=cols[j], ms=6, mec='k', mew=0.5, clip_on=False, zorder=5)
c.set_xlim(0, 650); c.set_ylim(0.05, 1.55); c.set_xlabel('Time since injection (s)'); c.set_ylabel('Pore pressure (MPa)')
c.set_title('(c)  Pressure at the monitoring wells', fontweight='bold'); c.grid(True, lw=0.3, alpha=0.6)
h = [Line2D([], [], color=cl) for cl in cols] + [Line2D([], [], color='k'), Line2D([], [], color='k', ls=':'),
     Line2D([], [], ls='', marker='v', mfc='0.6', mec='k'), Line2D([], [], ls='', marker='<', mfc='0.6', mec='k')]
c.legend(h, ['PT4', 'PT3', 'PT2', 'PT1', 'calibrated model', 'sharp-front test', 'lab 1% arrival', 'lab plateau'],
         loc='center left', bbox_to_anchor=(1.01, 0.5))
for ext in ('png', 'pdf', 'eps'):
    fig.savefig(f'FigureS16.{ext}', dpi=600 if ext == 'png' else None, bbox_inches='tight', pad_inches=0.03)
