# Rate-and-state model of fluid-injection-induced fault slip (Bolton, Lavier & Saffer)

Code for the numerical models in:

> Bolton, D. C., Lavier, L., & Saffer, D. *Aseismic creep and elastic stress transfer control the initiation and rupture extent of fluid-induced earthquakes: Insights from meter-scale laboratory experiments and numerical models.* Submitted to *Journal of Geophysical Research: Solid Earth*.

Repository: https://github.com/LucLavier/rsf-injection-slip. The laboratory data are available at https://doi.org/10.18738/T8/ZZYBKJ.

## The model

`model/rsf_scout.m` simulates the 0.86 m laboratory fault as a one-dimensional finite fault with free (traction-free, drained) ends:

- regularized rate-and-state friction with the aging law and laboratory PMMA parameters (a = 0.011, b = 0.014, Dc = 0.26 µm);
- quasi-dynamic elasticity (FFT stress kernel on the mirror-image extension of slip, radiation damping) and the machine loading spring;
- normal stress tilted by 30% along the specimen;
- one-dimensional pore-pressure diffusion, advection and leak-off along the fault, with a diffusivity and advection that increase as the fault opens; the measured injection-well pressure (`data/InjectionPressureMaster.csv`) drives the injector;
- synthetic strain gauges at the laboratory gauge positions and standoffs, computed with the exact elastic transfer function.

All parameters are fields of the configuration structure documented at the top of `rsf_scout.m`; `R = rsf_scout()` runs the laboratory protocol with the calibrated values used in the paper, and `R = rsf_scout(cfg)` overrides any field.

## Requirements

MATLAB R2020b or later, or GNU Octave 8 or later (no toolboxes). Python 3 with numpy, scipy and matplotlib for the scripts in `analysis/python` and `sensitivity`. One simulation takes a few minutes on a laptop.

## Reproducing the figures

From an empty working folder, in MATLAB or Octave:

```matlab
addpath /path/to/repo/scripts /path/to/repo/figures /path/to/repo/sensitivity
run_paper_simulations      % writes scout_*.mat (13 runs) in the current folder
make_all_figures           % draws the figures from them
run_sharp_front            % Figure S16 run: writes scout_sharpfront.mat
```

Call the scripts by name as above rather than with `run`, which switches to the script's own folder and would write the results there.

| Paper figure | Script | Input |
|---|---|---|
| Figure 9 | `figures/fig09_sensor_timeseries.m` | `scout_gauges.mat` |
| Figure 10 | `figures/fig10_spacetime.m` | `scout_gauges.mat` |
| Figure 11 | `figures/fig11_overshoot.m` | `scout_75pct.mat` … `scout_95pct.mat` |
| Figure S9 | `figures/figS9_standoff.m` | `scout_gauges.mat` |
| Figure S10 (model curves) | `figures/figS10_model_taps.m` → `model_taps_aperture.csv`, `model_taps_constantD.csv` | `scout_gauges.mat` |
| Figure S11 | `figures/figS11_stress_history.m` | `scout_gauges.mat` |
| Figures S12–S14 | `figures/fig10_spacetime.m` | `scout_75pct.mat`, `scout_85pct.mat`, `scout_95pct.mat` |
| Figure S15 | `figures/figS15_dc_sensitivity.m` | `scout_dc0260.mat` … `scout_dc2000.mat` |
| Figure S16 | `python sensitivity/figS16.py scout_gauges.mat scout_sharpfront.mat` | `scout_gauges.mat`, `scout_sharpfront.mat` |


## Other scripts

- `analysis/nucleation_vs_front.m`, `analysis/ms_catalog.m`: event catalogue, hypocenters and nucleation zone relative to the pressure front.
- `analysis/python/`: diagnostics quoted in the text, e.g. `python diag.py scout_gauges.mat` (stress change at hypocenters, creep edge versus pressure contours), `stressdrop.py` / `stressdrop2.py` (region of decreasing shear stress versus the front), `labhstar.py` (nucleation size measured from the synthetic gauges as in the laboratory).
- `sensitivity/`: the sharp-front test of Text S5. `fit_sharp_front.py` fits the along-fault hydraulic parameters with a pressure-only copy of the model's solver (`pressure_replica.py`) on a converged grid and writes `prof4_*.txt` and `prof4_scalars.m`, the fitted values used in the paper (`python fit_sharp_front.py --export` rewrites them from the saved fit). `run_sharp_front.m` runs the model with them.

## License

MIT (see `LICENSE`).
