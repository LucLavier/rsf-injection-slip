# Fluid-injection-induced aseismic slip on a rate-and-state fault

`RSF_injection_simplified.m` — a 1-D rate-and-state friction (RSF) fault model
coupled to an injection-driven pore-pressure field, used to study
fluid-injection-induced aseismic slip and rupture-front migration.

This repository accompanies the manuscript *[Shreedharan, Lavier & Marone, in
prep.]* and is provided so reviewers and readers can reproduce the simulation
results. **Update this citation, the DOI, and the license before release.**

---

## What the model does

- **Friction** — regularized rate-and-state (asinh form) with the aging
  state-evolution law.
- **Elasticity** — nonlocal quasi-static stress transfer through a spectral
  `|k|` boundary-integral kernel, center-collocated and evaluated by FFT.
- **Pore pressure** — a 1-D backward-Euler finite-volume advection–diffusion
  field with leak-off to ambient, Dirichlet ends (`P_amb`), and a Gaussian
  ("Robin") injector. It is driven by a measured injection-pressure time
  series. The governing update is

  ```
  p^{n+1} - p^n + dt * ( V_ADVECT * d^+_upwind p^{n+1}
                         - D_CONST * d_xx p^{n+1} ) = 0
  ```

- **Coupling** — pressure enters friction through the effective normal stress
  `sigma' = sigma_n - p`.

---

## Repository contents

| File | Description |
|------|-------------|
| `RSF_injection_simplified.m` | Main script (model + solver + figures). |
| `InjectionPressureMaster.csv` | Injection-pressure time series driving the run (**must be provided**). |
| `cbrewer2/` | *(optional)* ColorBrewer colormaps. If absent, the built-in `redblue()` helper is used. |
| `README.md` | This file. |

---

## Requirements

- MATLAB (developed on a recent release; uses only base MATLAB).
- *(Optional)* the `cbrewer2` colormap package, placed in a `cbrewer2/`
  subfolder next to the script. The script self-locates it and falls back to
  an internal `redblue()` colormap if it is not found.

No toolboxes beyond base MATLAB are required to run the model.

---

## How to run

1. Place `InjectionPressureMaster.csv` in the same folder as the script.
2. Open `RSF_injection_simplified.m` in MATLAB and run it.

The principal controls are grouped near the top of the script:

- `REGIME PRESETS` — reference table of the three flow regimes (see below).
- `ONLY TWO PRESSURE KNOBS` — `V_ADVECT`, `D_CONST`.
- `BASIC TOGGLES` — CSV handling, injector model, live plots, runtime caps.
- `MATERIAL / LOADING` and `RSF PARAMS` — elastic and frictional properties.

---

## Input: `InjectionPressureMaster.csv`

A two-column CSV: column 1 = time (s), column 2 = injection pressure. The
interpretation of the value column is set by `CSV_UNITS` (`'ratio'`, `'MPa'`,
or `'kPa'`) and the column indices by `CSV_TIME_COL` / `CSV_VALUE_COL`. CSV
timing is aligned to simulation time via the `CSV_ALIGN_*` and
`SIM_ALIGN_T_SIM` settings in the toggles block.

---

## Outputs

**Figures** (10 total):

1. Live probe traces (updated during time-stepping).
2–4. 1-D diagnostic plots (velocity, stress, state along the fault).
5. Block shear (average balance stress) vs injector pressure.
6. `log10|V|` space-time panel (publication-quality, tiled).
7. **2D fields** — the main space-time figure: (A) `log|V|` with `h*` bars,
   (B) pore pressure with `k/kc = 1` contour and pressure front, (C) Δτ_y,
   (D) dτ_y/dt. Rupture fronts are overlaid on panel A.
8. Tap (probe) time series.
9. Peak `|V|` over time.
10. `L_pp / h*` — pore-pressure front length vs nucleation scale.

**Data bundle**: a `.mat` file is written near the end of the run, named

```
RSF_run_Pe<log10Pe>_Da<log10Da>_<timestamp>.mat
```

containing the structure `R` (parameters, non-dimensional numbers, and
recorded fields) for post-processing and regime mapping.

---

## Flow-regime presets

The injection problem was explored in three flow regimes. The values are
documented in the `REGIME PRESETS` block at the top of the script. They are
**reference values only and are not applied automatically** — the active run
uses a hand-tuned ("custom") configuration assigned in the parameter sections.

| parameter | slow | normal | fast | active (custom) |
|-----------|------|--------|------|-----------------|
| `V_ADVECT` [m/s] | −1e-2 | −2e-3 | −2e-4 | −1e-3 |
| `D_CONST` [m²/s] | 1e-6 | 1e-5 | 1e-6 | 1e-6 |
| `LAMBDA_LEAK` [s⁻¹] | 8e-3 | 8e-3 | 5e-3 | 1e-3 |
| `INJ_TW` [s] | 35 | 35 | 5 | 5 |
| `H_WELL`* [s⁻¹] | 10 | 45 | 80 | 45 |
| `W_INJ_M`* [m] | 0.040 | 0.040 | 0.010 | 0.040 |
| `TAU_PW_LP`* [s] | 1.0 | 1.0 | 0.2 | 1.0 |

\* only active when `USE_ROBIN_INJ = true`.

> These were transcribed from the development notes; confirm them against the
> manuscript before citing the regime values.

---

## Notes for reproducibility

- The model is portable: the previous machine-specific `addpath`/`savepath`
  was replaced with a self-locating optional `cbrewer2` path.
- Four interactive diagnostic figures used only during development were
  removed for this release ("Simple Rupture Tracking", "Front Position
  Diagnostic", "Rupture fronts on log10|V|", "Front speed + k/kc at front").
  The bilateral front-tracking computation they relied on is retained because
  the kept "2D fields" figure overlays the tracked fronts.
- Time-stepping is adaptive: a coarse cap (`DT_MAX`) during slow phases and a
  fine cap (`DT_MAX_FAST`) during fast ruptures, triggered at
  `V_FAST_THRESHOLD`.

---

## Citation

> *[Author list]*, *[Title]*, *[Journal / preprint]*, *[Year]*. DOI: *[…]*

## License

This project is released under the MIT License. See [LICENSE](LICENSE) for details.

Copyright (c) 2026 Luc Lavier.
