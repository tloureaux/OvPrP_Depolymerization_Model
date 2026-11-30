# Kinetic model of H190A OvPrP P1 oligomer depolymerization

MATLAB code and data accompanying:

> T. Loureaux, P. Lemarre, H. Rezaei, L. Pujo-Menjouet, S. Sindi,
> *Transient intermediates generate bistability and oscillations in a kinetic
> model of H190A ovine prion oligomer depolymerization*, Biophysical Journal.

Archived at [doi:10.5281/zenodo.24683208](https://doi.org/10.5281/zenodo.24683208).

---

## Requirements

- MATLAB R2019b or later (uses `islocalmin`, `tiledlayout`, `exportgraphics`,
  and local functions in scripts).
- Optimization Toolbox (`lsqnonlin`) for the fitting scripts.
- Statistics and Machine Learning Toolbox (`lhsdesign`, `prctile`) for the
  sampling and sensitivity scripts. `global_sampling_low_C0.m` falls back to
  uniform sampling if `lhsdesign` is absent.
- Parallel Computing Toolbox is optional (`parfor`, off by default).

Run every script from this directory, with `F_ode.m` on the path.

Most scripts only open figure windows; the figures in the article were saved and annotated from those windows. The "Files written" column lists what each script saves to disk, and a dash means it saves nothing.

## Core files

| File | Role |
|---|---|
| `F_ode.m` | Right-hand side of the model, Eq. (1). Every script depends on it. |
| `SLS Data O1.xlsx` | Raw time-resolved static light scattering data. Column pairs (time, signal) in the order C0 = 8, 6, 4, 2, 1, 0.5, 0.41 uM. 50920 rows. |

## Main text

| Script | Figure or table | Files written |
|---|---|---|
| `main_simulation.m` | reference two-phase run used by the other scripts | — |
| `data.m` | Fig. 4 | — |
| `eigenvalues.m` | Fig. 8 | — |
| `hopf.m` | Fig. 9 | — |
| `phase_portraits.m`, `phasepor2.m` | Fig. 10 | — |
| `hysteresis_ini_cond.m` | Fig. 11 | — |
| `bistability.m` | Fig. 12 | `fig16_bistability.pdf` / `.png` |
| `high_C0.m` | Fig. 13 | — |
| `curve_fit.m` | Fig. 14 | `fig_model_vs_data.pdf` / `.png`, `data_features.csv`, `model_vs_data_result.mat` |

`hopf.m` reports C0^H = 3.152311 and omega_H = 5.6991. `curve_fit.m` fits the
concentration scale s = 2.34 with c1 = 65.5 and c2 = 4389.

Figures 1, 2, 3, 5, 6 and 7 are chromatograms, AFM images or schematics and are
not produced by this code.

## Supplemental Material

| Script | Figure or table | Files written |
|---|---|---|
| `Wevol.m` | Figs. S3, S4 | — |
| `phase_portraits.m` | Fig. S5 | — |
| `basin_s5.m` | Fig. S5 | `fig_basin_S.pdf` / `.png` |
| `low_C0.m` | Fig. S6 | — |
| `prelim_fit_quality.m` | Fig. S7 | `fig_S1_sscan.pdf` / `.png` |
| `refit_low_C0.m` | Table S1 | `refit_low_C0_result.mat` |
| `global_sampling_low_C0.m` | Section S8 counts | `global_sample_lowC0_result_heat<flag>.mat` |
| `global_sampling_s8.m` | Fig. S8 | `fig_S4_shape.pdf` / `.png` |
| `ablation.m` | Table S2, Fig. S9 | — |
| `sensitivity_analysis.m` | Table S3 | — |

Figure S1 is a chromatogram and is not produced by this code.

## The two sampling runs

`global_sampling_low_C0.m` has a flag `require_heating`:

- `false` — phase-1 and phase-2 rates drawn independently.
  Writes `global_sample_lowC0_result_heat0.mat`.
  **This is the run reported in Section S8**: 9988 valid simulations, 10
  dip-then-rise hits, 1949 sustained oscillations, 579 dip only, 11 rise only.
  It is also the run plotted in Fig. S8.
- `true` — each phase-2 rate drawn between 1 and `heat_max` = 25 times its
  phase-1 value. Writes `global_sample_lowC0_result_heat1.mat`.
  Produces no dip-then-rise hit at all (0 of 9996 valid simulations), reported
  in Section S8 as a second, constrained screen.

Both `.mat` files are included, so `global_sampling_s8.m` and
`global_sampling_run.m` run without repeating the screens, which take hours.

## Exploratory, not used in the article

| Script | Role |
|---|---|
| `global_sampling_run.m` | Local refit of all 15 rates from set #1224 of the unconstrained screen, s fixed at that set's value. Tests whether the low-concentration rebound can be grown near that point. |

## Reproducing the published results

1. `curve_fit.m` — Fig. 14 and the calibration s, c1, c2.
2. `eigenvalues.m`, `hopf.m` — Figs. 8 and 9, and the bifurcation points
   C0^cr = 0.37 uM and C0^H = 3.1523 uM.
3. `bistability.m`, `basin_s5.m` — Figs. 12 and S5, the bistability prediction.
4. `refit_low_C0.m` — Table S1.
5. `ablation.m`, `sensitivity_analysis.m` — Tables S2 and S3.

The sampling screens are the only long runs; use the deposited `.mat` files
unless you want to regenerate them.
