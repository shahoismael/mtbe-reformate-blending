# MTBE blending windows for an Iraqi catalytic reformate (version 2.3)

[![Code DOI](https://img.shields.io/badge/Code_DOI-10.5281%2Fzenodo.25090821-blue)](https://doi.org/10.5281/zenodo.25090821) [![Data DOI](https://img.shields.io/badge/Data_DOI-10.5281%2Fzenodo.24427383-blue)](https://doi.org/10.5281/zenodo.24427383) [![License: CC BY 4.0](https://img.shields.io/badge/License-CC_BY_4.0-green)](LICENSE)

Data, open-source Python models and Aspen HYSYS cases for:

**MTBE blending windows for an Iraqi catalytic reformate as summer gasoline: calibrated volatility models and octane uncertainty**

Serwan Ibrahem Abdulkhader, Shaho Ismael Hassen
Chemical and Petrochemical Engineering Department, College of Engineering, Salahaddin University-Erbil, Kurdistan Region, Iraq
serwan.abdulkhader@su.edu.krd, shaho.hassen@su.edu.krd

Zenodo (all versions): https://doi.org/10.5281/zenodo.24427383
Version 2.2: https://doi.org/10.5281/zenodo.25090821 · Version 2.1: https://doi.org/10.5281/zenodo.24447230 · Version 2.0: https://doi.org/10.5281/zenodo.24444962 · Version 1.0 (HYSYS workflow): https://doi.org/10.5281/zenodo.24427384

## What is new in version 2.3

- Aspen HYSYS isopentane screening files added in `data/raw/hysys_isopentane` (about 1.1 vol% E70 and 1.0 kPa RVP per vol% isopentane at 20 vol% MTBE).

## What is new in version 2.2

- The surrogates are fitted with the reflux ratio fixed at the blend reflux ratio calibrated on measured MTBE blends, so the base fuel and the blends use the same R; fit and calibration are iterated by `src/fit_calibrate_loop.py` (R = 0.436 for A, 0.227 for B).
- The fit with free R (R = 37.2 for A, 3.81 for B) is kept as a sensitivity case (`surrogate_<A|B>_rayleigh_freeR_*`).
- The Base 2 surrogate of the Kopp et al. (1993) test is fitted with R fixed at the reflux ratio calibrated without the Kopp data.

## What is new in version 2.1

- One fitted surrogate composition (`surrogate_<A|B>_rayleigh_fit.json`) is used for both vapour pressure and distillation.
- Reflux-ratio bound in the surrogate fit widened from 20 to 100 (surrogate A no longer at the bound; R = 37.2).
- Calibration and blending data checked against Hamid and Ali (1995), Mustafa (1989), Kopp et al. (1993) and Ershov et al. (2020).
- Figures renumbered: `fig3_validation`, `fig4_windows`.

## What is new in version 2.0

| Part | Script | Result |
|---|---|---|
| 1 Surrogate fit | `src/surrogate_fit.py` | Surrogates A and B fitted to measured D86, RVP, density, PIONA |
| 2 Vapour pressure | `src/blend_vapor_pressure.py` | RVP and TVP of blends: ideal, UNIFAC, NRTL fitted to binary VLE |
| 3 D86 model | `src/surrogate_fit_rayleigh.py`, `src/blend_distillation.py` | Batch distillation with one equilibrium stage, delta-corrected |
| 4 Reflux calibration | `src/calibrate_reflux.py`, `src/fit_calibrate_loop.py` | Reflux fitted to measured MTBE blends (T50, E70), iterated with the surrogate fit |
| 5 Octane uncertainty | `src/octane_uncertainty.py` | Monte Carlo grade bounds |
| 6 Windows | `src/windows.py` | MTBE blending windows |
| 7 Figures, tables | `src/figures.py`, `src/tables.py` | `figures/`, `results/tables/` |

## Folders

| Folder | Content |
|---|---|
| `data/processed` | Base fuel, specifications, surrogates, component properties (JSON) |
| `data/raw` | Version 1.0 results, parameters and compositions |
| `src` | Python code |
| `tests` | Code checks (pytest) |
| `results` | Outputs of all parts |
| `figures` | Figures (PNG and TIFF, 600 dpi) |
| `cases/hysys` | Version 1.0 Aspen HYSYS V11 case files |

## Run

```
pip install -r requirements.txt
python src/component_props.py
python src/surrogate_fit.py A
python src/surrogate_fit.py B
python src/surrogate_fit_rayleigh.py A free
python src/surrogate_fit_rayleigh.py B free
python src/fit_calibrate_loop.py A
python src/fit_calibrate_loop.py B
python src/blend_vapor_pressure.py A_fitted
python src/blend_vapor_pressure.py B_fitted
python src/blend_vapor_pressure.py A_original
python src/blend_vapor_pressure.py B_original
python src/blend_distillation.py A
python src/blend_distillation.py B
python src/delta_test_kopp.py
python src/octane_uncertainty.py
python src/windows.py
python src/figures.py
python src/tables.py
python -m pytest tests -q
```

Run all commands from the repository root.

## Citation

Abdulkhader, S. I., & Hassen, S. I. (2026). MTBE blending windows for an Iraqi catalytic reformate as summer gasoline: data, open-source models and Aspen HYSYS cases (Version 2.3) [Data set]. Zenodo. https://doi.org/10.5281/zenodo.24427383

## License

CC BY 4.0
