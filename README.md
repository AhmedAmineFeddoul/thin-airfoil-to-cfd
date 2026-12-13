# From Thin Airfoil Theory to CFD: NACA 0012, 2412, 4412 at Re = 3e6

[![DOI](https://zenodo.org/badge/1486030919.svg)](https://doi.org/10.5281/zenodo.25141041)

Lift, moment and drag of three NACA sections from four models of increasing fidelity,
each verified on its own and then compared with wind-tunnel data.

| Level | Model | Code |
|---|---|---|
| 1 | Thin airfoil theory | `src/airfoilkit/thin_airfoil.py` |
| 2a | Linear-strength vortex panel method (in-house) | `src/airfoilkit/panel.py` |
| 2b | XFOIL 6.996 (viscous-inviscid, e^n transition) | `src/airfoilkit/xfoil_driver.py` |
| 3 | SU2 8.6.0 RANS, k-omega SST (1994m) | `cfd/`, `src/airfoilkit/su2cfg.py`, `src/airfoilkit/cgrid.py` |

## Layout
- `src/airfoilkit/` geometry (closed-TE NACA 4-digit), thin airfoil theory, panel code, XFOIL driver, C-grid mesher, SU2 config writer, metrics
- `tests/` unit tests (`python -m pytest -q`)
- `data/tmr/` NASA TMR NACA 0012 reference data (Ladson, Gregory & O'Reilly, Abbott, CFL3D)
- `results/experiment/` NACA Report 824 data for the 2412 and 4412: `report824_digitized_final.csv` is the validation reference (mean of two digitizing passes, see its README)
- `results/cfd/sweeps_L3_coefficients.csv` the 49 fine-mesh RANS cases (coefficients, amplitudes, friction/pressure drag, separation point); `surface_cp_cf_L3_selected.csv` surface Cp and Cf
- `results/metrics_all_models.csv` lift slope, zero-lift angle, aerodynamic centre, cm_ac, cl_max, cd_min for every model and data set
- `results/figures/` result figures (lift, moment, drag, drag split and separation, pressure distributions, flow field, mesh convergence, digitizing check)
- `results/xfoil/`, `results/panel/`, `results/geometry/`, `results/meshes/` model outputs and checks
- `cfd/` SU2 cases: `g1/` Gate 1 verification (TMR NACA 0012), `meshstudy3/` Gate 2 on Construct2D grids, `make_sweeps_L3.py` + `RUN_SWEEP_CASES.bat` for the fine-mesh sweeps

## Running the CFD on Windows
Put SU2 in `..\bin` (as in the Aero Project folder) and double-click a `RUN_*.bat` in `cfd/`.
Meshes are generated with `src/airfoilkit/cgrid.py` (not stored in git).

## Licence
Code: MIT (`LICENSE`). Data and figures: CC BY 4.0 (`LICENSE-DATA.md`). The NACA, NASA and other source data in `data/tmr/` keep their original terms. To cite this project, use the Zenodo DOI [10.5281/zenodo.25141041](https://doi.org/10.5281/zenodo.25141041) (all versions) or `CITATION.cff` (GitHub shows it as "Cite this repository").
