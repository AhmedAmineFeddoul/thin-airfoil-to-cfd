# From Thin Airfoil Theory to CFD: NACA 0012, 2412, 4412 at Re = 3e6

Lift, moment and drag of three NACA sections from four models of increasing fidelity,
each verified on its own and then compared with wind-tunnel data.

| Level | Model | Code |
|---|---|---|
| 1 | Thin airfoil theory | `src/airfoilkit/thin_airfoil.py` |
| 2a | Linear-strength vortex panel method (ours) | `src/airfoilkit/panel.py` |
| 2b | XFOIL 6.996 (viscous-inviscid, e^n transition) | `src/airfoilkit/xfoil_driver.py` |
| 3 | SU2 8.6.0 RANS, k-omega SST (1994m) | `cfd/`, `src/airfoilkit/su2cfg.py`, `src/airfoilkit/cgrid.py` |

## Layout
- `src/airfoilkit/` geometry (closed-TE NACA 4-digit), thin airfoil theory, panel code, XFOIL driver, C-grid mesher, SU2 config writer, metrics
- `tests/` unit tests (`python -m pytest -q`)
- `data/tmr/` NASA TMR NACA 0012 reference data (Ladson, Gregory & O'Reilly, Abbott, CFL3D)
- `results/experiment/` NACA Report 824 data for the 2412 and 4412, digitized (pass A) with provenance per point
- `results/xfoil/`, `results/panel/`, `results/geometry/`, `results/meshes/` model outputs and checks
- `cfd/` SU2 cases: `g1/` Gate 1 verification (TMR NACA 0012), `meshstudy/` Gate 2, runner `RUN_CASES.bat`

## Running the CFD on Windows
Put SU2 in `..\bin` (as in the Aero Project folder) and double-click a `RUN_*.bat` in `cfd/`.
Meshes are generated with `src/airfoilkit/cgrid.py` (not stored in git).
