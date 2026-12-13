# Data and figures licence

The code in this repository is under the MIT License (see `LICENSE`).

The data and figures produced in this project are licensed under the
**Creative Commons Attribution 4.0 International licence (CC BY 4.0)**:
https://creativecommons.org/licenses/by/4.0/

This covers, in particular:

- the digitized NACA Report 824 data and their uncertainty estimates (`results/experiment/`)
- the XFOIL, panel-code and RANS results (`results/xfoil/`, `results/panel/`, `results/cfd/`, `results/metrics_all_models.csv`)
- the figures in `results/figures/`

You may share and adapt them for any purpose, including commercial use, provided you give credit:

> Ahmed Amine Feddoul, *From Thin Airfoil Theory to CFD: NACA 0012, 2412, 4412 at Re = 3e6*, 2026.
> https://github.com/AhmedAmineFeddoul/thin-airfoil-to-cfd, doi:10.5281/zenodo.25141041

## Third-party source data

The original wind-tunnel measurements come from NACA Report 824 (Abbott, von Doenhoff and Stivers, 1945)
and NASA TM-4074 (Ladson, 1988), which are works of the U.S. government. The reference files in `data/tmr/`
were downloaded from the NASA Langley Turbulence Modeling Resource, which compiles published experiments
(including Gregory and O'Reilly's NPL measurements) and CFL3D results. All of these source documents and
data stay under their original terms; this licence does not apply to them. It applies to this project's own
digitization, processing and results.
