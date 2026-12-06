"""SU2 configuration writer: one place for every case's numerics.

Numerics follow SU2's own regression setup for the TMR NACA 0012 case
(TestCases/rans/naca0012): Roe (compressible) or FDS (incompressible) with
MUSCL and no limiter, least-squares gradients, FGMRES + ILU, implicit Euler
with an adaptive CFL up to 1000, no multigrid. SST is the 1994m form
(SST_OPTIONS= V1994m), matching TMR's "SSTm" reference results.
"""
from __future__ import annotations

import math

FREESTREAM_TURB = """FREESTREAM_TURBULENCEINTENSITY= 0.000516
FREESTREAM_TURB2LAMVISCRATIO= 0.009
"""

NUMERICS = """%
% ---- numerics (SU2 TestCases/rans/naca0012 practice) ----
NUM_METHOD_GRAD= WEIGHTED_LEAST_SQUARES
NUM_METHOD_GRAD_RECON= LEAST_SQUARES
MUSCL_FLOW= YES
SLOPE_LIMITER_FLOW= NONE
CONV_NUM_METHOD_TURB= SCALAR_UPWIND
MUSCL_TURB= NO
SLOPE_LIMITER_TURB= NONE
TIME_DISCRE_FLOW= EULER_IMPLICIT
TIME_DISCRE_TURB= EULER_IMPLICIT
CFL_REDUCTION_TURB= 1.0
LINEAR_SOLVER= FGMRES
LINEAR_SOLVER_PREC= ILU
LINEAR_SOLVER_ERROR= 1E-10
LINEAR_SOLVER_ITER= 20
MGLEVEL= 0
EDGE_COLORING_GROUP_SIZE= 128
CFL_NUMBER= {cfl0}
CFL_ADAPT= YES
CFL_ADAPT_PARAM= ( 0.5, 1.2, {cflmin}, {cflmax} )
MAX_DELTA_TIME= 1E10
"""

COMMON = """%
% ---- reference and markers ----
REF_ORIGIN_MOMENT_X= 0.25
REF_ORIGIN_MOMENT_Y= 0.00
REF_ORIGIN_MOMENT_Z= 0.00
REF_LENGTH= 1.0
REF_AREA= 1.0
MARKER_HEATFLUX= ( airfoil, 0.0 )
MARKER_FAR= ( farfield )
MARKER_PLOTTING= ( airfoil )
MARKER_MONITORING= ( airfoil )
%
% ---- convergence: residual drop and steady lift and drag ----
ITER= {iters}
CONV_FIELD= ( RMS_{resvar}, LIFT, DRAG )
CONV_RESIDUAL_MINVAL= {resmin}
CONV_STARTITER= 100
CONV_CAUCHY_ELEMS= 300
CONV_CAUCHY_EPS= 1E-7
%
% ---- input and output ----
MESH_FILENAME= {mesh}
MESH_FORMAT= SU2
RESTART_SOL= {restart}
SOLUTION_FILENAME= {solution}
RESTART_FILENAME= restart_flow.dat
OUTPUT_FILES= ( {outputs} )
TABULAR_FORMAT= CSV
CONV_FILENAME= history
VOLUME_FILENAME= flow
SURFACE_FILENAME= surface_flow
OUTPUT_WRT_FREQ= 1000
VOLUME_OUTPUT= ( COORDINATES, SOLUTION, PRIMITIVE, RESIDUAL, MESH_QUALITY )
HISTORY_OUTPUT= ( ITER, RMS_RES, AERO_COEFF, CAUCHY, WALL_TIME, CFL_NUMBER )
SCREEN_OUTPUT= ( INNER_ITER, WALL_TIME, RMS_{resvar}, {turbres}, LIFT, DRAG, MOMENT_Z, AVG_CFL )
SCREEN_WRT_FREQ_INNER= 50
"""


def _outputs(volume: bool) -> str:
    """SURFACE_CSV holds only the solved variables in SU2 8; SURFACE_TECPLOT_ASCII adds Cp, Cf and y+."""
    return ", ".join(["RESTART"] + (["PARAVIEW"] if volume else []) + ["SURFACE_CSV", "SURFACE_TECPLOT_ASCII"])


def compressible(alpha_deg: float, mesh: str, model: str = "SST", mach: float = 0.15, re: float = 6.0e6,
                 iters: int = 8000, restart: bool = False, solution: str = "solution_flow.dat",
                 note: str = "", volume: bool = True) -> str:
    head = f"""% {note}
SOLVER= RANS
KIND_TURB_MODEL= {model}
{'SST_OPTIONS= V1994m' if model == 'SST' else '%'}
MATH_PROBLEM= DIRECT
MACH_NUMBER= {mach}
AOA= {alpha_deg}
FREESTREAM_TEMPERATURE= 300.0
REYNOLDS_NUMBER= {re:.6g}
REYNOLDS_LENGTH= 1.0
REF_DIMENSIONALIZATION= FREESTREAM_PRESS_EQ_ONE
VISCOSITY_MODEL= SUTHERLAND
FREESTREAM_NU_FACTOR= 3.0
{FREESTREAM_TURB}CONV_NUM_METHOD_FLOW= ROE
MUSCL_KAPPA_FLOW= 0.5
"""
    return (head + NUMERICS.format(cfl0=10.0, cflmin=10.0, cflmax=1000.0)
            + COMMON.format(iters=iters, resvar="DENSITY", resmin=-11,
                            turbres="RMS_NU_TILDE" if model == "SA" else "RMS_TKE",
                            mesh=mesh, restart="YES" if restart else "NO", solution=solution,
                            outputs=_outputs(volume)))


def incompressible(alpha_deg: float, mesh: str, re: float = 3.0e6, iters: int = 8000,
                   restart: bool = False, solution: str = "solution_flow.dat", note: str = "",
                   volume: bool = True) -> str:
    a = math.radians(alpha_deg)
    head = f"""% {note}
SOLVER= INC_RANS
KIND_TURB_MODEL= SST
SST_OPTIONS= V1994m
MATH_PROBLEM= DIRECT
INC_NONDIM= INITIAL_VALUES
INC_DENSITY_MODEL= CONSTANT
INC_DENSITY_INIT= 1.0
INC_VELOCITY_INIT= ( {math.cos(a):.12f}, {math.sin(a):.12f}, 0.0 )
INC_ENERGY_EQUATION= NO
VISCOSITY_MODEL= CONSTANT_VISCOSITY
MU_CONSTANT= {1.0 / re:.8e}
{FREESTREAM_TURB}CONV_NUM_METHOD_FLOW= FDS
"""
    return (head + NUMERICS.format(cfl0=10.0, cflmin=10.0, cflmax=1000.0)
            + COMMON.format(iters=iters, resvar="PRESSURE", resmin=-12, turbres="RMS_TKE",
                            mesh=mesh, restart="YES" if restart else "NO", solution=solution,
                            outputs=_outputs(volume)))
