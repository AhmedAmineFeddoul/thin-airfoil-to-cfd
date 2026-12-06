"""Construct2D (D. Prosser, GPLv3, v2.1.4) driver: C-grids for the mesh study and sweeps.

Construct2D is not bundled. Build it from Construct2D_2.1.4.zip
(sourceforge.net/projects/construct2d/files) with `make -f Makefile_Linux_MacOSX`
and point $C2D_EXE at the binary.

Why Construct2D: our explicit marcher (cgrid.py) cannot cluster the surface as NASA's
TMR grids do (LE 1e-4 c, TE 1e-3 c) without folding cells, and the v2 mesh study showed
that alpha = 12 deg pressure drag needs that clustering (Gate 2, 6 Dec 2026).

Settings tuned on the NACA 2412, level L2 (6 Dec 2026): alfa = 5 (implicit marching,
helps the concave TE corner) and radi = 900 (hyperbolic marching places the boundary
only approximately; this keeps it 520-1,130 c away). Result: min cell angle 48 deg,
1% quantile 61 deg, no inverted cells, neighbour area ratio <= 1.25.
"""
from __future__ import annotations

import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np

from .geometry import naca4, write_dat

C2D_EXE = os.environ.get("C2D_EXE", "/home/claude/vendor/construct2d/src/Construct2D_2.1.4/construct2d")
RE = 3e6

# Refinement ratio sqrt(2) in spacing (2 in cell count) between levels.
LEVELS = {
    "L1": dict(nsrf=257, nwke=56, jmax=97, lesp=2.0e-4, tesp=2.0e-3, y0=6.0e-6),
    "L2": dict(nsrf=363, nwke=80, jmax=137, lesp=1.4e-4, tesp=1.4e-3, y0=4.24e-6),
    "L3": dict(nsrf=513, nwke=112, jmax=193, lesp=1.0e-4, tesp=1.0e-3, y0=3.0e-6),
}
HYPERBOLIC = dict(alfa=5.0, epsi=15.0, epse=0.0, funi=0.01, asmt=20, radi=900.0)


def ypls_for(y0: float, re: float = RE, lref: float = 1.0) -> float:
    """Invert Construct2D's wall_distance(): y0 = y+ Lref / (Re sqrt(Cf/2)),
    Cf = (2 log10 Re - 0.65)^-2.3."""
    cf = (2.0 * np.log10(re) - 0.65) ** -2.3
    return y0 * re * np.sqrt(0.5 * cf) / lref


def options_text(name: str, nsrf: int, nwke: int, jmax: int, lesp: float, tesp: float, y0: float,
                 alfa: float, epsi: float, epse: float, funi: float, asmt: int, radi: float) -> str:
    return f"""&SOPT
  nsrf = {nsrf}
  lesp = {lesp:.6e}
  tesp = {tesp:.6e}
  radi = {radi:.1f}
  nwke = {nwke}
  fdst = 1.0
  fwkl = 1.0
  fwki = 10.0
/
&VOPT
  name = '{name}'
  jmax = {jmax}
  slvr = 'HYPR'
  topo = 'CGRD'
  ypls = {ypls_for(y0):.8f}
  recd = {RE:.1f}
  stp1 = 1000
  stp2 = 20
  nrmt = 1
  nrmb = 1
  alfa = {alfa}
  epsi = {epsi}
  epse = {epse}
  funi = {funi}
  asmt = {asmt}
  cfrc = 1.0
/
&OOPT
  gdim = 2
  npln = 1
  dpln = 1.0
/
"""


def read_p3d(path) -> np.ndarray:
    """2D formatted Plot3D (imax jmax, then all x, then all y) -> X[j, i, 2]."""
    tok = Path(path).read_text().split()
    ni, nj = int(tok[0]), int(tok[1])
    v = np.array(tok[2:2 + 2 * ni * nj], float)
    return np.stack([v[:ni * nj].reshape(nj, ni), v[ni * nj:].reshape(nj, ni)], axis=-1)


def generate(code: str, level: str, **override):
    """Run Construct2D for a NACA 4-digit airfoil (closed TE) at a mesh level.

    Returns (X, i_lo, i_up, log): X[j, i] with j = 0 on the wall and wake cut, i running
    lower wake (outlet -> TE), lower surface, upper surface, upper wake (TE -> outlet),
    matching cgrid.write_su2; i_lo and i_up are the two copies of the TE point.
    """
    p = {**LEVELS[level], **HYPERBOLIC, **override}
    name = f"n{code}_{level}"
    with tempfile.TemporaryDirectory() as tmp:
        x, y = naca4(code, n_panels=600, closed=True)
        write_dat(Path(tmp, f"naca{code}.dat"), x, y, f"NACA {code} closed TE")
        Path(tmp, "grid_options.in").write_text(options_text(name, **p))
        r = subprocess.run([C2D_EXE, f"naca{code}.dat"], input=b"GRID\nSMTH\nQUIT\n", cwd=tmp,
                           capture_output=True, timeout=600)
        log = r.stdout.decode(errors="replace")
        X = read_p3d(Path(tmp, f"{name}.p3d"))
    nw = p["nwke"]
    i_lo, i_up = nw, X.shape[1] - 1 - nw
    assert np.allclose(X[0, i_lo], (1.0, 0.0), atol=1e-6) and np.allclose(X[0, i_up], (1.0, 0.0), atol=1e-6), "TE not where expected"
    assert np.allclose(X[0, :nw], X[0, ::-1][:nw]), "wake cut points do not coincide"
    assert X[0, i_lo + 1, 1] < 0 < X[0, i_up - 1, 1], "unexpected side ordering"
    return X, i_lo, i_up, log
