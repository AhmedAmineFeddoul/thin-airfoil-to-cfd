"""Unit tests: geometry, thin airfoil theory and the vortex panel code.

Run from the repository root with:  python -m pytest -q
"""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from airfoilkit import geometry as geo
from airfoilkit import panel as pm
from airfoilkit import thin_airfoil as ta


@pytest.mark.parametrize("code", ["0012", "2412", "4412"])
def test_closed_trailing_edge(code):
    x, y = geo.naca4(code, 200, closed=True)
    assert x[0] == x[-1] == 1.0 and y[0] == y[-1] == 0.0
    assert abs(geo.thickness(1.0, 0.12, closed=True)) < 1e-12
    assert geo.thickness(1.0, 0.12, closed=False) == pytest.approx(0.00126, abs=1e-5)


@pytest.mark.parametrize("code,aL0,cm", [("2412", -2.0772, -0.05312), ("4412", -4.1545, -0.10624)])
def test_thin_airfoil_numeric_matches_closed_form(code, aL0, cm):
    n, c = ta.thin_airfoil_numeric(code), ta.thin_airfoil_closed_form(code)
    assert n.alpha_L0_deg == pytest.approx(c.alpha_L0_deg, abs=1e-8)
    assert n.cm_c4 == pytest.approx(c.cm_c4, abs=1e-10)
    assert n.alpha_L0_deg == pytest.approx(aL0, abs=1e-4)
    assert n.cm_c4 == pytest.approx(cm, abs=1e-5)


def test_panel_thin_section_lift_slope():
    s = pm.VortexPanelSolver(*geo.naca4("0001", 200))
    cl = s.solve(2.0).cl
    assert cl == pytest.approx(2 * np.pi * np.radians(2.0), rel=0.02)


def test_panel_symmetric_zero_lift():
    s = pm.VortexPanelSolver(*geo.naca4("0012", 200))
    r = s.solve(0.0)
    assert abs(r.cl) < 1e-10 and abs(r.cm_c4) < 1e-10


def test_panel_convergence_and_dalembert():
    a = pm.VortexPanelSolver(*geo.naca4("2412", 200)).solve(4.0)
    b = pm.VortexPanelSolver(*geo.naca4("2412", 400)).solve(4.0)
    assert abs(b.cl - a.cl) / abs(b.cl) < 0.005
    assert abs(b.cd_pressure) < 1e-4
    assert a.cl == pytest.approx(a.cl_circulation, rel=0.002)
