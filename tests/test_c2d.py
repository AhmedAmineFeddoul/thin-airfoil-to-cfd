"""Construct2D meshes: quality and conversion checks (skipped when the binary is absent)."""
import os
import numpy as np
import pytest

from airfoilkit import c2d
from airfoilkit.cgrid import cell_areas
from test_cgrid import min_angles

pytestmark = pytest.mark.skipif(not os.path.exists(c2d.C2D_EXE), reason="Construct2D not built")


@pytest.mark.parametrize("code", ["2412", "4412", "0012"])
def test_l1_quality_and_spacing(code):
    X, i_lo, i_up, _ = c2d.generate(code, "L1")
    A = cell_areas(X)
    assert (np.sign(A) == np.sign(np.median(A))).all()
    assert min_angles(X).min() > 35.0
    d = np.hypot(*np.diff(X[0, i_lo:i_up + 1], axis=0).T)
    assert d.min() == pytest.approx(c2d.LEVELS["L1"]["lesp"], rel=0.05)
    assert d[-1] == pytest.approx(c2d.LEVELS["L1"]["tesp"], rel=0.05)
    wall = np.median(np.hypot(*(X[1, i_lo:i_up + 1] - X[0, i_lo:i_up + 1]).T))
    assert wall == pytest.approx(c2d.LEVELS["L1"]["y0"], rel=0.05)
