"""Mesh-quality checks for the C-grid marcher.

The SU2 runs of 6 Dec 2026 diverged at alpha = 4 deg on our meshes because the
cells behind the trailing edge were sheared to near-zero angles (the NASA TMR
grids have no cell below 59 deg). These tests pin the quality down.
"""
import numpy as np
import pytest

from airfoilkit.cgrid import CGridSpec, cell_areas, march

L1 = dict(n_side=128, n_wake=40, n_normal=96, dy1=6e-6)


def min_angles(X):
    """Smallest interior angle (deg) of every quad of a structured grid X[k, i]."""
    c = [X[:-1, :-1], X[:-1, 1:], X[1:, 1:], X[1:, :-1]]
    out = np.full((X.shape[0] - 1, X.shape[1] - 1), 180.0)
    for j in range(4):
        a = c[(j - 1) % 4] - c[j]
        b = c[(j + 1) % 4] - c[j]
        cos = np.sum(a * b, axis=-1) / (np.linalg.norm(a, axis=-1) * np.linalg.norm(b, axis=-1))
        out = np.minimum(out, np.degrees(np.arccos(np.clip(cos, -1, 1))))
    return out


@pytest.fixture(scope="module", params=["2412", "4412", "0012"])
def grid(request):
    X, i_lo, i_up, info = march(request.param, CGridSpec(**L1))
    return X, i_lo, i_up


def test_no_inverted_cells(grid):
    X, _, _ = grid
    A = cell_areas(X)
    assert (np.sign(A) == np.sign(np.median(A))).all()


def test_wake_cells_not_sheared(grid):
    X, i_lo, i_up = grid
    ang = min_angles(X)
    wake = np.r_[0:i_lo, i_up:X.shape[1] - 1]
    assert ang[:, wake].min() > 20.0


def test_no_sliver_cells_anywhere(grid):
    X, _, _ = grid
    assert min_angles(X).min() > 10.0


@pytest.mark.parametrize("code", ["2412", "4412", "0012"])
def test_surface_end_spacing(code):
    """ds_le / ds_te set the first (LE) and last (TE) surface panel lengths on each side."""
    from airfoilkit.cgrid import surface
    lo, up = surface(code, 181, 0.85 * np.pi, ds_le=2e-4, ds_te=1.4e-3)
    for side in (up, lo[::-1]):                      # both LE -> TE
        d = np.hypot(*np.diff(side, axis=0).T)
        assert d[0] == pytest.approx(2e-4, rel=0.1)
        assert d[-1] == pytest.approx(1.4e-3, rel=0.1)
        assert np.all(d[1:] / d[:-1] < 1.25) and np.all(d[1:] / d[:-1] > 0.8)   # smooth stretching
