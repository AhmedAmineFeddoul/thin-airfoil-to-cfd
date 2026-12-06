"""Thin airfoil theory for NACA 4-digit mean lines (Anderson Ch. 4.7 to 4.8).

With x = (c/2)(1 - cos theta):
    A0 = alpha - (1/pi) * int_0^pi dz/dx dtheta
    An = (2/pi) * int_0^pi dz/dx cos(n theta) dtheta
    alpha_L0 = -(1/pi) * int_0^pi dz/dx (cos theta - 1) dtheta
    cl = 2 pi (alpha - alpha_L0)
    cm_c/4 = (pi/4) (A2 - A1)
    x_cp/c = 1/4 [1 + pi/cl (A1 - A2)]

The 4-digit mean line changes formula at x = p (slope continuous, curvature
not), so the quadrature is split at theta_p = arccos(1 - 2p). Closed-form
integrals are provided as an independent check.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.integrate import quad

from .geometry import camber_slope_theta, parse_naca4


@dataclass
class ThinAirfoilResult:
    code: str
    alpha_L0_deg: float
    A1: float
    A2: float
    cm_c4: float
    lift_slope_per_rad: float = 2 * np.pi

    def cl(self, alpha_deg):
        a = np.radians(np.asarray(alpha_deg, dtype=float))
        return self.lift_slope_per_rad * (a - np.radians(self.alpha_L0_deg))

    def A0(self, alpha_deg):
        """A0 = alpha - (1/pi) int dz/dx dtheta; equals cl/(2 pi) - A1/2."""
        return self.cl(alpha_deg) / (2 * np.pi) - self.A1 / 2

    def x_cp(self, alpha_deg):
        """Centre of pressure as a fraction of chord (undefined where cl = 0)."""
        cl = self.cl(alpha_deg)
        with np.errstate(divide="ignore", invalid="ignore"):
            return 0.25 * (1.0 + np.pi / cl * (self.A1 - self.A2))


def _split_quad(f, theta_p):
    pts = [0.0, np.pi] if theta_p in (0.0, np.pi) else [0.0, theta_p, np.pi]
    total = 0.0
    for a, b in zip(pts[:-1], pts[1:]):
        val, _ = quad(f, a, b, limit=200, epsabs=1e-13, epsrel=1e-12)
        total += val
    return total


def thin_airfoil_numeric(code: str) -> ThinAirfoilResult:
    m, p, _ = parse_naca4(code)
    if m == 0.0:
        return ThinAirfoilResult(code, 0.0, 0.0, 0.0, 0.0)
    theta_p = float(np.arccos(1.0 - 2.0 * p))
    slope = lambda th: float(camber_slope_theta(np.array([th]), m, p)[0])
    i_L0 = _split_quad(lambda th: slope(th) * (np.cos(th) - 1.0), theta_p)
    i_A1 = _split_quad(lambda th: slope(th) * np.cos(th), theta_p)
    i_A2 = _split_quad(lambda th: slope(th) * np.cos(2 * th), theta_p)
    alpha_L0 = -i_L0 / np.pi
    A1 = 2.0 / np.pi * i_A1
    A2 = 2.0 / np.pi * i_A2
    return ThinAirfoilResult(code, float(np.degrees(alpha_L0)), A1, A2, np.pi / 4 * (A2 - A1))


def thin_airfoil_closed_form(code: str) -> ThinAirfoilResult:
    """Exact integrals of the piecewise-linear-in-cos(theta) slope.

    On each piece dz/dx = K (k + cos(theta)/2) with k = p - 1/2 and
    K = 2m/p^2 (fore) or 2m/(1-p)^2 (aft).
    """
    m, p, _ = parse_naca4(code)
    if m == 0.0:
        return ThinAirfoilResult(code, 0.0, 0.0, 0.0, 0.0)
    k = p - 0.5
    tp = np.arccos(1.0 - 2.0 * p)
    Kf, Ka = 2 * m / p**2, 2 * m / (1 - p) ** 2
    F = lambda t: (k - 0.5) * np.sin(t) - k * t + t / 4 + np.sin(2 * t) / 8      # (k + c/2)(c - 1)
    G = lambda t: k * np.sin(t) + t / 4 + np.sin(2 * t) / 8                     # (k + c/2) c
    H = lambda t: k * np.sin(2 * t) / 2 + np.sin(t) / 4 + np.sin(3 * t) / 12     # (k + c/2) cos 2t
    piece = lambda fn: Kf * (fn(tp) - fn(0.0)) + Ka * (fn(np.pi) - fn(tp))
    alpha_L0 = -piece(F) / np.pi
    A1 = 2 / np.pi * piece(G)
    A2 = 2 / np.pi * piece(H)
    return ThinAirfoilResult(code, float(np.degrees(alpha_L0)), A1, A2, np.pi / 4 * (A2 - A1))
