"""Linear-strength vortex panel method with a Kutta condition.

The surface is cut into N straight panels. The vortex sheet strength varies
linearly along each panel, so it is described by its N+1 nodal values gamma_j.
Flow tangency is enforced at the N panel midpoints and the Kutta condition
gamma_1 + gamma_{N+1} = 0 closes the system at the trailing edge. This is the
formulation of Kuethe and Chow (Foundations of Aerodynamics, 5th ed., sec. 5.10)
and is the same linear-vorticity idea that XFOIL's inviscid solver uses
(Drela 1989). It extends the constant-strength vortex panel method of
Anderson Ch. 4.10.

Influence coefficients follow Kuethe and Chow; gamma is non-dimensionalised as
gamma' = gamma / (2 pi V_inf). Points are processed clockwise (trailing edge,
lower surface, leading edge, upper surface, trailing edge).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class PanelGeometry:
    X: np.ndarray      # nodes, clockwise, N+1 (first = last = TE)
    Y: np.ndarray
    xc: np.ndarray     # control points (panel midpoints), N
    yc: np.ndarray
    S: np.ndarray      # panel lengths
    theta: np.ndarray  # panel angles
    nx: np.ndarray     # outward unit normals
    ny: np.ndarray


def make_geometry(x, y) -> PanelGeometry:
    """Build panels from Selig-ordered coordinates (TE, upper, LE, lower, TE)."""
    X = np.asarray(x, float)[::-1].copy()   # -> clockwise: TE, lower, LE, upper, TE
    Y = np.asarray(y, float)[::-1].copy()
    dx, dy = np.diff(X), np.diff(Y)
    S = np.hypot(dx, dy)
    theta = np.arctan2(dy, dx)
    xc = 0.5 * (X[:-1] + X[1:])
    yc = 0.5 * (Y[:-1] + Y[1:])
    # outward normal for a clockwise contour: tangent rotated by +90 degrees
    nx, ny = -np.sin(theta), np.cos(theta)
    cx, cy = xc.mean(), yc.mean()
    if np.sum(nx * (xc - cx) + ny * (yc - cy)) < 0:  # safety: flip if inward
        nx, ny = -nx, -ny
    return PanelGeometry(X, Y, xc, yc, S, theta, nx, ny)


def influence_matrices(g: PanelGeometry):
    """Normal (An) and tangential (At) influence matrices, shapes (N+1, N+1) and (N, N+1)."""
    N = len(g.S)
    xi = g.xc[:, None]
    yi = g.yc[:, None]
    Xj = g.X[None, :-1]
    Yj = g.Y[None, :-1]
    Sj = g.S[None, :]
    thi = g.theta[:, None]
    thj = g.theta[None, :]

    A = -(xi - Xj) * np.cos(thj) - (yi - Yj) * np.sin(thj)
    B = (xi - Xj) ** 2 + (yi - Yj) ** 2
    C = np.sin(thi - thj)
    D = np.cos(thi - thj)
    E = (xi - Xj) * np.sin(thj) - (yi - Yj) * np.cos(thj)
    F = np.log1p(Sj * (Sj + 2 * A) / B)
    G = np.arctan2(E * Sj, B + A * Sj)
    P = (xi - Xj) * np.sin(thi - 2 * thj) + (yi - Yj) * np.cos(thi - 2 * thj)
    Q = (xi - Xj) * np.cos(thi - 2 * thj) - (yi - Yj) * np.sin(thi - 2 * thj)

    Cn2 = D + 0.5 * Q * F / Sj - (A * C + D * E) * G / Sj
    Cn1 = 0.5 * D * F + C * G - Cn2
    Ct2 = C + 0.5 * P * F / Sj + (A * D - C * E) * G / Sj
    Ct1 = 0.5 * C * F - D * G - Ct2

    idx = np.arange(N)
    Cn1[idx, idx] = -1.0
    Cn2[idx, idx] = 1.0
    Ct1[idx, idx] = 0.5 * np.pi
    Ct2[idx, idx] = 0.5 * np.pi

    An = np.zeros((N + 1, N + 1))
    At = np.zeros((N, N + 1))
    An[:N, 0] = Cn1[:, 0]
    An[:N, N] = Cn2[:, N - 1]
    An[:N, 1:N] = Cn1[:, 1:] + Cn2[:, :-1]
    At[:, 0] = Ct1[:, 0]
    At[:, N] = Ct2[:, N - 1]
    At[:, 1:N] = Ct1[:, 1:] + Ct2[:, :-1]
    An[N, 0] = 1.0   # Kutta condition
    An[N, N] = 1.0
    return An, At


@dataclass
class PanelSolution:
    alpha_deg: float
    cl: float
    cl_circulation: float
    cm_c4: float
    cd_pressure: float
    x: np.ndarray       # control points
    y: np.ndarray
    cp: np.ndarray
    upper: np.ndarray   # boolean mask of upper-surface control points


class VortexPanelSolver:
    """Solve once per geometry; any number of angles of attack by superposition."""

    def __init__(self, x, y):
        self.g = make_geometry(x, y)
        self.An, self.At = influence_matrices(self.g)
        N = len(self.g.S)
        rhs_s = np.append(np.sin(self.g.theta), 0.0)   # sin(theta_i) part
        rhs_c = np.append(np.cos(self.g.theta), 0.0)   # cos(theta_i) part
        sol = np.linalg.solve(self.An, np.column_stack([rhs_s, rhs_c]))
        self._gs, self._gc = sol[:, 0], sol[:, 1]
        self.chord = self.g.X.max() - self.g.X.min()
        i_le = int(np.argmin(self.g.X))
        self._upper = np.zeros(N, bool)
        self._upper[i_le:] = True   # clockwise: after the LE node comes the upper surface

    def gamma(self, alpha_deg: float):
        """Nodal sheet strengths gamma' = gamma / (2 pi V_inf), clockwise order."""
        a = np.radians(alpha_deg)
        return np.cos(a) * self._gs - np.sin(a) * self._gc   # RHS_i = sin(theta_i - alpha)

    def solve(self, alpha_deg: float, x_ref: float = 0.25, method: str = "nodal") -> PanelSolution:
        """Forces from the pressure distribution.

        method="nodal" (default): surface speed at each node equals the local
        sheet strength, q = 2 pi gamma', Cp = 1 - q^2 varies linearly along each
        panel and is integrated exactly. Second-order in panel count, as in XFOIL.
        method="control": Cp from the tangential velocity at panel midpoints,
        constant on each panel (first-order; kept for comparison).
        """
        g = self.g
        a = np.radians(alpha_deg)
        gam = self.gamma(alpha_deg)
        cl_circ = 2 * np.pi * np.sum((gam[:-1] + gam[1:]) * g.S) / self.chord
        if method == "control":
            Vt = np.cos(g.theta - a) + self.At @ gam
            cp = 1.0 - Vt**2
            Fx, Fy = -cp * g.nx * g.S, -cp * g.ny * g.S
            Mz = (g.xc - x_ref) * Fy - g.yc * Fx
            xs, ys, upper = g.xc.copy(), g.yc.copy(), self._upper.copy()
        else:
            q = 2 * np.pi * gam
            cpn = 1.0 - q**2
            c0, c1 = cpn[:-1], cpn[1:]
            cbar = 0.5 * (c0 + c1)
            Fx, Fy = -cbar * g.nx * g.S, -cbar * g.ny * g.S
            dX, dY = np.diff(g.X), np.diff(g.Y)
            # exact integrals of a linear cp times a linear lever arm along each panel
            lin = lambda p0, dp: c0 * p0 + (c0 * dp + (c1 - c0) * p0) / 2 + (c1 - c0) * dp / 3
            Ix = lin(g.X[:-1] - x_ref, dX)
            Iy = lin(g.Y[:-1], dY)
            Mz = -Ix * g.ny * g.S + Iy * g.nx * g.S
            cp, xs, ys = cpn, g.X.copy(), g.Y.copy()
            i_le = int(np.argmin(g.X))
            upper = np.zeros(len(cpn), bool)
            upper[i_le:] = True
        cx, cy = Fx.sum() / self.chord, Fy.sum() / self.chord
        cl = cy * np.cos(a) - cx * np.sin(a)
        cdp = cy * np.sin(a) + cx * np.cos(a)
        cm = -np.sum(Mz) / self.chord**2   # nose-up positive, about (x_ref, 0)
        return PanelSolution(alpha_deg, float(cl), float(cl_circ), float(cm), float(cdp),
                             xs, ys, cp, upper)

    def polar(self, alphas_deg, x_ref: float = 0.25):
        out = [self.solve(a, x_ref) for a in alphas_deg]
        return (np.array([s.cl for s in out]), np.array([s.cm_c4 for s in out]),
                np.array([s.cd_pressure for s in out]))
