"""NACA 4-digit geometry with a closed (sharp) trailing edge.

The standard 4-digit thickness polynomial ends with -0.1015 x^4 and leaves a
trailing-edge gap of about 0.25 % chord. Replacing that coefficient with
-0.1036 closes the trailing edge at x/c = 1. This project uses the closed form
for every model so that one coordinate file feeds the panel code, XFOIL and the
CFD meshes.
"""
from __future__ import annotations

import numpy as np

A_STANDARD = (0.2969, -0.1260, -0.3516, 0.2843, -0.1015)
A_CLOSED = (0.2969, -0.1260, -0.3516, 0.2843, -0.1036)


def parse_naca4(code: str) -> tuple[float, float, float]:
    """Return (m, p, t) as chord fractions for a 4-digit designation."""
    code = code.strip().upper().replace("NACA", "").strip()
    if len(code) != 4 or not code.isdigit():
        raise ValueError(f"not a NACA 4-digit code: {code!r}")
    m = int(code[0]) / 100.0
    p = int(code[1]) / 10.0
    t = int(code[2:]) / 100.0
    return m, p, t


def thickness(x, t: float, closed: bool = True):
    """Half-thickness y_t(x) for thickness ratio t."""
    a = A_CLOSED if closed else A_STANDARD
    x = np.asarray(x, dtype=float)
    return 5.0 * t * (a[0] * np.sqrt(x) + a[1] * x + a[2] * x**2 + a[3] * x**3 + a[4] * x**4)


def camber(x, m: float, p: float):
    """Mean line y_c(x) and slope dy_c/dx for the 4-digit mean line."""
    x = np.asarray(x, dtype=float)
    yc = np.zeros_like(x)
    dyc = np.zeros_like(x)
    if m == 0.0 or p == 0.0:
        return yc, dyc
    fwd = x < p
    yc[fwd] = m / p**2 * (2 * p * x[fwd] - x[fwd] ** 2)
    dyc[fwd] = 2 * m / p**2 * (p - x[fwd])
    aft = ~fwd
    yc[aft] = m / (1 - p) ** 2 * ((1 - 2 * p) + 2 * p * x[aft] - x[aft] ** 2)
    dyc[aft] = 2 * m / (1 - p) ** 2 * (p - x[aft])
    return yc, dyc


def camber_slope_theta(theta, m: float, p: float):
    """Mean-line slope as a function of the Glauert angle, x = (1 - cos theta)/2."""
    x = 0.5 * (1.0 - np.cos(theta))
    return camber(x, m, p)[1]


def naca4(code: str, n_panels: int = 200, closed: bool = True):
    """Coordinates of a NACA 4-digit section, cosine-spaced.

    Returns (x, y) ordered from the trailing edge over the upper surface to the
    leading edge and back along the lower surface (Selig/XFOIL order), with
    n_panels + 1 points. The first and last points coincide at the trailing
    edge when closed=True.
    """
    if n_panels % 2:
        raise ValueError("n_panels must be even")
    m, p, t = parse_naca4(code)
    nh = n_panels // 2
    beta = np.linspace(0.0, np.pi, nh + 1)
    xc = 0.5 * (1.0 - np.cos(beta))  # 0 .. 1, clustered at both ends
    yt = thickness(xc, t, closed)
    yc, dyc = camber(xc, m, p)
    th = np.arctan(dyc)
    xu, yu = xc - yt * np.sin(th), yc + yt * np.cos(th)
    xl, yl = xc + yt * np.sin(th), yc - yt * np.cos(th)
    x = np.concatenate([xu[::-1], xl[1:]])
    y = np.concatenate([yu[::-1], yl[1:]])
    if closed:
        x[0] = x[-1] = 1.0
        y[0] = y[-1] = 0.0
    return x, y


def write_dat(path, x, y, name: str):
    """Write an XFOIL/Selig coordinate file (name line, then x y pairs)."""
    with open(path, "w") as f:
        f.write(f"{name}\n")
        for xi, yi in zip(x, y):
            f.write(f"{xi: .8f} {yi: .8f}\n")


def tmr_naca0012(n_panels: int = 200):
    """The TMR verification shape: the standard 0012 run to its sharp end at
    x = 1.008930411365 and scaled back to unit chord (max t/c about 11.894 %)."""
    xe = 1.008930411365
    nh = n_panels // 2
    beta = np.linspace(0.0, np.pi, nh + 1)
    xs = xe * 0.5 * (1.0 - np.cos(beta))
    yt = thickness(xs, 0.12, closed=False)
    xs, yt = xs / xe, yt / xe
    x = np.concatenate([xs[::-1], xs[1:]])
    y = np.concatenate([yt[::-1], -yt[1:]])
    x[0] = x[-1] = 1.0
    y[0] = y[-1] = 0.0
    return x, y
