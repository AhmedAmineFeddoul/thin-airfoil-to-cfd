"""Structured C-grid generator for 2-D airfoil RANS, written in SU2 format.

The inner C-line runs from the far-wake outlet along the wake cut to the
trailing edge, around the airfoil (lower surface, leading edge, upper
surface) and back along the wake cut to the outlet. Layers are marched
outward along smoothed normals with geometric growth from a prescribed first
cell height (near-wall cells stay nearly orthogonal), with Laplacian smoothing
that grows with distance from the wall so concave corners do not fold. The two
wake-cut lines and the trailing-edge point are merged, so the SU2 mesh is
conformal with no internal boundary. Same idea as Construct2D's hyperbolic
mode; written here so the whole chain is ours.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq

from .geometry import camber, parse_naca4, thickness


@dataclass
class CGridSpec:
    n_side: int = 181          # surface points per side, LE to TE (inclusive)
    n_wake: int = 57           # wake points from TE (exclusive) to the outlet
    n_normal: int = 136        # layers marched outward
    dy1: float = 4.24e-6       # first cell height (chord units)
    r_far: float = 500.0       # distance marched (chords)
    l_wake: float = 500.0      # wake cut length (chords)
    beta_max: float = 0.85 * np.pi   # surface spacing parameter (TE spacing grows as beta_max falls)
    ds_le: float | None = None       # first surface panel at the LE (chords); with ds_te, replaces beta_max
    ds_te: float | None = None       # last surface panel at the TE (chords)


def growth_for(ds0: float, n: int, total: float) -> float:
    """Geometric ratio g with ds0 (g^n - 1)/(g - 1) = total."""
    f = lambda g: ds0 * (g**n - 1) / (g - 1) - total
    return brentq(f, 1.0 + 1e-9, 3.0)


def _vinokur(n: int, ds0: float, ds1: float) -> np.ndarray:
    """Vinokur (1983) two-sided tanh stretching on [0, 1] with n intervals whose first
    and last intervals are about ds0 and ds1 (fractions of the length)."""
    xi = np.arange(n + 1) / n
    s0, s1 = 1.0 / (n * ds0), 1.0 / (n * ds1)
    a, b = np.sqrt(s0 / s1), np.sqrt(s0 * s1)
    if b > 1.0 + 1e-9:
        dy = brentq(lambda y: np.sinh(y) / y - b, 1e-6, 50.0)
        u = 0.5 * (1.0 + np.tanh(dy * (xi - 0.5)) / np.tanh(0.5 * dy))
    elif b < 1.0 - 1e-9:
        dy = brentq(lambda y: np.sin(y) / y - b, 1e-6, np.pi - 1e-6)
        u = 0.5 * (1.0 + np.tan(dy * (xi - 0.5)) / np.tan(0.5 * dy))
    else:
        u = xi
    return u / (a + (1.0 - a) * u)


def _stretched(n: int, length: float, ds0: float, ds1: float) -> np.ndarray:
    """Arc-length stations 0..length with end spacings ds0, ds1 (fixed-point corrected)."""
    t0, t1 = ds0 / length, ds1 / length
    for _ in range(30):
        s = _vinokur(n, t0, t1)
        d = np.diff(s)
        t0 *= (ds0 / length) / d[0]
        t1 *= (ds1 / length) / d[-1]
    return s * length


def _side(code: str, upper: bool):
    m, p, t = parse_naca4(code)
    b = np.linspace(0.0, np.pi, 20001)
    xc = 0.5 * (1.0 - np.cos(b))
    yt = thickness(xc, t, closed=True)
    yc, dyc = camber(xc, m, p)
    th = np.arctan(dyc)
    sgn = 1.0 if upper else -1.0
    return np.column_stack([xc - sgn * yt * np.sin(th), yc + sgn * yt * np.cos(th)])


def surface(code: str, n_side: int, beta_max: float, ds_le: float | None = None, ds_te: float | None = None):
    """Closed-TE NACA 4-digit surface.

    Default (ds_le, ds_te None): cosine-type spacing in x up to beta_max (v1/v2 meshes).
    With ds_le and ds_te: two-sided tanh (Vinokur) spacing in arc length on each side,
    first panel ds_le at the LE and last panel ds_te at the TE (chords). NASA's TMR
    897x257 NACA 0012 grid has about 1e-4 at the LE and 1e-3 at the TE.

    Returns lower (TE->LE) and upper (LE->TE) arrays that share the LE point.
    """
    if ds_le is not None and ds_te is not None:
        sides = []
        for upper in (True, False):
            P = _side(code, upper)
            s = np.concatenate([[0.0], np.cumsum(np.hypot(*np.diff(P, axis=0).T))])
            st = _stretched(n_side - 1, s[-1], ds_le, ds_te)
            Q = np.column_stack([np.interp(st, s, P[:, 0]), np.interp(st, s, P[:, 1])])
            Q[0] = (0.0, 0.0)
            Q[-1] = (1.0, 0.0)
            sides.append(Q)
        up, lo = sides
        return lo[::-1], up
    m, p, t = parse_naca4(code)
    b = np.linspace(0.0, beta_max, n_side)
    xc = (1.0 - np.cos(b)) / (1.0 - np.cos(beta_max))
    xc[-1] = 1.0
    yt = thickness(xc, t, closed=True)
    yc, dyc = camber(xc, m, p)
    th = np.arctan(dyc)
    up = np.column_stack([xc - yt * np.sin(th), yc + yt * np.cos(th)])
    lo = np.column_stack([xc + yt * np.sin(th), yc - yt * np.cos(th)])
    up[-1] = lo[-1] = (1.0, 0.0)
    return lo[::-1], up   # lower TE->LE, upper LE->TE


def inner_cline(code: str, spec: CGridSpec):
    lo, up = surface(code, spec.n_side, spec.beta_max, spec.ds_le, spec.ds_te)
    ds_te = np.hypot(*(up[-1] - up[-2]))
    g = growth_for(ds_te, spec.n_wake, spec.l_wake)
    xw = 1.0 + ds_te * (g ** np.arange(1, spec.n_wake + 1) - 1) / (g - 1)
    wake = np.column_stack([xw, np.zeros_like(xw)])
    line = np.vstack([wake[::-1], lo, up[1:], wake])
    i_te_lo = spec.n_wake
    i_te_up = len(line) - 1 - spec.n_wake
    return line, i_te_lo, i_te_up, ds_te, g


def _normals(P):
    t = np.zeros_like(P)
    t[1:-1] = P[2:] - P[:-2]
    t[0] = P[1] - P[0]
    t[-1] = P[-1] - P[-2]
    t /= np.linalg.norm(t, axis=1)[:, None]
    # line runs outlet -> lower wake -> lower surface -> LE -> upper surface -> outlet;
    # the fluid side is to the left of the direction of travel: rotate t by +90 deg
    return np.column_stack([-t[:, 1], t[:, 0]])


def march(code: str, spec: CGridSpec):
    line, i_lo, i_up, ds_te, gw = inner_cline(code, spec)
    n_i = len(line)
    g = growth_for(spec.dy1, spec.n_normal, spec.r_far)
    ds = spec.dy1 * g ** np.arange(spec.n_normal)
    X = np.zeros((spec.n_normal + 1, n_i, 2))
    X[0] = line
    T = _targets(line, i_lo, i_up, spec.r_far)
    s_cum = np.concatenate([[0.0], np.cumsum(ds)])
    s_a, s_b = 0.03, 1.0      # pure wall-normal marching inside s_a; fully target-directed beyond s_b
    for k in range(spec.n_normal):
        P = X[k]
        n = _normals(P)
        z = np.clip((s_cum[k] - s_a) / (s_b - s_a), 0.0, 1.0)
        blend = z * z * (3 - 2 * z)
        if blend > 0:
            tdir = T - P
            tdir /= np.maximum(np.linalg.norm(tdir, axis=1), 1e-30)[:, None]
            n = (1 - blend) * n + blend * tdir
            n /= np.linalg.norm(n, axis=1)[:, None]
        # the wake cut is shared by the two sides: march straight down/up there at k = 0
        if k == 0:
            n[: i_lo] = (0.0, -1.0)
            n[i_up + 1:] = (0.0, 1.0)
            n[i_lo] = _te_bisector(P, i_lo, lower=True)
            n[i_up] = _te_bisector(P, i_up, lower=False)
        # smooth the marching directions, more so away from the wall
        frac = k / spec.n_normal
        w_dir = 0.15 + 0.35 * frac
        for _ in range(2 + int(10 * frac)):
            nn = n.copy()
            nn[1:-1] = (1 - w_dir) * n[1:-1] + 0.5 * w_dir * (n[:-2] + n[2:])
            n = nn / np.linalg.norm(nn, axis=1)[:, None]
        n[0] = (0.0, -1.0)
        n[-1] = (0.0, 1.0)
        Q = P + ds[k] * n
        # Laplacian smoothing of the new layer (none at the wall, growing outward).
        # While a layer is thin compared with the point spacing along it, a move that is
        # large compared with the layer height damages the cells, so it is scaled by the
        # aspect-ratio factor f = height / spacing:
        #  - the normal part everywhere (on the tightly curved LE it folds cells);
        #  - the along-layer part on the WAKE columns. There the spacing is geometric, the
        #    plain midpoint lies downstream of each point, and full smoothing dragged the
        #    wake lines downstream layer after layer until near-wake cells were under 1 deg
        #    (SU2 diverged on them, 6 Dec 2026). Wake lines march straight by design, so
        #    nothing is lost.
        # Airfoil columns keep the full along-layer part: it spreads the lines that converge
        # at the concave TE corner (without it the fine 4412 grid folds about 0.5 c out).
        w_pos = 0.0 if k < 8 else min(0.5, 0.03 * (k - 8))
        wake_cols = np.zeros(len(P), bool)
        wake_cols[:i_lo] = True
        wake_cols[i_up + 1:] = True
        for _ in range(0 if k < 8 else 2 + int(12 * frac)):
            nq = _normals(Q)
            sp = np.zeros(len(Q))
            sp[1:-1] = 0.5 * (np.linalg.norm(Q[2:] - Q[1:-1], axis=1) + np.linalg.norm(Q[1:-1] - Q[:-2], axis=1))
            f_ar = np.clip(ds[k] / np.maximum(sp, 1e-30), 0.0, 1.0)
            f_t = np.where(wake_cols, f_ar, 1.0)
            d = np.zeros_like(Q)
            d[1:-1] = w_pos * (0.5 * (Q[:-2] + Q[2:]) - Q[1:-1])
            dn = np.sum(d * nq, axis=1)[:, None] * nq
            Q = Q + f_t[:, None] * (d - dn) + f_ar[:, None] * dn
            Q[0, 0] = P[0, 0]
            Q[-1, 0] = P[-1, 0]   # keep the outlet line vertical
        X[k + 1] = Q
    # The outer boundary is the target curve itself (semicircle about the TE plus the
    # straight wake edges). Left to the smoother, the last layer let neighbouring wake
    # lines above the TE converge onto one point (3 deg cells at the far field).
    X[-1] = T
    return X, i_lo, i_up, dict(growth_normal=g, growth_wake=gw, ds_te=ds_te)


def _targets(line, i_lo, i_up, r_far):
    """Far-field target for each grid line: wake lines go straight up or down;
    airfoil lines fan onto a semicircle of radius r_far centred on the TE,
    from the top (above the TE) round the front to the bottom, in order of
    arc length along the surface."""
    T = np.zeros_like(line)
    T[:i_lo + 1] = np.column_stack([line[:i_lo + 1, 0], -r_far * np.ones(i_lo + 1)])
    T[i_up:] = np.column_stack([line[i_up:, 0], r_far * np.ones(len(line) - i_up)])
    seg = np.linalg.norm(np.diff(line[i_lo:i_up + 1], axis=0), axis=1)
    f = np.concatenate([[0.0], np.cumsum(seg)]) / seg.sum()        # 0 at lower TE, 1 at upper TE
    phi = -0.5 * np.pi - np.pi * f                                   # -90 deg (below TE) -> -270 deg (above TE)
    T[i_lo:i_up + 1] = np.column_stack([1.0 + r_far * np.cos(phi), r_far * np.sin(phi)])
    return T


def _te_bisector(P, i, lower: bool):
    a = P[i - 1] - P[i]
    b = P[i + 1] - P[i]
    a /= np.linalg.norm(a)
    b /= np.linalg.norm(b)
    v = -(a + b)
    v /= np.linalg.norm(v)
    if (lower and v[1] > 0) or (not lower and v[1] < 0):
        v = -v
    return v


def cell_areas(X):
    a = X[:-1, :-1]; b = X[:-1, 1:]; c = X[1:, 1:]; d = X[1:, :-1]
    return 0.5 * ((a[..., 0] * b[..., 1] - b[..., 0] * a[..., 1]) + (b[..., 0] * c[..., 1] - c[..., 0] * b[..., 1])
                  + (c[..., 0] * d[..., 1] - d[..., 0] * c[..., 1]) + (d[..., 0] * a[..., 1] - a[..., 0] * d[..., 1]))


def write_su2(path, X, i_lo, i_up):
    """Write the C-grid as an SU2 mesh with markers 'airfoil' and 'farfield'."""
    K, I = X.shape[0] - 1, X.shape[1] - 1
    idx = -np.ones((K + 1, I + 1), dtype=np.int64)
    pts = []
    for k in range(K + 1):
        for i in range(I + 1):
            if k == 0 and i > i_up:          # upper wake cut -> merge with lower wake cut
                idx[k, i] = idx[0, I - i]
                continue
            if k == 0 and i == i_up:         # TE point of the upper surface -> lower TE point
                idx[k, i] = idx[0, i_lo]
                continue
            idx[k, i] = len(pts)
            pts.append(X[k, i])
    pts = np.array(pts)
    elems = []
    for k in range(K):
        for i in range(I):
            elems.append((idx[k, i], idx[k, i + 1], idx[k + 1, i + 1], idx[k + 1, i]))
    airfoil = [(idx[0, i], idx[0, i + 1]) for i in range(i_lo, i_up)]
    far = [(idx[K, i], idx[K, i + 1]) for i in range(I)]
    far += [(idx[k, 0], idx[k + 1, 0]) for k in range(K)]
    far += [(idx[k, I], idx[k + 1, I]) for k in range(K)]
    with open(path, "w") as f:
        f.write("NDIME= 2\n")
        f.write(f"NELEM= {len(elems)}\n")
        for e_i, e in enumerate(elems):
            f.write(f"9 {e[0]} {e[1]} {e[2]} {e[3]} {e_i}\n")
        f.write(f"NPOIN= {len(pts)}\n")
        for p_i, pnt in enumerate(pts):
            f.write(f"{pnt[0]:.12e} {pnt[1]:.12e} {p_i}\n")
        f.write("NMARK= 2\n")
        for tag, edges in (("airfoil", airfoil), ("farfield", far)):
            f.write(f"MARKER_TAG= {tag}\nMARKER_ELEMS= {len(edges)}\n")
            for a, b in edges:
                f.write(f"3 {a} {b}\n")
    return len(elems), len(pts)
