"""Digitizing pass B for NACA Report 824 (Abbott, von Doenhoff, Stivers 1945), NACA 2412 and 4412 data plots.

Workflow used for the frozen pass B (results/experiment/report824_passB_digitized.csv, commit 2a01607):
  1. calibrate(): 4-point affine map from pixels to data, each grid crossing refined on local line-darkness peaks.
  2. Circle centres: circle_fit() (robust Kasa least-squares on dark pixels in an annulus) from eye-read seeds, or
     circ_search() (maximise the minimum sector darkness on a ring, so squares and diamonds fail at their corners)
     for stacked symbols; every pick checked by eye on a contact sheet.
Pass B v2 (results/experiment/report824_passB_v2_gridfit.csv): the same pixel centres mapped with grid_fit(), a robust
quadratic fit of data level to 400-700 measured printed grid lines per plot. It replaced the 4-point map because the heavy
axis lines used as calibration points sit up to 5 px off the printed grid on the 2412 plots.
Conversions: left plots cm_c/4 = (cl-scale reading)/4; right plots cm_ac = (cd-scale reading) x 25.
Images: grayscale crops of the report pages, loaded as darkness D = 255 - gray.
"""
import numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter1d


def peak(profile, lo):
    p = gaussian_filter1d(profile, 1.0); i = int(np.argmax(p))
    if 0 < i < len(p) - 1:
        a, b, c = p[i-1], p[i], p[i+1]; off = 0.5 * (a - c) / (a - 2*b + c) if (a - 2*b + c) != 0 else 0.0
    else:
        off = 0.0
    return lo + i + off


def load(path):
    return 255.0 - np.asarray(Image.open(path).convert("L"), float)   # darkness


def refine(D, x0, y0, side_x, side_y, win=14, band=(12, 70)):
    """Exact crossing of a vertical and a horizontal grid line near (x0, y0).
    side_x / side_y: which side of the crossing the band for the OTHER line is taken (+1 or -1)."""
    x0, y0 = int(round(x0)), int(round(y0))
    ys = slice(y0 + side_y*band[0], y0 + side_y*band[1], side_y)          # rows away from the horizontal line
    rows = D[min(ys.start, ys.stop):max(ys.start, ys.stop), x0-win:x0+win+1]
    xv = peak(rows.mean(0), x0 - win)
    xs0, xs1 = sorted([x0 + side_x*band[0], x0 + side_x*band[1]])
    cols = D[y0-win:y0+win+1, xs0:xs1]
    yh = peak(cols.mean(1), y0 - win)
    return xv, yh


def fit_affine(px, data):
    """data = M @ [u, v, 1]; least squares over the calibration points."""
    P = np.column_stack([px, np.ones(len(px))])
    M, *_ = np.linalg.lstsq(P, data, rcond=None)
    res = P @ M - data
    return M.T, res


def to_data(M, uv): return (M @ np.column_stack([uv, np.ones(len(uv))]).T).T


def to_px(M, xy):
    A = M[:, :2]; b = M[:, 2]
    return np.linalg.solve(A, (np.asarray(xy) - b).T).T


def calibrate(D, cal):
    px, dat = [], []
    for k, ((x0, y0), dv, (sx, sy)) in cal.items():
        xv, yh = refine(D, x0, y0, sx, sy); px.append((xv, yh)); dat.append(dv)
        print(k, "rough", (round(x0, 1), round(y0, 1)), "-> refined", (round(float(xv), 2), round(float(yh), 2)), dv)
    M, res = fit_affine(np.array(px), np.array(dat)); print("residuals:\n", res.round(6)); return M


def circle_fit(D, x0, y0, R=8.5, band=3.0, thresh=110):
    """Robust algebraic (Kasa) circle fit to dark pixels in an annulus around a guessed centre.
    Returns (xc, yc, r, n_used) or None."""
    x0i, y0i = int(round(x0)), int(round(y0)); w = int(R + band + 4)
    sub = D[y0i-w:y0i+w+1, x0i-w:x0i+w+1]
    yy, xx = np.mgrid[y0i-w:y0i+w+1, x0i-w:x0i+w+1]
    m = sub > thresh
    xs, ys = xx[m].astype(float), yy[m].astype(float)
    xc, yc, r = float(x0), float(y0), R
    for _ in range(8):
        dist = np.hypot(xs - xc, ys - yc)
        sel = np.abs(dist - r) < (band if _ == 0 else 1.6)
        if sel.sum() < 12: return None
        A = np.column_stack([2*xs[sel], 2*ys[sel], np.ones(sel.sum())]); b = xs[sel]**2 + ys[sel]**2
        (cx, cy, c), *_ = np.linalg.lstsq(A, b, rcond=None)
        r_new = np.sqrt(c + cx**2 + cy**2)
        if not (5.0 < r_new < 12.5) or np.hypot(cx - x0, cy - y0) > 6: return None
        xc, yc, r = cx, cy, r_new
    return xc, yc, r, int(sel.sum())


def ring_min_sector(D, xc, yc, R, half=1.3, nsec=16):
    """min over angular sectors of the mean darkness on the ring R±half (circles score high; squares/diamonds fail at corners)."""
    h, w = D.shape; x0, x1 = int(xc - R - 3), int(xc + R + 4); y0, y1 = int(yc - R - 3), int(yc + R + 4)
    yy, xx = np.mgrid[y0:y1, x0:x1]; r = np.hypot(xx - xc, yy - yc); th = np.arctan2(yy - yc, xx - xc)
    m = np.abs(r - R) <= half; sec = ((th[m] + np.pi) / (2*np.pi) * nsec).astype(int) % nsec
    vals = D[yy[m].clip(0, h-1), xx[m].clip(0, w-1)] / 255.0
    return min(vals[sec == s].mean() for s in range(nsec))


def circ_search(D, x, y, win=6, Rs=(7.5, 8.0, 8.5, 9.0, 9.5), step=0.5):
    best = (-1, x, y, None)
    for dy in np.arange(-win, win + 1e-9, step):
        for dx in np.arange(-win, win + 1e-9, step):
            for R in Rs:
                s = ring_min_sector(D, x + dx, y + dy, R)
                if s > best[0]: best = (s, x + dx, y + dy, R)
    return best


def line_pos(D, axis, center, lo, hi, band, search=6):
    """Sub-pixel position of a grid line near `center`. axis='h': a horizontal line, measured as a row, using columns in `band`;
    axis='v': a vertical line, measured as a column, using rows in `band`. Median of per-strip peaks."""
    peaks = []
    for (b0, b1) in band:
        for s in range(int(b0), int(b1), 3):
            if axis == "h": prof = D[int(center - search):int(center + search) + 1, s:s + 3].mean(1)
            else:           prof = D[s:s + 3, int(center - search):int(center + search) + 1].mean(0)
            j = int(np.argmax(prof))
            if prof[j] < 120 or j == 0 or j == len(prof) - 1: continue
            a, b, c = prof[j - 1], prof[j], prof[j + 1]; den = a - 2*b + c
            off = 0.5*(a - c)/den if den != 0 else 0.0
            peaks.append(int(center - search) + j + off)
    return (np.median(peaks), len(peaks)) if len(peaks) >= 4 else (np.nan, len(peaks))


def local_read(D, M, u, v, sx, sy, gap=13, reach=60):
    X, Y = to_data(M, np.array([[u, v]]))[0]
    out = {}
    # y: horizontal lines bracketing Y, measured in column bands left and right of the symbol
    yl = np.floor(Y/sy + 1e-9)*sy; rows = []
    for L in (yl, yl + sy):
        pu, pv = to_px(M, [(X, L)])[0]
        rows.append(line_pos(D, "h", pv, None, None, [(u - reach, u - gap), (u + gap, u + reach)])[0])
    out["y_loc"] = yl + sy*(rows[0] - v)/(rows[0] - rows[1])
    xl = np.floor(X/sx + 1e-9)*sx; cols = []
    for L in (xl, xl + sx):
        pu, pv = to_px(M, [(L, Y)])[0]
        cols.append(line_pos(D, "v", pu, None, None, [(v - reach, v - gap), (v + gap, v + reach)])[0])
    out["x_loc"] = xl + sx*(u - cols[0])/(cols[1] - cols[0])
    out["x_glob"], out["y_glob"] = X, Y
    out["cell_px_y"], out["cell_px_x"] = rows[0] - rows[1], cols[1] - cols[0]
    return out


def grid_fit(Dp, Mp, sx, sy, xr, yr, box, nb=14, bw=36, search=7, maxdev=6.0):
    """Measure many printed grid lines in clean bands; fit level = quadratic(u, v) separately for the x and y families."""
    u0, v0, u1, v1 = box; meas = {"h": [], "v": []}
    ucs = np.linspace(u0 + 30, u1 - 30, nb); vcs = np.linspace(v0 + 30, v1 - 30, nb)
    for L in np.arange(yr[0], yr[1] + sy/2, sy):          # horizontal lines
        for uc in ucs:
            xval = to_data(Mp, np.array([[uc, 0.5*(v0 + v1)]]))[0][0]; pv = to_px(Mp, [(xval, L)])[0][1]
            if not (v0 + 10 < pv < v1 - 10): continue
            pos, n = line_pos(Dp, "h", pv, None, None, [(uc - bw/2, uc + bw/2)], search=search)
            if np.isfinite(pos) and abs(pos - pv) <= maxdev: meas["h"].append((uc, pos, L))
    for L in np.arange(xr[0], xr[1] + sx/2, sx):          # vertical lines
        for vc in vcs:
            yval = to_data(Mp, np.array([[0.5*(u0 + u1), vc]]))[0][1]; pu = to_px(Mp, [(L, yval)])[0][0]
            if not (u0 + 10 < pu < u1 - 10): continue
            pos, n = line_pos(Dp, "v", pu, None, None, [(vc - bw/2, vc + bw/2)], search=search)
            if np.isfinite(pos) and abs(pos - pu) <= maxdev: meas["v"].append((pos, vc, L))
    fits = {}
    for fam in ("h", "v"):
        A_ = np.array(meas[fam]); u, v, lev = A_[:, 0], A_[:, 1], A_[:, 2]
        X_ = np.column_stack([np.ones_like(u), u, v, u*u, u*v, v*v]); keep = np.ones(len(u), bool)
        for _ in range(6):
            c, *_ = np.linalg.lstsq(X_[keep], lev[keep], rcond=None); res = lev - X_ @ c
            s = 1.4826*np.median(np.abs(res[keep] - np.median(res[keep]))); new = np.abs(res) <= max(3*s, 1e-12)
            if (new == keep).all(): break
            keep = new
        step = sy if fam == "h" else sx
        fits[fam] = dict(coef=c, n=int(keep.sum()), n_all=len(u), rms_px=float(np.sqrt((res[keep]**2).mean())/step*36.9))
    return fits


def gf_eval(fits, u, v):
    X_ = np.array([1, u, v, u*u, u*v, v*v]); return float(X_ @ fits["v"]["coef"]), float(X_ @ fits["h"]["coef"])
