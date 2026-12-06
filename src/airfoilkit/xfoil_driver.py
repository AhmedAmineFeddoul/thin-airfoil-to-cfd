"""Batch driver for XFOIL (Drela, MIT), run headless through its command line.

Every run loads our own coordinate file (never XFOIL's built-in NACA
generator), repanels it with XFOIL's own paneling (PPAR N, default 280 nodes),
and writes polar, Cp and boundary-layer files that are parsed back into numpy.
Viscous sweeps start at alpha = 0 and march up, then restart at 0 and march
down, so each point starts from a converged neighbour.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
from dataclasses import dataclass, field

import numpy as np

XFOIL = os.environ.get("XFOIL_EXE", "/home/claude/vendor/bin/xfoil6996")


@dataclass
class Polar:
    alpha: np.ndarray
    cl: np.ndarray
    cd: np.ndarray
    cdp: np.ndarray
    cm: np.ndarray
    xtr_top: np.ndarray
    xtr_bot: np.ndarray
    meta: dict = field(default_factory=dict)

    def as_table(self):
        return np.column_stack([self.alpha, self.cl, self.cd, self.cdp, self.cm, self.xtr_top, self.xtr_bot])


def _run(cmds: list[str], cwd: str, exe: str = XFOIL, timeout: float = 600.0) -> str:
    script = "\n".join(["PLOP", "G F", ""] + cmds + ["", "QUIT", ""])
    with open(os.path.join(cwd, "session.in"), "w") as f:
        f.write(script)
    proc = subprocess.run([exe], input=script, capture_output=True, text=True, cwd=cwd, timeout=timeout)
    with open(os.path.join(cwd, "session.log"), "w") as f:
        f.write(proc.stdout)
    return proc.stdout


def read_polar(path: str) -> Polar:
    rows = []
    with open(path) as f:
        lines = f.readlines()
    start = next(i for i, ln in enumerate(lines) if ln.strip().startswith("------")) + 1
    for ln in lines[start:]:
        parts = ln.split()
        if len(parts) >= 7:
            rows.append([float(v) for v in parts[:7]])
    a = np.array(rows).reshape(-1, 7)
    a = a[np.argsort(a[:, 0])]
    _, keep = np.unique(np.round(a[:, 0], 4), return_index=True)
    a = a[keep]
    return Polar(*[a[:, k] for k in range(7)])


def read_columns(path: str) -> dict:
    """Read a whitespace table whose header line starts with '#'."""
    with open(path) as f:
        lines = [ln for ln in f if ln.strip()]
    header = None
    data = []
    for ln in lines:
        if ln.lstrip().startswith("#"):
            header = ln.lstrip("#").split()
            continue
        try:
            data.append([float(v) for v in ln.split()])
        except ValueError:
            continue
    width = min(len(r) for r in data)
    arr = np.array([r[:width] for r in data])
    names = header[:width] if header and len(header) >= width else [f"c{i}" for i in range(width)]
    return {n: arr[:, i] for i, n in enumerate(names)}


def _prelude(coord_file: str, n_nodes: int) -> list[str]:
    return ["LOAD " + coord_file, "PPAR", f"N {n_nodes}", "", "", "PANE"]


def polar(coord_file: str, alphas_up, alphas_down=None, re: float | None = None,
          ncrit: float = 9.0, n_nodes: int = 280, iters: int = 300, exe: str = XFOIL,
          workdir: str | None = None) -> Polar:
    """Viscous (re given) or inviscid (re=None) polar over the given angles.

    alphas_up are run in order from a fresh start, then alphas_down from
    another fresh start; both lists normally begin at 0.
    """
    own = workdir is None
    wd = workdir or tempfile.mkdtemp(prefix="xf_")
    shutil.copy(coord_file, os.path.join(wd, "foil.dat"))
    parts = []
    for k, seq in enumerate([alphas_up, alphas_down]):
        if seq is None or len(seq) == 0:
            continue
        pf = f"pol{k}.txt"
        if os.path.exists(os.path.join(wd, pf)):
            os.remove(os.path.join(wd, pf))
        cmds = _prelude("foil.dat", n_nodes) + ["OPER"]
        if re is not None:
            cmds += ["VPAR", f"N {ncrit}", "", f"VISC {re:.6g}"]
        cmds += [f"ITER {iters}", "PACC", pf, ""]
        for a in seq:
            cmds.append(f"ALFA {a:.4f}")
        cmds += ["PACC", ""]
        _run(cmds, wd, exe)
        parts.append(read_polar(os.path.join(wd, pf)))
    tab = np.vstack([p.as_table() for p in parts])
    tab = tab[np.argsort(tab[:, 0])]
    _, keep = np.unique(np.round(tab[:, 0], 4), return_index=True)
    tab = tab[keep]
    out = Polar(*[tab[:, k] for k in range(7)], meta={"re": re, "ncrit": ncrit, "n_nodes": n_nodes, "exe": os.path.basename(exe)})
    if own:
        shutil.rmtree(wd, ignore_errors=True)
    return out


def surface(coord_file: str, alpha: float, re: float | None = None, ncrit: float = 9.0,
            n_nodes: int = 280, iters: int = 300, exe: str = XFOIL, approach=None):
    """Cp distribution (and, viscous, the boundary-layer dump) at one angle.

    approach: optional list of angles to march through first, so that a
    high-alpha viscous point starts from a converged neighbour.
    """
    wd = tempfile.mkdtemp(prefix="xfs_")
    shutil.copy(coord_file, os.path.join(wd, "foil.dat"))
    cmds = _prelude("foil.dat", n_nodes) + ["OPER"]
    if re is not None:
        cmds += ["VPAR", f"N {ncrit}", "", f"VISC {re:.6g}"]
    cmds += [f"ITER {iters}"]
    for a in (approach or []):
        cmds.append(f"ALFA {a:.4f}")
    cmds += [f"ALFA {alpha:.4f}", "CPWR cp.txt"]
    if re is not None:
        cmds += ["DUMP bl.txt"]
    log = _run(cmds, wd, exe)
    cp = read_columns(os.path.join(wd, "cp.txt"))
    bl = read_columns(os.path.join(wd, "bl.txt")) if re is not None and os.path.exists(os.path.join(wd, "bl.txt")) else None
    converged = "VISCAL:  Convergence failed" not in log.split(f"ALFA {alpha:.4f}")[-1] if re is not None else True
    shutil.rmtree(wd, ignore_errors=True)
    return cp, bl, converged
