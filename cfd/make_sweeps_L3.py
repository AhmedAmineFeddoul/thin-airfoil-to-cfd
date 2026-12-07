"""Generate the fine-mesh (Construct2D L3) angle-of-attack sweeps for the three airfoils.

Each case restarts from its neighbour's solution (restart chain); the alpha 4 and 12 L3 cases of the mesh
study (cfd/meshstudy3) are reused as sweep points and as chain seeds. Every case folder holds:
  config.cfg       restart from the file named in restart_from.txt
  config_cold.cfg  the same case from the freestream (used if the restart file is missing or the restart run fails)
  restart_from.txt relative path of the neighbour's restart_flow.dat
Run order (cases_sweeps_L3.txt): 2412, 4412, 0012; per airfoil 6, 8, 10 (from 4), 2, 0, -2, -4 (from 4, downward),
13 to 20 (from 12, upward in 1 deg steps). Volume output (ParaView) only at 0, 8, 14, 16 and 18 deg.
Usage: python cfd/make_sweeps_L3.py   (writes cfd/sweeps_L3/ and cfd/cases_sweeps_L3.txt)
"""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from airfoilkit.su2cfg import incompressible  # noqa: E402

CFD = Path(__file__).resolve().parent
OUT = CFD / "sweeps_L3"
VOLUME_AT = {0, 8, 14, 16, 18}


def tag(a: int) -> str:
    return f"a{a:02d}" if a >= 0 else f"am{-a}"


def chain(af: str):
    """(alpha, seed alpha) pairs in run order; seeds 4 and 12 come from the mesh study."""
    up_low = [(6, 4), (8, 6), (10, 8)]
    down = [(2, 4), (0, 2), (-2, 0), (-4, -2)] if af != "naca0012" else [(2, 4), (0, 2)]
    up_high = [(13, 12)] + [(a, a - 1) for a in range(14, 21)]
    return up_low + down + up_high


def case_dir(af: str, a: int) -> str:
    if a in (4, 12):
        return f"meshstudy3/{af}_L3_{tag(a)}"
    return f"sweeps_L3/{af}_{tag(a)}"


def main():
    lines = ["# Fine-mesh (L3) alpha sweeps, restart chain; alpha 4 and 12 reuse meshstudy3"]
    for af in ("naca2412", "naca4412", "naca0012"):
        for a, seed in chain(af):
            d = OUT / f"{af}_{tag(a)}"
            d.mkdir(parents=True, exist_ok=True)
            src = "../../" + case_dir(af, seed) + "/restart_flow.dat"   # relative to the case folder
            note = f"Fine-mesh sweep: NACA {af[4:]}, mesh L3, alpha={a}, Re=3e6, SST-1994m"
            vol = a in VOLUME_AT
            mesh = f"../../meshes_c2d/{af}_L3.su2"
            (d / "config.cfg").write_text(incompressible(a, mesh, restart=True, solution=src, volume=vol,
                                                          note=note + f", restart from alpha {seed}"), newline="\r\n")
            (d / "config_cold.cfg").write_text(incompressible(a, mesh, restart=False, volume=vol,
                                                               note=note + ", cold start"), newline="\r\n")
            (d / "restart_from.txt").write_text(src.replace("/", "\\") + "\n", newline="\r\n")
            lines.append(f"sweeps_L3\\{af}_{tag(a)}")
    (CFD / "cases_sweeps_L3.txt").write_text("\n".join(lines) + "\n", newline="\r\n")
    print(len(lines) - 1, "cases")


if __name__ == "__main__":
    main()
