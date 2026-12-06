# NACA Report 824 digitized data (NACA 2412 and 4412)

Source: Abbott, von Doenhoff and Stivers, *Summary of Airfoil Data*, NACA Report 824 (1945).
NACA 2412: p. 136 (PDF p. 138), Re = 3.1 x 10^6. NACA 4412: p. 141 (PDF p. 143), Re = 3.0 x 10^6.
Only the circle symbols (smooth surface, lowest Reynolds number) were read. Squares, diamonds, triangles
(standard roughness) and the 4412's inverted triangles (split flap) were ignored.

Each airfoil page has two plots: lift and quarter-chord moment against angle of attack (left), and drag and
moment about the aerodynamic centre against lift (right). Moment scales: left `cm_c/4 = (cl-scale reading)/4`,
right `cm_ac = (cd-scale reading) x 25`.

## Use this file

**`report824_digitized_final.csv`**: the validation reference. 113 points.

| column | meaning |
|---|---|
| `quantity` | `cl`, `cm_c4` (against alpha in deg) or `cd`, `cm_ac` (against cl) |
| `x`, `y` | mean of the two passes (or pass B alone where `n_passes` = 1) |
| `u_x`, `u_y` | standard digitizing uncertainty: max(half the A-B gap, half the quantity's A-B rms) for 2 passes; rms/sqrt(2) for 1 pass |
| `x_A`, `y_A`, `x_B`, `y_B` | the two passes' readings |
| `flags` | `A+B`, `B only`, `B stacked` (circle read inside a stack of symbols), pass A notes |

Typical uncertainties (median `u_y`): cl 0.0025 to 0.0037, cd 2 to 3 x 10^-5, cm_c/4 about 0.001,
cm_ac 0.001 to 0.0015. Angle of attack: about 0.05 to 0.09 deg.

## How it was made

1. **Pass A** (`R824_digitized_passA_all.csv` and the per-quantity `*_passA.csv` files): calibrated crops with
   symbol snapping.
2. **Pass B**, done blind to pass A (`tools/digitize_passB.py`):
   - Each circle centre was found by a robust least-squares (Kasa) circle fit from an eye-read seed.
   - For circles buried in symbol stacks, a ring search was used instead. It scores the minimum darkness over 16 sectors of a ring, so squares and diamonds fail at their corners.
   - Every pick was checked by eye on a contact sheet.
   - Frozen with a 4-point affine calibration as `report824_passB_digitized.csv` (commit 2a01607, sha256 `2600bc0b...`) before pass A was opened.
3. **Comparison** showed systematic A-B offsets on the 2412 plots only (cl +0.012, cd +1.1 x 10^-4,
   cm_ac +0.0046), about 4 to 5 px. The cause was the calibration, not the symbol reading:
   - The heavy axis lines that the 4-point calibration snapped to sit up to 5 px off the printed grid.
   - The printed grid is uneven, with 0.7 to 1.1 px rms local scatter.
4. **Pass B v2** (`report824_passB_v2_gridfit.csv`) keeps the same pixel centres but maps them with a robust quadratic fit to 400 to 700 measured printed grid lines per plot.
   - The fit uses no pass A data.
   - It removes every systematic offset: 2412 cl -0.0008, 2412 cd 0.0, 4412 cl +0.0004.
   - v2 was chosen after the comparison, so both versions are kept and reported.
5. Passes were paired one to one by an assignment on x. Pass A's own flagged stall point (2412, alpha 16.3,
   "ambiguous symbol") was left out of the pairing.
   - The one pass B point flagged low confidence (4412 cm_c/4 at alpha 15.3) is not in pass A, so it is excluded, by the rule fixed before pass A was opened.
   - Nine pass B points are kept as `B only`, among them five 4412 lift circles hidden in symbol stacks (alpha about -10, -6, 4, 6 and 14 deg).

Agreement after v2 (`report824_passAB_agreement.csv`, A-B rms): cl 0.005 to 0.007, cd 4 to 6 x 10^-5,
cm_c/4 0.002, cm_ac 0.002 to 0.003.

## Source-level consistency check

The aerodynamic-centre positions in the report's legend (2412: x 0.239, y 0.006; 4412: x 0.245, y -0.068)
link the two moment plots:
`cm_c/4 = cm_ac - (x_ac - 0.25) cn + y_ac ca`, with `cn = cl cos(a) + cd sin(a)`, `ca = cd cos(a) - cl sin(a)`.

Over alpha -6 to 10 deg, the residual `cm_c/4 - transferred cm_ac` is:

- **NACA 4412:** -0.0018 +/- 0.0009. Consistent.
- **NACA 2412:** +0.0081 +/- 0.0023. Both passes agree on each plot, so the report's two 2412 moment plots
  disagree with each other by about 0.008. Treat the 2412 moment reference as uncertain by about +/- 0.004 on top of the digitizing uncertainty.

Figure: `results/figures/report824_digitizing_passes.png`.
