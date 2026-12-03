# Wall cell at a level edge: update-matrix spectrum (route (b), 2026-12-03/04)

Script: `docs/analysis-amplification-sl/sympy/wall_level_edge.py`. The docstring holds the model, the pre-registered read-out, and every RESULT block.

## Model
- Finite update matrix, no Bloch waves across the level edge. Coarse size 1, fine size 1/2 (2:1, hanging nodes). Wall at x = -1/2.
- Along y (and z in 3D) the model is periodic: one coarse strip and one fine strip from the wall to the far end. So two level edges meet the wall at a right angle.
- The far end carries exact data (two frozen coarse layers). A uniform mesh with the same far end is the control.
- Unknowns: all cell values, and the face values that a variant advects. Uniform velocity, d = Co h_fine e, Co in 0.0164 to 1. Ten directions: outflow, tangential, inflow.
- The base fit copies `fitCell`: restricted data with the second moment, ghost data from the coarse fit, `inflowOnly` faces, and the Cholesky test 1e-10.
- The production variant P copies `buildWall`, including the pruning sweeps.
- Mesh sizes: 2D 180 cells. 3D 576 cells, and 1296 cells for the size check.

## Variants
- **P**: the production class.
- **B1**: every wall cell uses its tensor interpolant. A missing point of a coarse wall cell comes from a tensor Lagrange interpolation over fine primary data (cells and wall faces). A missing point of a fine wall cell comes from the interpolant of the coarse wall cell.
- **B2**: a missing interior point comes from the least-squares fit of the cell that contains it.
- **B3**: B1, and a ghost datum that an interior cell reads from a coarse wall cell comes from the tensor interpolant of that cell.
- **Controls**: U-T (one level, tensor), U-LS (one level, base fit), I (B3 with the wall rows frozen: the interior edge only).

## Pre-registered read-out
- P1: B exact for a quadratic (<= 1e-12).
- P2: rho(A) - 1 <= 5e-3 for B, except at inflow with a departure point outside the domain.
- P3: P has growth >= 1e-2 at an outflow wall, at the edge (it reproduces the solver).
- P4: the power bound of the worst case.
- B3 (P5), I, and the size check were each pre-registered before their own run.

## Results (MEASURED, growth = rho(A) - 1)
| variant | exact | worst growth (case) | worst at outflow |
|---|---|---|---|
| U-T 3D | 2.0e-14 | +7.9e-4 (outflow normal, Co 0.25) | +7.9e-4 |
| P 2D / 3D | no (0.26 / 0.23) | +1.26e-2 (2D outflow grazing, Co 1) / +5.11e-3 (3D tangential, interior) | +1.26e-2 / +1.22e-3 |
| B1, B2 3D | no (3.9e-2, 0.34) | +5.07e-3, +5.91e-3 (tangential, interior) | +2.7e-3 |
| B3 2D / 3D | 9.2e-14 / 2.5e-14 | +2.98e-3 / +5.05e-3 (tangential Co 1, interior cell at the edge) | +2.9e-4 / +2.68e-3 (oblique, Co 0.25) |
| I 3D | 2.0e-14 | +5.14e-3 (the same case as B3) | -4.4e-4 at Co 0.25 |
| B3 3D, larger grid | 4.6e-14 | +3.19e-3 | +2.68e-3 (the same) |

- P1 holds for B3 only. B1 and B2 fail because the base fit of a coarse wall cell at an outflow wall is LINEAR. Its data have an exactly singular basis matrix in 2D (rank 4 of 5). Interior fine cells next to the edge take ghost data from that fit.
- P2 fails for B3 in 3D by the letter (+5.05e-3), but control I gives +5.14e-3: that mode is the interior 2:1 transition, not the wall. The wall rule of B3 adds at most +3.1e-3 at outflow.
- P3 is FALSIFIED in 3D (P at outflow <= +1.22e-3) and holds only at its threshold in 2D. **The model does not reproduce the event of the solver.** So this analysis does not show that B3 removes that event.
- P4: the B3 worst case has a power bound of 4.4e4 at n = 2000, against (1 + g)^2000 = 2.4e4. This is exponential growth of the interior mode, with no extra algebraic growth.
- Read from the code and confirmed: the pruning sweeps of `buildWall` remove the tensor treatment from up to 20 wall cells on each side of an edge (in the model, from all wall cells). This explains why `wallBandTensorTranslation3D` gave the same events as the unit-cube fit.

## What the C++ class needs for B3
1. Order per step:
   1. Compute the coarse wall interpolants at an edge from fine primary data.
   2. Compute the fine base fits, with ghosts from a coarse wall cell read through its interpolant (`evaluateRaw`, not `poly(stCoeff_)`).
   3. Compute the fine wall interpolants from the coarse wall interpolant.
2. A coarse wall cell at an edge reads fine cell values and fine face values up to 1.25 coarse widths beyond its face. These are outside its cell-point-cell stencil (24 values in 2D, 720 in 3D in the model). It needs a wider stencil or a two-stage exchange: a fine cell computes the value, and a field carries it.
3. The 27 node values of a coarse wall cell (`tVal_`) must be exchanged, so that a fine cell on another rank can read the interpolant. Every exchange goes through the stencil map and works across processor boundaries.
4. All wall cells must keep their face state: no pruning at an edge.

## Open
- The cause of the event in the solver. Not tested here (HYPOTHESES):
  - the changing mesh: the boundary state is set again after a refinement, and psi is mapped;
  - three levels at the wall: an incomplete parent puts its restricted datum off the lattice, which can give a coarse wall cell a quadratic fit with a small pivot;
  - the corners and the edges parallel to the wall of a finite refined patch.
- The cheapest discriminator: a solver run on a STATIC adapted mesh with a level edge on the outflow wall.
- The model has one 2:1 edge only, a uniform velocity, and cubic cells.
