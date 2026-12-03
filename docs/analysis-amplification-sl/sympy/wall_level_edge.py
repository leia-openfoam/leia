#!/usr/bin/env python3
"""The semi-Lagrangian wall treatment at a change of refinement level along a wall.

ROUTE (b) of the supervisor, 2026-12-03: a stable treatment for the wall cell at a level edge.
MEASURED in the solver (2026-12-01, STATUS 11.47 S, config/slAmr/wallBandTranslation3D.yaml,
wallBandTensorTranslation3D.yaml): a refined region that touches an OUTFLOW wall has a level
edge on the wall, and the level set grows without bound there (false sign changes from
t = 0.608, about 3.4 times per step at the end); one level along the whole wall is stable.

THE MODEL (a finite update matrix, no Bloch periodicity across the level edge).
  Units: the coarse cell size is 1, the fine cell size 1/2 (2:1, hanging nodes as hexRef).
  x is normal to the wall. The wall is at x = -1/2; the coarse cell centres are x = 0..Kx-1,
  the fine cell centres x = -1/4 + k/2. Along y (and z in 3D) the model is PERIODIC: a coarse
  strip of Wc coarse cells and a fine strip of Wf coarse widths (2 Wf fine cells), both from
  the wall to the far end, so the period holds TWO level edges, normal to the wall, which
  meet the wall. In 3D z is periodic with Lz coarse cells, the strips span all z.
  The far end x = Kx - 1/2 is NOT a boundary: two more coarse widths of cells (the same level
  layout) carry EXACT data (zero perturbation, "inflow data far away"). They are not
  unknowns. A control on a mesh of one level with the same far end measures the floor of
  this choice.
  Unknowns: every cell value of the domain, and the value of every boundary face that the
  variant advects (the face state of a tensor wall cell).
  The velocity is uniform; the displacement per step is d = Co h_f e, with h_f = 1/2 the
  FINE cell size (the Courant number of the solver is that of the smallest cell, as in
  scheme_matrix_three_levels.py). e_x < 0 is outflow through the wall, e_x > 0 inflow.
  A cell takes the value of the interpolant of its ARRIVAL cell at x_c - d (the solver's
  rule, also when the departure point leaves the cell or the domain).

THE BASE FIT (read from cubicLatticeQuadraticWeightedLeastSquaresReconstruction.C, fitCell):
  the anchored weighted least-squares quadratic, weights 1/|s|^2, data from the cell-point-
  cell stencil: cells of the own level; one RESTRICTED datum per refined parent (the mean of
  its 2^d children, at the parent centre, its basis row plus 0.5 M_aa and M_ab with the
  second moment M = (h_f/2)^2 I of the children); GHOST data at the free positions of the
  own 3^d lattice that lie in a coarser stencil cell (the base fit of that coarser cell,
  computed first, level by level); boundary faces of the stencil (only for a cell that shares
  a point with the face, i.e. wall cells) with `stencilBoundaryFaces inflowOnly`, the setting
  of the measured runs: an outflow face is not data; an inflow or tangential face is data
  with the patch value (rigidMotionProfile: exact, zero perturbation). Solve: Jacobi scaling,
  Cholesky with the pivot test d <= 1e-10, rank ladder quadratic -> linear -> constant.

VARIANTS.
  P   PRODUCTION (cubicLatticeWallTensorReconstruction.C, buildWall): a wall cell whose 3^d
      tensor points all exist at its own size (cell centres of its size, wall faces of wall
      cells of its size) is a candidate; then candidates are PRUNED for up to 20 sweeps: a
      candidate that reads a face owned by a non-tensor cell is not a tensor cell. Tensor
      cells advect their face; every other wall cell uses the base fit (with inflowOnly).
      Read from the code: the pruning propagates one wall cell per sweep along the wall from
      each level edge, so up to 20 wall cells on each side of an edge (in 3D a band of that
      width around the edge line) lose the tensor treatment, not only the cells at the edge.
  B1  CANDIDATE route (b), rule "coarse first, interpolation from primary data": every wall
      cell is a tensor cell and owns an advected face value. A tensor point that does not
      exist at the cell's own size is VIRTUAL; its value at time n is:
        - for a COARSE wall cell (the point lies in the fine region): the tensor-product
          quadratic Lagrange interpolation over a 3^d block of FINE primary data at time n
          (fine cell centres; the fine wall-face values for the node x = -1/2). Per axis the
          three nodes are the three fine node coordinates nearest to the point (ties: the
          lower one); along x the node set is {-1/2 (face)} and the fine centres; along y
          only fine centres inside the fine strip. Uses no fit and no virtual value.
        - for a FINE wall cell (the point lies in a coarse wall cell C): the tensor
          interpolant of C, with C's virtual points from the rule above.
      Non-circular: coarse virtual points read primary fine data only; fine virtual points
      read the coarse interpolant only.
  B2  CANDIDATE route (b), the literal rule of the task, "virtual interior point from the
      least-squares fit of the cell that contains it":
        - COARSE wall cell, interior virtual point (x = 0 or 1): the mean of the base fits of
          the NON-wall fine cells whose closed box contains the point (a corner of 2^d fine
          cells), evaluated at the point. Boundary virtual point: as B1 (Lagrange over the
          fine face values along the wall).
        - FINE wall cell, interior virtual point: the base fit of the coarse cell that
          contains it (a coarse WALL cell); boundary virtual point: the tensor interpolant of
          that coarse wall cell (with the B2 virtual points).
  Controls (not criteria): U-T, a mesh of one level (coarse), all wall cells tensor;
  U-LS, a mesh of one level, all wall cells with the base fit and inflowOnly.

PRE-REGISTERED READ-OUT (written 2026-12-03 before the first run of this script).
  P1  Exactness: with psi a quadratic polynomial, one step of B1 and of B2 gives the exact
      translated value in every cell and every face, |error| <= 1e-12, for every direction
      and Co. (P is expected to FAIL this at an outflow wall: the base fit of a wall cell
      with dropped outflow faces falls to linear. Reported, not a criterion.)
  P2  B1: the spectral radius rho(A) <= 1 + 5e-3 (the interior 2:1 transition: 3.3e-3 in 2D,
      4.4e-3 in 3D) for every direction and every Co <= 1, except the inflow cases in which
      a departure point of a cell leaves the domain (flagged in the output).
      FALSIFIED if any other case of B1 has rho - 1 > 5e-3. Then rule B1 is not a stable
      wall treatment at a level edge.
      B2: the same criterion is reported. PREDICTION (HYPOTHESIS, written before the run):
      B2 FAILS P2 at an outflow wall, because the base fit of the coarse wall cell at the edge
      takes its x^2 coefficient only from the second moment of the restricted data (the
      cell values give x offsets 0 and 1 only), which amplifies noise by about 32.
  P3  P reproduces the measured instability: rho - 1 >= 1e-2 for at least one OUTFLOW
      direction with Co <= 1, with the eigenvector concentrated (more than half of |v|^2)
      in the wall cells within 2 coarse widths of a level edge. FALSIFIED if every outflow
      case of P has rho - 1 < 1e-2: then the model does not reproduce the solver, and no
      verdict on B is drawn from it.
  P4  Power bound, the worst case of B1 (largest rho) and of P: max over n <= 2000 of
      ||A^n||_2. For B1, if its largest rho - 1 <= 1e-12, P_max < 10. Reported for P.
  Controls: U-T rho - 1 <= 1e-3 everywhere except inflow cases with a departure point
      outside the domain (the slab result of wall_face_unknowns.py, faceUnknownsTensorI2).

RESULT OF THE FIRST RUN (2026-12-03, laptop, 2D, Kx 6, Wc 6, Wf 6, period 12; MEASURED; 33 s).
  growth = rho(A) - 1; "*" = a departure point of a cell leaves the domain (inflow).
  U-T   largest growth 4.6e-5 (inflow grazing, Co 0.1); tangential <= 1.8e-15; every outflow
        case decays. Exactness 4.4e-12 (inflow rows; see the note on round-off below).
  U-LS  largest growth 6.9e-4 (outflow grazing, Co 1); not exact at outflow (0.25: the linear
        fall-back of the wall cells, as in wall_face_unknowns.py).
  P     the pruning sweeps remove the tensor treatment from ALL 18 wall cells (6 sweeps; 4
        cells have a missing point). Largest growth with the departure point inside:
        +1.26e-2 at outflow grazing (e = (-0.05, 1)), Co 1, mode in the fine wall cell
        (-0.25, 6.75), 57 % of |v|^2 in the wall cells within 2 widths of an edge; outflow
        grazing Co 0.0164 / 0.1: +2.7e-4 / +7.6e-4; tangential +2.9e-3 at Co 1. Not exact at
        outflow (0.26).
  B1    largest growth +3.0e-3 (tangential, Co 1, mode in the INTERIOR coarse cell (3, 0) at
        the level edge: the interior 2:1 transition, 3.28e-3 in the symbol); every outflow
        case <= +3.2e-4 (grazing, Co 0.1). NOT EXACT at outflow (up to 0.11).
  B2    largest growth +3.4e-3 (tangential, Co 1); outflow <= +4.0e-4. Not exact at outflow.
  Inflow normal Co 1 (*): growth 1.14 to 1.15 in P, B1, B2 (the fine wall cell extrapolates
  beyond the face, as faceUnknownsTensorI at Co 1 in wall_face_unknowns.py).
  READING against the read-out:
    P1 FAILS for B1 and B2. Cause (found by the row check): the INTERIOR fine cells next to
       the edge, (0.25, 5.75) and (0.75, 5.75), take ghost data inside the coarse WALL cell
       (0, 5), from its base fit. That base fit is LINEAR at an outflow wall: its 5 data
       (cells (0,-1), (1,-1), (1,0), restricted (0,1), (1,1)) have an exactly singular
       basis matrix (rank 4, null vector (33/2, 1/2, -33, 1, 0)), so the Cholesky test
       drops it to linear. The defect is in the GHOST data of interior cells, not in the
       wall rule; production has it too.
    P2 HOLDS for B1 (+3.0e-3 <= 5e-3) and for B2 (+3.4e-3). The B2 PREDICTION is
       FALSIFIED: its premise (a quadratic base fit of the coarse edge cell from the second
       moment) is wrong in 2D, where that fit is linear.
    P3 HOLDS at the threshold, in one case only (+1.26e-2, outflow grazing, Co 1, 57 % near
       the edge). The 2D production growth is weak; the solver (3D) grew by about 3.4 per
       step. A 3D check is needed before the model is read as a reproduction.
  Note on round-off: the exactness error of U-T at inflow (3e-12 to 5e-12) is not a defect of
  a scheme. CORRECTED after the second run: its cause is the script, which rounded the
  position of the exact datum at the departure point of an inflow face to 12 decimals (an
  error of |grad q| 1e-12). From the third run the rounding is 14 decimals and the test
  quadratic is centred; U-T and B3 then have 9.2e-14 at inflow (the criterion is unchanged).

SECOND RUN, pre-registered after the first run and before its own run (2026-12-03):
  B3  B1, and a GHOST datum of the base fit whose coarse source cell is a wall cell takes the
      value of the TENSOR interpolant of that wall cell (B1 nodes) at the ghost position,
      not its base fit. Non-circular: the coarse wall interpolant reads primary fine data
      only (cells and faces, B1 rule); the fine base fits then read it; the fine wall cells
      read the coarse wall interpolant. In the C++ class: the ghost value calls evaluateRaw
      of the source (the tensor), not poly(stCoeff_).
  P5  B3 passes P1 (<= 1e-12) and P2 (<= 1 + 5e-3) for every case with the departure point
      inside the domain. FALSIFIED if either fails.
  Pnp (diagnostic, no criterion): P without the pruning sweeps (only the wall cells with a
      missing tensor point take the base fit), to see whether the sweeps matter.

RESULT OF THE SECOND RUN (2026-12-03, laptop, 2D, the same mesh, --powers; MEASURED; 45 s).
  B3  EXACT: 1.4e-14 at outflow and tangential flow; 9.2e-14 at inflow after the rounding
      correction (third run, inflow directions). Largest growth with the departure point
      inside: +2.98e-3 (tangential, Co 1), mode in the INTERIOR coarse cell (3, 5) at the
      level edge, 0 % near the wall: the interior 2:1 transition (3.28e-3 in the symbol).
      Outflow: largest +2.9e-4 (grazing, Co 0.1), +2.1e-4 at Co 0.0164; normal and oblique
      outflow decay at every Co. Inflow grazing +5.1e-4 (Co 0.1).
      P5 HOLDS: P1 (9.2e-14) and P2 (+2.98e-3 <= 5e-3).
      Power bound, worst case (tangential, Co 1): max ||A^n|| = 521 at n = 2000, against
      (1 + 2.98e-3)^2000 = 385: the growth of the interior transition mode, no extra
      algebraic growth (ratio 1.35).
  B1  the growth equals B3 to 3 digits (+2.99e-3), but not exact (0.11), as in the first run.
  P   as in the first run; power bound at outflow grazing Co 1: 1.4e11 at n = 2000 against
      (1 + 1.26e-2)^2000 = 7.1e10.
  Pnp 14 of 18 wall cells tensor (4 at the edges take the base fit; their faces are stale
      data for the neighbours): largest +4.4e-3 (tangential, Co 1); outflow grazing +4.2e-3
      at Co 1 against +1.26e-2 with the sweeps. Not exact (0.26).
  U-T power bound 1.34 (n = 146).
  READING (2D): the base fit at a wall cell next to a level edge is the defect, and its
  effect reaches the interior cells through their ghost data. B3 (every wall cell on its
  tensor interpolant, virtual points from primary fine data and from the coarse wall
  interpolant, and ghost data from a wall cell read from its interpolant) is exact and has
  no growth above the interior transition. The 2D production growth is weak (1.26e-2 in one
  case), so P3 holds at its threshold only.

THIRD RUN, 3D, pre-registered before its run (2026-12-04): the mesh Kx 4, Wc 4, Wf 4,
  Lz 4 (period 8 x 4; 576 cells, 80 wall cells, 24 of them with a missing tensor point), the
  ten directions DIRS3, the six Co. The criteria P1 to P5 apply unchanged (P2 and P5 with the
  same 5e-3; the 3D interior transition is 4.4e-3 in the symbol). P3 in 3D is the test of
  the model against the solver. Variants U-T, P, Pnp, B1, B2, B3; --powers.

RESULT OF THE THIRD RUN (2026-12-04, laptop, 3D, MEASURED; 3 min).
  growth = rho(A) - 1, the largest over the directions per variant, departure point inside:
    U-T   +7.9e-4 (outflow normal, Co 0.25); tangential <= 7.8e-15; exact 2.0e-14;
          power bound 10.7 at n = 2000 against (1 + 7.9e-4)^2000 = 4.9.
    P     +5.11e-3 (tangential +y, Co 1, interior coarse cell (1, 0, 2), 8 % near the wall
          at an edge). OUTFLOW: largest +1.22e-3 (grazing, Co 0.1), +7.9e-4 (oblique, Co 0.1).
          The pruning sweeps remove the tensor treatment from all 80 wall cells (4 sweeps).
          Not exact (0.23). Power bound 4.4e4 at n = 2000 against 2.7e4.
    Pnp   +8.43e-3 (tangential +y, Co 1, coarse WALL cell (0, 2, 2), 33 % near an edge).
    B1    +5.07e-3 (tangential +y, Co 1, interior); not exact (3.9e-2).
    B2    +5.91e-3 (tangential +y, Co 1); not exact (0.34).
    B3    +5.05e-3 (tangential +y, Co 1, INTERIOR coarse cell (2, 0, 0) at the level edge,
          0 % near the wall). Outflow: largest +2.68e-3 (oblique (-1 1 0), Co 0.25, 41 % near
          the wall at an edge), +1.80e-3 (the same, Co 0.1); normal outflow <= +4.5e-4.
          EXACT: 2.5e-14. Power bound 4.4e4 at n = 2000 against (1 + 5.05e-3)^2000 = 2.4e4.
    Inflow normal Co 1 (*): 1.12 to 1.15 in every variant (extrapolation beyond the face).
    No wall cell has a quadratic base fit at an outflow wall in 3D either.
  READING against the read-out:
    P1 HOLDS for B3 (2.5e-14); FAILS for B1 and B2 (the ghost defect of the second run).
    P2/P5 for B3: FAILS by the letter, +5.05e-3 > 5e-3 by 1 %, in the tangential case at
       Co 1 with the mode in an INTERIOR cell at the level edge (0 % near the wall). P, B1
       and B2 have the same mode at +5.11e-3, +5.07e-3, +5.91e-3; the uniform control has
       nothing in tangential flow (7.8e-15). The 3D symbol of the interior 2:1 transition
       reaches 5.2e-3 at Co 1 with buffer k = 3 (scheme_matrix_three_levels.py), so the
       threshold 5e-3 was set below the range of the interior value. This is a fault of the
       read-out, not a result for the wall; control I below tests the attribution.
    P3 FALSIFIED in 3D: every outflow case of P is below 1e-2 (largest +1.22e-3). With the
       2D result (+1.26e-2 in one case) the static model of a straight level edge normal to
       the wall DOES NOT reproduce the solver's growth (about 3.4 per step). By the
       pre-registered rule no verdict on route (b) as a fix of the measured event is drawn
       from this model. What the model does show: B3 is exact at a level edge on a wall,
       and its growth stays at the value of the interior transition (2D and 3D).

FOURTH RUN, pre-registered after the third run and before its own run (2026-12-04):
  I   CONTROL: B3 with every wall-cell value and every face value frozen (exact data, the
      rows are zero). It isolates the interior level edges of the same finite model.
      READ-OUT: if rho_I - 1 in the B3 worst case (3D, tangential +y, Co 1) is within 5 % of
      +5.05e-3, the B3 maximum is the interior transition, not the wall rule.
  SIZE CHECK (step 5 of the research loop): B3 and P in 3D on Kx 6, Wc 6, Wf 6, Lz 4, the
      directions outflow normal, outflow oblique +, tangential +y, every Co. READ-OUT: the
      B3 outflow maximum stays below 5e-3, and P stays below 1e-2 at outflow (the model
      size does not hide the solver's event).

RESULT OF THE FOURTH RUN (2026-12-04, laptop, 3D; MEASURED).
  I   tangential +y Co 1: +5.14e-3 (interior coarse cell (2, 0, 1)), against B3 +5.05e-3:
      within 2 %. The B3 maximum of the third run is the INTERIOR transition. HOLDS.
      Outflow oblique (-1 1 0): I +8.8e-4 (Co 0.1), -4.4e-4 (Co 0.25), against B3 +1.80e-3
      and +2.68e-3: the wall rule of B3 at a level edge adds up to +3.1e-3 at outflow.
  SIZE CHECK (Kx 6, Wc 6, Wf 6, Lz 4; 1296 cells, 120 wall cells; 38 s):
      B3 exact (4.6e-14); outflow largest +2.68e-3 (oblique, Co 0.25: the same value as on
      the small grid), normal outflow <= +3.2e-4; tangential +3.19e-3 (Co 1; the interior
      transition depends on the strip widths, see --scan of scheme_matrix_three_levels.py).
      P outflow largest +7.9e-4 (oblique, Co 0.1); P stays far below 1e-2. HOLDS.

VERDICT (2026-12-04).
  1. B3 is the rule of route (b) that this model supports: exact for a quadratic at a level
     edge on a wall (<= 9.2e-14 in 2D and 3D), and no growth at the wall above +3.1e-3
     (3D, outflow, Co 0.25; 2D <= +2.9e-4). Its largest growth in every run is the interior
     2:1 transition (control I). B1 and B2 are not exact: a ghost datum that an interior
     cell reads from a coarse WALL cell must come from that cell's tensor interpolant.
  2. The model does NOT reproduce the event of the solver (P3 FALSIFIED in 3D, at the
     threshold in 2D). So this analysis does not show that B3 removes that event. A static
     straight level edge normal to an outflow wall is not unstable with the production
     data either; the cause of the event is elsewhere (HYPOTHESES, not tested here): the
     changing mesh (a refined or merged wall cell gets its boundary state again from the
     boundary data, and psi is mapped), three levels at the wall (an incomplete parent puts
     its restricted datum off the lattice, which can make the fit of a coarse wall cell
     quadratic with a small pivot), or the corners and the edges parallel to the wall of a
     finite refined patch.
  3. Read from the code and confirmed by the model: the pruning sweeps of buildWall remove
     the tensor treatment from up to 20 wall cells on each side of a level edge (all wall
     cells of this model). In wallBandTensorTranslation3D the wall near an edge therefore
     ran the base fit, which explains why D1 there gave the same events as the unit-cube fit.

Usage: python3 wall_level_edge.py [--dim 2|3] [--variants U-T U-LS P Pnp B1 B2 B3 I] [--powers]
       [--Kx K --Wc W --Wf W --Lz L] [--dirs NAME ...] [--cos CO ...]
Runs of the record: 2D defaults (Kx 6, Wc 6, Wf 6); 3D --Kx 4 --Wc 4 --Wf 4 --Lz 4, and the
size check --Kx 6 --Wc 6 --Wf 6 --Lz 4.
"""
import argparse, itertools, sys, time
from collections import defaultdict
import numpy as np

EPS = 1e-9

# ---------------------------------------------------------------- functionals
# A functional is a dict: ('u', idx, shift) -> coef (an unknown, seen through the periodic
# image `shift`, a tuple of ints per tangential axis), or ('f', pos) -> coef (exact data at
# the unwrapped position pos: zero perturbation; the exact value in the exactness test).

def fadd(dst, src, coef=1.0, shift=None, L=None):
    if coef == 0.0:
        return dst
    for k, v in src.items():
        if shift is not None and any(shift):
            if k[0] == 'u':
                k = ('u', k[1], tuple(a + b for a, b in zip(k[2], shift)))
            else:
                p = np.array(k[1]); p[1:] += np.asarray(shift)*L
                k = ('f', tuple(np.round(p, 14)))
        dst[k] = dst.get(k, 0.0) + coef*v
    return dst

def fconst_at(pos):
    return {('f', tuple(np.round(np.asarray(pos, float), 14))): 1.0}

def lagrange(nodes, x):
    w = []
    for j, xj in enumerate(nodes):
        v = 1.0
        for m, xm in enumerate(nodes):
            if m != j:
                v *= (x - xm)/(xj - xm)
        w.append(v)
    return w

# ---------------------------------------------------------------- the mesh

class Mesh:
    def __init__(self, dim, Kx, Wc, Wf, Lz, nfrz=2):
        self.dim, self.Kx = dim, Kx
        self.Wc, self.Wf = Wc, Wf
        self.L = np.array([Wc + Wf] + ([Lz] if dim == 3 else []), float)
        cells = []
        zc = list(range(Lz)) if dim == 3 else [None]
        zf = [-0.25 + 0.5*k for k in range(2*Lz)] if dim == 3 else [None]
        for i in range(Kx + nfrz):
            for j in range(Wc):
                for z in zc:
                    cells.append(((i, j) + ((z,) if dim == 3 else ()), 1.0))
        for i in range(2*(Kx + nfrz)):
            for j in range(2*Wf):
                for z in zf:
                    x = -0.25 + 0.5*i; y = Wc - 0.25 + 0.5*j
                    cells.append(((x, y) + ((z,) if dim == 3 else ()), 0.5))
        # domain cells first
        cells.sort(key=lambda c: (c[0][0] >= Kx - 0.5, ))
        self.X = np.array([c[0] for c in cells], float)
        self.h = np.array([c[1] for c in cells], float)
        self.level = (self.h < 0.75).astype(int)
        self.dom = self.X[:, 0] < Kx - 0.5
        self.Nd = int(self.dom.sum())
        assert self.dom[:self.Nd].all() and not self.dom[self.Nd:].any()
        self.wall = self.dom & (np.abs(self.X[:, 0] - self.h/2 + 0.5) < EPS)
        self.cellAt = {}
        for c in range(len(self.X)):
            self.cellAt[(self.key(self.X[c]), self.h[c])] = c
        # faces: one per wall cell (all of them; a variant decides which are unknowns)
        self.walls = [c for c in range(self.Nd) if self.wall[c]]
        self.faceOf = {}
        self.faceAt = {}
        self.Fpos = []
        for k, c in enumerate(self.walls):
            p = self.X[c].copy(); p[0] = -0.5
            self.faceOf[c] = self.Nd + k
            self.faceAt[(self.key(p), self.h[c])] = self.Nd + k
            self.Fpos.append(p)
        self.Fpos = np.array(self.Fpos)
        self.N = self.Nd + len(self.walls)
        self.pos = np.vstack([self.X[:self.Nd], self.Fpos])
        self.parent = np.round(self.X)          # fine centres are never at a tie
        self.children = defaultdict(list)
        for c in range(len(self.X)):
            if self.level[c] == 1:
                self.children[self.key(self.parent[c])].append(c)
        self._nbrs()

    def key(self, p):
        return tuple(int(round(4*v)) for v in p)

    def canon(self, p):
        """Canonical position and image shift of an unwrapped position."""
        p = np.array(p, float); s = []
        for a in range(1, self.dim):
            k = int(np.floor((p[a] + 0.5)/self.L[a - 1] + 1e-12))
            p[a] -= k*self.L[a - 1]; s.append(k)
        return p, tuple(s)

    def cell_at(self, p, h):
        q, s = self.canon(p)
        c = self.cellAt.get((self.key(q), h))
        return c, s

    def val_cell(self, p, h):
        """Functional of the value of the cell of size h centred at the unwrapped p."""
        c, s = self.cell_at(p, h)
        if c is None:
            return None
        if c < self.Nd:
            return {('u', c, s): 1.0}
        return fconst_at(p)

    def val_face(self, p, h):
        q, s = self.canon(p)
        f = self.faceAt.get((self.key(q), h))
        if f is None:
            return None
        return {('u', f, s): 1.0}

    def _nbrs(self):
        """Cell-point-cell stencil: every cell whose closed box shares a point with the cell,
        through every periodic image; and the wall faces that share a point with it."""
        d = self.dim
        shifts = list(itertools.product((-1, 0, 1), repeat=d - 1))
        self.nb = []
        self.nbF = []
        for c in range(len(self.X)):
            lst = []
            for s in shifts:
                off = np.zeros(d); off[1:] = np.asarray(s)*self.L
                rel = self.X + off - self.X[c]
                lim = (self.h + self.h[c])/2 + EPS
                ok = np.all(np.abs(rel) <= lim[:, None], axis=1)
                ok[c] = ok[c] and any(s)
                for j in np.nonzero(ok)[0]:
                    lst.append((int(j), s, rel[j]))
            self.nb.append(lst)
            fl = []
            if self.dom[c] and self.wall[c]:
                for s in shifts:
                    off = np.zeros(d); off[1:] = np.asarray(s)*self.L
                    rel = self.Fpos + off - self.X[c]
                    hf = self.h[self.walls]
                    lim = (hf + self.h[c])/2 + EPS
                    ok = np.all(np.abs(rel[:, 1:]) <= lim[:, None], axis=1)
                    for k in np.nonzero(ok)[0]:
                        fl.append((self.walls[k], s, rel[k]))
            self.nbF.append(fl)

# ---------------------------------------------------------------- the base fit

def basis(dim, s):
    s = np.atleast_2d(np.asarray(s, float))
    cols = [s[:, a] for a in range(dim)] + [0.5*s[:, a]**2 for a in range(dim)]
    cols += [s[:, a]*s[:, b] for a in range(dim) for b in range(a + 1, dim)]
    return np.stack(cols, axis=1)

def chol_ok(M):
    """The Cholesky test of the code: Jacobi scaling, pivot <= 1e-10 fails."""
    n = len(M)
    dg = np.diag(M)
    if np.any(dg <= 1e-300):
        return False
    s = 1/np.sqrt(dg); A = M*s[:, None]*s[None, :]
    Lm = np.zeros_like(A)
    for j in range(n):
        dd = A[j, j] - np.dot(Lm[j, :j], Lm[j, :j])
        if dd <= 1e-10:
            return False
        Lm[j, j] = np.sqrt(dd)
        for i in range(j + 1, n):
            Lm[i, j] = (A[i, j] - np.dot(Lm[i, :j], Lm[j, :j]))/Lm[j, j]
    return True

class BaseFit:
    """The base fits of every domain cell for one kind of the wall (outflow, inflow,
    tangential: it decides which wall faces are data). ghost_hook(j, disp): the functional
    of a ghost datum read from coarse cell j at the displacement disp from its centre, or
    None for the base fit of j (variant B3)."""
    def __init__(self, mesh, wallkind, ghost_hook=None):
        self.m = m = mesh
        self.kind = wallkind
        self.ghost_hook = ghost_hook
        d = m.dim
        self.nc = 2*d + d*(d - 1)//2
        self.t = {}
        self.order = {}
        self.ghosts = defaultdict(list)     # fine cell -> coarse source cells of its ghosts
        for L in (0, 1):
            for c in range(m.Nd):
                if m.level[c] == L:
                    self._fit(c)

    def psi(self, c):
        return {('u', c, (0,)*(self.m.dim - 1)): 1.0}

    def poly(self, c, disp):
        """Functional of the base fit of domain cell c at the displacement disp."""
        out = dict(self.psi(c))
        b = basis(self.m.dim, disp)[0]
        for k in range(self.nc):
            fadd(out, self.t[c][k], b[k])
        return out

    def _fit(self, c):
        m = self.m; d = m.dim; h = m.h[c]
        X, V, Mrow = [], [], []
        coarse = []
        seenP = set()
        for j, s, rel in m.nb[c]:
            if m.level[j] == m.level[c]:
                X.append(rel); V.append(m.val_cell(m.X[c] + rel, m.h[j])); Mrow.append(None)
            elif m.level[j] > m.level[c]:
                pc = m.parent[j] + np.concatenate([[0], np.asarray(s)*m.L]) - m.X[c]
                kk = tuple(np.round(pc, 9))
                if kk in seenP:
                    continue
                seenP.add(kk)
                v = {}
                kids = m.children[m.key(m.parent[j])]
                for ch in kids:
                    fadd(v, m.val_cell(m.X[c] + pc + (m.X[ch] - m.parent[j]), m.h[ch]), 1.0/len(kids))
                X.append(pc); V.append(v); Mrow.append((m.h[j]/2)**2)
            else:
                coarse.append((j, s, rel))
        if self.kind != 'outflow':
            for owner, s, rel in m.nbF[c]:
                X.append(rel); V.append(fconst_at(m.X[c] + rel)); Mrow.append(None)
        if coarse:
            for off in itertools.product((-1, 0, 1), repeat=d):
                if not any(off):
                    continue
                q = np.asarray(off, float)*h
                if any(np.sum((x - q)**2) < 0.09*h*h for x in X):
                    continue
                src = None
                for j, s, rel in coarse:
                    if np.all(np.abs(q - rel) < m.h[j]/2 - 1e-12):
                        src = (j, s, rel); break
                if src is None:
                    continue
                j, s, rel = src
                if j < m.Nd:
                    gh = self.ghost_hook(j, q - rel) if self.ghost_hook else None
                    g = fadd({}, gh if gh is not None else self.poly(j, q - rel), 1.0, s, m.L)
                    self.ghosts[c].append(j)
                else:
                    g = fconst_at(m.X[c] + q)
                X.append(q); V.append(g); Mrow.append(None)
        X = np.array(X)
        B = basis(d, X)
        for i, mm in enumerate(Mrow):
            if mm is not None:
                B[i, d:2*d] += 0.5*mm          # 0.5 M_aa; M_ab = 0 for a complete parent
        w2 = 1.0/np.maximum(np.sum(X**2, axis=1), 1e-300)
        t = [dict() for _ in range(self.nc)]
        order = 0
        for n in (self.nc, d):
            Bn = B[:, :n]
            M = (Bn*w2[:, None]).T @ Bn
            if len(X) >= n and chol_ok(M):
                G = np.linalg.solve(M, (Bn*w2[:, None]).T)
                psi_c = self.psi(c)
                for k in range(n):
                    for i in range(len(X)):
                        if G[k, i] != 0.0:
                            fadd(t[k], V[i], G[k, i])
                            fadd(t[k], psi_c, -G[k, i])
                order = 2 if n == self.nc else 1
                break
        self.t[c] = t
        self.order[c] = order

# ---------------------------------------------------------------- tensor interpolants

def xnodes():
    return (-0.5, 0.0, 1.0)

class Tensor:
    """Node functionals of the tensor wall cells of one variant."""
    def __init__(self, mesh, variant, base):
        self.m = m = mesh; self.variant = variant; self.base = base
        d = m.dim
        self.offs = list(itertools.product(range(3), *([(-1, 0, 1)]*(d - 1))))
        self.nodes = {}
        self.missing = {}
        for c in m.walls:
            miss = []
            for o in self.offs:
                if self._primary(c, o) is None:
                    miss.append(o)
            self.missing[c] = miss
        if variant in ('P', 'Pnp'):
            cand = {c: not self.missing[c] for c in m.walls}
            tens = dict(cand)
            self.sweeps = 0
            for it in range(20 if variant == 'P' else 0):
                pr = []
                for c in m.walls:
                    if not tens[c]:
                        continue
                    for o in self.offs:
                        if o[0] == 0:
                            p = m.X[c] + self._rel(c, o)
                            q, s = m.canon(p)
                            f = m.faceAt[(m.key(q), m.h[c])]
                            if not tens[m.walls[f - m.Nd]]:
                                pr.append(c); break
                for c in pr:
                    tens[c] = False
                self.sweeps = it + 1
                if not pr:
                    break
            self.tensor = tens
        elif variant == 'U-LS':
            self.tensor = {c: False for c in m.walls}
        else:
            self.tensor = {c: True for c in m.walls}
        # coarse cells first (a fine cell's virtual point reads a coarse interpolant)
        for c in sorted(m.walls, key=lambda c: m.level[c]):
            if self.tensor[c]:
                self.nodes[c] = [self._node(c, o) for o in self.offs]

    def _rel(self, c, o):
        h = self.m.h[c]
        r = np.zeros(self.m.dim)
        r[0] = xnodes()[o[0]]*h
        for a in range(1, self.m.dim):
            r[a] = o[a]*h
        return r

    def _primary(self, c, o):
        m = self.m; p = m.X[c] + self._rel(c, o)
        if o[0] == 0:
            return m.val_face(p, m.h[c])
        return m.val_cell(p, m.h[c])

    def _node(self, c, o):
        v = self._primary(c, o)
        if v is not None:
            if self.variant in ('P', 'Pnp') and o[0] == 0:
                q, s = self.m.canon(self.m.X[c] + self._rel(c, o))
                f = self.m.faceAt[(self.m.key(q), self.m.h[c])]
                if not self.tensor[self.m.walls[f - self.m.Nd]]:
                    return fconst_at(self.m.X[c] + self._rel(c, o))   # stale: no feedback
            return v
        assert self.variant in ('B1', 'B2'), (self.variant, c, o)
        m = self.m; p = m.X[c] + self._rel(c, o)
        if m.level[c] == 0:
            if self.variant == 'B2' and o[0] != 0:
                return self._mean_fine_fits(p)
            return self._fine_lagrange(p)
        # fine wall cell: the coarse wall cell that contains p
        C, s = m.cell_at(np.round(p), 1.0)
        assert C is not None and m.wall[C], (c, o, p)
        Cx = m.X[C] + np.concatenate([[0], np.asarray(s)*m.L])
        if self.variant == 'B2' and o[0] != 0:
            return fadd({}, self.base.poly(C, p - Cx), 1.0, s, m.L)
        return fadd({}, self.value(C, (p - Cx)/m.h[C]), 1.0, s, m.L)

    def _fine_lagrange(self, p):
        """Tensor Lagrange interpolation over fine primary data around p (B1)."""
        m = self.m; d = m.dim
        axes = []
        for a in range(d):
            if a == 0:
                cand = [-0.5] + [-0.25 + 0.5*k for k in range(2*(m.Kx + 2))]
            elif a == 1:
                base = np.floor(p[1]/m.L[0])*m.L[0]
                cand = [base + k*m.L[0] + m.Wc - 0.25 + 0.5*j for k in (-1, 0, 1) for j in range(2*m.Wf)]
            else:
                cand = [np.floor(p[2]) - 2.25 + 0.5*k for k in range(10)]
            cand = sorted(cand, key=lambda x: (abs(x - p[a]) + 1e-9*x))
            axes.append(sorted(cand[:3]))
        out = {}
        W = [lagrange(nd, p[a]) for a, nd in enumerate(axes)]
        for idx in itertools.product(range(3), repeat=d):
            w = np.prod([W[a][idx[a]] for a in range(d)])
            q = np.array([axes[a][idx[a]] for a in range(d)])
            if abs(q[0] + 0.5) < EPS:
                qq = q.copy(); qq[0] = -0.5
                v = m.val_face(qq, 0.5)
            else:
                v = m.val_cell(q, 0.5)
            assert v is not None, (p, q)
            fadd(out, v, w)
        return out

    def _mean_fine_fits(self, p):
        """Mean of the base fits of the non-wall fine cells whose closed box contains p (B2)."""
        m = self.m; d = m.dim
        out = {}; cs = []
        for corner in itertools.product((-0.25, 0.25), repeat=d):
            q = p + np.asarray(corner)
            c, s = m.cell_at(q, 0.5)
            assert c is not None
            if c < m.Nd and m.wall[c]:
                continue
            cs.append((c, s, q))
        for c, s, q in cs:
            if c < m.Nd:
                fadd(out, fadd({}, self.base.poly(c, p - q), 1.0, s, m.L), 1.0/len(cs))
            else:
                fadd(out, fconst_at(p), 1.0/len(cs))
        return out

    def value(self, c, xi):
        """Functional of the tensor interpolant of wall cell c at xi (cell sizes)."""
        d = self.m.dim
        W = [lagrange(xnodes(), xi[0])] + [lagrange((-1, 0, 1), xi[a]) for a in range(1, d)]
        out = {}
        for k, o in enumerate(self.offs):
            w = W[0][o[0]]*np.prod([W[a][o[a] + 1] for a in range(1, d)])
            fadd(out, self.nodes[c][k], w)
        return out

# ---------------------------------------------------------------- the step matrix

def wallkind(dvec):
    if dvec[0] < -1e-14: return 'outflow'
    if dvec[0] > 1e-14: return 'inflow'
    return 'tangential'

class Model:
    def __init__(self, mesh):
        self.m = mesh
        self.base = {}
        self.tens = {}

    def get(self, variant, kind):
        if variant == 'I':
            return self.get('B3', kind)
        if variant == 'B3':
            if ('B3', kind) not in self.tens:
                m = self.m
                T = Tensor(m, 'B1', None)        # B1 nodes need no base fit
                def hook(j, disp):
                    if m.wall[j] and T.tensor.get(j) and j in T.nodes:
                        return T.value(j, disp/m.h[j])
                    return None
                self.base[('B3', kind)] = BaseFit(m, kind, hook)
                self.tens[('B3', kind)] = T
            return self.base[('B3', kind)], self.tens[('B3', kind)]
        if kind not in self.base:
            self.base[kind] = BaseFit(self.m, kind)
        if (variant, kind) not in self.tens:
            v = {'U-T': 'B1'}.get(variant, variant)
            self.tens[(variant, kind)] = Tensor(self.m, v, self.base[kind])
        return self.base[kind], self.tens[(variant, kind)]

    def rows(self, variant, dvec):
        m = self.m
        kind = wallkind(dvec)
        base, T = self.get(variant, kind)
        rows, targets, outside = [], [], False
        for c in range(m.Nd):
            if variant == 'I' and m.wall[c]:
                rows.append({}); targets.append(None); continue
            if m.wall[c] and T.tensor[c]:
                rows.append(T.value(c, -dvec/m.h[c]))
            else:
                rows.append(base.poly(c, -dvec))
            targets.append(m.X[c] - dvec)
            if m.X[c][0] - dvec[0] < -0.5 - EPS:
                outside = True
        active = list(range(m.Nd))
        for c in m.walls:
            if not T.tensor[c] or variant == 'I':
                continue
            f = m.faceOf[c]; active.append(f)
            xi = np.zeros(m.dim); xi[0] = -0.5
            xi = xi - dvec/m.h[c]
            if xi[0] < -0.5 - 1e-9:
                rows.append(fconst_at(m.pos[f] - dvec))     # inflow: the boundary condition
            else:
                rows.append(T.value(c, xi))
            targets.append(m.pos[f] - dvec)
        return rows, targets, active, outside

    def matrix(self, rows, active, frozen_ok=False):
        col = {k: i for i, k in enumerate(active)}
        A = np.zeros((len(active), len(active)))
        for i, r in enumerate(rows):
            for k, v in r.items():
                if k[0] == 'u':
                    j = col.get(k[1])
                    if j is None:
                        assert frozen_ok, k      # control I: a frozen face value
                        continue
                    A[i, j] += v
        return A

    def exactness(self, rows, targets, active):
        m = self.m
        rng = np.random.default_rng(7)
        d = m.dim
        a0, a1 = rng.normal(), rng.normal(size=d)
        a2 = rng.normal(size=(d, d)); a2 = a2 + a2.T
        x0 = np.concatenate([[m.Kx/2], m.L/2])          # centred (from the second run)
        q = lambda p: a0 + a1 @ (p - x0) + 0.5*(p - x0) @ a2 @ (p - x0)
        err = 0.0
        for r, tg in zip(rows, targets):
            if tg is None:
                continue                 # control I: a frozen wall row
            v = 0.0
            for k, w in r.items():
                if k[0] == 'u':
                    p = m.pos[k[1]].copy(); p[1:] += np.asarray(k[2])*m.L
                else:
                    p = np.asarray(k[1])
                v += w*q(p)
            err = max(err, abs(v - q(np.asarray(tg))))
        return err

# ---------------------------------------------------------------- read-out

def edge_fraction(m, active, v):
    """Fraction of |v|^2 in the wall cells (and their faces) within 2 coarse widths of a
    level edge, and the location of the largest entry."""
    edges = [m.Wc - 0.5, -0.5, m.L[0] - 0.5]
    a = np.abs(v)**2; a /= a.sum()
    near = 0.0
    for i, k in enumerate(active):
        p = m.pos[k]
        is_wall = k >= m.Nd or m.wall[k]
        if is_wall and min(abs(p[1] - e) for e in edges) <= 2.0 + EPS:
            near += a[i]
    i = int(np.argmax(a)); k = active[i]
    what = 'face' if k >= m.Nd else ('cell h=%g' % (m.h[k]))
    return near, f"{what} at ({', '.join('%g' % x for x in m.pos[k])})"

def power_bound(A, N=2000):
    P = np.eye(len(A)); best, nbest = 1.0, 0
    for n in range(1, N + 1):
        P = A @ P
        if n <= 200 or n % 10 == 0:
            nn = np.linalg.norm(P, 2)
            if nn > best:
                best, nbest = nn, n
    return best, nbest

DIRS2 = {"outflow normal": (-1, 0), "outflow oblique +": (-1, 1), "outflow oblique -": (-1, -1),
         "outflow (-1 0.5)": (-1, 0.5), "outflow grazing": (-0.05, 1),
         "tangential +y": (0, 1), "tangential -y": (0, -1),
         "inflow grazing": (0.05, 1), "inflow oblique": (1, 1), "inflow normal": (1, 0)}
DIRS3 = {"outflow normal": (-1, 0, 0), "outflow oblique +": (-1, 1, 0), "outflow (-1 1 1)": (-1, 1, 1),
         "outflow (-1 -1 0.5)": (-1, -1, 0.5), "outflow grazing": (-0.05, 1, 0.3),
         "tangential +y": (0, 1, 0), "tangential (0 1 1)": (0, 1, 1), "tangential z": (0, 0, 1),
         "inflow oblique": (1, 1, 0), "inflow normal": (1, 0, 0)}
COS = (0.0164, 0.1, 0.25, 0.5, 0.75, 1.0)

def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--dim", type=int, default=2)
    ap.add_argument("--variants", nargs="+", default=["U-T", "U-LS", "P", "Pnp", "B1", "B2", "B3", "I"])
    ap.add_argument("--Kx", type=int, default=6); ap.add_argument("--Wc", type=int, default=6)
    ap.add_argument("--Wf", type=int, default=6); ap.add_argument("--Lz", type=int, default=4)
    ap.add_argument("--powers", action="store_true")
    ap.add_argument("--cos", type=float, nargs="+")
    ap.add_argument("--dirs", nargs="+")
    a = ap.parse_args()
    dirs = DIRS2 if a.dim == 2 else DIRS3
    if a.dirs:
        dirs = {k: v for k, v in dirs.items() if k in a.dirs}
    cos = a.cos or COS
    meshes = {}
    summary = {}
    for var in a.variants:
        uni = var.startswith('U-')
        key = 'uni' if uni else 'edge'
        if key not in meshes:
            t0 = time.time()
            meshes[key] = Model(Mesh(a.dim, a.Kx, a.Wc + a.Wf, 0, a.Lz) if uni
                                else Mesh(a.dim, a.Kx, a.Wc, a.Wf, a.Lz))
            mm = meshes[key].m
            print(f"# mesh {key}: dim {a.dim}, Kx {a.Kx}, period {mm.L}, {mm.Nd} cells, "
                  f"{len(mm.walls)} wall cells ({time.time() - t0:.1f} s)", flush=True)
        M = meshes[key]
        print(f"\n=== {var}", flush=True)
        worst = (-np.inf, None)
        for name, e in dirs.items():
            e = np.asarray(e, float); e /= np.linalg.norm(e)
            line = []
            for Co in cos:
                dvec = Co*0.5*e
                rows, tg, act, outside = M.rows(var, dvec)
                A = M.matrix(rows, act, var == 'I')
                ex = M.exactness(rows, tg, act)
                lam, V = np.linalg.eig(A)
                i = int(np.argmax(np.abs(lam))); g = abs(lam[i]) - 1
                near, where = edge_fraction(M.m, act, V[:, i])
                summary[(var, name, Co)] = (g, ex, outside, near, where)
                if not outside and g > worst[0]:
                    worst = (g, (name, Co, A))
                line.append(f"Co {Co:g}: {g:+.2e}{'*' if outside else ''} ex {ex:.0e} near {near:.2f}")
            print(f"  {name:20s} " + "  ".join(line), flush=True)
        if var in ('P', 'Pnp', 'B1', 'B3', 'U-T'):
            _, T = M.get(var, 'outflow')
            nt = sum(T.tensor.values()); nm = sum(1 for c in T.missing if T.missing[c])
            print(f"  wall cells {len(T.tensor)}, tensor {nt}, with a missing tensor point {nm}"
                  + (f", pruning sweeps {T.sweeps}" if var == 'P' else ""))
        bo = M.base.get('outflow')
        if bo is not None:
            wl = [c for c in M.m.walls]
            q2 = [c for c in wl if bo.order[c] == 2]
            print(f"  base fit, outflow: wall cells with a QUADRATIC fit: "
                  + ", ".join(f"({', '.join('%g' % x for x in M.m.X[c])}) h {M.m.h[c]:g}" for c in q2[:12])
                  + (f" ... ({len(q2)})" if len(q2) > 12 else f" ({len(q2)})"))
        g, info = worst
        if info is not None:
            name, Co, A = info
            print(f"  WORST (departure inside the domain): {g:+.3e} at {name}, Co {Co:g}; "
                  f"mode: {summary[(var, name, Co)][4]}, fraction near an edge "
                  f"{summary[(var, name, Co)][3]:.2f}", flush=True)
            if a.powers:
                t0 = time.time(); pm, n = power_bound(A)
                print(f"  POWER BOUND worst case: max ||A^n||_2 (n <= 2000) = {pm:.4e} at n = {n}; "
                      f"(1 + growth)^2000 = {(1 + g)**2000:.3e} ({time.time() - t0:.0f} s)", flush=True)
        exmax = max(v[1] for k, v in summary.items() if k[0] == var)
        print(f"  largest exactness error {exmax:.2e}")
    return 0

if __name__ == "__main__":
    sys.exit(main())
