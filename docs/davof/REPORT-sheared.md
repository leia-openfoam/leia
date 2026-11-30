# Static normals on the exact sheared interface; error histories of the transport runs (pre-registration, main session, 2026-11-30)

Measured before this (REPORT-locate-tables.md, 939af659): E_shape(LIN0)/E_shape(PLIC) on shear3D at N 64,
Co 0.5, is 0.96, 1.60, 1.42, 1.23 for the period T = 0.5, 1, 2, 3 (LIN1: 0.90, 1.45, 1.40, 1.23). The excess
over plicRDF exists at T = 1, where the interface is only moderately deformed, and the end-of-run normal
of LIN1 at T = 1 is more accurate than plicRDF's (0.0126 against 0.0228 in L1 |n - n_e|). The excess is
therefore acquired while the interface is not a sphere. Not known: whether the fit's normal is less
accurate than plicRDF's on the exact deformed interface (a property of the estimator), or only on the
transported alpha (a property of the loop).

The exact interface of the 3D shear flow at time t of a run with period T is the image of the initial
sphere under the steady flow u0 for the pseudo-time s = (T/pi) sin(pi t/T); the half-period state of
period T is s = T/pi. phi(x) = |X0(x) - c| - R with X0 the back-traced point; exact normal from the
gradient of phi; exact alpha by subdivision of the cells with phi.

S1. Static normals on exact alpha, states s = 0, 1/pi, 2/pi, 3/pi, N 32 and 64, serial. Rows plicRDF,
    ringArea, ringLinear at pass 1 and at its corrector fixed point (pass 20), start B. Norms L1 |n - n_e|,
    L1 1 - n.n_e, Linf |n - n_e| over the interface cells.
  PS1a: at s = 1/pi, N 64, ringLinear(fixed point)/plicRDF in L1 |n - n_e| lies between 0.2 and 1.0.
        Falsifier: above 1.0.
  PS1b: at N 64 this ratio rises with s over 0, 1/pi, 2/pi, 3/pi and exceeds 1 at s = 3/pi.
  PS1c: at s = 0 the numbers of the sphere test are reproduced within 5 % (plicRDF 1.229e-2, ringLinear
        fixed point 6.497e-4 at N 64).
  Reading rule, fixed now: ratio at least 1 at s = 1/pi: the estimator itself is the deficit on a
  non-spherical interface, and the next step is the estimator. Ratio at most 0.7 at s = 1/pi: the estimator
  is the more accurate one on the exact state, the deficit under transport is produced by the loop, and the
  next step is the fit's response to the errors of the transported alpha (S3). In between: both.

S2. Error histories of the runs of 2026-11-30 (N 64, Co 0.5; T = 1 and T = 3; rows PLIC, LIN0, LIN1):
    E_shape(t) against the exact alpha at t = T/4, T/2, 3T/4, T.
  PS2a: at T = 1, E_shape(LIN1)/E_shape(PLIC) is at least 1.3 already at t = T/2. Falsifier: at most 1.1
        (the excess then arises on the way back).
  PS2b: at T = 3 the ratio at t = T/2 is at least 1.15.

S3. The two estimators on transported alpha at t = T/2 (N 64, Co 0.5, T = 1 and T = 3): plicRDF and
    ringLinear (fixed point) evaluated statically on the alpha field of the PLIC run and on that of the LIN1
    run, against the exact normal of that time.
  PS3a: on the alpha of the PLIC run at T = 1, ringLinear/plicRDF in L1 |n - n_e| is at least 1.5 times
        the same ratio on the exact alpha of S1 (the fit responds more strongly to transported errors).
        Falsifier: at most 1.1 times.
  PS3b: on both transported fields at T = 1, plicRDF's normal is the more accurate (ratio above 1).

Static plicRDF has no previous-step normals to interpolate; this differs from plicRDF inside a run and is
recorded as a limitation. Thresholds and verdicts are the main session's.
