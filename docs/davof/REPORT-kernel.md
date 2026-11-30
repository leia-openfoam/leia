# Distance weights in the ring linear fit: is its error at kappa h above 0.15 a bias of the stencil width? (pre-registration, main session, 2026-11-30)

Measured (REPORT-sheared-tables.md): on the exact sheared interface at N 64 the ring linear fit has 0.75 of
plicRDF's normal error in the cells with kappa h < 0.15 and 1.16 to 1.26 between 0.15 and 0.6; plicRDF's
error follows 0.12 kappa h. Hypothesis: the fit's error there is the bias of a linear model over a ring of
three cells width, proportional to the second moment of the stencil.

Test: the same fit with every ring member's weight |m_j| multiplied by exp(-(d_j/(w L_k))^2), d_j the
distance of the member's PLIC centroid from the cell's own PLIC centroid, L_k = V_k^(1/3), w = 1.5, 1.0,
0.75; key off = the fit as it is. Static, exact alpha of the sheared sphere, s = 0, 1/pi, 2/pi, 3/pi,
N 32 and 64, corrector fixed point (pass 20) from start B; norm L1 |n - n_e|, per bin of kappa h at N 64.

PK1: at N 64, s = 1/pi, bin 0.15 to 0.3: the mean error falls monotonically over w = off, 1.5, 1.0.
     Falsifier: it rises from off to 1.0 (the error there is then not a bias of the stencil width).
PK2: with w = 1.0, N 64, s = 1/pi: ratio to plicRDF at most 1.0 in the bin 0.15 to 0.3 and at most 0.85 in
     the bin below 0.15.
PK3: with w = 1.0 the sphere (s = 0, N 64) stays below 0.2 of plicRDF's error.
PK4: with w = 1.0, N 64: overall ratio to plicRDF at most 0.9 at s = 1/pi and at most 1.1 at s = 3/pi.
Decision rule, fixed now: a width whose ratio to plicRDF is at most 1.0 in every bin below kappa h = 0.6 at
s = 1/pi and s = 2/pi (N 64) goes to the transport test. If no width does, the stencil width is not the
lever. Thresholds and verdicts are the main session's.