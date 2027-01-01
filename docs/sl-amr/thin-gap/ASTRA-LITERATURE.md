# Evidence from other transports of thin sheets

## Which observations are comparable?

The strongest comparison for this question would give the liquid
generated outside the traced interface and the liquid lost inside
it, both at maximum extension and after the return. The following
studies address parts of this comparison. Their volume measurements
do not by themselves determine the two errors.

- [Griebel and Klitz, Section 8.2, Figures 8.4–8.5 and Table 8.4](https://elib.dlr.de/108813/1/Preprint%20CLSVOF%20as%20a%20fast%20and%20mass%20conserving%20extension%20of%20the%20level%20set%20method%20for%20the%20simulation%20of%20two%20phase%20flow%20problems.pdf#page=31)
  use the same deformation, sphere and T = 3. At 128³ they describe
  under-resolution of the middle membrane for both methods and
  fragmentation near its edge for their level set. They report
  74.5% of the mass remaining at T with their level set and 99.3%
  with their coupled method at that resolution. This is a return
  measurement from VisIt. It cannot be used to infer the sign of
  our midpoint volume error.
- [Nave, Rosales and Seibold, Sections 6.2.4 and 6.2.6](https://arxiv.org/pdf/0905.3409#page=23)
  use the same initial sphere with T = 2.5. Their gradient-augmented
  scheme improves the representation of the thin sheet relative
  to WENO on 50³. They use a Hermite interpolant and evolve spatial
  derivatives. Our passive material gradient has a different role.
- [Li et al., Figure 15 and the discussion of LeVeque's sphere](https://starryuniv.cn/files/siga23levelset.pdf#page=14)
  compare interpolation with and without a reference map at 50³,
  with a different period and scaling. They explicitly discuss
  cancellation during reversal. Section 36 of [the log](ASTRA-LOG.md)
  measures this risk in our own prototype. A corrected map left
  just three false and zero lost centers after reversal at 32³,
  while losing 213 of 393 true liquid centers halfway through.
- [Enright, Losasso and Fedkiw](https://doi.org/10.1016/j.compstruc.2004.04.024)
  use particles near the interface to correct diffusion. That route
  adds a separate representation of the interface. Here the
  question is what can be obtained from the quadratic cell samples.
- [Mercier, Yin and Nave](https://doi.org/10.1137/18M1234424)
  separate evolving a map from composing it with the original
  data. This motivates the diagnostic in Section 35. A stored
  initial field and nonlocal searches would complicate distributed
  adaptive transport. The local product identity in Sections 38–41
  avoids queries to the initial surface at distant positions.

## Interpretation for this case

The literature supports the concern that the folding sphere can
be under-resolved even at substantial resolution. Mass loss in
another method does not establish that net generation in this one
is unavoidable. A signed quadratic interpolation weight can turn a
positive initial contribution negative. The map experiment changes
the order in which interpolation and quadratic evaluation occur.
That removes many false signs but can lose true liquid. This is
why both counts, both local volume errors and both times remain
separate in our tests.

The [rational advection work of Xiao and colleagues](https://www.sciencedirect.com/science/article/abs/pii/0010465595001247)
motivated a separate scalar experiment. The affine denominator
in Section 37 is our own choice. Its failure in the return test
does not apply to their algorithm.

## Stability away from a lattice

[Besse and Mehrenberger, Mathematics of Computation 77 (2008)](https://lagrange.oca.eu/images/LAGRANGE/pages_perso/nbesse/pub/NBesse_mathcomp07.pdf#page=23)
discuss the stability of interpolation on uniform grids and the
difficulty of extending that analysis to triangulations. Their
convergence result concerns the Vlasov–Poisson system. It cannot
certify a point stencil on a polyhedral finite volume mesh. This
motivates the separate experiment in Sections 49–50. The power
test measures the evolution of perturbations on the actual cell
geometry. Even a decreasing perturbation norm does not establish
accurate phase transport. On one coarse mesh the direct scalar
lost every initially liquid center upon return.
