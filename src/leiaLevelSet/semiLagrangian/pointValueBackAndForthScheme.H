/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::pointValueBackAndForthScheme

Description
    The point-value semi-Lagrangian step with the back-and-forth error
    compensation (BFECC; Dupont and Liu, J. Comput. Phys. 190, 2003):

        psi_f  = S_f(psi^n)                    one step forward
        psi_b  = S_b(psi_f)                    the same step with the reversed velocity
        psi^*  = psi^n + (psi^n - psi_b)/2     the error of one round trip, half of it
        psi^{n+1} = S_f(psi^*)

    S_f is the step of pointValueScheme (the same departure points, the same
    reconstruction, the same stencils); S_b is that step with the velocity
    -u, whose new time level is u^n and whose old time level is u^{n+1}.

    WHY (2026-12-01, the deformation flow; STATUS 11.47). The step S_f damps a
    marginally resolved structure: its symbol on the uniform cubic mesh keeps
    0.31 of a wave of 8 cells over a transport of 100 cells at Co 0.3
    (docs/analysis-amplification-sl/sympy/damping_marginal_waves.py). MEASURED:
    on a fixed mesh the shape error of the deformation flow rises with the
    Courant number as this damping does, and it does not depend on the foot
    integrator. With the symbol G of S_f, the symbol of S_b is its complex
    conjugate, and the corrected step has |G_c| = |G| (3 - |G|^2)/2 with the
    phase of G: the damping 1 - |G| = e becomes 3 e^2/2, and |G_c| <= 1 for
    every |G| < 2. The same wave keeps 0.994. The dispersion (the second-order
    error) is unchanged.

    BOUNDARY. A cell with a face on a boundary patch is not corrected (psi^* =
    psi^n there): its interpolant reads boundary data, which belong to one time
    level, and a boundary point may have its departure point outside the
    domain in one of the two directions. The boundary state of the
    reconstruction (cubicLatticeWallTensor) is advanced once, in the last
    stage. The stability of the transition between corrected and uncorrected
    cells is checked by the runs of its gate, not by a symbol yet.

    COST. Three steps per time step. No parameter.

    Selected with `scheme pointValueBackAndForth`.

SourceFiles
    pointValueBackAndForthScheme.C

\*---------------------------------------------------------------------------*/

#ifndef pointValueBackAndForthScheme_H
#define pointValueBackAndForthScheme_H

#include "pointValueScheme.H"

namespace Foam
{

class pointValueBackAndForthScheme
:
    public pointValueScheme
{
    //- Cells with a face on a boundary patch (not coupled, not empty).
    boolList boundaryCell_;

public:

    TypeName("pointValueBackAndForth");

    explicit pointValueBackAndForthScheme(const fvMesh& mesh);

    virtual ~pointValueBackAndForthScheme() = default;

    virtual void advance
    (
        volScalarField& psi,
        const volVectorField& Unew,
        const volVectorField& Uold,
        slReconstruction& recon,
        slCorrector& corrector
    );
};

} // End namespace Foam

#endif
