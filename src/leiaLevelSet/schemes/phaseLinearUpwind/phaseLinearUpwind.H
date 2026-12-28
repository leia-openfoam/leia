/*---------------------------------------------------------------------------*\
License
    This file is part of leia. GPL v3 or later.

Class
    Foam::phaseLinearUpwind

Description
    linearUpwind for the momentum of two phases with ONE VELOCITY GRADIENT PER PHASE.

    The velocity gradient jumps at the interface, because the tangential stress is
    continuous and the viscosities differ. linearUpwind extrapolates the velocity of
    the upwind cell C with one gradient over the interface. Here

        U_f = U_C + (x_f - x_C) & (m_f G_1 + (1 - m_f) G_2),
        m_f = alpha_f rho_1/(alpha_f rho_1 + (1 - alpha_f) rho_2),

    m_f is the share of phase 1 in the mass flux through the face, and G_k is the
    least-squares gradient over the face neighbours of C that hold mostly phase k,
    with the value of C as the anchor and the weights of the OpenFOAM scheme
    leastSquares. In a direction without a neighbour of phase k, G_k is zero.

    Away from the interface (every face neighbour of C holds mostly the same phase)
    G_k is the gradient of the named gradient scheme, so that the scheme IS
    linearUpwind there. Compact: face neighbours and the values of coupled patches.
    No parameter. The implicit part is upwind, as in linearUpwind.

    Selection (the momentum equation only, so the scheme exists for vectors only):

        div(rhoPhi,U)   Gauss phaseLinearUpwind <gradient scheme> <face area fraction>;
        div(rhoPhi,U)   Gauss phaseLinearUpwind gradU alphaf;

    The densities and the name of the phase fraction come from transportProperties.
    Derivation and test: STATUS.md 11.49 items 134 and 136.

SourceFiles
    phaseLinearUpwind.C
\*---------------------------------------------------------------------------*/

#ifndef phaseLinearUpwind_H
#define phaseLinearUpwind_H

#include "upwind.H"
#include "volFields.H"
#include "surfaceFields.H"

namespace Foam
{

class phaseLinearUpwind
:
    public upwind<vector>
{
    // Private Data

        //- Gradient scheme away from the interface
        const word gradSchemeName_;

        //- Name of the area fraction of phase 1 on the faces
        const word alphafName_;


    // Private Member Functions

        //- Pseudo-inverse: no contribution of a direction without data
        static symmTensor pseudoInverse(const symmTensor& dd);

        //- The two gradients in every cell, with the values of coupled patches
        void phaseGradients
        (
            const volVectorField& U,
            const volScalarField& alpha1,
            volTensorField& G1,
            volTensorField& G2
        ) const;

        //- No copy construct
        phaseLinearUpwind(const phaseLinearUpwind&) = delete;

        //- No copy assignment
        void operator=(const phaseLinearUpwind&) = delete;


public:

    //- Runtime type information
    TypeName("phaseLinearUpwind");


    // Constructors

        //- Construct from Istream (the name of the flux field comes first)
        phaseLinearUpwind(const fvMesh& mesh, Istream& schemeData);

        //- Construct from faceFlux and Istream
        phaseLinearUpwind
        (
            const fvMesh& mesh,
            const surfaceScalarField& faceFlux,
            Istream& schemeData
        );


    // Member Functions

        //- This scheme uses an explicit correction
        virtual bool corrected() const
        {
            return true;
        }

        //- The explicit correction to the upwind value
        virtual tmp<surfaceVectorField> correction
        (
            const volVectorField& U
        ) const;
};

} // End namespace Foam

#endif
