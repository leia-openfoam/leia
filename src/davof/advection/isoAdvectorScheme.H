/*---------------------------------------------------------------------------*\
    leia :: davof :: isoAdvectorScheme
-------------------------------------------------------------------------------
    Copyright (C) 2026 Tomislav Maric, TU Darmstadt
-------------------------------------------------------------------------------
License
    This file is part of leia, which is free software: you can redistribute
    it and/or modify it under the terms of the GNU General Public License as
    published by the Free Software Foundation, either version 3 of the
    License, or (at your option) any later version.

    leia is distributed in the hope that it will be useful, but WITHOUT ANY
    WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
    FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
    details.

    You should have received a copy of the GNU General Public License along
    with leia.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::isoAdvectorScheme

Description
    The comparison arm of the DAVOF studies: OpenFOAM's own geometric VoF
    advection, Foam::isoAdvection of libgeometricVoF (OpenFOAM v2606), with
    its own reconstruction scheme (plicRDF, isoAlpha, gradAlpha, selected by
    reconstructionScheme of the alpha solver dictionary), behind the
    davofAdvectionScheme interface (advectionScheme isoAdvector).

    J. Roenby, H. Bredmose, H. Jasak, A computational method for sharp
    interface advection, R. Soc. Open Sci. 3 (2016) 160405,
    doi:10.1098/rsos.160405. H. Scheufler, J. Roenby, Accurate and efficient
    surface reconstruction from volume fraction data on general meshes,
    J. Comput. Phys. 383 (2019) 1-23, doi:10.1016/j.jcp.2019.01.009.

    This is OpenFOAM proper's isoAdvection, not the TwoPhaseFlow fork's; the
    two differ (docs/davof/PORT-DESIGN.md section 1.3).

    The DAVOF reconstruction under isoAdvector (2026-11-09, leia davof-iter):
    with reconstructionScheme davof the state carries the face fractions
    alpha_f, which OpenFOAM's isoAdvection does not know. After every step
    this wrapper sets the predictor alpha_f^{n+1} the way the fork's
    plane-clipped loop did (TwoPhaseFlow davof-isoAdvector: the moving
    plane's submerged face area at the end of the step): every face
    touching an interface cell of the step's reconstruction takes the clip
    of the face polygon by the UPWIND cell's plane translated by U_k dt
    (U_k the cell velocity, set by setFlow at the half step), the other
    cell's translated plane when the upwind cell has none, the upwind
    cell's new alpha when neither has a plane; a non-coupled boundary face
    the owner's translated plane or its alpha; a coupled face the same on
    both sides (the half-sum). Then the davof scheme's face-fraction
    corrector runs when it is switched on (faceFractionCorrector mean).
    Nothing of isoAdvection's own flux or bounding changes.
    faceFractionPredictor interpolate (default planes): after the advection every face takes (alpha_o + alpha_n)/2 of the new alpha (a boundary face the owner's alpha, a coupled face the mean of the two sides); with faceFractionCorrector mean the planes and face fractions carried to the next step are then functions of alpha alone.

    isoFluxIntegration openfoam | corrected (default openfoam, 2026-12-25):
    the time-integrated flux of a face. openfoam is cutFaceAdvect of
    OpenFOAM v2606 as it is. corrected changes three statements of its
    triangle path, which is taken on non-planar faces only (lines 287, 452
    and 464 of cutFaceAdvect.C, see davofCutFaceAdvect.H), and nothing else:
    the same isoAdvection object, the same bounding. It acts on every
    reconstruction scheme behind this class (plicRDF, isoAlpha, gradAlpha,
    davof). The key is not named fluxIntegration because davofSwept reads
    that name from the same dictionary (prism | sweptFaceCells) and the case
    dictionaries of the standing matrix carry it.

SourceFiles
    isoAdvectorScheme.C

\*---------------------------------------------------------------------------*/

#ifndef isoAdvectorScheme_H
#define isoAdvectorScheme_H

#include "davofAdvectionScheme.H"
#include "isoAdvection.H"
#include "davofIsoAdvectionCorrected.H"
#include "zeroField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace reconstruction
{
    class davof;
}

/*---------------------------------------------------------------------------*\
                       Class isoAdvectorScheme Declaration
\*---------------------------------------------------------------------------*/

class isoAdvectorScheme
:
    public davofAdvectionScheme
{
    // Private data

        //- OpenFOAM's isoAdvection (it owns its reconstruction scheme)
        isoAdvection iso_;

        //- The davof reconstruction when selected (nullptr otherwise)
        reconstruction::davof* davofPtr_;

        //- planes | interpolate: how the face fractions are set after the advection (planes: the clip by the translated planes of the step's reconstruction; interpolate: the linear interpolation of the new alpha on every face, to be followed by the face-fraction corrector, so that alpha_f is a function of alpha alone)
        word predictor_;


    // Private Member Functions

        //- The predictor alpha_f^{n+1} from the translated planes of the
        //  step's reconstruction (see the Description)
        void predictFaceFractions();

        //- advectDiag (default false, print only; inv-warpedcut
        //  2026-12-15): one ADVDIAG line per step with the volume balance
        //  of the step (change of sum alpha V, the divergence source
        //  dt sum_k min(alpha_k, 1) sum_f phi_f, the boundary flux), the
        //  faces whose transported volume exceeds |phi_f| dt, and the cells
        //  above 1 with their attribution
        bool advectDiag_ = false;
        void advectDiagnostics();

        //- isoFluxIntegration corrected: the corrected face integration
        //  (not set with the default openfoam, see the Description)
        autoPtr<davofCutFaceAdvect> correctedFace_;

        //- The face update and the corrector after isoAdvection's step
        void afterAdvect();


public:

    //- Runtime type information
    TypeName("isoAdvector");


    // Constructors

        //- Construct given alpha, phi and the velocity field
        isoAdvectorScheme
        (
            volScalarField& alpha1,
            const surfaceScalarField& phi,
            const volVectorField& U
        );


    //- Destructor
    virtual ~isoAdvectorScheme() = default;


    // Member Functions

        //- Advection of the interface
        virtual void advect()
        {
            if (correctedFace_)
            {
                const davofCorrectedFlux c{correctedFace_(), nullptr, nullptr};
                iso_.advect<davofCorrectedFlux, davofCorrectedFlux>(c, c);
            }
            else
            {
                zeroField Sp;
                zeroField Su;
                iso_.advect<zeroField, zeroField>(Sp, Su);
            }
            alphaPhi_ = iso_.alphaPhi();
            afterAdvect();
        }

        //- Advection of the interface with source terms
        virtual void advect
        (
            const volScalarField::Internal& Sp,
            const volScalarField::Internal& Su
        )
        {
            if (correctedFace_)
            {
                const davofCorrectedFlux c{correctedFace_(), &Sp, &Su};
                iso_.advect<davofCorrectedFlux, davofCorrectedFlux>(c, c);
            }
            else
            {
                iso_.advect<volScalarField::Internal, volScalarField::Internal>
                (
                    Sp,
                    Su
                );
            }
            alphaPhi_ = iso_.alphaPhi();
            afterAdvect();
        }

        //- The reconstruction of isoAdvection
        virtual reconstructionSchemes& surf()
        {
            return iso_.surf();
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
