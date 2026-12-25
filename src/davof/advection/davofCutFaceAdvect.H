/*---------------------------------------------------------------------------*\
    leia :: davof :: davofCutFaceAdvect
-------------------------------------------------------------------------------
    Copyright (C) 2026 Tomislav Maric, TU Darmstadt
    Carries corrected copies of parts of OpenFOAM v2606's cutFaceAdvect.C
    (src/transportModels/geometricVoF/cellCuts/cutFace):
    Copyright (C) 2016-2017 DHI
    Copyright (C) 2018-2019 Johan Roenby
    Copyright (C) 2019-2020 DLR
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
    Foam::davofCutFaceAdvect

Description
    OpenFOAM's cutFaceAdvect (J. Roenby, H. Bredmose, H. Jasak, A
    computational method for sharp interface advection, R. Soc. Open Sci. 3
    (2016) 160405, doi:10.1098/rsos.160405; H. Scheufler, J. Roenby, Accurate
    and efficient surface reconstruction from volume fraction data on general
    meshes, J. Comput. Phys. 383 (2019) 1-23, doi:10.1016/j.jcp.2019.01.009)
    with the time-integrated flux of a face whose arrival times change
    direction more than twice around the face (nShifts > 2, a non-planar
    face, integrated triangle by triangle about the face centre) corrected
    in three statements of OpenFOAM v2606's cutFaceAdvect.C:

      line 287  const scalar phi_tri = phi*magSf_tri/magSf;
                The triangle fluxes are normalised by the magnitude of the
                face area vector. On a non-planar face the triangle
                magnitudes add up to more than that, so the triangle fluxes
                add up to more than phi. Corrected: the sum of the triangle
                magnitudes.
      line 452  calcSubFace(face(identity(pTimes.size())), fPts, pTimes, time);
                The initially submerged part of a triangle is cut with the
                arrival times themselves, which for Un0 > 0 gives the part
                the interface has NOT yet passed. Corrected:
                -sign(Un0)*pTimes, as the commented lines 450 and 451 and
                line 707 of the overload for a whole face.
      line 464  for (const scalar timeI : order)
                The loop over the vertex times of a triangle runs over the
                sort permutation (labels 0, 1, 2) and uses the labels as
                times. Corrected: pTimes[order[i]], as lines 718 to 720 of
                the overload for a whole face.

    Every other face (nShifts 0, 1 or 2, or |Un0| <= 1e-12) is passed to
    cutFaceAdvect::timeIntegratedFaceFlux unchanged, so on a mesh with planar
    faces the result is the one of OpenFOAM.

    Used by isoAdvectorScheme with fluxIntegration corrected through the
    specialisation in davofIsoAdvectionCorrected.H. To be removed, with that
    file, when the three statements are corrected in OpenFOAM.

SourceFiles
    davofCutFaceAdvect.C

\*---------------------------------------------------------------------------*/

#ifndef davofCutFaceAdvect_H
#define davofCutFaceAdvect_H

#include "cutFaceAdvect.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     Class davofCutFaceAdvect Declaration
\*---------------------------------------------------------------------------*/

class davofCutFaceAdvect
:
    public cutFaceAdvect
{
    // Private Data

        //- The mesh (private in cutFaceAdvect)
        const fvMesh& mesh_;

        //- Arrival times of the interface at the points of the face
        DynamicList<scalar> pTimes_;

        //- Number of faces integrated triangle by triangle so far
        label nTriangleFaces_;


    // Private Member Functions

        //- cutFaceAdvect::timeIntegratedArea(fPts, pTimes, dt, magSf, Un0)
        //  of OpenFOAM v2606 (cutFaceAdvect.C lines 381-517) with lines 452
        //  and 464 corrected
        scalar timeIntegratedTriangleArea
        (
            const pointField& fPts,
            const scalarField& pTimes,
            const scalar dt,
            const scalar magSf,
            const scalar Un0
        );


public:

    // Constructors

        //- Construct from the mesh and the volume fraction field
        davofCutFaceAdvect(const fvMesh& mesh, const volScalarField& alpha1);


    // Member Functions

        //- Time-integrated flux of a face: the triangle path of
        //  cutFaceAdvect::timeIntegratedFaceFlux (OpenFOAM v2606,
        //  cutFaceAdvect.C lines 266-299) with line 287 corrected for
        //  nShifts > 2, cutFaceAdvect::timeIntegratedFaceFlux otherwise.
        //  Hides the function of the base class.
        scalar timeIntegratedFaceFlux
        (
            const label faceI,
            const vector& x0,
            const vector& n0,
            const scalar Un0,
            const scalar dt,
            const scalar phi,
            const scalar magSf
        );

        //- Number of faces integrated triangle by triangle so far (this
        //  processor)
        label nTriangleFaces() const noexcept
        {
            return nTriangleFaces_;
        }
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
