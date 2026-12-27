/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.
Class
    Foam::fluxBalanceTraceSampler

Description
    The velocity of cellPoint plus a correction along the normal, so that the
    interface moves with the speed that the FACE FLUX gives (STATUS 11.49 item
    86, 2026-12-27; docs/sl-amr/plan-overdamping.md section 5).

    WHY. The capillary force does its work on the face flux. The interface
    moves with the point value of reconstruct(phi). The two differ by 1 to 2 %
    in size and by 0.4 % in phase (MEASURED on the oscillating droplet), and the
    phase makes the force a source of energy of 1.6 1/s.

    THE SPEED OF A CUT CELL j. The liquid part of the cell is a closed volume
    of a divergence-free flow, so with the wetted face fractions alpha_f and
    the outward fluxes phi_f

        N_j = - sum_f alpha_f S_f        (area times normal of the interface)
        s_j = - sum_f alpha_f phi_f / |N_j|.

    THE CORRECTION at a point x: d_j = s_j - n_j . U(x_j), with U the point
    value of reconstruct(phi) at the centroid x_j of the interface plane of
    the cell, is fitted linearly along the interface (weights: the area |N_j|
    times (1 - r^2/rho^2)^2, rho = reach = 2 cells); its value at x times the mean
    normal is added. A fit of the DIFFERENCE keeps the accuracy of the point
    value: a constant velocity gives d_j = 0 to round-off, because the same
    alpha_f are in N_j and in s_j.

    The value is a function of the point, of the flux and of the interface
    only. The data of the cut cells of all ranks are gathered (a surface, not
    a volume), so the result does not depend on the decomposition. The
    correction of the present flux is used for both time levels of the trace;
    the old level enters the foot in the difference quotient only.

    Dictionary (velocityExtension):
        traceSampler
        {
            type            fluxBalance;
            flux            phi;        // the volume flux
            faceFraction    alphaf;     // the wetted fraction of the faces
            levelSet        psi;        // for the planes of the cut cells
            reach           2;          // of the fit, in cells: the smallest
                                        // that covers two tangential
                                        // directions; NOT a tuning value
        }

SourceFiles
    fluxBalanceTraceSampler.C

\*---------------------------------------------------------------------------*/

#ifndef fluxBalanceTraceSampler_H
#define fluxBalanceTraceSampler_H

#include "cellPointTraceSampler.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class fluxBalanceTraceSampler
:
    public cellPointTraceSampler
{
    word fluxName_, fractionName_, levelSetName_;

    //- Reach of the linear fit along the interface, in cells
    scalar reach_;

    //- The cut cells of all ranks: centroid of the plane, area vector out of
    //  the liquid, difference of the two speeds
    pointField x_;
    vectorField N_;
    scalarField d_;

    //- The correction of every point: the same for all velocities of one set
    vectorField correction_;
    boolList corrected_;
    bool inSet_, haveCorrection_;

    //- Replaces the registered level set if it is set
    const volScalarField* psiPtr_;

    //- Fill the three lists (collective)
    void cutCells();


public:

    TypeName("fluxBalance");

    fluxBalanceTraceSampler(const fvMesh& mesh, const dictionary& dict);

    virtual ~fluxBalanceTraceSampler() = default;

    virtual void setLevelSet(const volScalarField* psi) { psiPtr_ = psi; }

    virtual void beginSet() { inSet_ = true; haveCorrection_ = false; }
    virtual void endSet() { inSet_ = false; haveCorrection_ = false; }

    virtual void sample
    (
        const volVectorField& U,
        const boolList& mask,
        const pointField& points,
        vectorField& values,
        boolList& found
    );
};

} // End namespace Foam

#endif

// ************************************************************************* //
