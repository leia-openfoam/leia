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
    Foam::forceConjugateTraceSampler

Description
    The velocity of the interface on which the capillary force does its work,
    as one polynomial fit along the interface (STATUS 11.49 item 117,
    2026-12-27).

    WHY. The sampler fluxBalance moves waves of 4 to 8 cells AGAINST the face
    flux, and the point value of cellPoint has a part below 4 cells of the
    wrong sign. In both cases the capillary force puts energy into the droplet
    at rest (MEASURED, item 116).

    THE SPEED THAT IS CONJUGATE TO THE FORCE. The force on a face is
    sigma kappa_f (alpha_N - alpha_P), kappa_f = sum_c w_cf kappa_c with the
    weights w_cf of the linear interpolation and kappa_c the curvature at the
    interface point x_c of the cell. Its power on the face flux is

        sum_f sigma kappa_f (alpha_N - alpha_P) phi_f = sigma sum_c kappa_c b_c
        b_c = sum_f w_cf (alpha_N - alpha_P) phi_f.

    With N_c = sum_f w_cf (alpha_N - alpha_P) S_f, the interface at x_c moves
    with the normal speed b_c/|N_c|. If the level set takes this speed, the
    power is the rate of change of the surface energy, and a disturbance that
    the curvature opposes cannot gain energy (DERIVED, for a curvature operator
    that is symmetric; ours is not checked for this).

    THE VALUE AT A CELL OF THE SUPPORT (N_c not 0):
        v_c = U(x_c) + (b_c - N_c . U_phi(x_c)) N_c/|N_c|^2,
    U_phi = reconstruct(phi), so N_c . v_c = b_c for the present flux, and a
    uniform stream is exact. THE VALUE AT ANY POINT x is the least-squares
    polynomial of degree 2 in the two tangential coordinates through the v_c
    within the reach, weights |N_c| (1 - r^2/rho^2)^2. There is no part
    outside the fit. Degree 2: the curved interface in a linear velocity field
    is exact to third order. A fit that is not determined falls back to degree
    1 and to the mean, and the log counts these points.

    The data of the support cells of all ranks are gathered (a surface, not a
    volume), so the result does not depend on the decomposition.

    Dictionary (velocityExtension):
        traceSampler
        {
            type            forceConjugate;
            flux            phi;
            reach           2;     // cells; the smallest that covers two tangential directions
            degree          2;     // 0, 1: research only
        }
    The phase fraction is that of the first phase of transportProperties, as in
    the solver.

SourceFiles
    forceConjugateTraceSampler.C

\*---------------------------------------------------------------------------*/

#ifndef forceConjugateTraceSampler_H
#define forceConjugateTraceSampler_H

#include "cellPointTraceSampler.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class forceConjugateTraceSampler
:
    public cellPointTraceSampler
{
    word fluxName_;
    scalar reach_;
    label degree_;

    bool inSet_, haveSet_;

    //- The support cells of this rank and their conjugate area vectors
    labelList cells_;
    vectorField N_;

    //- (b_c - N_c . U_phi(x_c)) N_c/|N_c|^2 of the present flux
    vectorField corr_;

    //- The rows of the fit: for every masked cell the support cells (index in
    //  the gathered list) and their weights in the value
    labelList rowCell_, rowStart_, rowIndex_;
    scalarField rowWeight_;
    label nQuadratic_, nLinear_, nMean_, nNone_;

    void support();
    void rows
    (
        const boolList& mask,
        const pointField& points,
        const pointField& x,
        const vectorField& N
    );

    //- The values of the support cells of all ranks, in the order of the ranks
    template<class Type>
    static Field<Type> gathered(const UList<Type>& mine);


public:

    TypeName("forceConjugate");

    forceConjugateTraceSampler(const fvMesh& mesh, const dictionary& dict);

    virtual ~forceConjugateTraceSampler() = default;

    virtual void beginSet() { inSet_ = true; haveSet_ = false; }
    virtual void endSet() { inSet_ = false; haveSet_ = false; }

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
