/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Tomislav Maric, TU Darmstadt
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
    Foam::davofNormalModels::ringLinear

Description
    The area-weighted linear fit of the ring's area vectors (Tomislav Maric,
    2026-11-24; ported from the TwoPhaseFlow fork, branch
    davof-isoAdvector-normal, src/VoF/davof/normalModels/ringLinearNormal.[HC]
    at 8e5ffc3, to leia 2026-11-25). m_k is the area vector of the interface
    cell k (the scheme's areaNormal, V_k and A_k its volume and surface area,
    |Sigma_k| the area of its plane, S_f the face area vectors, alpha_f the
    face fractions: m_k = sum_f alpha_f S_f^out), w_k = |m_k|, x_k the
    centroid of the PLIC polygon of the cell k.

    Stage 1: the ring-sum normal d_k = sum_j m_j over the point-neighbour
    ring of the cell (the cell included, only the interface cells
    contributing: the ringArea normal, davofNormalModel::ringAreaNormals),
    the plane of every interface cell positioned by alpha_k along it
    (davof::positionPlane, CCS). This gives x_j for every cell holding a
    plane.

    Stage 2, for every interface cell k, over the ring cells j (the same
    ring, k included) that hold a plane after stage 1: W = sum_j w_j,
    abar = sum_j m_j/W, nbar = abar/|abar|. In 3D (t1, t2) is an
    orthonormal pair orthogonal to nbar and q_j = ((x_j - x_k).t1,
    (x_j - x_k).t2); in 2D (e the empty direction) the e component is
    removed from nbar, t1 = nbar x e normalised and q_j = (x_j - x_k).t1.
    qbar = sum_j w_j q_j/W, C = sum_j w_j (q_j - qbar)(q_j - qbar)^T,
    C y = qbar (Cramer's rule in 3D, a division in 2D), a = sum_j m_j
    [1/W - (q_j - qbar).y], the normal of the cell k is a/|a|: the weighted
    least-squares fit of a linear unit-normal field with the weights w_j,
    evaluated at x_k. With y = 0 it is the ring sum over the same cells.
    Solvability, not a tolerance: fewer than 3 ring cells holding a plane in
    3D (fewer than 2 in 2D) or an exactly zero determinant of C gives
    y = 0. x_k is the centroid of the plane of the cell k when it holds
    one, otherwise the cell centre.

    Stage 3: the planes repositioned by alpha_k along the new normals; with
    ringLinearPasses 2 stages 2 and 3 are repeated once with the new x_j
    (m_j unchanged). The scheme positions the final plane along the
    returned normal.

    ringLinearGradAlpha true (default false): an interface cell k whose ring
    (every ring cell, k included) does not hold both a cell with alpha > 1/2
    and a cell with alpha < 1/2 takes the normalised least-squares gradient
    of alpha over the ring (leastSquareGrad, polyDegree1, as
    reconstruction::gradAlpha) instead of the fit; if the gradient vanishes
    the fit stays. No tolerance. x_j, the planes and m_j of the ring cells on
    other processors come through zoneDistribute's exchange, as in ringFit.

        normalModel            ringLinear;
        ringLinearPasses       1;      // 1 | 2
        ringLinearCorrection   true;   // false: y = 0 everywhere
        ringLinearDiag         false;  // print only, per pass
        ringLinearConvex       false;  // weights clipped at zero
        ringLinearConvexOpposed false; // clip only where the ring holds a member with g_j m_j . abar < 0
        ringLinearLimit        false;  // y scaled so that the smallest weight is zero
        ringLinearDiagCells    false;  // print one NEGW line per cell with a negative weight
        ringLinearConvexFrom / ringLinearConvexUntil  // diagnostic time window of ringLinearConvex
        ringLinearGradAlpha   false;  // gradient of alpha where the ring holds no resolved interface
        ringLinearExplicitCentroids false;
        ringLinearSameSide    false;

    ringLinearExplicitCentroids true (default false): stage 1 is not
    computed; x_j is the centroid of the polygon that the explicit plane
    {x : (x - x_c).n_c = p_c}, n_c = m_c/|m_c|, cuts from the cell j, a ring
    cell is a member of the fit when its explicit plane cuts it, and x_k is
    that centroid when the explicit plane of k cuts it, otherwise the cell
    centre. The plane of the reconstruction is positioned by CCS from
    alpha_k along the fitted normal as before.

    ringLinearSameSide true (default false): in the fit of the cell k a ring
    member j is skipped when m_j . m_k < 0, m_k the cell's own area vector;
    with m_k = 0 nothing is skipped. No tolerance.

    The diagnostics (always counted, printed with ringLinearDiag): the
    number of interface cells with y = 0 by the solvability condition, the
    number with a negative weight 1/W - (q_j - qbar).y for some j, and the
    maximum over the cells of max_j |W (q_j - qbar).y| (reduced over the
    processors; the counts of the last pass).

SourceFiles
    ringLinearNormal.C

\*---------------------------------------------------------------------------*/

#ifndef davofNormalModels_ringLinear_H
#define davofNormalModels_ringLinear_H

#include "ringAreaNormal.H"
#include "bitSet.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace davofNormalModels
{

/*---------------------------------------------------------------------------*\
                          Class ringLinear Declaration
\*---------------------------------------------------------------------------*/

class ringLinear
:
    public ringArea
{
    // Private Data

        //- 1 | 2
        label passes_;

        //- false: y = 0 everywhere
        bool correction_;

        //- Print only
        bool diag_;

        //- Width (in cell lengths V_k^(1/3)) of the Gaussian distance weight
        //  exp(-(d_j/(w L_k))^2) of the ring members; 0 = off
        scalar kernelWidth_;

        //- In an interface cell whose ring does not hold both a cell with
        //  alpha > 1/2 and a cell with alpha < 1/2 the normal is the
        //  least-squares gradient of alpha over the ring
        bool gradAlpha_;

        //- The ring's centroids x_j from the explicit planes (the cut of the
        //  scheme's diagnostics) instead of a first positioning along the
        //  ring-sum normal
        bool explicitCentroids_;

        //- A ring member j is skipped in the fit of the cell k when
        //  m_j . m_k < 0
        bool sameSide_;

        //- Update zoneCPCStencil only when an interface cell is new to it
        bool stencilWhenNew_;

        //- The cells whose stencil has been computed
        bitSet stencilKnown_;

        //- davofFewSyncs: the reductions of the fit's counters wait for the
        //  end of the reconstruction (no synchronisation of the ranks
        //  between the fit and the positioning)
        bool fewSyncs_;

        //- ringLinearExplicitCCS: with explicit centroids, the explicit
        //  plane of every ring member is positioned by CCS from alpha_k
        //  along m_k (start: the explicit position), so that the
        //  centroids belong to planes that carry the cells' volumes
        bool explicitCCS_;

        //- ringLinearCommPatternReuse: the exchange pattern is set up for the
        //  interface cells and their point neighbours and kept while every
        //  interface cell lies in that set
        bool commReuse_;

        //- ringLinearConvex (default false): the weights 1/W - (q_j - qbar).y
        //  of the fit are clipped at zero, so that the normal is a
        //  non-negative combination of the ring's area vectors g_j m_j and
        //  stays in their cone (no extrapolation beyond the ring; inv-wisps
        //  2026-12-07)
        bool convex_;

        //- ringLinearConvexFrom / ringLinearConvexUntil (diagnostic of
        //  inv-convex256, defaults -GREAT / GREAT): ringLinearConvex acts
        //  only while the time value t satisfies From <= t < Until
        scalar convexFrom_;
        scalar convexUntil_;

        //- ringLinearConvexOpposed (default false, inv-convex256): with
        //  ringLinearConvex the weights are clipped only in a cell whose ring
        //  holds a member opposed to the ring mean, g_j m_j . abar < 0 (both
        //  sides of a filament in the ring)
        bool convexOpposed_;

        //- ringLinearLimit (default false, inv-convex256): instead of
        //  clipping each negative weight, the linear correction y is scaled
        //  by theta = min(1, min_j (1/W)/((q_j - qbar).y)) so that the
        //  smallest weight is zero and the fit stays linear (a slope limiter
        //  in the sense of Barth and Jespersen); overrides ringLinearConvex
        bool limit_;

        //- ringLinearDiagCells (default false, inv-convex256, print only):
        //  one line per interface cell with a negative weight (Pout)
        bool diagCells_;

        //- ringLinearDiagFlip (default false, inv-flipnormal, print only):
        //  one line per reconstruction with the count of the interface cells
        //  whose normal is opposed to the least-squares gradient of alpha
        //  over the ring (n . grad alpha < 0, the normal points into the
        //  liquid), and one FLIPC line per such cell (Pout).
        //  ringLinearDiagFlipAll: at write times a FLIPC line for every
        //  interface cell with a normal
        bool diagFlip_;
        bool diagFlipAll_;

        //- ringLinearDiagFlipCells (default true): with ringLinearDiagFlip
        //  the FLIPC line per cell. false leaves the one line per
        //  reconstruction (the counts)
        bool diagFlipCells_;

        //- ringLinearMemberPlaneArea (default false, inv-flipnormal): a
        //  ring member j enters the fit with the direction of its
        //  transported area normal m_j = sum_f alpha_f S_f and with the
        //  area |Sigma_j| of its plane positioned by CCS from alpha_j along
        //  m_j (ringLinearExplicitCCS) instead of |m_j|. The weight
        //  g_j |Sigma_j| of a member is then the interface area its volume
        //  fraction holds, so a near-empty or near-full cell whose face
        //  fractions overstate its interface (a face fraction of 0.1 to 0.4
        //  next to alpha of 1e-8, measured 2026-12-15) cannot set a normal.
        //  For face fractions cut by one plane |m_j| = |Sigma_j| and the
        //  fit is unchanged
        bool memberPlaneArea_;

        //- The cells the kept exchange pattern was set up for
        boolList zonePlus_;

        //- The pass of the last fit and whether its counters are still local
        label lastPass_;
        bool countersLocal_;

        //- Cells that took the gradient, last pass (reduced)
        label nGradAlpha_;

        //- Interface cells with at least one skipped member, last pass
        //  (reduced)
        label nSameSide_;

        //- Diagnostics of the last pass (reduced)
        label nYZero_;
        label nNegWeight_;
        scalar maxWy_;


    // Private Member Functions

        //- Position the plane of every interface cell by alpha_k along n
        void positionPlanes(const vectorField& n);

        //- Stage 2 for every interface cell: the normals a/|a| into n
        void fit(vectorField& n, const label pass);

        //- Reduce the counters of the last fit and print its lines
        void reduceAndReport();


public:

    //- Runtime type information
    TypeName("ringLinear");


    //- Construct from the davof dictionary and the scheme
    ringLinear
    (
        const dictionary& dict,
        const reconstruction::davof& scheme
    );


    //- Destructor
    virtual ~ringLinear() = default;


    // Member Functions

        virtual void modelNormals(const scalar tState, vectorField& n);

        //- The deferred reductions and lines of the fit
        virtual void endOfReconstruct();

        //- Interface cells with y = 0 by solvability (last pass)
        label nYZero() const noexcept
        {
            return nYZero_;
        }

        //- Interface cells with a negative weight (last pass)
        label nNegWeight() const noexcept
        {
            return nNegWeight_;
        }

        //- Cells that took the gradient of alpha (last pass)
        label nGradAlpha() const noexcept
        {
            return nGradAlpha_;
        }

        //- Interface cells with at least one skipped member (last pass)
        label nSameSide() const noexcept
        {
            return nSameSide_;
        }

        //- Max over the cells of max_j |W (q_j - qbar).y| (last pass)
        scalar maxWy() const noexcept
        {
            return maxWy_;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace davofNormalModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
