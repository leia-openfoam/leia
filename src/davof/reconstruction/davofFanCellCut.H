/*---------------------------------------------------------------------------*\
    leia :: davof :: davofFanCellCut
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
    Foam::davofFanCellCut

Description
    The cut of a cell by a plane in the cell geometry that is consistent
    with OpenFOAM's own V_k and S_f (key cellCut fan of the davof
    reconstruction, default openfoam; investigation warpedcut, 2026-12-15).

    OpenFOAM's cell volume is V_k = (1/3) sum_f S_f^out . (x_f - c) with the
    face area vector S_f (the vector area of the face polygon) and the face
    centre x_f (primitiveMeshTools::cellCentresAndVols). The surface
    integral of x . n over the fan of triangles (x_f, v_i, v_{i+1}) of a
    face is x_f . S_f, because every fan triangle contains x_f and the
    vector area of the closed polygon does not depend on the apex. So V_k is
    exactly the volume of the polyhedron P_k whose faces are these fans, for
    planar and for non-planar faces.

    This class cuts P_k by the half-space (x - b) . n > 0 (the liquid side,
    b = x_c + p n, as cutCellPLIC): every fan triangle is clipped in closed
    form, and with A_t the vector area of the wetted part of triangle t
    (outward of the cell) the liquid volume and the cut polygon are

        V(p)   = (1/3) sum_t A_t . (x_f(t) - b),
        A(p) n = sum_t A_t                  (the closure of the liquid part),

    by the divergence theorem with x . n constant on every planar piece.
    V(p) is continuous and non-increasing, dV/dp = -A(p), V is a cubic
    between two consecutive levels of the cell's points and face centres,
    V = V_k when every point is wetted and 0 when none is. OpenFOAM's
    cutCellPLIC (cutFace::calcSubFaceCentreAndArea) takes the wetted part of
    a non-planar face as a fan about the average of its own points instead,
    which is another surface for every position of the plane: its V(p)
    jumps where the plane passes a vertex of a non-planar face and its
    full-cell limit is not V_k (measured in the fork's cut study,
    FINDINGS 2026-11-15, and in REPORT-inv-warpedcut.md).

    On planar faces P_k is the cell itself and the two cuts agree to
    round-off (other arithmetic, not bit-identical).

    The cut polygon's centroid is the area-weighted centroid of the
    triangles (b, q_1, q_2) over the cut segments (q_1, q_2) of the fan
    triangles (exact for the planar polygon, convex or not).

SourceFiles
    none (inline)

\*---------------------------------------------------------------------------*/

#ifndef davofFanCellCut_H
#define davofFanCellCut_H

#include "fvMesh.H"
#include "DynamicList.H"
#include "ListOps.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                       Class davofFanCellCut Declaration
\*---------------------------------------------------------------------------*/

class davofFanCellCut
{
    // Private Data

        const fvMesh& mesh_;

        label cellI_;
        vector normal_;
        scalar cutValue_;
        label cellStatus_;
        scalar subCellVolume_;
        vector faceArea_;
        point faceCentre_;

        //- The cut segments (pairs of points) of the last cut
        DynamicList<point> segPoints_;

        //- The points of the cut polygon, sorted (filled on demand)
        DynamicList<point> facePoints_;

        //- Work: the signed distances of a face's points
        DynamicList<scalar> d_;


    // Private Member Functions

        //- Clip the triangle (a, b, c) (outward orientation of the cell
        //  after the sign s) with the distances da, db, dc; accumulate the
        //  wetted vector area, the volume term and the cut segment
        inline void clipTriangle
        (
            const point& a, const point& b, const point& c,
            const scalar da, const scalar db, const scalar dc,
            const scalar s,
            const point& base,
            vector& sumA,
            scalar& sumV,
            vector& sumAc,
            scalar& sumAn
        )
        {
            const label nWet = (da > 0) + (db > 0) + (dc > 0);
            if (nWet == 0) return;
            const vector At = (0.5*s)*((b - a) ^ (c - a));
            if (nWet == 3)
            {
                sumA += At;
                sumV += At & (a - base);
                return;
            }
            // rotate so that the single vertex (the wet one for nWet 1,
            // the dry one for nWet 2) is first
            const point* p0 = &a; const point* p1 = &b; const point* p2 = &c;
            scalar d0 = da, d1 = db, d2 = dc;
            const bool single0 = (nWet == 1) ? (da > 0) : !(da > 0);
            const bool single1 = (nWet == 1) ? (db > 0) : !(db > 0);
            if (!single0)
            {
                if (single1)
                {
                    p0 = &b; p1 = &c; p2 = &a; d0 = db; d1 = dc; d2 = da;
                }
                else
                {
                    p0 = &c; p1 = &a; p2 = &b; d0 = dc; d1 = da; d2 = db;
                }
            }
            // the cut points on the edges (p0, p1) and (p0, p2): the wet
            // and the dry distance differ in sign or one is zero, never
            // both zero
            const scalar t1 = d0/(d0 - d1);
            const scalar t2 = d0/(d0 - d2);
            const point q1 = *p0 + t1*(*p1 - *p0);
            const point q2 = *p0 + t2*(*p2 - *p0);
            const scalar w = (nWet == 1) ? t1*t2 : (1 - t1*t2);
            const vector Aw = w*At;
            sumA += Aw;
            sumV += Aw & (*p0 - base);
            // the cut segment in the orientation of the wetted part's
            // boundary: q1 -> q2 (one wet vertex), q2 -> q1 (two); with s
            // the orientation of the triangle itself
            const vector r1 = q1 - base, r2 = q2 - base;
            const scalar sg = ((nWet == 1) ? s : -s);
            const scalar an = (0.5*sg)*((r1 ^ r2) & normal_);
            sumAn += an;
            sumAc += an*(r1 + r2);
            segPoints_.append(q1);
            segPoints_.append(q2);
        }


public:

    // Constructors

        explicit davofFanCellCut(const fvMesh& mesh)
        :
            mesh_(mesh),
            cellI_(-1),
            normal_(Zero),
            cutValue_(0),
            cellStatus_(-1),
            subCellVolume_(-10),
            faceArea_(Zero),
            faceCentre_(Zero),
            segPoints_(64),
            facePoints_(16),
            d_(16)
        {
            mesh.C();
            mesh.V();
            mesh.Cf();
        }


    // Member Functions

        //- Cut celli by the plane (x - x_c) . n = cutValue (n a unit
        //  vector, liquid where (x - x_c) . n > cutValue). Returns 0 (cut),
        //  -1 (all liquid), 1 (no liquid), as cutCellPLIC::calcSubCell
        label calcSubCell
        (
            const label celli,
            const scalar cutValue,
            const vector& normal
        )
        {
            cellI_ = celli;
            normal_ = normal;
            cutValue_ = cutValue;
            segPoints_.clear();
            facePoints_.clear();
            faceArea_ = Zero;
            faceCentre_ = Zero;

            const pointField& P = mesh_.points();
            const faceList& faces = mesh_.faces();
            const vectorField& Cf = mesh_.faceCentres();
            const labelUList& own = mesh_.faceOwner();
            const cell& c = mesh_.cells()[celli];
            const scalar Vc = mesh_.V()[celli];
            const point base = mesh_.C()[celli] + cutValue*normal;

            label nWetPts = 0, nPts = 0;
            vector sumA(Zero), sumAc(Zero);
            scalar sumV = 0, sumAn = 0;

            for (const label facei : c)
            {
                const face& f = faces[facei];
                const label m = f.size();
                const scalar s = (own[facei] == celli) ? 1 : -1;
                d_.clear();
                for (label i = 0; i < m; ++i)
                {
                    const scalar di = (P[f[i]] - base) & normal;
                    d_.append(di);
                    ++nPts;
                    if (di > 0) ++nWetPts;
                }
                if (m == 3)
                {
                    // a planar triangle is its own fan
                    clipTriangle
                    (
                        P[f[0]], P[f[1]], P[f[2]], d_[0], d_[1], d_[2],
                        s, base, sumA, sumV, sumAc, sumAn
                    );
                    continue;
                }
                const point& xf = Cf[facei];
                const scalar df = (xf - base) & normal;
                for (label i = 0; i < m; ++i)
                {
                    const label j = (i + 1 == m) ? 0 : i + 1;
                    clipTriangle
                    (
                        xf, P[f[i]], P[f[j]], df, d_[i], d_[j],
                        s, base, sumA, sumV, sumAc, sumAn
                    );
                }
            }

            if (nWetPts == nPts)
            {
                cellStatus_ = -1;
                subCellVolume_ = Vc;
                return cellStatus_;
            }
            if (nWetPts == 0)
            {
                cellStatus_ = 1;
                subCellVolume_ = 0;
                return cellStatus_;
            }

            const scalar A = sumA & normal;
            const scalar V = sumV/3.0;
            if (!(A > ROOTVSMALL))
            {
                // the plane touches the cell in a point or a line: the
                // cell is full or empty (as cutCellPLIC)
                if (V > 0.5*Vc)
                {
                    cellStatus_ = -1;
                    subCellVolume_ = Vc;
                }
                else
                {
                    cellStatus_ = 1;
                    subCellVolume_ = 0;
                }
                return cellStatus_;
            }
            cellStatus_ = 0;
            subCellVolume_ = V;
            // the area vector of the cut polygon, into the liquid (as
            // cutCellPLIC::faceArea)
            faceArea_ = A*normal;
            faceCentre_ =
                (mag(sumAn) > ROOTVSMALL) ? point(base + sumAc/(3.0*sumAn)) : base;
            return cellStatus_;
        }

        label cellStatus() const noexcept { return cellStatus_; }
        scalar subCellVolume() const noexcept { return subCellVolume_; }
        scalar VolumeOfFluid() const
        {
            return subCellVolume_/mesh_.V()[cellI_];
        }
        const vector& faceArea() const noexcept { return faceArea_; }
        const point& faceCentre() const noexcept { return faceCentre_; }
        scalar cutValue() const noexcept { return cutValue_; }

        //- The points of the cut polygon, sorted by the angle about its
        //  centroid (as cutCell::calcIsoFacePointsFromEdges)
        const DynamicList<point>& facePoints()
        {
            if (facePoints_.empty() && cellStatus_ == 0 && segPoints_.size() >= 2)
            {
                const vector zhat = normal_;
                vector xhat = segPoints_[0] - faceCentre_;
                xhat -= (xhat & zhat)*zhat;
                if (mag(xhat) > 0)
                {
                    xhat /= mag(xhat);
                    const vector yhat = zhat ^ xhat;
                    scalarList ang(segPoints_.size());
                    forAll(segPoints_, i)
                    {
                        const vector r = segPoints_[i] - faceCentre_;
                        ang[i] = Foam::atan2(r & yhat, r & xhat);
                    }
                    const labelList order(Foam::sortedOrder(ang));
                    facePoints_.append(segPoints_[order[0]]);
                    for (label i = 1; i < order.size(); ++i)
                    {
                        if (mag(ang[order[i]] - ang[order[i - 1]]) > 1e-8)
                        {
                            facePoints_.append(segPoints_[order[i]]);
                        }
                    }
                }
            }
            return facePoints_;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
