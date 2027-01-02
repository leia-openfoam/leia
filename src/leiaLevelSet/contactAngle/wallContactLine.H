/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::wallContactLine

Description
    The contact line on one wall patch and the FREE contact angle there, read
    from the cell values of the level set psi (psi < 0 in the liquid). Nothing
    is prescribed: in a flow with v.n = 0 on the wall the level set equation has
    no boundary condition, and the velocity alone changes the angle (Fricke,
    Koehne, Bothe, Physica D 394 (2019) 26, doi 10.1016/j.physd.2019.01.008,
    Remark 3 and Theorem 3).

    Cells 0, 1, 2 lie along the wall normal at h/2, 3h/2, 5h/2. Their quadratic
    gives the value w and the inward normal derivative q on the wall:
        w = 1.5 psi_0 - 0.5 psi_1 + 0.375 D,
        q = (psi_1 - psi_0 - D)/h,          D = psi_0 - 2 psi_1 + psi_2.
    With g_t, the gradient of w along the wall,
        cos(theta_d) = -n_Sigma . n_wall = q/sqrt(q^2 + |g_t|^2).
    The points of the contact line are the zeros of w between neighbouring wall
    faces. All of it is exact for a quadratic psi (w, q) and for a sphere cap.

    SCOPE (version 1). Cubes with axes along x, y, z at the wall, one cell size
    there, a wall normal to an axis; anything else is a fatal error. The points
    are gathered on every rank. The constructor is collective.

SourceFiles
    wallContactLine.C

\*---------------------------------------------------------------------------*/

#ifndef wallContactLine_H
#define wallContactLine_H

#include "fvPatch.H"
#include "volFields.H"

namespace Foam
{

class wallContactLine
{
    //- For every wall face.
    scalarField w_;
    vectorField gt_;
    vectorField Cf_;

    //- The contact line, all ranks.
    DynamicList<point> X_;
    DynamicList<scalar> cos_;
    //- Unit normal of the contact line in the wall, out of the liquid.
    DynamicList<vector> n_;

public:

    wallContactLine(const fvPatch& patch, const scalarField& psi);

    //- The value of the interior quadratic on every wall face.
    const scalarField& wallValue() const { return w_; }

    //- The gradient of the wall value along the wall, on every wall face.
    const vectorField& wallGradient() const { return gt_; }

    label size() const { return X_.size(); }

    //- Nearest point of the contact line, or -1 without a contact line.
    label nearest(const label facei) const;

    //- Distance of a wall face from the line tangent at point k, with sign.
    scalar distance(const label facei, const label k) const
    {
        return (Cf_[facei] - X_[k]) & n_[k];
    }

    const point& position(const label k) const { return X_[k]; }

    //- cos(theta_d) at point k.
    scalar cosAngle(const label k) const { return cos_[k]; }

    //- The contact line normal extended to a wall face: g_t/|g_t| there.
    vector normal(const label facei) const
    {
        return gt_[facei]/max(mag(gt_[facei]), VSMALL);
    }

    //- Mean, smallest and largest angle in degrees, and the mean distance of
    //  the points from their mean, in the log.
    void report(Ostream& os) const;
};

} // End namespace Foam

#endif
