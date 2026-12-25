/*---------------------------------------------------------------------------*\
    leia :: davof :: davofCutFaceAdvect (see davofCutFaceAdvect.H)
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
\*---------------------------------------------------------------------------*/

#include "davofCutFaceAdvect.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::davofCutFaceAdvect::davofCutFaceAdvect
(
    const fvMesh& mesh,
    const volScalarField& alpha1
)
:
    cutFaceAdvect(mesh, alpha1),
    mesh_(mesh),
    pTimes_(10),
    nTriangleFaces_(0)
{}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

// OpenFOAM v2606, cutFaceAdvect.C lines 381-517, cutFaceAdvect::
// timeIntegratedArea(fPts, pTimes, dt, magSf, Un0), with two statements
// corrected (marked). This overload is called for the triangles only.
Foam::scalar Foam::davofCutFaceAdvect::timeIntegratedTriangleArea
(
    const pointField& fPts,
    const scalarField& pTimes,
    const scalar dt,
    const scalar magSf,
    const scalar Un0
)
{
    // Initialise time integrated area returned by this function
    scalar tIntArea = 0.0;

    // Finding ordering of vertex points
    const labelList order(Foam::sortedOrder(pTimes));
    const scalar firstTime = pTimes[order.first()];
    const scalar lastTime = pTimes[order.last()];

    // Dealing with case where face is not cut by surface during time interval
    // [0,dt] because face was already passed by surface
    if (lastTime <= 0)
    {
        // If all face cuttings were in the past and cell is filling up (Un0>0)
        // then face must be full during whole time interval
        tIntArea = magSf * dt * pos0(Un0);
        return tIntArea;
    }

    // Dealing with case where face is not cut by surface during time interval
    // [0, dt] because dt is too small for surface to reach closest face point
    if (firstTime >= dt)
    {
        // If all cuttings are in the future but non of them within [0,dt] then
        // if cell is filling up (Un0 > 0) face must be empty during whole time
        // interval
        tIntArea = magSf * dt * neg(Un0);
        return tIntArea;
    }

    // Face-interface intersection line (FIIL) to be swept across face
    DynamicList<point> FIIL(3);
    // Submerged area at beginning of each sub time interval time
    scalar initialArea = 0.0;
    // Running time keeper variable for the integration process
    scalar time = 0.0;

    // Special treatment of first sub time interval
    if (firstTime > 0)
    {
        // If firstTime > 0 the face is uncut in the time interval
        // [0, firstTime] and hence fully submerged in fluid A or B.
        // If Un0 > 0 cell is filling up and it must initially be empty.
        // If Un0 < 0 cell must initially be full(y immersed in fluid A).
        time = firstTime;
        initialArea = magSf * neg(Un0);
        tIntArea = initialArea * time;
        cutPoints(fPts, pTimes, time, FIIL);
    }
    else
    {
        // If firstTime <= 0 then face is initially cut and we must
        // calculate the initial submerged area and FIIL:
        time = 0.0;
        // CORRECTED, OpenFOAM v2606 cutFaceAdvect.C line 452:
        //     calcSubFace(face(identity(pTimes.size())), fPts, pTimes, time);
        // calcSubFace returns the part with a positive value. The points the
        // interface has passed have negative arrival times, and they are the
        // submerged ones when the cell is filling (Un0 > 0), so the sign of
        // Un0 must enter, as in the commented lines 450 and 451 and in line
        // 707 of the overload for a whole face, calcSubFace(faceI,
        // -sign(Un0), time).
        const scalarField signedTimes(-sign(Un0)*pTimes);
        calcSubFace(face(identity(pTimes.size())), fPts, signedTimes, time);
        initialArea = mag(subFaceArea());
        cutPoints(fPts, pTimes, time, FIIL);
    }

    // Making sorted array of all vertex times that are between max(0,firstTime)
    // and dt and further than tSmall from the previous time.
    DynamicList<scalar> sortedTimes(pTimes.size());
    {
        scalar prevTime = time;
        const scalar tSmall = max(1e-6*dt, 10*SMALL);

        // CORRECTED, OpenFOAM v2606 cutFaceAdvect.C line 464:
        //     for (const scalar timeI : order)
        // order is the sort permutation (labelList, line 394), so the loop
        // took the labels 0, 1, 2 as times. The time is pTimes[order[i]], as
        // in lines 718 to 720 of the overload for a whole face.
        for (const label oI : order)
        {
            const scalar timeI = pTimes[oI];
            if (timeI > prevTime + tSmall && timeI <= dt)
            {
                sortedTimes.append(timeI);
                prevTime = timeI;
            }
        }
    }

    // Sweeping all quadrilaterals corresponding to the intervals defined above
    for (const scalar newTime : sortedTimes)
    {
        // New face-interface intersection line
        DynamicList<point> newFIIL(3);
        cutPoints(fPts, pTimes, newTime, newFIIL);

        // quadrilateral area coefficients
        scalar alpha = 0, beta = 0;
        quadAreaCoeffs(FIIL, newFIIL, alpha, beta);
        // Integration of area(t) = A*t^2+B*t from t = 0 to 1
        tIntArea += (newTime - time) *
                    (initialArea + sign(Un0) * (alpha/3.0 + 0.5*beta));
        // Adding quad area to submerged area
        initialArea += sign(Un0)*(alpha + beta);

        FIIL = newFIIL;
        time = newTime;
    }

    // Special treatment of last time interval
    if (lastTime > dt)
    {
        // FIIL will end up cutting the face at dt
        // New face-interface intersection line
        DynamicList<point> newFIIL(3);
        cutPoints(fPts, pTimes, dt, newFIIL);

        // quadrilateral area coefficients
        scalar alpha = 0, beta = 0;
        quadAreaCoeffs(FIIL, newFIIL, alpha, beta);
        // Integration of area(t) = A*t^2+B*t from t = 0 to 1
        tIntArea += (dt - time) *
                    (initialArea + sign(Un0)*(alpha / 3.0 + 0.5 * beta));
    }
    else
    {
        // FIIL will leave the face at lastTime and face will be fully in fluid
        // A or fluid B in the time interval from lastTime to dt.
        tIntArea += magSf*(dt - lastTime)*pos0(Un0);
    }

    return tIntArea;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar Foam::davofCutFaceAdvect::timeIntegratedFaceFlux
(
    const label faceI,
    const vector& x0,
    const vector& n0,
    const scalar Un0,
    const scalar dt,
    const scalar phi,
    const scalar magSf
)
{
    if (mag(Un0) > 1e-12)
    {
        // The arrival times and the number of their changes of direction
        // around the face: OpenFOAM v2606 cutFaceAdvect.C lines 227-260
        const face& f = mesh_.faces()[faceI];
        const label nPoints = f.size();

        pTimes_.clear();
        for (const label fi : f)
        {
            scalar value = ((mesh_.points()[fi] - x0) & n0) / Un0;
            if (mag(value) < 10 * SMALL)
            {
                value = 0;
            }
            pTimes_.append(value);
        }

        label nShifts = 0;
        forAll(pTimes_, pi)
        {
            const label oldEdgeSign =
                sign(pTimes_[(pi + 1) % nPoints] - pTimes_[pi]);
            const label newEdgeSign =
                sign(pTimes_[(pi + 2) % nPoints] - pTimes_[(pi + 1) % nPoints]);

            if (newEdgeSign != oldEdgeSign)
            {
                nShifts++;
            }
        }

        if (nShifts > 2)
        {
            // Triangle decomposition of the non-planar face: OpenFOAM v2606
            // cutFaceAdvect.C lines 266-299 with line 287 corrected
            ++nTriangleFaces_;

            scalar dVf = 0;

            const pointField fPts(f.points(mesh_.points()));
            pointField fPts_tri(3);
            scalarField pTimes_tri(3);
            fPts_tri[0] = mesh_.faceCentres()[faceI];
            pTimes_tri[0] = ((fPts_tri[0] - x0) & n0)/Un0;

            // The sum of the triangle magnitudes, for the correction below
            scalar magSfSum = 0;
            for (label pi = 0; pi < nPoints; ++pi)
            {
                magSfSum +=
                    mag
                    (
                        0.5
                       *(fPts[(pi + 1) % nPoints] - fPts_tri[0])
                       ^(fPts[pi] - fPts_tri[0])
                    );
            }

            for (label pi = 0; pi < nPoints; ++pi)
            {
                fPts_tri[1] = fPts[pi];
                pTimes_tri[1] = pTimes_[pi];
                fPts_tri[2] = fPts[(pi + 1) % nPoints];
                pTimes_tri[2] = pTimes_[(pi + 1) % nPoints];
                const scalar magSf_tri =
                    mag
                    (
                        0.5
                       *(fPts_tri[2] - fPts_tri[0])
                       ^(fPts_tri[1] - fPts_tri[0])
                    );

                // CORRECTED, OpenFOAM v2606 cutFaceAdvect.C line 287:
                //     const scalar phi_tri = phi*magSf_tri/magSf;
                // magSf is the magnitude of the face area vector, which on a
                // non-planar face is smaller than the sum of the triangle
                // magnitudes, so the triangle fluxes added up to more than
                // phi. They are normalised by the sum of the triangle
                // magnitudes.
                const scalar phi_tri = phi*magSf_tri/magSfSum;
                dVf +=
                    phi_tri/magSf_tri
                   *timeIntegratedTriangleArea
                    (
                        fPts_tri,
                        pTimes_tri,
                        dt,
                        magSf_tri,
                        Un0
                    );
            }

            return dVf;
        }
    }

    // Every other face: OpenFOAM's function, unchanged
    return cutFaceAdvect::timeIntegratedFaceFlux
    (
        faceI,
        x0,
        n0,
        Un0,
        dt,
        phi,
        magSf
    );
}


// ************************************************************************* //
