/*---------------------------------------------------------------------------*\
  inv-warpedcut: TEST INSTRUMENT, not part of leia and not part of OpenFOAM.

  A replacement of ONE member function of OpenFOAM v2606,

      Foam::scalar Foam::cutFaceAdvect::timeIntegratedArea
      (const pointField&, const scalarField&, scalar, scalar, scalar)

  (src/transportModels/geometricVoF, cutFaceAdvect.C lines 381-517; J. Roenby,
  H. Bredmose, H. Jasak, A computational method for sharp interface advection,
  R. Soc. Open Sci. 3 (2016) 160405, doi:10.1098/rsos.160405; H. Scheufler,
  J. Roenby, Accurate and efficient surface reconstruction from volume
  fraction data on general meshes, J. Comput. Phys. 383 (2019) 1-23,
  doi:10.1016/j.jcp.2019.01.009), loaded with LD_PRELOAD so that the call in
  cutFaceAdvect::timeIntegratedFaceFlux (cutFaceAdvect.C line 290, bound
  through the PLT) reaches this definition. This overload is called only for
  the triangles (x_f, v_i, v_i+1) of a face whose arrival times change
  direction more than twice (nShifts > 2, cutFaceAdvect.C lines 266-299).

  The body is the original with two switches, environment variable WC_TRIFIX:
      0  the original statements (gate: results bit-identical to no preload)
      1  bit 0: the vertex times between the first sub-interval and dt are
         taken from pTimes[order[i]] as in the overload for a whole face
         (cutFaceAdvect.C lines 718-720); the original line 464,
         "for (const scalar timeI : order)", uses the sort permutation itself
         as the time
      2  bit 1: the initial submerged area is cut with -sign(Un0)*pTimes as in
         the overload for a whole face (cutFaceAdvect.C line 707) and as the
         commented lines 450-451 say; the original line 452 passes pTimes, so
         that for Un0 > 0 the part NOT yet reached by the interface is taken
      3  both
      4  bit 2: the volume dVf of a face (timeIntegratedFaceFlux, replaced
         below) is clipped to the interval between 0 and phi*dt
      7  all three
      8  bit 3 (Addendum B): on the triangle path the flux of a triangle is
         phi*|S_tri|/sum_t |S_t| instead of phi*|S_tri|/|S_f| (line 287)
     11  bits 0, 1 and 3: the three corrections without the clip
  Every call evaluates the original and the variant with both switches and
  counts the differences; the totals are printed to stderr when the process
  ends (lines WCFIX).
\*---------------------------------------------------------------------------*/

#include "cutFaceAdvect.H"
#include "SortableList.H"
#include <cstdio>
#include <cstdlib>

namespace
{
    struct wcFixStats
    {
        int mode;
        unsigned long nCalls, nDiffer, nAbove0, nAbove3, nBelow0, nBelow3;
        double sumAbsDiff, sumDiff, maxRel0, maxRel3, minRel0, minRel3;

        wcFixStats()
        :
            mode(0), nCalls(0), nDiffer(0), nAbove0(0), nAbove3(0),
            nBelow0(0), nBelow3(0), sumAbsDiff(0), sumDiff(0),
            maxRel0(0), maxRel3(0), minRel0(0), minRel3(0)
        {
            const char* e = std::getenv("WC_TRIFIX");
            if (e) mode = std::atoi(e);
            if (mode < 0 || mode > 15) mode = 0;
            char b[160];
            std::snprintf(b, sizeof(b), "WCFIX loaded mode %d\n", mode);
            std::fputs(b, stderr);
        }

        ~wcFixStats()
        {
            char b[640];
            std::snprintf
            (
                b, sizeof(b),
                "WCFIX mode %d calls %lu differ %lu original: above %lu "
                "below0 %lu maxRel %.6e minRel %.6e | bothFixed: above %lu "
                "below0 %lu maxRel %.6e minRel %.6e | sum(orig-fixed)/(magSf "
                "dt) %.6e sum|orig-fixed|/(magSf dt) %.6e\n",
                mode, nCalls, nDiffer, nAbove0, nBelow0, maxRel0, minRel0,
                nAbove3, nBelow3, maxRel3, minRel3, sumDiff, sumAbsDiff
            );
            std::fputs(b, stderr);
        }
    };

    wcFixStats wcFix;
}


Foam::scalar Foam::cutFaceAdvect::timeIntegratedArea
(
    const pointField& fPts,
    const scalarField& pTimes,
    const scalar dt,
    const scalar magSf,
    const scalar Un0
)
{
    auto area = [&](const bool fixLoop, const bool fixSign) -> scalar
    {
        // Initialise time integrated area returned by this function
        scalar tIntArea = 0.0;

        // Finding ordering of vertex points
        const labelList order(Foam::sortedOrder(pTimes));
        const scalar firstTime = pTimes[order.first()];
        const scalar lastTime = pTimes[order.last()];

        if (lastTime <= 0)
        {
            tIntArea = magSf * dt * pos0(Un0);
            return tIntArea;
        }

        if (firstTime >= dt)
        {
            tIntArea = magSf * dt * neg(Un0);
            return tIntArea;
        }

        DynamicList<point> FIIL(3);
        scalar initialArea = 0.0;
        scalar time = 0.0;

        if (firstTime > 0)
        {
            time = firstTime;
            initialArea = magSf * neg(Un0);
            tIntArea = initialArea * time;
            cutPoints(fPts, pTimes, time, FIIL);
        }
        else
        {
            time = 0.0;
            if (fixSign)
            {
                const scalarField signedTimes(-sign(Un0)*pTimes);
                calcSubFace
                (
                    face(identity(pTimes.size())), fPts, signedTimes, time
                );
            }
            else
            {
                calcSubFace
                (
                    face(identity(pTimes.size())), fPts, pTimes, time
                );
            }
            initialArea = mag(subFaceArea());
            cutPoints(fPts, pTimes, time, FIIL);
        }

        DynamicList<scalar> sortedTimes(pTimes.size());
        {
            scalar prevTime = time;
            const scalar tSmall = max(1e-6*dt, 10*SMALL);

            if (fixLoop)
            {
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
            else
            {
                for (const scalar timeI : order)
                {
                    if (timeI > prevTime + tSmall && timeI <= dt)
                    {
                        sortedTimes.append(timeI);
                        prevTime = timeI;
                    }
                }
            }
        }

        for (const scalar newTime : sortedTimes)
        {
            DynamicList<point> newFIIL(3);
            cutPoints(fPts, pTimes, newTime, newFIIL);

            scalar alpha = 0, beta = 0;
            quadAreaCoeffs(FIIL, newFIIL, alpha, beta);
            tIntArea += (newTime - time) *
                        (initialArea + sign(Un0) * (alpha/3.0 + 0.5*beta));
            initialArea += sign(Un0)*(alpha + beta);

            FIIL = newFIIL;
            time = newTime;
        }

        if (lastTime > dt)
        {
            DynamicList<point> newFIIL(3);
            cutPoints(fPts, pTimes, dt, newFIIL);

            scalar alpha = 0, beta = 0;
            quadAreaCoeffs(FIIL, newFIIL, alpha, beta);
            tIntArea += (dt - time) *
                        (initialArea + sign(Un0)*(alpha / 3.0 + 0.5 * beta));
        }
        else
        {
            tIntArea += magSf*(dt - lastTime)*pos0(Un0);
        }

        return tIntArea;
    };

    const int mode = wcFix.mode & 3;
    scalar a0, a3, ret;
    if (mode == 0)
    {
        a3 = area(true, true);
        a0 = area(false, false);
        ret = a0;
    }
    else if (mode == 3)
    {
        a0 = area(false, false);
        a3 = area(true, true);
        ret = a3;
    }
    else
    {
        a0 = area(false, false);
        a3 = area(true, true);
        ret = area(mode & 1, mode & 2);
    }

    const scalar ref = magSf*dt;
    if (ref > 0)
    {
        const double r0 = a0/ref, r3 = a3/ref;
        ++wcFix.nCalls;
        if (mag(r0 - r3) > 1e-12) ++wcFix.nDiffer;
        if (r0 > 1 + 1e-10) ++wcFix.nAbove0;
        if (r3 > 1 + 1e-10) ++wcFix.nAbove3;
        if (r0 < -1e-10) ++wcFix.nBelow0;
        if (r3 < -1e-10) ++wcFix.nBelow3;
        if (wcFix.nCalls == 1 || r0 > wcFix.maxRel0) wcFix.maxRel0 = r0;
        if (wcFix.nCalls == 1 || r3 > wcFix.maxRel3) wcFix.maxRel3 = r3;
        if (wcFix.nCalls == 1 || r0 < wcFix.minRel0) wcFix.minRel0 = r0;
        if (wcFix.nCalls == 1 || r3 < wcFix.minRel3) wcFix.minRel3 = r3;
        wcFix.sumDiff += r0 - r3;
        wcFix.sumAbsDiff += mag(r0 - r3);
    }

    return ret;
}


// The second replaced member function: cutFaceAdvect::timeIntegratedFaceFlux
// (faceI, x0, n0, Un0, dt, phi, magSf), cutFaceAdvect.C lines 187-331, the
// original statements (the warning of the branch nShifts == 1 is left out).
// It counts, by path, the faces whose volume dVf lies outside the interval
// between 0 and phi*dt, and with bit 2 of WC_TRIFIX (value 4) it clips dVf
// to that interval.
//   path 1  nShifts 0 or 2 (whole face), 2  nShifts > 2 (triangles about
//   x_f), 3  other nShifts (returns 0), 4  |Un0| <= 1e-12 (static sub-face)
namespace
{
    struct wcFluxStats
    {
        unsigned long n[5], above[5], negative[5];
        double maxRel[5], minRel[5], sumExcess[5];

        wcFluxStats()
        {
            for (int i = 0; i < 5; ++i)
            {
                n[i] = above[i] = negative[i] = 0;
                maxRel[i] = minRel[i] = sumExcess[i] = 0;
            }
        }

        ~wcFluxStats()
        {
            for (int i = 1; i < 5; ++i)
            {
                char b[400];
                std::snprintf
                (
                    b, sizeof(b),
                    "WCFLUX mode %d path %d faces %lu above %lu negative %lu "
                    "maxRel %.6e minRel %.6e sumExcessRel %.6e\n",
                    wcFix.mode, i, n[i], above[i], negative[i], maxRel[i],
                    minRel[i], sumExcess[i]
                );
                std::fputs(b, stderr);
            }
        }
    };

    wcFluxStats wcFlux;
}


Foam::scalar Foam::cutFaceAdvect::timeIntegratedFaceFlux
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
    clearStorage();

    const face& f = mesh_.faces()[faceI];
    const label nPoints = f.size();

    scalar dVf = 0;
    int path = 0;

    if (mag(Un0) > 1e-12)
    {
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

        if (nShifts == 2 || nShifts == 0)
        {
            path = 1;
            dVf = phi / magSf * timeIntegratedArea(faceI, dt, magSf, Un0);
        }
        else if (nShifts >  2) // triangle decompose the non planar face
        {
            path = 2;
            // the original reads pTimes_ after calcSubFace has cleared it
            // (the storage stays), a copy gives the same values
            scalarField pT(nPoints);
            forAll(pT, pi)
            {
                pT[pi] = pTimes_[pi];
            }
            const pointField fPts(f.points(mesh_.points()));
            pointField fPts_tri(3);
            scalarField pTimes_tri(3);
            fPts_tri[0] = mesh_.faceCentres()[faceI];
            pTimes_tri[0] = ((fPts_tri[0] - x0) & n0)/Un0;
            // bit 3 of WC_TRIFIX (value 8): the flux of a triangle is
            // phi*|S_tri|/sum_t |S_t| instead of phi*|S_tri|/|S_f|, so that
            // the triangle fluxes add up to phi on a non-planar face
            scalar magSfSum = magSf;
            if (wcFix.mode & 8)
            {
                magSfSum = 0;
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
            }
            for (label pi = 0; pi < nPoints; ++pi)
            {
                fPts_tri[1] = fPts[pi];
                pTimes_tri[1] = pT[pi];
                fPts_tri[2] = fPts[(pi + 1) % nPoints];
                pTimes_tri[2] = pT[(pi + 1) % nPoints];
                const scalar magSf_tri =
                    mag
                    (
                        0.5
                       *(fPts_tri[2] - fPts_tri[0])
                       ^(fPts_tri[1] - fPts_tri[0])
                    );

                const scalar phi_tri = phi*magSf_tri/magSfSum;
                dVf +=
                    phi_tri/magSf_tri
                   *timeIntegratedArea
                    (
                        fPts_tri,
                        pTimes_tri,
                        dt,
                        magSf_tri,
                        Un0
                    );
            }
        }
        else
        {
            path = 3;
        }
    }
    else
    {
        path = 4;
        calcSubFace(faceI, -n0, x0);
        const scalar alphaf = mag(subFaceArea() / magSf);
        dVf = phi * dt * alphaf;
    }

    const scalar ref = phi*dt;
    if (ref != 0)
    {
        const double r = dVf/ref;
        ++wcFlux.n[path];
        if (r > 1 + 1e-10)
        {
            ++wcFlux.above[path];
            wcFlux.sumExcess[path] += r - 1;
        }
        if (r < -1e-10) ++wcFlux.negative[path];
        if (wcFlux.n[path] == 1 || r > wcFlux.maxRel[path])
        {
            wcFlux.maxRel[path] = r;
        }
        if (wcFlux.n[path] == 1 || r < wcFlux.minRel[path])
        {
            wcFlux.minRel[path] = r;
        }
    }

    if (wcFix.mode & 4)
    {
        if (ref >= 0)
        {
            dVf = min(max(dVf, scalar(0)), ref);
        }
        else
        {
            dVf = max(min(dVf, scalar(0)), ref);
        }
    }

    return dVf;
}

// ************************************************************************* //
