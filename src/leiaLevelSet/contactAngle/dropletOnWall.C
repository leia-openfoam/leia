/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.
\*---------------------------------------------------------------------------*/

#include "dropletOnWall.H"
#include "addToRunTimeSelectionTable.H"
#include "surfaceFields.H"
#include "unitConversion.H"
#include "volFields.H"
#include "wallContactLine.H"

namespace Foam
{
namespace functionObjects
{
    defineTypeNameAndDebug(dropletOnWall, 0);
    addToRunTimeSelectionTable(functionObject, dropletOnWall, dictionary);
}
}


Foam::functionObjects::dropletOnWall::dropletOnWall
(
    const word& name,
    const Time& runTime,
    const dictionary& dict
)
:
    fvMeshFunctionObject(name, runTime, dict)
{
    read(dict);
    if (Pstream::master())
    {
        file_.reset(new OFstream(runTime.globalPath()/"dropletOnWall.csv"));
        file_() << "TIME,POINTS,RADIUS_MEAN,RADIUS_MIN,RADIUS_MAX,ANGLE_MEAN,"
            << "ANGLE_MIN,ANGLE_MAX,HEIGHT,LIQUID_VOLUME,WETTED_AREA,"
            << "FORCE_RADIAL,FORCE_MAGNITUDE,FORCE_MAGNITUDE_WALL,WALL_SPEED_MAX"
            << endl;
        file_().precision(12);
    }
}


bool Foam::functionObjects::dropletOnWall::read(const dictionary& dict)
{
    fvMeshFunctionObject::read(dict);
    patchName_ = dict.get<word>("patch");
    psiName_ = dict.getOrDefault<word>("psi", "psi");
    alphaName_ = dict.getOrDefault<word>("alpha", "alpha.water");
    mufName_ = dict.getOrDefault<word>("muf", "muf");
    return true;
}


bool Foam::functionObjects::dropletOnWall::execute()
{
    evaluate(false);
    return true;
}


bool Foam::functionObjects::dropletOnWall::write()
{
    evaluate(true);
    return true;
}


void Foam::functionObjects::dropletOnWall::evaluate(const bool profile)
{
    const label patchi = mesh_.boundaryMesh().findPatchID(patchName_);
    if (patchi < 0)
    {
        FatalErrorInFunction
            << "no patch " << patchName_ << exit(FatalError);
    }
    const fvPatch& p = mesh_.boundary()[patchi];
    const auto& psi = mesh_.lookupObject<volScalarField>(psiName_);
    const auto& alpha = mesh_.lookupObject<volScalarField>(alphaName_);
    const auto& U = mesh_.lookupObject<volVectorField>("U");
    const auto& muf = mesh_.lookupObject<surfaceScalarField>(mufName_);

    // every rank holds the whole contact line
    const wallContactLine line(p, psi.primitiveField());
    const label nL = line.size();
    point X0(Zero);
    for (label k = 0; k < nL; ++k) { X0 += line.position(k)/nL; }

    const vectorField n(p.nf());
    const vectorField& Cf = p.Cf();
    const scalarField& A = p.magSf();
    const vectorField Uw(U.boundaryField()[patchi]);
    vectorField tau(U.boundaryField()[patchi].patchInternalField() - Uw);
    tau -= n*(n & tau);
    tau *= muf.boundaryField()[patchi]*p.deltaCoeffs();

    scalarField r(p.size()), tauR(p.size()), speedR(p.size());
    scalar area = 0, forceR = 0, force = 0, forceWall = 0, speed = 0;
    forAll(r, i)
    {
        vector e(Cf[i] - X0);
        e -= n[i]*(n[i] & e);
        r[i] = mag(e);
        e /= max(r[i], VSMALL);
        tauR[i] = tau[i] & e;
        speedR[i] = Uw[i] & e;

        // the wetted fraction of a square face, the interface a straight line
        const vector& g = line.wallGradient()[i];
        const scalar across = Foam::sqrt(A[i])*(mag(g.x()) + mag(g.y()) + mag(g.z()));
        const scalar wet =
            max(0, min(1, 0.5 - line.wallValue()[i]/max(across, VSMALL)));
        area += wet*A[i];
        forceR += wet*A[i]*tauR[i];
        force += wet*A[i]*mag(tau[i]);
        forceWall += A[i]*mag(tau[i]);
        speed = max(speed, mag(Uw[i]));
    }

    // the height: crossings between two cells along the wall normal
    vector in(-gSum(p.Sf()));
    in /= mag(in);
    scalar plane = -GREAT, height = 0;
    forAll(Cf, i) { plane = max(plane, Cf[i] & in); }
    reduce(plane, maxOp<scalar>());
    auto crossing = [&](const scalar a, const scalar b, const point& x, const vector& d)
    {
        if (a*b > 0 || a == b || mag(d & in) < 0.999*mag(d)) { return; }
        height = max(height, ((x + a/(a - b)*d) & in) - plane);
    };
    const vectorField& C = mesh_.C().primitiveField();
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    forAll(nei, f)
    {
        crossing(psi[own[f]], psi[nei[f]], C[own[f]], C[nei[f]] - C[own[f]]);
    }
    forAll(mesh_.boundary(), pi)
    {
        const fvPatch& pp = mesh_.boundary()[pi];
        if (!pp.coupled()) { continue; }
        const vectorField d(pp.delta());
        const scalarField o(psi.boundaryField()[pi].patchNeighbourField());
        const labelUList& fc = pp.faceCells();
        forAll(fc, i) { crossing(psi[fc[i]], o[i], C[fc[i]], d[i]); }
    }

    scalar volume = sum(alpha.primitiveField()*mesh_.V());
    reduce(volume, sumOp<scalar>());
    reduce(area, sumOp<scalar>());
    reduce(forceR, sumOp<scalar>());
    reduce(force, sumOp<scalar>());
    reduce(forceWall, sumOp<scalar>());
    reduce(speed, maxOp<scalar>());
    reduce(height, maxOp<scalar>());

    if (!profile)
    {
        scalar rSum = 0, rMin = GREAT, rMax = 0, aSum = 0, aMin = GREAT, aMax = 0;
        for (label k = 0; k < nL; ++k)
        {
            const scalar rk = mag(line.position(k) - X0);
            const scalar ak =
                radToDeg(Foam::acos(max(-1, min(1, line.cosAngle(k)))));
            rSum += rk; rMin = min(rMin, rk); rMax = max(rMax, rk);
            aSum += ak; aMin = min(aMin, ak); aMax = max(aMax, ak);
        }
        if (Pstream::master())
        {
            const label m = max(nL, label(1));
            file_() << mesh_.time().value() << ',' << nL << ',' << rSum/m << ','
                << rMin << ',' << rMax << ',' << aSum/m << ',' << aMin << ','
                << aMax << ',' << height << ',' << volume << ',' << area << ','
                << forceR << ',' << force << ',' << forceWall << ',' << speed
                << endl;
        }
        return;
    }

    auto gathered = [](const scalarField& f)
    {
        List<scalarField> all(Pstream::nProcs());
        all[Pstream::myProcNo()] = f;
        Pstream::gatherList(all);
        return all;
    };
    const List<scalarField> aR(gathered(r)), aW(gathered(line.wallValue()));
    const List<scalarField> aT(gathered(tauR)), aS(gathered(speedR));
    if (Pstream::master())
    {
        OFstream os
        (
            mesh_.time().globalPath()/("wallProfile_" + mesh_.time().timeName() + ".csv")
        );
        os.precision(10);
        os << "R,PSI_WALL,TAU_R,SPEED_R" << nl;
        forAll(aR, k)
        {
            forAll(aR[k], i)
            {
                os << aR[k][i] << ',' << aW[k][i] << ',' << aT[k][i] << ','
                    << aS[k][i] << nl;
            }
        }
    }
}

// ************************************************************************* //
