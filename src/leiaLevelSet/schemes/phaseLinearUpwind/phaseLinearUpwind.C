/*---------------------------------------------------------------------------*\
License
    This file is part of leia. GPL v3 or later.
\*---------------------------------------------------------------------------*/

#include "phaseLinearUpwind.H"
#include "gradScheme.H"
#include "IOdictionary.H"
#include "syncTools.H"
#include "fvMesh.H"

namespace Foam
{
    defineTypeNameAndDebug(phaseLinearUpwind, 0);

    surfaceInterpolationScheme<vector>::
        addMeshConstructorToTable<phaseLinearUpwind>
        addPhaseLinearUpwindMeshConstructorToTable_;

    surfaceInterpolationScheme<vector>::
        addMeshFluxConstructorToTable<phaseLinearUpwind>
        addPhaseLinearUpwindMeshFluxConstructorToTable_;
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::symmTensor Foam::phaseLinearUpwind::pseudoInverse(const symmTensor& dd)
{
    // Cyclic Jacobi rotations: exact for a diagonal matrix (cubic cells) and
    // well defined for equal eigenvalues.
    scalar a[3][3] =
    {
        {dd.xx(), dd.xy(), dd.xz()},
        {dd.xy(), dd.yy(), dd.yz()},
        {dd.xz(), dd.yz(), dd.zz()}
    };
    scalar v[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};

    for (label sweep = 0; sweep < 20; ++sweep)
    {
        const scalar off = sqr(a[0][1]) + sqr(a[0][2]) + sqr(a[1][2]);
        if (off <= sqr(SMALL)*magSqr(dd)) break;

        for (label p = 0; p < 2; ++p)
        {
            for (label q = p + 1; q < 3; ++q)
            {
                if (a[p][q] == 0) continue;
                const scalar th = (a[q][q] - a[p][p])/(2*a[p][q]);
                const scalar t =
                    (th >= 0 ? 1.0 : -1.0)/(mag(th) + ::sqrt(sqr(th) + 1));
                const scalar c = 1/::sqrt(sqr(t) + 1), s = t*c;
                for (label k = 0; k < 3; ++k)
                {
                    const scalar akp = a[k][p], akq = a[k][q];
                    a[k][p] = c*akp - s*akq;
                    a[k][q] = s*akp + c*akq;
                }
                for (label k = 0; k < 3; ++k)
                {
                    const scalar apk = a[p][k], aqk = a[q][k];
                    a[p][k] = c*apk - s*aqk;
                    a[q][k] = s*apk + c*aqk;
                }
                for (label k = 0; k < 3; ++k)
                {
                    const scalar vkp = v[k][p], vkq = v[k][q];
                    v[k][p] = c*vkp - s*vkq;
                    v[k][q] = s*vkp + c*vkq;
                }
            }
        }
    }

    // Rank decision. On cubic cells the ratio of the eigenvalues is 0 or at
    // least 1/2, so that the bound decides nothing there. On other cells a
    // direction that the neighbours hardly see has no gradient (upwind).
    const scalar bound = 0.1*max(a[0][0], max(a[1][1], a[2][2]));

    symmTensor inv(Zero);
    for (label k = 0; k < 3; ++k)
    {
        if (a[k][k] > bound)
        {
            inv += sqr(vector(v[0][k], v[1][k], v[2][k]))/a[k][k];
        }
    }
    return inv;
}


void Foam::phaseLinearUpwind::phaseGradients
(
    const volVectorField& U,
    const volScalarField& alpha1,
    volTensorField& G1,
    volTensorField& G2
) const
{
    const fvMesh& mesh = this->mesh();
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const volVectorField& C = mesh.C();
    const surfaceScalarField& w = mesh.weights();
    const surfaceScalarField& magSf = mesh.magSf();

    // The phase that a cell mostly holds: 1 or 2 (bit k - 1 of the masks below)
    labelList phase(mesh.nCells());
    forAll(phase, celli)
    {
        phase[celli] = (alpha1[celli] >= 0.5 ? 1 : 2);
    }

    // ... and behind every boundary face: the cell of the other side, or the
    // value of the patch
    labelList bPhase;
    syncTools::swapBoundaryCellList(mesh, phase, bPhase);
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& p = mesh.boundary()[patchi];
        if (!p.coupled())
        {
            const scalarField& pa = alpha1.boundaryField()[patchi];
            forAll(p, i)
            {
                bPhase[p.start() + i - mesh.nInternalFaces()] =
                    (pa[i] >= 0.5 ? 1 : 2);
            }
        }
    }

    // Which phases do the face neighbours of a cell hold?
    labelList seen(mesh.nCells(), Zero);
    forAll(nei, facei)
    {
        seen[own[facei]] |= phase[nei[facei]];
        seen[nei[facei]] |= phase[own[facei]];
    }
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& p = mesh.boundary()[patchi];
        const labelUList& fc = p.faceCells();
        forAll(p, i)
        {
            seen[fc[i]] |= bPhase[p.start() + i - mesh.nInternalFaces()];
        }
    }

    // One phase around the cell: the gradient of the named scheme belongs to
    // it. Two phases: a fit for each.
    labelList fit(mesh.nCells(), -1);
    label nFit = 0;
    forAll(seen, celli)
    {
        if (seen[celli] == 3)
        {
            fit[celli] = nFit++;
        }
        else
        {
            (seen[celli] == 1 ? G2 : G1)[celli] = Zero;
        }
    }

    symmTensorField dd(2*nFit, Zero);
    tensorField rhs(2*nFit, Zero);

    const auto add =
        [&](const label celli, const label k, const scalar wt,
            const vector& d, const vector& dU)
        {
            if (fit[celli] >= 0)
            {
                const label i = 2*fit[celli] + k - 1;
                dd[i] += wt*sqr(d);
                rhs[i] += wt*(d*dU);
            }
        };

    forAll(nei, facei)
    {
        const label o = own[facei], n = nei[facei];
        if (fit[o] < 0 && fit[n] < 0) continue;

        const vector d(C[n] - C[o]);
        const vector dU(U[n] - U[o]);
        const scalar s = magSf[facei]/magSqr(d);

        add(o, phase[n], (1 - w[facei])*s, d, dU);
        add(n, phase[o], w[facei]*s, d, dU);
    }

    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& p = mesh.boundary()[patchi];
        if (!p.size()) continue;   // also the empty patches in 2D

        const labelUList& fc = p.faceCells();
        const fvPatchVectorField& pU = U.boundaryField()[patchi];
        const scalarField& pw = w.boundaryField()[patchi];
        const scalarField& pMagSf = magSf.boundaryField()[patchi];
        const bool coupled = p.coupled();

        const vectorField Un(coupled ? pU.patchNeighbourField()() : pU);
        const vectorField d
        (
            coupled ? p.delta()() : vectorField(p.Cf() - p.Cn())
        );

        forAll(p, i)
        {
            const label k = bPhase[p.start() + i - mesh.nInternalFaces()];
            add
            (
                fc[i],
                k,
                (coupled ? 1 - pw[i] : 1)*pMagSf[i]/magSqr(d[i]),
                d[i],
                Un[i] - U[fc[i]]
            );
        }
    }

    forAll(fit, celli)
    {
        if (fit[celli] >= 0)
        {
            const label i = 2*fit[celli];
            G1[celli] = pseudoInverse(dd[i]) & rhs[i];
            G2[celli] = pseudoInverse(dd[i + 1]) & rhs[i + 1];
        }
    }

    G1.correctBoundaryConditions();
    G2.correctBoundaryConditions();

    DebugInfo
        << typeName << ": " << returnReduce(nFit, sumOp<label>())
        << " cells with neighbours of both phases" << endl;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::phaseLinearUpwind::phaseLinearUpwind
(
    const fvMesh& mesh,
    Istream& schemeData
)
:
    upwind<vector>(mesh, schemeData),
    gradSchemeName_(schemeData),
    alphafName_(schemeData)
{}


Foam::phaseLinearUpwind::phaseLinearUpwind
(
    const fvMesh& mesh,
    const surfaceScalarField& faceFlux,
    Istream& schemeData
)
:
    upwind<vector>(mesh, faceFlux, schemeData),
    gradSchemeName_(schemeData),
    alphafName_(schemeData)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::surfaceVectorField> Foam::phaseLinearUpwind::correction
(
    const volVectorField& U
) const
{
    const fvMesh& mesh = this->mesh();
    const surfaceScalarField& faceFlux = this->faceFlux_;

    const IOdictionary& transport =
        mesh.lookupObject<IOdictionary>("transportProperties");
    const wordList phases(transport.lookup("phases"));
    const scalar rho1 =
        dimensionedScalar("rho", dimDensity, transport.subDict(phases[0])).value();
    const scalar rho2 =
        dimensionedScalar("rho", dimDensity, transport.subDict(phases[1])).value();

    const volScalarField& alpha1 =
        mesh.lookupObject<volScalarField>(IOobject::groupName("alpha", phases[0]));
    const surfaceScalarField& alphaf =
        mesh.lookupObject<surfaceScalarField>(alphafName_);

    tmp<fv::gradScheme<vector>> tgradScheme
    (
        fv::gradScheme<vector>::New(mesh, mesh.gradScheme(gradSchemeName_))
    );
    volTensorField G1
    (
        "phaseLinearUpwind::grad1", tgradScheme().grad(U, gradSchemeName_)()
    );
    volTensorField G2("phaseLinearUpwind::grad2", G1);

    phaseGradients(U, alpha1, G1, G2);

    // Share of phase 1 in the mass flux through a face
    const auto share =
        [&](const scalar af)
        {
            const scalar a = max(scalar(0), min(scalar(1), af));
            return a*rho1/(a*rho1 + (1 - a)*rho2);
        };
    const auto extrapolate =
        [](const scalar m, const vector& d, const tensor& g1, const tensor& g2)
        {
            return vector(m*(d & g1) + (1 - m)*(d & g2));
        };

    tmp<surfaceVectorField> tcorr
    (
        new surfaceVectorField
        (
            IOobject
            (
                "phaseLinearUpwind::correction(" + U.name() + ')',
                mesh.time().timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                IOobject::NO_REGISTER
            ),
            mesh,
            dimensionedVector(U.name(), U.dimensions(), Zero)
        )
    );
    surfaceVectorField& corr = tcorr.ref();

    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const volVectorField& C = mesh.C();
    const surfaceVectorField& Cf = mesh.Cf();

    forAll(faceFlux, facei)
    {
        const label celli = (faceFlux[facei] > 0) ? own[facei] : nei[facei];
        corr[facei] = extrapolate
        (
            share(alphaf[facei]), Cf[facei] - C[celli], G1[celli], G2[celli]
        );
    }

    forAll(corr.boundaryField(), patchi)
    {
        fvsPatchVectorField& pCorr = corr.boundaryFieldRef()[patchi];
        if (!pCorr.coupled()) continue;

        const fvPatch& p = mesh.boundary()[patchi];
        const labelUList& fc = p.faceCells();
        const vectorField& pCf = Cf.boundaryField()[patchi];
        const scalarField& pFlux = faceFlux.boundaryField()[patchi];
        const scalarField& pAlphaf = alphaf.boundaryField()[patchi];
        const tensorField G1n(G1.boundaryField()[patchi].patchNeighbourField());
        const tensorField G2n(G2.boundaryField()[patchi].patchNeighbourField());
        const vectorField pd(p.delta());

        forAll(p, i)
        {
            const scalar m = share(pAlphaf[i]);
            const vector d(pCf[i] - C[fc[i]]);
            pCorr[i] =
                pFlux[i] > 0
              ? extrapolate(m, d, G1[fc[i]], G2[fc[i]])
              : extrapolate(m, d - pd[i], G1n[i], G2n[i]);
        }
    }

    return tcorr;
}
