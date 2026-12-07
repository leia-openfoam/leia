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

\*---------------------------------------------------------------------------*/

#include "ringLinearNormal.H"
#include "davof.H"
#include "zoneDistribute.H"
#include "addToRunTimeSelectionTable.H"
#include "profiling.H"
#include "profilingTrigger.H"
#include "leastSquareGrad.H"
#include "davofOriginalCellIndex.H"
#include "calculatedFvPatchFields.H"
#include <algorithm>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace davofNormalModels
{
    defineTypeNameAndDebug(ringLinear, 0);
    addToRunTimeSelectionTable(davofNormalModel, ringLinear, dictionary);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::davofNormalModels::ringLinear::ringLinear
(
    const dictionary& dict,
    const reconstruction::davof& scheme
)
:
    ringArea(dict, scheme),
    passes_(dict.getOrDefault<label>("ringLinearPasses", 1)),
    correction_(dict.getOrDefault<Switch>("ringLinearCorrection", Switch(true))),
    diag_(dict.getOrDefault<Switch>("ringLinearDiag", Switch(false))),
    kernelWidth_(dict.getOrDefault<scalar>("ringLinearKernelWidth", 0)),
    gradAlpha_(dict.getOrDefault<Switch>("ringLinearGradAlpha", Switch(false))),
    explicitCentroids_(dict.getOrDefault<Switch>("ringLinearExplicitCentroids", Switch(false))),
    sameSide_(dict.getOrDefault<Switch>("ringLinearSameSide", Switch(false))),
    stencilWhenNew_(dict.getOrDefault<Switch>("ringLinearStencilWhenNew", Switch(false))),
    stencilKnown_(),
    fewSyncs_(dict.getOrDefault<Switch>("davofFewSyncs", Switch(false))),
    commReuse_(dict.getOrDefault<Switch>("ringLinearCommPatternReuse", Switch(false))),
    zonePlus_(),
    stencilOrder_(dict.getOrDefault<word>("ringLinearStencilOrder", "none")),
    origIndexPtr_(nullptr),
    lastPass_(0),
    countersLocal_(false),
    nGradAlpha_(0),
    nSameSide_(0),
    nYZero_(0),
    nNegWeight_(0),
    maxWy_(0)
{
    if (passes_ != 1 && passes_ != 2)
    {
        FatalIOErrorInFunction(dict)
            << "normalModel ringLinear: ringLinearPasses " << passes_
            << " is not 1 or 2." << exit(FatalIOError);
    }

    Info<< "davof: ringLinear kernel width " << kernelWidth_
        << (kernelWidth_ > 0 ? " (distance weight on)" : " (off)") << endl;

    if (gradAlpha_)
    {
        Info<< "davof: ringLinear gradAlpha on (gradient of alpha where the ring holds no resolved interface)" << endl;
    }

    if (explicitCentroids_)
    {
        Info<< "davof: ringLinear explicit centroids on (no first positioning)" << endl;
    }

    if (sameSide_)
    {
        Info<< "davof: ringLinear same side on (members with m_j.m_k < 0 skipped)" << endl;
    }

    if (stencilWhenNew_)
    {
        Info<< "davof: ringLinear stencil update only when an interface cell is new" << endl;
    }

    if (commReuse_)
    {
        Info<< "davof: ringLinear exchange pattern of the interface cells and their point neighbours, kept while it holds" << endl;
    }

    if (fewSyncs_)
    {
        Info<< "davof: ringLinear reductions of the fit deferred to the end of the reconstruction" << endl;
    }

    if
    (
        stencilOrder_ != "none"
     && stencilOrder_ != "ascending"
     && stencilOrder_ != "descending"
    )
    {
        FatalIOErrorInFunction(dict)
            << "ringLinearStencilOrder " << stencilOrder_
            << ": none | ascending | descending" << exit(FatalIOError);
    }
    if (stencilOrder_ != "none")
    {
        Info<< "davof: ringLinear ring members summed in " << stencilOrder_
            << " order of the undecomposed cell index" << endl;
    }
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::davofNormalModels::ringLinear::positionPlanes(const vectorField& n)
{
    // davof grants this class access to its private positionPlane (friend)
    reconstruction::davof& scheme = const_cast<reconstruction::davof&>(scheme_);
    const DynamicField<label>& labels = scheme_.interfaceLabels();
    forAll(labels, i)
    {
        scheme.positionPlane(labels[i], n[i]);
    }
    const_cast<volVectorField&>(scheme_.normal()).correctBoundaryConditions();
    const_cast<volVectorField&>(scheme_.centre()).correctBoundaryConditions();
}


void Foam::davofNormalModels::ringLinear::fit(vectorField& n, const label pass)
{
    addProfilingInFunction(geometricVoF);
    zoneDistribute& exchange = zoneDistribute::New(mesh_);
    const boolList& zone = scheme_.interfaceCell();
    // zoneCPCStencil keeps the point-neighbour stencil of every cell it has
    // computed, but its update costs two parallel point syncs at every call,
    // also when no cell of the zone is new (zoneCPCStencil::calculateStencil,
    // OpenFOAM v2606). With ringLinearStencilWhenNew the stencil is updated
    // only when some rank holds an interface cell that was never in the zone
    // (one reduction instead); the stencils, and with them every result, are
    // the same.
    bool updateStencil = true;
    bool setUp = true;
    const boolList* zoneComm = &zone;
    if (commReuse_)
    {
        // The pattern of setUpCommforZone costs a collective exchange at
        // every call. It is set up for the interface cells and their point
        // neighbours and kept until an interface cell of some rank lies
        // outside that set (one reduction per call). The stencils and the
        // values fetched for the interface cells are the same.
        const DynamicField<label>& ilabels = scheme_.interfaceLabels();
        bool outside = (zonePlus_.size() != mesh_.nCells() || mesh_.topoChanging());
        if (!outside)
        {
            for (const label celli : ilabels)
            {
                if (!zonePlus_[celli])
                {
                    outside = true;
                    break;
                }
            }
        }
        if (returnReduce(outside, orOp<bool>()))
        {
            zonePlus_.resize(mesh_.nCells());
            zonePlus_ = false;
            const labelListList& cPoints = mesh_.cellPoints();
            const labelListList& pCells = mesh_.pointCells();
            for (const label celli : ilabels)
            {
                zonePlus_[celli] = true;
                for (const label pointi : cPoints[celli])
                {
                    for (const label cellj : pCells[pointi])
                    {
                        zonePlus_[cellj] = true;
                    }
                }
            }
            zoneComm = &zonePlus_;
            Info<< "davof: ringLinear exchange pattern set up" << endl;
        }
        else
        {
            setUp = false;
        }
    }
    else
    {
        if (stencilWhenNew_)
        {
            if (stencilKnown_.size() != mesh_.nCells() || mesh_.topoChanging())
            {
                stencilKnown_.clear();
                stencilKnown_.resize(mesh_.nCells());
            }
            bool anyNew = false;
            for (const label celli : scheme_.interfaceLabels())
            {
                if (!stencilKnown_.test(celli))
                {
                    anyNew = true;
                    break;
                }
            }
            updateStencil = returnReduce(anyNew, orOp<bool>());
            if (updateStencil)
            {
                for (const label celli : scheme_.interfaceLabels())
                {
                    stencilKnown_.set(celli);
                }
            }
        }
    }
    if (setUp)
    {
        profilingTrigger pS("ringLinear::fit::setup");
        exchange.setUpCommforZone(*zoneComm, updateStencil);
    }

    const volVectorField& centre = scheme_.centre();
    const volVectorField& normal = scheme_.normal();

    // m_j of the interface cells (mInterface_, zero elsewhere), the planes
    // and their centroids x_j of the ring cells
    profilingTrigger pX("ringLinear::fit::exchange");
    const Map<vector> mapM(exchange.getDatafromOtherProc(zone, mInterface_));
    const Map<vector> mapX(exchange.getDatafromOtherProc(zone, centre));
    const Map<vector> mapN(exchange.getDatafromOtherProc(zone, normal));

    const volScalarField& alpha1 = scheme_.alpha1();
    Map<scalar> mapA;
    Map<vector> mapCC;
    if (gradAlpha_)
    {
        mapA = exchange.getDatafromOtherProc(zone, alpha1);
        mapCC = exchange.getDatafromOtherProc(zone, mesh_.C());
    }
    pX.stop();
    leastSquareGrad<scalar> lsGrad("polyDegree1", mesh_.geometricD());
    DynamicField<vector> gcs(100);
    DynamicField<scalar> gas(100);
    label nGrad = 0;

    const labelListList& stencil = exchange.getStencil();
    const DynamicField<label>& labels = scheme_.interfaceLabels();
    const vectorField& C = mesh_.cellCentres();

    // ringLinearStencilOrder: the ring of a cell in the order of the
    // undecomposed cell index of its members (independent of the
    // decomposition and of the zone zoneCPCStencil built the stencil for)
    const bool ordered = (stencilOrder_ != "none");
    const bool descending = (stencilOrder_ == "descending");
    Map<scalar> mapO;
    if (ordered)
    {
        if (!origIndexPtr_)
        {
            origIndexPtr_.reset
            (
                new volScalarField
                (
                    IOobject
                    (
                        "davofOrigCellIndex",
                        mesh_.time().timeName(),
                        mesh_,
                        IOobject::NO_READ,
                        IOobject::NO_WRITE,
                        IOobject::NO_REGISTER
                    ),
                    mesh_,
                    dimensionedScalar(dimless, Zero),
                    calculatedFvPatchScalarField::typeName
                )
            );
            const labelList id(davofOriginalCellIndex(mesh_));
            scalarField& f = origIndexPtr_->primitiveFieldRef();
            forAll(id, celli)
            {
                f[celli] = scalar(id[celli]);
            }
            origIndexPtr_->correctBoundaryConditions();
        }
        mapO = exchange.getDatafromOtherProc(zone, *origIndexPtr_);
    }
    labelList ordRing;
    DynamicList<std::pair<scalar, label>> keyed(32);
    auto ringOf = [&](const label celli) -> const labelList&
    {
        if (!ordered) return stencil[celli];
        // the cell itself stays first (zoneCPCStencil puts it first)
        const label own = exchange.globalNumbering().toGlobal(celli);
        keyed.clear();
        for (const label gblIdx : stencil[celli])
        {
            const scalar key =
                (gblIdx == own)
              ? (descending ? GREAT : -GREAT)
              : exchange.getValue(*origIndexPtr_, mapO, gblIdx);
            keyed.append(std::pair<scalar, label>(key, gblIdx));
        }
        std::sort
        (
            keyed.begin(),
            keyed.end(),
            [descending]
            (
                const std::pair<scalar, label>& a,
                const std::pair<scalar, label>& b
            )
            {
                return descending ? (a.first > b.first) : (a.first < b.first);
            }
        );
        ordRing.resize(keyed.size());
        forAll(keyed, j)
        {
            ordRing[j] = keyed[j].second;
        }
        return ordRing;
    };

    const bool is2D = (mesh_.nGeometricD() == 2);
    vector e(Zero);
    if (is2D)
    {
        const Vector<label>& gd = mesh_.geometricD();
        for (direction d = 0; d < 3; ++d)
        {
            if (gd[d] == -1) e[d] = 1;
        }
    }
    const label minHold = is2D ? 2 : 3;

    DynamicList<vector> ms(32);
    DynamicList<vector> xs(32);
    DynamicList<scalar> ws(32);
    DynamicList<scalar> q1s(32);
    DynamicList<scalar> q2s(32);

    label nSame = 0;
    label nYZero = 0;       // y = 0 by the solvability condition
    label nNegWeight = 0;   // a negative weight for some j
    scalar maxWy = 0;       // max over cells of max_j |W (q_j - qbar).y|

    vectorField nNew(labels.size(), Zero);
    profilingTrigger pL("ringLinear::fit::loop");

    forAll(labels, i)
    {
        const label celli = labels[i];
        const point xk = (mag(normal[celli]) > 0) ? centre[celli] : C[celli];
        const labelList& ring = ringOf(celli);

        if (gradAlpha_)
        {
            scalar aMin = GREAT;
            scalar aMax = -GREAT;
            for (const label gblIdx : ring)
            {
                const scalar aj = exchange.getValue(alpha1, mapA, gblIdx);
                aMin = min(aMin, aj);
                aMax = max(aMax, aj);
            }
            if (!(aMax > 0.5 && aMin < 0.5))
            {
                gcs.clear();
                gas.clear();
                for (const label gblIdx : ring)
                {
                    gcs.append(exchange.getValue(mesh_.C(), mapCC, gblIdx));
                    gas.append(exchange.getValue(alpha1, mapA, gblIdx));
                }
                gcs -= C[celli];
                const vector g = lsGrad.grad(gcs, gas);
                const scalar gMag = mag(g);
                if (gMag > 0 && gMag < ROOTVGREAT)
                {
                    nNew[i] = g/gMag;
                    ++nGrad;
                    continue;
                }
            }
        }

        const vector mk = mInterface_[celli];
        bool skipped = false;
        ms.clear(); xs.clear(); ws.clear();
        scalar W = 0;
        vector msum(Zero);
        for (const label gblIdx : ring)
        {
            const vector nk = exchange.getValue(normal, mapN, gblIdx);
            if (!(mag(nk) > 0)) continue;       // holds no plane
            const vector mj = exchange.getValue(mInterface_, mapM, gblIdx);
            if (sameSide_ && (mj & mk) < 0)
            {
                skipped = true;
                continue;
            }
            const vector xj = exchange.getValue(centre, mapX, gblIdx);
            scalar g = 1;
            if (kernelWidth_ > 0)
            {
                g = Foam::exp
                (
                    -sqr(mag(xj - xk)/(kernelWidth_*Foam::cbrt(mesh_.V()[celli])))
                );
            }
            ms.append(g*mj);
            xs.append(xj);
            ws.append(g*mag(mj));
            W += g*mag(mj);
            msum += g*mj;
        }
        if (skipped) ++nSame;

        if (!(W > 0))
        {
            continue;   // no weight: no normal (nNew stays zero)
        }

        const vector abar = msum/W;
        const scalar abarMag = mag(abar);
        if (!(abarMag > 0))
        {
            continue;
        }
        vector nbar = abar/abarMag;

        // The frame and the in-surface coordinates of the ring's centroids
        vector t1, t2;
        if (is2D)
        {
            nbar -= (nbar & e)*e;
            const scalar nbMag = mag(nbar);
            if (nbMag > 0)
            {
                nbar /= nbMag;
            }
            t1 = nbar ^ e;
            const scalar t1Mag = mag(t1);
            if (t1Mag > 0)
            {
                t1 /= t1Mag;
            }
            t2 = Zero;
        }
        else
        {
            davofNormalModel::frameOf(nbar, t1, t2);
        }

        q1s.clear(); q2s.clear();
        scalar q1bar = 0, q2bar = 0;
        forAll(xs, j)
        {
            const vector d = xs[j] - xk;
            const scalar q1 = (d & t1);
            const scalar q2 = is2D ? scalar(0) : (d & t2);
            q1s.append(q1);
            q2s.append(q2);
            q1bar += ws[j]*q1;
            q2bar += ws[j]*q2;
        }
        q1bar /= W;
        q2bar /= W;

        scalar c11 = 0, c12 = 0, c22 = 0;
        forAll(q1s, j)
        {
            const scalar d1 = q1s[j] - q1bar;
            const scalar d2 = q2s[j] - q2bar;
            c11 += ws[j]*d1*d1;
            c12 += ws[j]*d1*d2;
            c22 += ws[j]*d2*d2;
        }

        scalar y1 = 0, y2 = 0;
        bool solvable = (ms.size() >= minHold);
        if (correction_)
        {
            if (solvable)
            {
                if (is2D)
                {
                    if (c11 != 0) { y1 = q1bar/c11; } else { solvable = false; }
                }
                else
                {
                    const scalar det = c11*c22 - c12*c12;
                    if (det != 0)
                    {
                        y1 = (c22*q1bar - c12*q2bar)/det;
                        y2 = (c11*q2bar - c12*q1bar)/det;
                    }
                    else
                    {
                        solvable = false;
                    }
                }
            }
            if (!solvable) ++nYZero;
        }

        vector a(Zero);
        bool neg = false;
        forAll(ms, j)
        {
            const scalar wy =
                (y1*(q1s[j] - q1bar) + y2*(q2s[j] - q2bar));
            const scalar wgt = 1.0/W - wy;
            a += ms[j]*wgt;
            if (wgt < 0) neg = true;
            maxWy = max(maxWy, mag(W*wy));
        }
        if (neg) ++nNegWeight;

        const scalar aMag = mag(a);
        nNew[i] = (aMag > 0) ? a/aMag : vector(Zero);
    }

    pL.stop();
    n = nNew;
    nYZero_ = nYZero;
    nNegWeight_ = nNegWeight;
    maxWy_ = maxWy;
    nGradAlpha_ = nGrad;
    nSameSide_ = nSame;
    lastPass_ = pass;
    countersLocal_ = true;
    if (!(fewSyncs_ && passes_ == 1))
    {
        reduceAndReport();
    }
}


void Foam::davofNormalModels::ringLinear::reduceAndReport()
{
    if (!countersLocal_)
    {
        return;
    }
    countersLocal_ = false;
    profilingTrigger pR("ringLinear::fit::reduce and report");
    reduce(nYZero_, sumOp<label>());
    reduce(nNegWeight_, sumOp<label>());
    reduce(maxWy_, maxOp<scalar>());
    reduce(nGradAlpha_, sumOp<label>());
    reduce(nSameSide_, sumOp<label>());
    if (gradAlpha_)
    {
        Info<< "davof: ringLinear gradAlpha in " << nGradAlpha_ << " of "
            << returnReduce(scheme_.interfaceLabels().size(), sumOp<label>())
            << " interface cells" << endl;
    }
    if (sameSide_)
    {
        Info<< "davof: ringLinear same side skipped members in " << nSameSide_
            << " interface cells" << endl;
    }
    if (diag_)
    {
        Info<< "davof: ringLinear pass " << lastPass_ << ": y = 0 by solvability in "
            << nYZero_ << " interface cells, negative weight in " << nNegWeight_
            << ", max |W (q - qbar).y| " << maxWy_ << endl;
    }
}


void Foam::davofNormalModels::ringLinear::endOfReconstruct()
{
    reduceAndReport();
}


void Foam::davofNormalModels::ringLinear::modelNormals
(
    const scalar,
    vectorField& n
)
{
    addProfilingInFunction(geometricVoF);

    // Stage 1: the ring sums d_k (the ringArea normals, un-normalised here:
    // the positioning normalises), the planes positioned along them
    if (explicitCentroids_)
    {
        // m_j of the interface cells; the explicit planes' centroids as the
        // planes of the ring (normal_ non-zero marks a member of the fit)
        fillInterfaceNormals();
        reconstruction::davof& scheme =
            const_cast<reconstruction::davof&>(scheme_);
        volVectorField& normal = const_cast<volVectorField&>(scheme_.normal());
        volVectorField& centre = const_cast<volVectorField&>(scheme_.centre());
        const DynamicField<label>& labels = scheme_.interfaceLabels();
        const volVectorField& mA = scheme_.areaNormal();
        forAll(labels, i)
        {
            const label celli = labels[i];
            if (scheme.explicitCut_[i])
            {
                normal[celli] = mA[celli];
                centre[celli] = scheme.explicitCentre_[i];
            }
            else
            {
                normal[celli] = Zero;
                centre[celli] = Zero;
            }
        }
        // no boundary correction here: the fit reads the ring through zoneDistribute and reconstruct() corrects both fields at its end
        n.resize(labels.size());
    }
    else
    {
        ringAreaNormals(scheme_, mInterface_, filled_, n);
        positionPlanes(n);
    }

    // Stage 2 (and 3 between the passes)
    for (label pass = 1; pass <= passes_; ++pass)
    {
        fit(n, pass);
        if (pass < passes_)
        {
            positionPlanes(n);
        }
    }
}


// ************************************************************************* //
