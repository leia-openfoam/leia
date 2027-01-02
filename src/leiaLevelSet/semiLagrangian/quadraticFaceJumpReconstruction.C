/*---------------------------------------------------------------------------*\
    See quadraticFaceJumpReconstruction.H
\*---------------------------------------------------------------------------*/

#include "quadraticFaceJumpReconstruction.H"
#include "addToRunTimeSelectionTable.H"
#include "syncTools.H"
#include "globalIndex.H"
#include "HashSet.H"
#include "OFstream.H"
#include <algorithm>

namespace Foam
{
    defineTypeNameAndDebug(quadraticFaceJumpReconstruction, 0);
    addToRunTimeSelectionTable(slReconstruction, quadraticFaceJumpReconstruction, Mesh);
}

Foam::quadraticFaceJumpReconstruction::quadraticFaceJumpReconstruction
(
    const fvMesh& mesh
)
:
    Parent(mesh),
    built_(false),
    allLocalFits_(false)
{}


// Modified Gram-Schmidt on the scaled, weighted design matrix. Store
// the operator in physical units so each subsequent update is a dot
// product against differences. The same row ordering defines g and H.
bool Foam::quadraticFaceJumpReconstruction::factor
(
    const label c,
    const List<vector>& centres
)
{
    const labelList& row = rows_[c];
    const label dim = directions_.size();
    const label m = dim + dim*(dim+1)/2;
    if (row.size() < m) return false;

    const scalar h = Foam::cbrt(mesh_.V()[c]);
    auto& q = weights_[c];
    q.setSize(row.size());
    scalarField w(row.size());
    forAll(row, i)
    {
        const vector d = (centres[row[i]] - centres[c])/h;
        if (magSqr(d) <= VSMALL) return false;
        w[i] = 1/(magSqr(d)*mag(d));
        label k = 0;
        for (const label a : directions_) q[i][k++] = w[i]*d[a];
        for (const label a : directions_)
        for (const label b : directions_)
        {
            if (a <= b) q[i][k++] = w[i]*d[a]*d[b]*(a == b ? 0.5 : 1);
        }
    }

    scalar r[9][9] = {};
    for (label k=0; k<m; ++k)
    {
        scalar norm = 0;
        for (const auto& v : q) norm += sqr(v[k]);
        for (label j=0; j<k; ++j)
        {
            for (const auto& v : q) r[j][k] += v[j]*v[k];
            for (auto& v : q) v[k] -= r[j][k]*v[j];
        }
        scalar pivot = 0;
        for (const auto& v : q) pivot += sqr(v[k]);
        if (pivot <= 1e-10*norm) return false;
        r[k][k] = Foam::sqrt(pivot);
        for (auto& v : q) v[k] /= r[k][k];
    }
    forAll(q, i)
    {
        for (label j=m-1; j>=0; --j)
        {
            for (label k=j+1; k<m; ++k) q[i][j] -= r[j][k]*q[i][k];
            q[i][j] /= r[j][j];
        }
        for (label k=0; k<m; ++k) q[i][k] *= w[i]/(k < dim ? h : h*h);
    }
    return true;
}


void Foam::quadraticFaceJumpReconstruction::build()
{
    const label n = mesh_.nCells();
    const auto& patches = mesh_.boundary();
    FixedList<scalar, 27> v;
    localFit_.setSize(n, false);
    label count = 0;
    forAll(localFit_, c)
    {
        localFit_[c] = !(tensor_.size() && tensor_[c]) && !latticeValues(c, v);
        count += localFit_[c];
    }
    reduce(count, sumOp<label>());
    const label total = returnReduce(n, sumOp<label>());
    auto record = [&](label failed)
    {
        if (Pstream::master())
        {
            OFstream file(mesh_.time().path()/"slFaceJumpCounts.csv");
            file << "cells,tensor,faceJump,incomplete" << nl << total << ','
                 << total-count << ',' << count-failed << ',' << failed << nl;
        }
    };
    if (!count)
    {
        record(0);
        built_ = true;
        return;
    }

    for (label a=0; a<3; ++a)
    {
        if (mesh_.geometricD()[a] > 0) directions_.append(a);
    }

    // Global ids of cells in the point stencil. Boundary face slots
    // are not cell data. Distribute ordinary face adjacency as well,
    // including across processor boundaries for the second ring.
    const globalIndex numbering(n);
    const auto& pointMap = stencil_.map();
    labelList ids(pointMap.constructSize(), -1);
    labelList ownId(n);
    forAll(ownId,c) ownId[c] = ids[c] = numbering.toGlobal(c);
    pointMap.distribute(ids);
    labelList other;
    syncTools::swapBoundaryCellList(mesh_, ownId, other);
    labelListList adjacent(pointMap.constructSize());
    const label ni = mesh_.nInternalFaces();
    const auto& owner = mesh_.faceOwner();
    const auto& neighbour = mesh_.faceNeighbour();
    forAll(neighbour,f)
    {
        adjacent[owner[f]].append(ownId[neighbour[f]]);
        adjacent[neighbour[f]].append(ownId[owner[f]]);
    }
    for (const auto& patch : patches)
    {
        if (!patch.coupled()) continue;
        forAll(patch,i)
        {
            const label f = patch.start()+i;
            adjacent[owner[f]].append(other[f-ni]);
        }
    }
    pointMap.distribute(adjacent);

    rows_.setSize(n);
    forAll(rows_, c)
    {
        if (!localFit_[c]) continue;
        labelHashSet nbr;
        for (const label j : stencil_.stencil()[c])
        {
            if (ids[j] < 0 || ids[j] == ownId[c]) continue;
            nbr.insert(ids[j]);
            if (adjacent[c].found(ids[j]))
            {
                for (const label k : adjacent[j]) nbr.insert(k);
            }
        }
        nbr.erase(ownId[c]);
        rows_[c] = nbr.toc();
    }
    List<Map<label>> compact;
    exchange_.reset(new mapDistribute(numbering, rows_, compact));
    List<vector> centres(mesh_.C().primitiveField());
    exchange_->distribute(centres);

    weights_.setSize(n);
    label rejected = 0;
    forAll(rows_,c)
    {
        if (!localFit_[c]) continue;
        // Order by physical location for the same sums on all ranks.
        std::sort(rows_[c].begin(), rows_[c].end(), [&](label i, label j)
        {
            for (label k=0; k<3; ++k)
            {
                if (centres[i][k] != centres[j][k]) return centres[i][k] < centres[j][k];
            }
            return false;
        });
        if (!factor(c, centres))
        {
            ++rejected;
            localFit_[c] = false;
        }
    }
    reduce(rejected, sumOp<label>());
    record(rejected);
    allLocalFits_ = count-rejected == total;
    Info<< "quadraticFaceJump: " << count-rejected << " fitted, "
        << rejected << " incomplete" << endl;
    gradient_.setSize(n, Zero);
    hessian_.setSize(n, Zero);
    jump_.setSize(mesh_.nFaces(), Zero);
    extend_.setSize(mesh_.nBoundaryFaces(), false);
    built_ = true;
}


Foam::scalar Foam::quadraticFaceJumpReconstruction::polynomial
(
    const label c,
    const point& x
) const
{
    const vector d = x - mesh_.C()[c];
    return (*psiOldPtr_)[c] + (d & (gradient_[c] + 0.5*(hessian_[c] & d)));
}


void Foam::quadraticFaceJumpReconstruction::traces(const volScalarField& psi)
{
    const auto& centre = mesh_.faceCentres();
    const auto& own = mesh_.faceOwner();
    const auto& nbr = mesh_.faceNeighbour();
    const label ni = mesh_.nInternalFaces();
    forAll(nbr,f)
    {
        jump_[f] = polynomial(nbr[f],centre[f]) - polynomial(own[f],centre[f]);
    }
    scalarField across(mesh_.nBoundaryFaces(), Zero);
    forAll(across,i)
    {
        const label f = ni+i;
        across[i] = polynomial(own[f],centre[f]);
    }
    syncTools::swapBoundaryFaceList(mesh_, across);
    forAll(psi.boundaryField(), p)
    {
        const auto& patch = psi.boundaryField()[p];
        forAll(patch,i)
        {
            const label f = patch.patch().start()+i;
            const scalar here = polynomial(own[f],centre[f]);
            extend_[f-ni] = !patch.coupled() && !patch.fixesValue();
            jump_[f] = patch.coupled() ? across[f-ni]-here
                     : patch.fixesValue() ? patch[i]-here : 0;
        }
    }
}


void Foam::quadraticFaceJumpReconstruction::update(const volScalarField& psi)
{
    // On a wholly non-lattice mesh no parent polynomial is consumed.
    // Always collect the base data used by the radius and range checks.
    if (allLocalFits_) collectStencil(psi);
    else Parent::update(psi);
    if (!built_) build();
    if (!exchange_) return;

    List<scalar> field(psi.primitiveField());
    exchange_->distribute(field);
    const label dim = directions_.size();
    const label m = dim + dim*(dim+1)/2;
    forAll(rows_, c)
    {
        if (!localFit_[c])
        {
            Parent::fitDerivatives(c, gradient_[c], hessian_[c]);
            continue;
        }
        scalar coef[9] = {};
        const auto& row = rows_[c];
        const auto& w = weights_[c];
        forAll(row, i)
        {
            const scalar v = field[row[i]] - field[c];
            for (label k=0; k<m; ++k) coef[k] += v*w[i][k];
        }
        label k = 0;
        for (const label a : directions_) gradient_[c][a] = coef[k++];
        tensor h(Zero);
        for (const label a : directions_)
        for (const label b : directions_)
        {
            if (a <= b) h(a,b) = h(b,a) = coef[k++];
        }
        hessian_[c] = symm(h);
    }
    traces(psi);
    computeLimiters();
}


Foam::scalar Foam::quadraticFaceJumpReconstruction::evaluateRaw
(
    const label c,
    const point& x
) const
{
    if (!built_ || !localFit_[c]) return Parent::evaluateRaw(c,x);
    const auto& own = mesh_.faceOwner();
    const auto& area = mesh_.faceAreas();
    vector d = x - mesh_.C()[c];
    const label ni = mesh_.nInternalFaces();
    bool shifted = false;
    for (const label f : mesh_.cells()[c])
    {
        if (f >= ni && extend_[f-ni] && (d & area[f]) > 0)
        {
            // Constant extension in the normal direction where there
            // is no externally prescribed inflow scalar.
            d -= ((d & area[f])/magSqr(area[f]))*area[f];
            shifted = true;
        }
    }
    scalar extra = 0;
    for (const label f : mesh_.cells()[c])
    {
        const scalar swept = d & area[f];
        if (own[f] == c ? swept > 0 : swept < 0) extra += swept*jump_[f];
    }
    return polynomial(c,shifted ? mesh_.C()[c]+d : x) + extra/mesh_.V()[c];
}


Foam::label Foam::quadraticFaceJumpReconstruction::fitDerivatives
(
    const label c,
    vector& g,
    symmTensor& h
) const
{
    if (!built_ || !localFit_[c]) return Parent::fitDerivatives(c,g,h);
    g = gradient_[c];
    h = hessian_[c];
    return 2;
}
