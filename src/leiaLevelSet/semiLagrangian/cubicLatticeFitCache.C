/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of the leia OpenFOAM module.

\*---------------------------------------------------------------------------*/

#include "cubicLatticeFitCache.H"
#include <cstring>

namespace Foam
{
    defineTypeNameAndDebug(cubicLatticeFitCache, 0);
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::scalarField Foam::cubicLatticeFitCache::valuesOf(const volScalarField& f)
{
    label n = f.primitiveField().size();
    forAll(f.boundaryField(), p) { n += f.boundaryField()[p].size(); }
    scalarField v(n);
    n = 0;
    for (const scalar x : f.primitiveField()) { v[n++] = x; }
    forAll(f.boundaryField(), p)
    {
        for (const scalar x : f.boundaryField()[p]) { v[n++] = x; }
    }
    return v;
}


bool Foam::cubicLatticeFitCache::get
(
    const scalarField& values,
    const uint64_t stencil,
    tensorField& coeffs,
    labelList& order
) const
{
    // bits, not values; bit k of `have`: this rank has the fit k
    unsigned have = 0;
    forAll(kept_, k)
    {
        const entry& e = kept_[k];
        if
        (
            e.values.size() == values.size() && e.stencil == stencil
         && e.coeffs.size() == coeffs.size()
         && (
                values.empty()
             || !std::memcmp
                (
                    e.values.cdata_bytes(), values.cdata_bytes(),
                    values.size_bytes()
                )
            )
        )
        {
            have |= (1u << k);
        }
    }
    reduce(have, bitAndOp<unsigned>());
    forAll(kept_, k)
    {
        if (have & (1u << k))
        {
            coeffs = kept_[k].coeffs;
            order = kept_[k].order;
            next_ = 1 - k;      // the older one is replaced first
            return true;
        }
    }
    return false;
}


void Foam::cubicLatticeFitCache::put
(
    scalarField&& values,
    const uint64_t stencil,
    const tensorField& coeffs,
    const labelList& order
) const
{
    entry& e = kept_[next_];
    e.values.transfer(values);
    e.stencil = stencil;
    e.coeffs = coeffs;
    e.order = order;
    next_ = 1 - next_;
}

// ************************************************************************* //
