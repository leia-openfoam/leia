/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::cubicLatticeFitCache

Description
    The last quadratic fits of cubicLatticeQuadraticWeightedLeastSquares on
    this mesh (STATUS 11.49 item 106, 2026-12-27).

    Several objects of that class and of its derived classes fit the same
    level set in one step: the locator of the trace points, the transport in
    every outer iteration, the curvature and the mesh transfer. The fit is a
    function of the mesh, of the stencil entries that are data and of the
    values of the field. A fit with the same bits in all of them is copied
    and not computed again. The object is deleted with the mesh topology.

\*---------------------------------------------------------------------------*/

#ifndef cubicLatticeFitCache_H
#define cubicLatticeFitCache_H

#include "MeshObject.H"
#include "fvMesh.H"
#include "volFields.H"
#include "FixedList.H"

namespace Foam
{

class cubicLatticeFitCache
:
    public MeshObject<fvMesh, GeometricMeshObject, cubicLatticeFitCache>
{
    typedef MeshObject<fvMesh, GeometricMeshObject, cubicLatticeFitCache>
        MeshObject_type;

    struct entry
    {
        scalarField values;     // cells, then patch faces
        uint64_t stencil;       // the stencil entries that are data
        tensorField coeffs;
        labelList order;
    };

    //- The two last fits: psi^n and psi^{n+1}; the next one replaces next_
    mutable FixedList<entry, 2> kept_;
    mutable label next_;


public:

    TypeName("cubicLatticeFitCache");

    explicit cubicLatticeFitCache(const fvMesh& mesh)
    :
        MeshObject_type(mesh),
        next_(0)
    {}

    virtual ~cubicLatticeFitCache() = default;

    //- The cell and the patch values of a field in one list
    static scalarField valuesOf(const volScalarField& f);

    //- Copy the fit of these values if every rank has it. Collective.
    bool get
    (
        const scalarField& values,
        const uint64_t stencil,
        tensorField& coeffs,
        labelList& order
    ) const;

    void put
    (
        scalarField&& values,
        const uint64_t stencil,
        const tensorField& coeffs,
        const labelList& order
    ) const;
};

} // End namespace Foam

#endif

// ************************************************************************* //
