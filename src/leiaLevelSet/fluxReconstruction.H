/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::fluxReconstruction

Description
    fvc::reconstruct of a scalar face flux with the geometry of the mesh kept.

    fvc::reconstruct computes in every call the unit face normals, the sum
    S = sum_f (Sf Sf/|Sf|) of every cell with its exchange over the coupled
    patches, and the inverse of S. They depend on the mesh only. This object
    computes them once, and again after a change of the mesh (it is deleted by
    a motion of the points and by a change of the topology). The operations
    on the flux are those of fvc::reconstruct in the same order, so the result
    has the same bits (STATUS 11.49 item 99).

    leiaReconstruct(phi) is used in the place of fvc::reconstruct(phi).

SourceFiles
    fluxReconstruction.C

\*---------------------------------------------------------------------------*/

#ifndef fluxReconstruction_H
#define fluxReconstruction_H

#include "MeshObject.H"
#include "fvMesh.H"
#include "volFields.H"
#include "surfaceFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class fluxReconstruction
:
    public MeshObject<fvMesh, GeometricMeshObject, fluxReconstruction>
{
    typedef MeshObject<fvMesh, GeometricMeshObject, fluxReconstruction>
        MeshObject_type;

    //- Sf/|Sf|
    surfaceVectorField SfHat_;

    //- inv(sum_f SfHat Sf)
    volTensorField invS_;


public:

    TypeName("fluxReconstruction");

    explicit fluxReconstruction(const fvMesh& mesh);

    virtual ~fluxReconstruction() = default;

    //- The cell vectors of the face flux ssf
    tmp<volVectorField> reconstruct(const surfaceScalarField& ssf) const;
};


//- fvc::reconstruct(ssf), the same bits, with the kept geometry
tmp<volVectorField> leiaReconstruct(const surfaceScalarField& ssf);
tmp<volVectorField> leiaReconstruct(const tmp<surfaceScalarField>& tssf);

} // End namespace Foam

#endif

// ************************************************************************* //
