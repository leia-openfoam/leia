/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::slFarField

Description
    The treatment of psi in the cells below the finest level of a refining mesh
    (2026-12-07, route 2 of STATUS 11.47 U10). The oracle runs of 2026-12-05
    showed that the error of the transported psi in those cells is the cause of
    the coarsening deficit of the deformation flow.

    This class is the inert default of the family, `transported`: psi in the
    coarse cells is the transported psi; apply() does nothing.
    Selected with levelSet.semiLagrangian.farField (default `transported`).

    apply(psi) is called once per time step after the transport and before the
    refinement band and mesh.update().

SourceFiles
    slFarField.C

\*---------------------------------------------------------------------------*/

#ifndef slFarField_H
#define slFarField_H

#include "fvMesh.H"
#include "volFields.H"
#include "runTimeSelectionTables.H"

namespace Foam
{

class slFarField
{
protected:

    const fvMesh& mesh_;

public:

    TypeName("transported");

    declareRunTimeSelectionTable
    (
        autoPtr,
        slFarField,
        Mesh,
        (const fvMesh& mesh),
        (mesh)
    );

    explicit slFarField(const fvMesh& mesh);

    //- levelSet.semiLagrangian.farField, default `transported`.
    static autoPtr<slFarField> New(const fvMesh& mesh);

    virtual ~slFarField() = default;

    //- Replace psi in cells below the finest level. The default does nothing.
    virtual void apply(volScalarField& psi);
};

} // End namespace Foam

#endif
