/*---------------------------------------------------------------------------*\
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::cubicLatticeWallTensorReconstruction

Description
    The unit-cube reconstruction (cubicLatticeQuadraticWeightedLeastSquares)
    with the boundary treatment decided on 2026-11-26 (docs/plan-sl-amr-preprint.md
    section 6 item 8; symbol analysis docs/analysis-amplification-sl/sympy/
    wall_face_unknowns.py, candidate faceUnknownsTensorI2, and
    wall_edges_corners.py).

    BOUNDARY POINTS AS ADVECTED UNKNOWNS. A cell that touches a wall carries the
    psi value of every boundary point it owns: one face centre per wall it
    touches, one point on each boundary edge between two of its walls (at the
    height of the cell centre), and the corner if it touches three walls. Each
    value is moved by the semi-Lagrangian step from its own departure point,
    evaluated in the interpolant of its cell (advanceBoundary). Where the
    departure point lies outside the domain (inflow), the value comes from the
    boundary condition of psi at the new time: the patch value for a face; for
    an edge or a corner point the quadratic in the wall plane through the patch
    values and cell values next to it, which is exact for a quadratic field.

    THE WALL CELL. A cell that touches a wall is evaluated with the tensor-product
    quadratic interpolant on 27 points: the nodes {wall, 0, 1} (in cell sizes,
    mirrored at a high wall) along each axis on which it touches a wall, and
    {-1, 0, 1} along the other axes. The points are cell centres and boundary
    points of its own stencil. Every other cell keeps the fit of the base class.

    SCOPE (version 1). The treatment applies to a wall cell that is a cube with
    axes along x, y, z, whose wall faces are normal to those axes, and whose 27
    points exist at its own level. Every other wall cell keeps the base fit and
    is counted in the log. The unstructured formulation is a roadmap item
    (plan section 6 item 9). Dynamic meshes (since 2026-12-01): the
    boundary values are fields of the mesh registry, which the mesh maps. A
    wall cell that the mesh refines or merges does not keep its transported
    boundary values: they are set again from the boundary data (exact where
    the patch prescribes psi, the first values of the class otherwise). So the
    wall cells should not change: use the refinement band `interfaceAndWalls`,
    which keeps the boundary layers at the finest level.

    Requires the direct corrector: advanceBoundary uses the interpolants of
    psi^n that update() built.

    OUTER ITERATIONS. A solver that moves psi again from psi^n must set the
    boundary state back to t^n as well (storeBoundaryState where it keeps psi^n,
    restoreBoundaryState where it sets psi back). MEASURED 2026-12-28 (STATUS
    11.49 item 118): without this the boundary values moved twice per step with
    two outer iterations; at an outflow wall a cell-to-cell wave of size h formed
    and travelled upstream to the droplet.

    Selected with `reconstruction cubicLatticeWallTensor`.

SourceFiles
    cubicLatticeWallTensorReconstruction.C

\*---------------------------------------------------------------------------*/

#ifndef cubicLatticeWallTensorReconstruction_H
#define cubicLatticeWallTensorReconstruction_H

#include "cubicLatticeQuadraticWeightedLeastSquaresReconstruction.H"
#include "FixedList.H"

namespace Foam
{

class cubicLatticeWallTensorReconstruction
:
    public cubicLatticeQuadraticWeightedLeastSquaresReconstruction
{
protected:

    //- Kind of a boundary point by its set of wall axes: 0 cell centre,
    //  1..3 face on the wall of axis 0..2, 4..6 edge of the axis pairs
    //  (0 1), (0 2), (1 2), 7 corner.
    static label kindOf(const FixedList<label, 3>& atWall);

    //- Wall side of every cell along each axis: -1 low wall, +1 high wall, 0 none.
    List<FixedList<label, 3>> side_;

    //- True for a cell that uses the tensor interpolant.
    boolList tensor_;

    //- The tensor cells: the wall treatment reads the stencil values of these
    //  cells only (slReconstruction::collectFor).
    DynamicList<label> wallCells_;

    //- Cell size of every tensor cell.
    scalarField h_;

    //- Own boundary face of a tensor cell on each axis (mesh face index, -1 none).
    List<FixedList<label, 3>> wallFace_;

    //- For a tensor cell, per tensor point (27, index a*9 + b*3 + c over the
    //  nodes of x, y, z): the raw stencil index of the owning cell and the kind.
    List<FixedList<label, 27>> tRaw_;
    List<FixedList<label, 27>> tKind_;

    //- The values of the 27 points of every tensor cell, gathered in update().
    List<FixedList<scalar, 27>> tVal_;

    //- Boundary state: the value of each kind (1..7) owned by a cell. The
    //  fields belong to the registry of the mesh (wallTensorState1..7), so
    //  that a dynamic mesh maps them and an object that is constructed after
    //  a change of the mesh finds them (since 2026-12-01).
    UPtrList<volScalarField> state_;

    //- The cell size at which the boundary state of a cell was set (registry
    //  field wallTensorStateH, zero: never). The mesh maps it with the state.
    //  A cell whose size differs from this value was made by a refinement or
    //  a merge: its mapped state is not used, and update() sets it again from
    //  the boundary data (initialiseState).
    volScalarField* stateH_;

    //- The state of the raw stencil entries, collected in update().
    List<List<List<scalar>>> stState_;

    //- psi of the raw stencil entries.
    List<List<scalar>> stPsi_;

    //- Raw stencil centres (built once).
    List<List<vector>> stC_;

    bool wallBuilt_;
    bool wallReported_;

    //- Counters of the last step.
    label nOutside_, nInflowPoints_, nAdvectedPoints_, nKeptPoints_;

    //- The wall-normal Courant number of the wall cells toward their wall,
    //  u . n dt / h with n into the domain (positive where the flow enters):
    //  the largest value so far on this rank, and the cell-steps above 1/2,
    //  where the departure point of the cell centre lies outside the nodes of
    //  the interpolant. The class is for values of at most 1/2; the log line
    //  of advanceBoundary shows that the bound holds (2026-12-30, STATUS 11.50).
    //  An object lives until the next change of the mesh, so on a dynamic mesh
    //  the two numbers start again after each change.
    scalar wallCoMax_;
    label nWallCoAboveHalf_;

    //- Classify the walls and build the tensor maps. Called once.
    void buildWall();

    //- The node coordinates (cell sizes) along axis a of tensor cell c.
    inline void nodes(const label c, const label a, scalar n[3]) const
    {
        const label s = side_[c][a];
        if (s < 0) { n[0] = -0.5; n[1] = 0; n[2] = 1; }
        else if (s > 0) { n[0] = 0.5; n[1] = 0; n[2] = -1; }
        else { n[0] = -1; n[1] = 0; n[2] = 1; }
    }

    //- Tensor interpolant of cell c at the displacement xi (cell sizes).
    scalar tensorValue(const label c, const vector& xi) const;

    //- Value of a boundary point of kind k (4..7) of cell c from boundary data
    //  at the new time: the quadratic in a wall plane through the face values
    //  fv (per axis, of the cell and its neighbours) and the new cell values.
    scalar inflowPointValue
    (
        const label c,
        const label k,
        const volScalarField& psi,
        const List<FixedList<scalar, 3>>& faceNew
    ) const;

    //- Set the boundary state of the cells `need` from the boundary data of
    //  psi: all tensor cells at the first call; on a dynamic mesh the cells
    //  that a change of the mesh made.
    void initialiseState(const volScalarField& psi, const boolList& need);

    // Hooks of a derived class (added 2026-12-01, inert in this class)

        //- True if the boundary condition of psi is a datum for the boundary point
        //  of kind k (1..7) of cell c. This class reads every boundary condition
        //  as a datum.
        virtual bool hasBoundaryDatum
        (
            const label c,
            const label k,
            const volScalarField& psi
        ) const
        {
            return true;
        }

        //- Called once before initialFaceValue is read (collective). A derived
        //  class collects the data that its first values need (2026-12-28).
        //- True if the acceleration of a boundary point takes the time
        //  difference of the velocity AT THE POINT: the term
        //  dx . (G - G_old)/dt is added to the time difference of the cell
        //  centre, with G_old the velocity gradient of the old level
        //  (2026-12-30, STATUS 11.50 item 1). false = the form of every run
        //  before that date, which misses this term.
        virtual bool pointAcceleration() const
        {
            return false;
        }

        //- true: a boundary point whose departure point lies behind its wall takes
        //  the interpolant of its cell there. Default: the boundary datum.
        virtual bool evaluatesBehindWall() const
        {
            return false;
        }

        virtual void prepareInitialFaceValues(const volScalarField& psi)
        {}

        //- The first value of the boundary face of cell c on axis a. This class
        //  takes the patch value of psi.
        virtual scalar initialFaceValue
        (
            const label c,
            const label a,
            const volScalarField& psi
        ) const;

public:

    TypeName("cubicLatticeWallTensor");

    explicit cubicLatticeWallTensorReconstruction(const fvMesh& mesh);

    virtual ~cubicLatticeWallTensorReconstruction() = default;

    virtual void update(const volScalarField& psiOld);

    virtual scalar evaluateRaw(const label c, const point& x) const;

    virtual void advanceBoundary
    (
        const volVectorField& uNew,
        const volVectorField& uOld,
        const scalar dt,
        volScalarField& psi
    ) override;

    //- Keep / set back the boundary state (registry fields wallTensorState<k>Old).
    virtual void storeBoundaryState() override;
    virtual void restoreBoundaryState() override;
};

} // End namespace Foam

#endif
