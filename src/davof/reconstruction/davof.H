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

Class
    Foam::reconstruction::davof

Description
    DAVOF (dual area/volume-of-fluid) interface reconstruction: the PLIC
    normal of every interface cell is recovered from the face liquid-area
    fractions alpha_f of the cell's own faces by the Gauss identity, without
    iteration and without neighbouring cells,

        m_c = sum_f alpha_f S_f^out,   S_f^out = +S_f (owner), -S_f (neighbour),

    and the plane is positioned along m_c so that its cut volume equals
    alpha_c (surfaceIteratorPLIC::vofCutCell): normal_ is the cut polygon's
    area vector, centre_ its centroid.

    Sign conventions (TwoPhaseFlow's): normal_ and m_c point INTO the liquid
    (alpha = 1), as cutCell/cutFacePLIC assume ((p - base).n > 0 is liquid).
    leia's area normal is -m_c (out of the liquid).

    Interface cells: |m_c| > wispTol V_c^(2/3); m_c is set to zero exactly
    in cells whose face fractions are all equal (all wet or all dry: the sum
    of S_f vanishes only to round-off).

    The normal model (davofNormalModel, keyword normalModel; the models
    cellLocal, youngs, plicRDF, exact, ringArea, ringFit, each with applyTo
    all | check, sliverTol and maxAngle): the model returns the normal it
    proposes for every interface cell and the cells in which m_c is
    replaced (all of them, or the slivers |m_c| < sliverTol V_c^(2/3) and
    the cells deviating from the model normal by more than maxAngle
    degrees); the plane of every interface cell is positioned by alpha
    along the selected normal (the model normal where it replaces m_c, m_c
    otherwise). The models that read the planes positioned along m_c
    (needsPositionedPlanes(): exact, the centroid at which the exact normal
    is taken; ringFit, the ring's planes) get them in a first pass over the
    interface cells, and the cells whose normal changed are re-positioned
    in a second one; every other model positions once (same plane: the
    positioning starts from the cell's vertex values every time). The
    deprecated keys sliverNormal and normalSource are mapped onto the
    models (davofNormalModel.H).

    Diagnostics (AUTO_WRITE), per cell:

        areaNormalDavof.<group>   m_c [m^2]
        sliverFlag.<group>        1 in sliver cells (0 otherwise)
        pPlane.<group>            the EXPLICIT plane position: the signed
                                  distance from the cell centre along
                                  n_c = m_c/|m_c| to the plane that the Gauss
                                  theorem for x on the liquid sub-volume
                                  implies (exact on planar faces),

            pPlane_c = ( sum_f alpha_f (x_f - x_c).S_f^out - 3 alpha_c V_c ) / |m_c|,

                                  the plane {x : (x - x_c).n_c = pPlane_c},
                                  liquid where (x - x_c).n_c > pPlane_c. This
                                  is cutCellPLIC's cutValue; it equals MINUS
                                  leia's p_c = (3 alpha V - sum_f ...)/|m|,
                                  whose n points out of the liquid.
        planeVolDefect.<group>    |alpha_plane - alpha_c|, alpha_plane the
                                  fraction cut by the explicit plane
        planeAreaDefect.<group>   |A_plane n_plane - m_c| / V_c^(2/3), the
                                  explicit plane's polygon area vector
                                  against m_c

    Both defects are round-off for a plane and O(h^2) on a curved surface
    whose state no single plane realizes (the realizability defect). They
    are always formed from m_c, whatever normal positions the plane.

    The face fractions alphaf.<group> are looked up from the registry; when
    not registered they are read from the time directory (initDavofFields
    writes them). Nothing updates them here: the face update is the
    transport step (isoAdvection stores the moving plane's submerged face
    area at the end of every step as alphaf, see isoAdvection.H), not the
    reconstruction.

    Dictionary (the reconstruction dictionary):
        wispTol      1e-3;      // leia's value (V^(2/3) scaled)
        surfCellTol  1e-8;
        isoFaceTol   1e-8;
        normalModel  cellLocal; // cellLocal | youngs | plicRDF | exact | ringArea | ringFit
        applyTo      check;     // all | check (the model's default otherwise)
        sliverTol    0.1;       // c: a sliver has |m_c| < c V_c^(2/3)
        maxAngle     15;        // degrees (applyTo check)
        exactNormal             // normalModel exact: as areaFractionError
        {
            functionType sphere;
            origin       (0.5 0.5 0.5);   // at t = 0
            radius       0.15;            // and the function's other keys
            U0           (1 0 0);
        }
        weight       area;      // ringFit: area | alpha

    The state time of the exact model: the first reconstruction of a time
    index is the advection step's and describes the state at t - dt, every
    later one in the same index (the function objects at the end of the
    step) the state at t, the constructor's the state at the start time;
    the time used is printed in the Info line.

    The curvature tensor (2026-10-15, for the face-clipping model
    planeSagitta of isoAdvection): on request (requestCurvatureTensor,
    called by isoAdvection when its model needs it) every reconstruction
    keeps, per interface cell, the unit normal the plane was positioned
    along (usedNormals()) and the second moments of the positioned
    plane's cut polygon about its centroid; updateCurvatureTensor() then
    fits, per interface cell, the Monge patch of davofNormalModel::
    mongeFit through the ring's positioned planes (centroids and unit
    normals, the point-neighbour ring across processors, the cell
    included, weights |m_k|) in the frame of the cell's used normal n
    (INTO the liquid) at its plane centroid, and stores

        curvatureTensorDavof.<group>   B = the Hessian of the patch in the
                                       tangent frame of n, as a symmetric
                                       tensor in the global frame [1/m]:
                                       t.B.t is the normal curvature in
                                       the tangent direction t, positive
                                       where the surface bends TOWARD the
                                       liquid (a liquid sphere: B = I_t/R,
                                       tr B = 2/R)
        curvatureOffsetDavof.<group>   z_0 = -(1/2) B : M [m], the offset
                                       of the paraboloid's vertex from the
                                       positioned plane along n that makes
                                       the paraboloid z = z_0 + (1/2) x.B.x
                                       (x in the plane from the centroid)
                                       cut the same volume as the plane,
                                       M the cut polygon's second moments

    both zero outside the interface cells and in the cells whose fit is
    not possible (fewer than tensorMinCells usable ring planes, default
    6, n.e3 <= tensorAlignTol, default 0.2, or a singular system),
    counted as tensor fallbacks; written with writeCurvatureTensor true
    (default false; the fields are allocated on request only). The
    tensor of the start-of-step reconstruction serves the whole step.

    The iterative face-fraction corrector (2026-11-09, leia davof-iter):

        faceFractionCorrector  none | mean;   // default none (bit for bit)
        correctorIterations    1;             // the most iterations per step
        correctorTolerance     1e-12;         // stop: max |dalpha_f| below it
        correctorLog           false;         // the per-step line

    With mean, the advection scheme calls correctFaceFractions() once the
    fluxes have set alpha_k^{n+1} and the transported alpha_f^{n+1} (the
    predictor). The corrector reconstructs the planes from that state
    (the ring area normal d_k = sum_{j in R(k)} m_j of the normal model,
    the plane positioned by CCS from alpha_k), forms the face fractions
    the planes induce (a face between two interface cells: the mean of
    the two planes' clips of the face polygon, cutFacePLIC, wet area
    over face area; a face shared with a cell that has no plane: that
    cell's alpha, which is 0 or 1 within the tolerance, enters the mean
    in place of a clip; a face touching no interface cell, and every
    non-coupled boundary face, unchanged; a processor or cyclic face
    receives the identical value on both sides, the half-sum of the two
    sides' means), replaces alpha_f by the induced values and
    reconstructs again, up to correctorIterations times or until the
    largest change of alpha_f falls below correctorTolerance (the
    replacement is then not made). The final alpha_f is the state
    carried to the next step and written; the final planes are the
    reconstruction the next step's flux uses (the first reconstruct()
    of the next time index returns without recomputing them). During
    the iteration the interface cells are the cells with
    surfCellTol < alpha_k < 1 - surfCellTol (interfaceCellRule
    alphaOnly, forced by the corrector), not the cells flagged by their
    face fractions. The per-step line (correctorLog) prints the
    iterations used, the max and L1 change of alpha_f per iteration,
    the interface-cell count and the identity sum_k m_k = sum_b alpha_f
    S_f over the non-coupled boundary faces (one value per face), which
    holds to round-off exactly when every face carries one value.

    Prior art: normals iterated from the neighbouring interface
    positions are B. Swartz, The second-order sharpening of blurred
    smooth borders, Math. Comp. 52 (1989) 675-714,
    doi:10.1090/S0025-5718-1989-0983313-8, and S. J. Mosso, B. K.
    Swartz, D. B. Kothe, R. C. Ferrell, A parallel, volume-tracking
    algorithm for unstructured meshes, Parallel CFD '96 (Capri, 1996),
    in: Parallel Computational Fluid Dynamics: Algorithms and Results
    Using Advanced Computers, Elsevier, 1997, pp. 368-375, Los Alamos
    report LA-UR-96-2420 (no DOI): there the normal of a cell is
    corrected from the positions of the neighbours' planes (the line
    through the neighbouring interface points). Here the normals are
    not touched by the iteration: the iterate is the FACE FRACTION the
    neighbouring planes induce, and the normal follows from the face
    fractions by the area identity m_k = sum_f alpha_f S_f (and the
    ring sum), so that the state (alpha_k, alpha_f) stays a DAVOF state
    at every iterate.

SourceFiles
    davof.C

\*---------------------------------------------------------------------------*/

#ifndef davof_H
#define davof_H

#include "typeInfo.H"
#include "reconstructionSchemes.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "dimensionedScalar.H"
#include "autoPtr.H"
#include "surfaceIteratorPLIC.H"
#include "cutCellPLIC.H"
#include "davofCellCut.H"
#include "davofNormalModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace reconstruction
{

/*---------------------------------------------------------------------------*\
                            Class davof Declaration
\*---------------------------------------------------------------------------*/

class davof
:
    public reconstructionSchemes
{
    //- The normal model ringLinear positions planes (positionPlane)
    friend class davofNormalModels::ringLinear;

    // Private Data

        //- Reference to mesh
        const fvMesh& mesh_;

        //- Interface cell: |m_c| > wispTol V_c^(2/3)
        scalar wispTol_;

        //- Tolerance for marking of surface cells by alpha (vofCutCell)
        scalar surfCellTol_;

        //- Tolerance of the plane positioning by alpha
        scalar isoFaceTol_;

        //- Decision 3 (Tomislav, 2026-11-07): the interface-cell rule, key
        //  interfaceCellRule normalOnly | normalAndAlpha | normalAndAlphaReset.
        //  normalOnly = |m_c| above the threshold regardless of alpha (before
        //  2026-11-07, the reference); normalAndAlpha = also
        //  surfCellTol < alpha < 1 - surfCellTol: a dry or full cell never
        //  gets a plane, its face fractions are left; normalAndAlphaReset =
        //  the same, and the faces of such a cell whose fractions differ from
        //  its state are set to the state (0 dry, 1 full): a face shared with
        //  a neighbour changes the neighbour's m_c too, no mass moves (alpha
        //  is untouched), synchronised across processor faces (the larger
        //  flag wins where both sides reset). Per step: the cells with |m_c|
        //  above the threshold and alpha outside (tol, 1 - tol) ("dry cells
        //  with wet faces"), how many got a plane, the cells and faces reset,
        //  the largest |dalphaf|.
        word interfaceCellRule_;

        //- davofFewSyncs: the reductions of the report wait for the end of
        //  the reconstruction and the coupled patches of the planes' fields
        //  are evaluated at the write times only
        bool fewSyncs_;
        label nRuleOutside_;
        label nRuleOutsidePlane_;
        label nRuleResetCells_;
        label nRuleResetFaces_;
        scalar ruleResetMaxDaf_;

        //- The iterative face-fraction corrector (2026-11-09, see the
        //  Description): the keys, the time index of the last correction
        //  (the first reconstruction of the following index is skipped)
        //  and the record of the last call
        word faceFractionCorrector_;
        label correctorIterations_;
        scalar correctorTolerance_;
        bool correctorLog_;

        //- The rule for a face that touches ONE plane (key correctorNoPlaneRule,
        //  2026-11-10): clip (the default): the face takes that plane's clip
        //  and a face touching no plane is left unchanged; alpha (the
        //  pre-registered rule of 2026-11-09): the plane-less cell's alpha
        //  enters the mean in place of a clip. The alpha rule is wrong by
        //  O(alpha^(2/3)) on a face shared with a cell the plane grazes
        //  (alpha within surfCellTol of 0 or 1, no plane, but the shared
        //  face still cut by the plane): the plane gate of 2026-11-10 showed
        //  changes of 1e-10 to 1.7e-5 per step on exactly such faces, and
        //  the divergence of the plane at N 80, Co 1 (the face of the
        //  interface cell is described by the plane that cuts it; the
        //  neighbour's alpha says nothing about the face's wet area).
        word correctorNoPlaneRule_;
        label correctedTimeIndex_;
        label corrIterationsUsed_;
        scalarList corrMaxChange_;
        scalarList corrL1Change_;
        label corrFaces_;
        label corrNoPlaneCells_;
        label corrInterfaceCells_;
        scalar corrIdentity_;

        //- The plane positioning (key positioning, 2026-11-04): vofCutCell
        //  (surfaceIteratorPLIC::vofCutCell to isoFaceTol in alpha, the
        //  default = before) or ccs (Consecutive Cubic Spline positioning
        //  on the same cut, davofCcsPositioning.H, started from the
        //  explicit position pPlane_c, to positioningTol of V_c or the
        //  round-off floor, at most positioningMaxIter cuts; T. Maric,
        //  J. Comput. Phys.: X 11 (2021) 100093,
        //  doi:10.1016/j.jcpx.2021.100093, arXiv:2012.02227). With ccs the
        //  cells with alpha within isoFaceTol of 0 or 1 get a plane too
        //  (vofCutCell returns them as full or empty before any cut).
        word positioning_;
        scalar positioningTol_;
        label positioningMaxIter_;

        //- The grazing-cut rule of the cell cuts below (key grazingCut,
        //  2026-11-06): openfoam (v2606's cutCellPLIC, ROOTVSMALL, the
        //  default) | fork (the TwoPhaseFlow threshold 10*SMALL in the copy
        //  davofCutCellPLIC, the opt-in of PORT-DESIGN 1.2 item 1)
        word grazingCut_;

        //- ccs: the cut object of the positioned plane (normal_, centre_
        //  and the polygon moments are read from it)
        davofCellCut cutCellPos_;

        //- ccs: the per-cell signed residual (V_cut - alpha V)/V of the
        //  positioned plane (zero where none; registered, not written) and the
        //  counters of the last reconstruction (reduced in the Info line)
        volScalarField positioningResidual_;
        label nPosCells_;
        label nPosEvals_;
        label maxPosEvals_;
        label nPosFloor_;
        label nPosMaxIter_;
        label nPosEnd_;
        label nPosEndNoPlane_;
        scalar maxPosRes_;
        scalar sumPosRes_;
        labelList posEvalHist_;

        //- Time index of the last reconstruction and the number of
        //  reconstructions in it (the state time of the exact model)
        label lastTimeIndex_;
        label nReconstructInIndex_;

        //- Finds the plane position for a given normal and alpha
        surfaceIteratorPLIC sIterPLIC_;

        //- Cuts the explicit plane for the defects
        davofCellCut cutCell_;

        //- The face fractions when this scheme had to read them
        autoPtr<surfaceScalarField> alphafPtr_;

        //- The face fractions alphaf.<group> (registered)
        surfaceScalarField& alphaf_;

        //- The face state on warped faces (key faceState, 2026-10-25):
        //  scalar (alphaf alone, the default) or vector, where the wetted
        //  area vector wettedAreaDavof.<group> (per face the sum over the
        //  fan triangles about the face centre of the wetted area times
        //  the triangle's unit normal, in the face's orientation; read
        //  from the time directory unless registered) replaces alpha_f S_f
        //  in m_c and in the face moment of the explicit position. Every
        //  fan triangle contains the face centre, so (x - x_f).n_t = 0 on
        //  it and the first-moment identity needs nothing beyond the
        //  vector: int_f chi (x - x_c).n dS = (x_f - x_c).a_f
        word faceState_;
        autoPtr<surfaceVectorField> wetVecOwnPtr_;
        surfaceVectorField* wetVecPtr_;

        //- Faces that carry a face-fraction value (the internal faces and
        //  the faces of patches whose fvsPatchField has the patch size);
        //  built once per mesh (updateHasValue)
        boolList hasValue_;

        //- The faces of empty patches (no value; the cross-section of the
        //  one-cell-thick mesh of the 2D tests is the cell's, so the
        //  explicit plane position takes alpha_c there); built with
        //  hasValue_ (the fork's davof-isoAdvector 3ff7ac7, 2026-11-07)
        boolList emptyFace_;

        //- The faces with alpha_f != 0 after the last transport step, in
        //  ascending face order (isoAdvection keeps the list and hands it
        //  over, setWetFaces); nullptr, or built for another face count,
        //  or a changing topology: the area normal is summed over every
        //  face
        const labelUList* wetFacesPtr_;
        label wetFacesNFaces_;

        //- The cells the area normal was summed into in the last
        //  reconstruction (every other cell holds exactly +0): zeroed
        //  before the next sum, visited by the interface-cell selection
        bitSet touchedCell_;

        //- m_c = sum_f alpha_f S_f^out [m^2]
        volVectorField areaNormal_;

        //- 1 in sliver cells
        volScalarField sliverFlag_;

        //- The explicit plane position (cutValue convention, see above) [m]
        volScalarField pPlane_;

        //- |alpha_plane - alpha_c|
        volScalarField planeVolDefect_;

        //- |A_plane n_plane - m_c| / V_c^(2/3)
        volScalarField planeAreaDefect_;

        //- Maxima of the two defects over the interface cells (reduced)
        scalar maxPlaneVolDefect_;
        scalar maxPlaneAreaDefect_;

        //- The normal model (constructed after the fields, before the
        //  first reconstruction)
        autoPtr<davofNormalModel> normalModel_;

        //- The unit normal every interface cell's plane was positioned
        //  along (indexed as interfaceLabels_; zero when none)
        vectorField usedNormal_;

        //- The centroid of the polygon the explicit plane cuts from every
        //  interface cell (the cell centre where it cuts none) and whether
        //  it cuts the cell (indexed as interfaceLabels_)
        vectorField explicitCentre_;
        boolList explicitCut_;


        // The curvature tensor (see Description)

            //- Requested by isoAdvection's face-clipping model: the
            //  reconstruction then keeps the cut polygons' second moments
            bool tensorRequested_;

            //- tensorAlignTol (0.2), tensorMinCells (6), writeCurvatureTensor
            scalar tensorAlignTol_;
            label tensorMinCells_;
            bool writeCurvatureTensor_;

            //- The second moments of the positioned plane's cut polygon
            //  about its centroid, global frame (indexed as
            //  interfaceLabels_; kept when tensorRequested_)
            Field<symmTensor> polyMoment_;

            //- The fields, allocated on the first update
            autoPtr<volSymmTensorField> curvatureTensorPtr_;
            autoPtr<volScalarField> curvatureOffsetPtr_;

            //- The exchanged field of the ring fit (m_c in the interface
            //  cells) and the cells it was last filled in
            autoPtr<volVectorField> mRingPtr_;
            labelList mRingFilled_;

            //- The cells the tensor was last set in (zeroed before the
            //  next update)
            labelList tensorCells_;

            //- The centroids the Monge fit reads in place of centre_ when
            //  isoAdvection has set them for the coming update
            //  (tensorCentroid anchored; tensorCentres()): a NO_REGISTER
            //  field for the ring exchange, valid until consumed
            autoPtr<volVectorField> tensorCentrePtr_;
            bool tensorCentresValid_;

            //- Counts of the last update (reduced)
            label nTensorCells_;
            label nTensorFallback_;


        // inv-kcxlcost 2026-12-13 (the last data members: the layout of the
        // members above is the one the applications were compiled against)

            //- ccs: the steps by kind and the positionings whose first
            //  point was the explicit cut (counters of the last
            //  reconstruction, local to the rank; printed by
            //  ringLinearPosDiag)
            label nPosHermite_ = 0;
            label nPosNewton_ = 0;
            label nPosBisect_ = 0;
            label nPosReused_ = 0;

            //- ringLinearExplicitCCSReuseCut (default false): the status,
            //  the volume and the area vector of the explicit cut are kept
            //  (indexed as interfaceLabels_), and the CCS positioning of the
            //  explicit plane along m_k (ringLinearExplicitCCS) takes them as
            //  its first point instead of repeating that cut
            bool reuseExplicitCut_ = false;
            labelList explicitStatus_;
            scalarField explicitVolume_;
            vectorField explicitArea_;

            //- positioningSlopeFree none | warped | all (default none;
            //  changes the planes at round-off where it acts): the CCS
            //  positioning continues, after one cubic step that did not end
            //  it, with inverse quadratic interpolation through the last
            //  three points (davofCcsPositioning.H). warped: in the cells
            //  with a non-planar face only (a face point farther than
            //  1e-10 sqrt(|S_f|) from the plane through the face centre
            //  along S_f), where the cut's dV/dp is not the area of the cut
            //  polygon. Mode 0 | 1 | 2, the cells of mode 1 (static mesh)
            //  and the steps taken (counter of the last reconstruction).
            label slopeFreeMode_ = 0;
            bitSet warpedCell_;
            label nPosSlopeFree_ = 0;


    // Private Member Functions

        //- The second moments about the centroid of the cut polygon of
        //  the last positionPlane (sIterPLIC_), global frame, by the fan
        //  of triangles from the centroid (the points are sorted by angle)
        symmTensor cutPolygonMoments();

        //- Read alphaf.<group> from the time directory unless registered
        static autoPtr<surfaceScalarField> readAlphafIfAbsent
        (
            const volScalarField& alpha1
        );

        //- Read wettedAreaDavof.<group> from the time directory unless
        //  registered (faceState vector; nullptr otherwise)
        static autoPtr<surfaceVectorField> readWetVecIfAbsent
        (
            const volScalarField& alpha1,
            const word& faceState
        );

        //- The wetted area vector of a polyMesh face that carries a value
        inline vector faceWettedArea(const label facei) const;

        //- Set the face fraction of a face (internal or patch)
        void setFaceFraction(const label facei, const scalar v);

        //- Position the plane of celli by alpha along n; sets normal_ and
        //  centre_ (zero when the cut fails). Returns the success. With
        //  positioning ccs the start is pPlane_[celli] (set before the call).
        //  reuseI >= 0 (ringLinearExplicitCCSReuseCut): n is m_k and reuseI
        //  the cell's index in interfaceLabels_; the explicit cut kept under
        //  that index is the first point of the CCS iteration.
        bool positionPlane
        (
            const label celli,
            const vector& n,
            const label reuseI = -1
        );

        //- Build hasValue_ when the mesh (its face count) changed
        void updateHasValue();

        //- The face fraction of a polyMesh face that carries a value
        //  (hasValue_): the internal value or the patch value
        inline scalar faceFraction(const label facei) const;

        //- m_c = sum_f alpha_f S_f^out into areaNormal_, over the wet
        //  faces in ascending order when the list is valid, else over
        //  every face (davofInit::areaNormal's loop); the cells the sum
        //  touched in touchedCell_
        void formAreaNormal();

        //- The time the current state belongs to (see Description)
        scalar stateTime();

        //- The face fractions the current planes induce (the corrector's
        //  step 2): afNew holds, per mesh face, the induced value where
        //  the face touches an interface cell (set[facei]), the current
        //  value otherwise; the largest and the summed |change| over the
        //  set faces (a coupled face counted once), their count and the
        //  interface cells without a plane whose alpha entered a mean
        //  (all reduced over the processors)
        void inducedFaceFractions
        (
            scalarField& afNew,
            bitSet& set,
            scalar& dMax,
            scalar& dSum,
            label& nSet,
            label& nNoPlane
        );

        //- No copy construct
        davof(const davof&) = delete;

        //- No copy assignment
        void operator=(const davof&) = delete;


public:

    //- Runtime type information
    TypeName("davof");


    //- Construct from components
    davof
    (
        volScalarField& alpha1,
        const surfaceScalarField& phi,
        const volVectorField& U,
        const dictionary& dict
    );


    //- Destructor
    virtual ~davof() = default;


    // Member Functions

        //- Reconstruct interface
        virtual void reconstruct(bool forceUpdate = true);

        //- The faces with alpha_f != 0, ascending, valid for the current
        //  face fractions (isoAdvection, at the end of every step); the
        //  list object must outlive the next reconstruction
        void setWetFaces(const labelUList& faces)
        {
            wetFacesPtr_ = &faces;
            wetFacesNFaces_ = mesh_.nFaces();
        }

        //- The mesh
        const fvMesh& mesh() const noexcept
        {
            return mesh_;
        }

        //- The volume fractions
        const volScalarField& alpha1() const noexcept
        {
            return alpha1_;
        }

        //- The volumetric flux
        const surfaceScalarField& phi() const noexcept
        {
            return phi_;
        }

        //- The velocity
        const volVectorField& U() const noexcept
        {
            return U_;
        }

        //- The face fractions
        const surfaceScalarField& alphaf() const
        {
            return alphaf_;
        }

        //- The face fractions
        surfaceScalarField& alphaf()
        {
            return alphaf_;
        }

        //- The area normal m_c
        const volVectorField& areaNormal() const
        {
            return areaNormal_;
        }

        //- The wetted area vector field (nullptr with faceState scalar)
        surfaceVectorField* wettedAreaPtr()
        {
            return wetVecPtr_;
        }

        const surfaceVectorField* wettedAreaPtr() const
        {
            return wetVecPtr_;
        }

        //- The centroids for the next updateCurvatureTensor (allocated on
        //  the first call, sized to the cells; marked valid until the
        //  update consumes them)
        vectorField& tensorCentres();

        //- The sliver flag
        const volScalarField& sliverFlag() const
        {
            return sliverFlag_;
        }

        //- The explicit plane position
        const volScalarField& pPlane() const
        {
            return pPlane_;
        }

        const volScalarField& planeVolDefect() const
        {
            return planeVolDefect_;
        }

        const volScalarField& planeAreaDefect() const
        {
            return planeAreaDefect_;
        }

        scalar maxPlaneVolDefect() const
        {
            return maxPlaneVolDefect_;
        }

        scalar maxPlaneAreaDefect() const
        {
            return maxPlaneAreaDefect_;
        }

        scalar wispTol() const
        {
            return wispTol_;
        }

        //- The plane positioning (vofCutCell | ccs) and, with ccs, the
        //  per-cell residual |V_cut - alpha V|/V of the positioned plane
        const word& positioning() const noexcept
        {
            return positioning_;
        }

        const volScalarField& positioningResidual() const
        {
            return positioningResidual_;
        }

        //- The normal model
        const davofNormalModel& normalModel() const
        {
            return *normalModel_;
        }

        scalar sliverTol() const
        {
            return normalModel_->sliverTol();
        }

        //- Sliver cells of the last reconstruction
        label nSliver() const
        {
            return normalModel_->nSliver();
        }

        //- The unit normal every interface cell's plane was positioned
        //  along in the last reconstruction (indexed as interfaceLabels())
        const vectorField& usedNormals() const noexcept
        {
            return usedNormal_;
        }


    // The iterative face-fraction corrector (see the Description)

        //- none | mean
        const word& faceFractionCorrector() const noexcept
        {
            return faceFractionCorrector_;
        }

        //- Run the corrector on the current state (alpha_k, alpha_f) at
        //  the end of the advection step: reconstruct, induce, replace,
        //  repeat. Returns true when alpha_f was changed. With
        //  faceFractionCorrector none nothing is done (false).
        bool correctFaceFractions();

        //- The record of the last call: the replacements made, the max and
        //  L1 change of alpha_f at every iteration evaluated (the last
        //  entry is the one below the tolerance when the loop stopped
        //  early), the identity defect
        label correctorIterationsUsed() const noexcept
        {
            return corrIterationsUsed_;
        }

        const scalarList& correctorMaxChange() const noexcept
        {
            return corrMaxChange_;
        }

        const scalarList& correctorL1Change() const noexcept
        {
            return corrL1Change_;
        }

        scalar correctorIdentity() const noexcept
        {
            return corrIdentity_;
        }


    // The curvature tensor

        //- Keep what the tensor needs in every reconstruction from now on
        void requestCurvatureTensor(const bool on)
        {
            tensorRequested_ = on;
        }

        bool curvatureTensorRequested() const noexcept
        {
            return tensorRequested_;
        }

        //- Fit the curvature tensor and the paraboloid offset of every
        //  interface cell from the ring of the last reconstruction
        //  (requestCurvatureTensor must have been on for it)
        void updateCurvatureTensor();

        //- The curvature tensor B [1/m] (allocated by the first update)
        const volSymmTensorField& curvatureTensor() const
        {
            return *curvatureTensorPtr_;
        }

        //- The paraboloid offset z_0 [m] (allocated by the first update)
        const volScalarField& curvatureOffset() const
        {
            return *curvatureOffsetPtr_;
        }

        label nTensorCells() const noexcept
        {
            return nTensorCells_;
        }

        label nTensorFallback() const noexcept
        {
            return nTensorFallback_;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace reconstruction
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

inline Foam::scalar Foam::reconstruction::davof::faceFraction
(
    const label facei
) const
{
    const label nInt = mesh_.nInternalFaces();
    if (facei < nInt)
    {
        return alphaf_.primitiveField()[facei];
    }
    const polyBoundaryMesh& pbm = mesh_.boundaryMesh();
    const label patchi = pbm.patchID()[facei - nInt];
    return alphaf_.boundaryField()[patchi][facei - pbm[patchi].start()];
}


inline Foam::vector Foam::reconstruction::davof::faceWettedArea
(
    const label facei
) const
{
    const label nInt = mesh_.nInternalFaces();
    if (facei < nInt)
    {
        return wetVecPtr_->primitiveField()[facei];
    }
    const polyBoundaryMesh& pbm = mesh_.boundaryMesh();
    const label patchi = pbm.patchID()[facei - nInt];
    return wetVecPtr_->boundaryField()[patchi][facei - pbm[patchi].start()];
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
