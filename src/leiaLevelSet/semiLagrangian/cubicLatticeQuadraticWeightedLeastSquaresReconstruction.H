/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of the leia OpenFOAM module.

Class
    Foam::cubicLatticeQuadraticWeightedLeastSquaresReconstruction

Description
    The anchored quadratic weighted least-squares fit with ghost cells at a 2:1
    refinement transition, for CUBIC cells, with ONE fit operator for all
    regular cells. It is the scheme of ghostCellQuadraticWeightedLeastSquares
    (C-Cp/L2+g); that class stays unchanged and is the reference.

    THE UNIT OPERATOR. A cubic cell whose 26 lattice positions all hold one
    datum (a cell centre of the own level, the mean of the children of a finer
    parent, or a ghost value read from the fit of a coarser cell) has a regular
    stencil. The weights are 1/distance^2, so the weighted least-squares
    solution in lattice coordinates xi = d . inv(lattice) is the same linear
    map for every such cell: a 9 x 26 matrix, computed once for the unit cube.
    The physical gradient and Hessian follow from the lattice of the cell:
        g = inv(L) . g_xi,     H = inv(L) . H_xi . inv(L)^T .
    This holds for a cube of any size and orientation, also at a transition.

    NOT REGULAR, fitted per cell as in the reference class: a cell with a
    physical patch face in its stencil (the datum is at the face centre, half a
    cell away), a cell with a ghost position that no coarser stencil cell
    contains, a cell that is not a cube, and every cell of a 2D case.

    LEVELS. The refinement levels are taken from the registered objects
    cellLevel and pointLevel (a dynamic mesh that refines keeps them in the
    registry and does not write them between write times); if they are not
    registered they are read from polyMesh, as refineHexMesh writes them. The
    object is built once for one mesh: after a topology change the owner
    constructs a new object.

    Also provides fitDerivatives (the gradient and the Hessian at the centre).

    Selected with `reconstruction cubicLatticeQuadraticWeightedLeastSquares`.

SourceFiles
    cubicLatticeQuadraticWeightedLeastSquaresReconstruction.C

\*---------------------------------------------------------------------------*/

#ifndef cubicLatticeQuadraticWeightedLeastSquaresReconstruction_H
#define cubicLatticeQuadraticWeightedLeastSquaresReconstruction_H

#include "slReconstruction.H"
#include "volFields.H"

namespace Foam
{

class cubicLatticeQuadraticWeightedLeastSquaresReconstruction
:
    public slReconstruction
{
    //- Active (non-empty) mesh directions and the coefficient count
    //  (5 in 2D, 9 in 3D).
    labelList activeDirs_;
    label ncoeff_;

    //- Refinement level of every cell, the largest level on all ranks, and the
    //  parent centre point of every cell (-1: no parent found).
    labelList cellLevel_;
    label maxLevel_;
    labelList parentPoint_;

    //- Number of children that share each parent centre point (all ranks).
    scalarField parentCount_;

    //- Lattice vectors of every cell (rows of the tensor); zero if the cell is
    //  not a hexahedron.
    tensorField lattice_;

    //- Fields that are exchanged through the stencil map.
    volScalarField levelFld_;
    volVectorField parentCentreFld_;
    volScalarField parentMeanFld_;
    //- Second moment of the centres of the present children of the parent about
    //  the position of the restricted datum: M = mean (x_k - xbar)(x_k - xbar).
    volTensorField parentMomentFld_;
    volTensorField coeffFld_;

    //- The same quantities per stencil entry (raw stencil positions).
    List<List<scalar>> stLevel_;
    List<List<vector>> stParentC_;
    List<List<scalar>> stParentMean_;
    List<List<tensor>> stParentM_;
    List<List<tensor>> stCoeff_;

    //- The cells without the 26 cells of their own level around them. Only
    //  their fits read stParentMean_ and stCoeff_, so only they get them.
    DynamicList<label> searchCells_;

    bool built_;

    //- A sum over keep_: the stencil entries that are data (0: all)
    uint64_t stencilKey_;

    //- The unit operator: 9 coefficients (in lattice coordinates) from the 26
    //  lattice data, row-major 9 x 26. Built in the constructor (3D only).
    scalar P_[9*26];
    bool haveP_;

    //- True if the cell is a cube (three equal, orthogonal lattice vectors).
    boolList cube_;

    //- For a cell whose stencil is exactly the 26 cells of its own level:
    //  the lattice position (0..25) of the kept stencil entries 1..n-1.
    //  Empty for every other cell.
    List<labelList> slot_;

    //- Fit order of every cell after the last update (2, 1 or 0).
    labelList order_;

    //- Counters of the last update: cells fitted with the unit operator
    //  through slot_, through the matched data, and per cell.
    label nUnitSlot_, nUnitMatched_, nPerCell_;

    //- Cells without a lattice that keep coarser cells in their stencil.
    label nMixed_;

    //- True during updateAverages: fitCell builds the rows of cell averages.
    bool averageRows_;

    //- Lattice position 0..25 of the lattice coordinates xi, or -1 if xi is
    //  not within 0.05 of a lattice position other than the centre.
    static label latticeSlot(const vector& xi);

    //- Build P_.
    void buildUnitOperator();

    //- Store the coefficients of a regular cell from its 26 lattice data
    //  (value minus centre value, in lattice order).
    void fitUnit(const label c, const scalar* rl);

    //- Counters of the last update, for the one-off report.
    label nGhost_, nRestricted_, nLinear_, nConstant_;
    bool reported_;

    //- Raw position in stencil_[c] of the i-th kept entry.
    inline label raw(const label c, const label i) const
    {
        return excludeBoundaryFaces_ ? keep_[c][i] : i;
    }

    //- Basis b(d), without the constant.
    void basis(const vector& d, scalar* b) const;

    //- Value of the polynomial with coefficients t and centre value psiC at
    //  the displacement d from its centre.
    scalar poly(const tensor& t, const scalar psiC, const vector& d) const;

    //- Controls of the curvature functions. The keys and the defaults are
    //  those of uncachedQuadraticWeightedLeastSquares.
    label curvatureNewtonIters_;
    label closestPointIters_;
    const word offsetCorrection_;
    scalar fpTolRel_;
    scalar fpAlphaMax_;
    label fpCycles_;
    label fpSurfIters_;
    scalar offsetBeta_;

    //- FOOT POINT REACH, `semiLagrangian { footPointReach stencil; }`: the
    //  largest distance from the cell centre at which footPoint accepts a point.
    //    stencil      (default) the radius of the stencil: 1.41 h on squares,
    //                 1.73 h on cubes;
    //    forceSupport at least the largest distance to a vertex of the cell or
    //                 of a face neighbour. The capillary force reads the
    //                 curvature of a cell only if the cell or one of its face
    //                 neighbours holds the interface, so no such cell can have
    //                 an interface point farther away. 1.58 h on squares, 1.66 h
    //                 on cubes: on equal cubes the stencil radius is larger and
    //                 nothing changes. No parameter; any polyhedral mesh; the
    //                 value does not depend on the decomposition.
    //  (STATUS 11.49 item 135, 2026-12-29)
    const word fpReach_;
    scalarField reach_;
    void buildReach();

    //- Signed offset from the cell centre to the zero set of the fit along
    //  the normal ray: the stable root d = 2 psi/(|g| + sqrt(D)),
    //  D = |g|^2 - 2 psi h_nn, while D >= offsetBeta |g|^2; psi/|g| otherwise.
    inline scalar offsetDistance
    (
        const scalar psiC,
        const scalar gm,
        const scalar hnn,
        bool& fallback
    ) const
    {
        const scalar D = gm*gm - 2.0*psiC*hnn;
        if (D >= offsetBeta_*gm*gm)
        {
            fallback = false;
            return 2.0*psiC/(gm + Foam::sqrt(D));
        }
        fallback = true;
        return psiC/gm;
    }

    //- Parallel-curve inverse kappa = kd/(1 - d kd), skipped if |1 - d kd|
    //  is not above 1/2.
    inline scalar offsetCorrected(const scalar kd, const scalar d) const
    {
        const scalar denom = 1 - d*kd;
        return (Foam::mag(denom) > 0.5) ? kd/denom : kd;
    }

    //- Offset of the mode offsetCorrection.
    scalar curvatureOffset
    (
        const scalar psiC,
        const vector& g,
        const scalar gm,
        const symmTensor& H
    ) const;

protected:

    // Protected since 2026-12-15 (access only, no change of behaviour): the
    // derived geometry fit cubicLatticeHessianFoot evaluates the curvature at
    // the foot point with a corrected Hessian and needs these two helpers.

    //- kappa = (tr(H)|g|^2 - g.H.g)/|g|^3.
    static inline scalar kappaOf(const vector& g, const symmTensor& H)
    {
        const scalar gm = Foam::mag(g);
        return (tr(H)*gm*gm - (g & (H & g)))/(gm*gm*gm);
    }

    //- Closest point of the displacement dp on the set {fit = level} of cell
    //  c, by the stabilized foot-point algorithm. On success dFoot is the
    //  displacement of the foot from the cell centre and gFoot is the gradient
    //  of the fit there.
    bool footPoint
    (
        const label c,
        const vector& dp,
        const scalar level,
        vector& dFoot,
        vector& gFoot,
        symmTensor& H
    ) const;

    // Read-only accessors since 2026-12-15 (access only, no change of
    // behaviour): the derived geometry fit cubicLatticeFootCentred refits the
    // 27 lattice data of the cell that contains a foot point.

    //- Lattice vectors of cell c (rows); zero if c is not a hexahedron.
    inline const tensor& cellLattice(const label c) const
    {
        return lattice_[c];
    }

    //- Refinement level of cell c.
    inline label cellLevelOf(const label c) const { return cellLevel_[c]; }

    //- Level of the compact stencil entry i of cell c (negative: no cell).
    inline scalar stencilLevel(const label c, const label i) const
    {
        return stLevel_[c][raw(c, i)];
    }

    //- Raw position in stencil_[c] of the compact entry i.
    inline label rawEntry(const label c, const label i) const
    {
        return raw(c, i);
    }

    //- The 27 data of a cell whose stencil is exactly the 26 cells of its own
    //  level, in lattice order (slots 0..25, then the cell itself at 26).
    //  False for every other cell.
    inline bool latticeValues(const label c, FixedList<scalar, 27>& v) const
    {
        if (!slot_[c].size()) { return false; }
        const List<scalar>& s = stencilPsi_[c];
        const labelList& sl = slot_[c];
        for (label i = 1; i < s.size() && i <= sl.size(); ++i)
        {
            v[sl[i - 1]] = s[i];
        }
        v[26] = s[0];
        return true;
    }

    //- Lattice coordinates (each of -1, 0, 1) of slot k (0..25; 26 = centre),
    //  the inverse of latticeSlot().
    static inline vector latticeCoord(const label k)
    {
        const label idx = (k == 26) ? 13 : (k < 13 ? k : k + 1);
        return vector
        (
            scalar(idx/9 - 1),
            scalar((idx/3) % 3 - 1),
            scalar(idx % 3 - 1)
        );
    }

private:

    //- Levels, parents and lattices. Called once.
    void build();

    //- Fit one cell from its data at its own level.
    void fitCell(const label c);

public:

    TypeName("cubicLatticeQuadraticWeightedLeastSquares");

    explicit cubicLatticeQuadraticWeightedLeastSquaresReconstruction
    (
        const fvMesh& mesh
    );

    virtual ~cubicLatticeQuadraticWeightedLeastSquaresReconstruction() = default;

    virtual void update(const volScalarField& psiOld);

    //- The fit of cell averages: the rows of the data of another cell size
    //  carry (h_k^2 - h_c^2)/24 tr(H) in place of the terms of point values
    //  (fitCell; 2026-12-30, STATUS 11.50 item 2). The fit cache is not used.
    virtual void updateAverages(const volScalarField& avg) override;

    virtual scalar evaluateRaw(const label c, const point& x) const;

    //- Gradient and Hessian of the fit at the cell centre; returns the order.
    virtual bool providesFitDerivatives() const override { return true; }

    virtual label fitDerivatives(const label c, vector& g, symmTensor& H) const;

    //- The curvature functions of slReconstruction, from the coefficients of
    //  this fit. The algorithms are those of
    //  uncachedQuadraticWeightedLeastSquares. Each function reads only the
    //  polynomial of one cell, so it holds on every refinement level.
    virtual void meanCurvature(volScalarField& kappa) const override;
    virtual void meanCurvatureLaplacian(volScalarField& kappa) const override;
    virtual void meanCurvatureNoExtension(volScalarField& kappa) const override;
    virtual void meanCurvatureClosestPoint(volScalarField& kappa) const override;
    virtual scalar signedOffset(const label c, bool& fallback) const override;
    virtual scalar footPointDistance
    (
        const label c,
        const point& p,
        const scalar level,
        bool& ok
    ) const override;
    virtual scalar curvatureAtFootPoint
    (
        const label c,
        const point& p,
        bool& ok
    ) const override;

    virtual point interfacePoint
    (
        const label c,
        const point& p,
        bool& ok
    ) const
    {
        const point& xc = mesh_.C()[c];
        vector s(Zero), g(Zero);
        symmTensor H(Zero);
        ok = footPoint(c, p - xc, 0.0, s, g, H);
        return xc + s;
    }
};

} // End namespace Foam

#endif
