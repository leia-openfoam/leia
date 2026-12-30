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
    Foam::slReconstruction

Description
    Abstract base for runtime-selectable spatial reconstructions of the OLD
    level-set field at the semi-Lagrangian departure (foot) point. Selected by
    `levelSet { semiLagrangian { reconstruction ...; } }` in fvSolution.

    Contract: every reconstruction is centred on the ARRIVAL cell c and
    REPRODUCES the cell value there,

        evaluate(c, x_c) == psiOld[c]   (to machine precision),

    so that under the CFL <= 1 foot bound the evaluation at x_d is always
    interpolation inside c's point-neighbour (cell-point-cell) stencil, never
    extrapolation. The arrival-cell polynomial is built from a one-layer
    cell-point-cell (CPC) stencil whose remote (processor/cyclic) neighbours are
    gathered by OpenFOAM's extendedCentredCellToCellStencil map -- so evaluate()
    is only ever called for local arrival cells and needs no cell search.

    Base services: the cached CPC stencil, a per-step collect of psiOld (and a
    one-off collect of the cell centres) over that stencil, and the stencil
    min/max used by the optional monotonicity clip.

SourceFiles
    slReconstruction.C

\*---------------------------------------------------------------------------*/

#ifndef slReconstruction_H
#define slReconstruction_H

#include "fvMesh.H"
#include "fvSolution.H"
#include "volFields.H"
#include "Switch.H"
#include "autoPtr.H"
#include "runTimeSelectionTables.H"
#include "extendedCentredCellToCellStencil.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                       Class slReconstruction Declaration
\*---------------------------------------------------------------------------*/

class slReconstruction
{
protected:

    const fvMesh& mesh_;
    const fvSolution& fvSolution_;
    const dictionary& levelSetDict_;
    //- Copy: subOrEmptyDict returns a temporary when the sub-dict is absent.
    dictionary slDict_;

    //- Optional monotonicity clip of the reconstructed value to the stencil
    //  bounds of psiOld (default false; quadratic fits can overshoot).
    Switch clipToStencilBounds_;

    //- WHERE the quasi-monotone clip may act. Read only when
    //  clipToStencilBounds is true; the clip stays off otherwise.
    //    all         -- every cell. This is the GLOBAL clip, and it is a METHOD
    //                   CHANGE at the interface: MEASURED on Popinet's 2D
    //                   hexahedral translating droplet at N = 64, it moves
    //                   L1|u'| -6 %, L2|u'| -5 %, the volume error +30 %, the
    //                   shape error +5 % and the centroid error +12 %. Kept as
    //                   the default so every existing SL_CLIP true study keeps
    //                   the behaviour it was measured with.
    //    outsideBand -- every cell EXCEPT the sign-change narrow band, so the
    //                   FAR FIELD only. The level set carries no interface
    //                   there, and the clip cannot touch an interface metric by
    //                   construction. This is the form the polyhedral far-field
    //                   defect needs; see slCorrector::buildClipMask.
    const word clipRegion_;

    //- Withhold the clip from a cell whose OWN value is already the extremum of
    //  its stencil (default false; the measured behaviour of every existing
    //  SL_CLIP true study keeps the clip there).
    //
    //  WHY IT IS NEEDED. A quasi-monotone bound cannot represent an extremum:
    //  where psi_c is already the stencil minimum, every reconstructed value
    //  below it is bounded UP to psi_c, so the extremum is flattened at every
    //  step. The level set has such extrema by construction -- the apex of the
    //  distance cone at the droplet centre, and the box corner farthest from the
    //  interface -- and the fit undershoots at the apex because a smooth
    //  quadratic cannot follow a non-differentiable minimum.
    //
    //  MEASURED 2026-09-09 on Popinet's 2D hexahedral translating droplet at
    //  N = 64 (config/popinet2D_clipFiringProbe.yaml): the mesh has exactly SIX
    //  cells where psi is its own stencil's extremum -- the four box corners and
    //  the two cells at the droplet centre -- and ALL FOUR cells the clip fired
    //  in were among them. Nothing else fired, at any step. So on that mesh the
    //  clip's whole activity was the flattening of genuine extrema, which is why
    //  the global clip cost +30 % volume error and why withholding the clip from
    //  the narrow band changed nothing: every firing was already outside it.
    //
    //  This is the classical exemption of a monotonicity-preserving limiter at a
    //  smooth extremum. It carries NO coefficient: the test is psi_c == lo or
    //  psi_c == hi, exact in floating point because lo and hi are the min and max
    //  over a stencil that CONTAINS psi_c. It leaves the SPURIOUS extremum -- the
    //  one the fit creates in a cell that was not an extremum -- fully bounded,
    //  which is the polyhedral far-field defect the clip exists for.
    Switch clipKeepExtrema_;

    //- Legacy switch: limitSlope true == slopeLimiter barthJespersen (kept for
    //  backward compatibility with existing dictionaries).
    Switch limitSlope_;

    //- Slope-limiter family (default derived from limitSlope_ for compat):
    //    none            -- phi_ = 1, unlimited (default; bitwise unchanged).
    //    barthJespersen  -- hard min-ratio cap; MEASURED to collapse the
    //                       quadratic convergence order (3.0 -> 0.1) over the
    //                       wide point stencil.
    //    venkatakrishnan -- SMOOTH cap that deactivates in smooth regions
    //                       (epsilon^2 = (venkK*h)^3), so it bounds overshoot
    //                       near extrema WITHOUT collapsing the order.
    const word limiterType_;

    //- Venkatakrishnan threshold constant K (epsilon^2 = (venkK_*radius_[c])^3).
    //  Larger K => limiter deactivates over a wider smooth band (more accuracy,
    //  less bounding). Default 5.
    const scalar venkK_;

    //- Per-cell Barth-Jespersen limiter (filled by computeLimiters()).
    scalarField phi_;

    //- Fill phi_ from the stencil bounds and the model's evaluateRaw() at the
    //  stencil neighbour centres. Call at the end of each model's update().
    void computeLimiters();

    //- Cached cell-point-cell stencil (arrival cell = stencil[c][0]); remote
    //  neighbours gathered via its mapDistribute in collectStencil().
    const extendedCentredCellToCellStencil& stencil_;

    //- Physical boundary faces as stencil data (2026-09-05). OpenFOAM's
    //  cell-to-cell stencils treat every non-coupled, non-empty boundary FACE as
    //  a data point; with psi zeroGradient each such face brings the cell's own
    //  value at h/2 (0.19 h in cfMesh's boundary cells) with a 1/d^2 weight four
    //  to thirty times a neighbour's, and the fit's boundary-normal gradient
    //  collapses toward zero. MEASURED on Popinet's translating droplet (2D and
    //  3D): with the faces INCLUDED the inlet layer is frozen (1-20 % of the exact
    //  transport) and the outlet carries a stationary alternating error, stable;
    //  with ALL faces EXCLUDED the outlet becomes exact but the inlet -- whose
    //  departure foot lies outside the domain -- extrapolates and blows up (2D
    //  hex, step 716). The rule that is right on both: a boundary face is data
    //  where the boundary condition speaks (inflow, phi_f < 0, and no-flow) and
    //  not where the interior determines the value (outflow, phi_f > 0, upwind).
    //    stencilBoundaryFaces include     -- every physical face (former behaviour)
    //    stencilBoundaryFaces exclude     -- none (unstable at inflow; a control)
    //    stencilBoundaryFaces inflowOnly  -- per face by the sign of the flux
    //                                        (default once gated); processor
    //                                        patches are remote cells, never
    //                                        boundary slots, so MPI is untouched
    word boundaryFaceMode_;
    bool excludeBoundaryFaces_;   // true unless mode == include (keep_ in use)

    //- Name of the face flux read for inflowOnly (default phi).
    word boundaryFluxName_;

    //- Positions i of stencil_[c] that are kept (only built when excluding;
    //  compact indices in [nLocal_, nLocal_ + nBoundaryFaces) are boundary slots).
    labelListList keep_;

    //- Number of local cells. A compact stencil index g < nLocal_ is a LOCAL
    //  cell whose centre is read directly from mesh_.C() -- so the local stencil
    //  geometry is NOT duplicated per stencil entry (the dominant per-cell saving
    //  on the retained-centre models: >90% of interior cells store nothing here).
    label nLocal_;

    //- Compact-array TAIL: the [nLocal_ .. map.constructSize()) slice of the
    //  distributed cell centres -- boundary-face + processor-halo entries only,
    //  built once (geometry static). Indexed by (g - nLocal_) in stencilC().
    List<vector> centreTail_;
    bool haveCentres_;

    //- Per tail entry (same index as centreTail_): true when the entry is a
    //  PHYSICAL patch face, of this rank or of another rank. Built with the
    //  centre tail by distributing a flag over the stencil map, because the
    //  compact index alone identifies only the patch faces of the own rank.
    boolList faceTail_;

    //- Per-cell interpolation radius (max stencil-centre distance), cached on the
    //  first collectStencil() via the stencilC() accessor.
    scalarField radius_;

    //- Per-cell stencil psiOld (compact, incl. remote) -- collected per step
    //  when a model or the clip needs it.
    List<List<scalar>> stencilPsi_;

    //- The field passed to the most recent update().
    const volScalarField* psiOldPtr_;

    //- The values of fld on the raw stencil of the listed cells: the exchange of
    //  extendedCellToFaceStencil::collectData, then the pull for these cells
    //  only. The lists of the other cells stay as they are (empty). Collective.
    template<class Type>
    void collectFor
    (
        const labelUList& cells,
        const GeometricField<Type, fvPatchField, volMesh>& fld,
        List<List<Type>>& st
    ) const
    {
        List<Type> flat(stencil_.map().constructSize(), Zero);
        forAll(fld, c) { flat[c] = fld[c]; }
        forAll(fld.boundaryField(), p)
        {
            const fvPatchField<Type>& pf = fld.boundaryField()[p];
            label n = pf.patch().start() - mesh_.nInternalFaces() + mesh_.nCells();
            forAll(pf, i) { flat[n++] = pf[i]; }
        }
        stencil_.map().distribute(flat);

        st.setSize(mesh_.nCells());
        for (const label c : cells)
        {
            const labelList& from = stencil_.stencil()[c];
            st[c].setSize(from.size());
            forAll(from, i) { st[c][i] = flat[from[i]]; }
        }
    }

    //- Fill stencilPsi_ from psiOld (one paired halo exchange); build the centre
    //  tail + radius on the first call. Call once per step, uniformly on all ranks.
    void collectStencil(const volScalarField& psiOld);

    //- Build centreTail_ (+ set nLocal_): the boundary-face + processor-halo slice
    //  of the compact distributed cell centres. Called once (mesh static).
    void buildCentreTail();

    //- Build keep_ (positions of the entries that stay data) ONCE, before any
    //  accessor is used: exclude -> every boundary-face slot dropped; inflowOnly
    //  -> the outflow-face slots (phi_f > 0 on the flux at the first call).
    void buildKeep();
    bool keepReported_;

    //- Number of entries in cell c's compact stencil (self + neighbours).
    inline label stencilSize(const label c) const
    {
        return excludeBoundaryFaces_
          ? keep_[c].size()
          : stencil_.stencil()[c].size();
    }

    //- Centre of the i-th stencil entry of cell c. Local entries (compact index
    //  < nLocal_) are read straight from mesh_.C(); boundary/halo entries from
    //  centreTail_. Reproduces the former stencilC_[c][i] with no per-cell store.
    inline point stencilC(const label c, const label i) const
    {
        const label g =
            stencil_.stencil()[c][excludeBoundaryFaces_ ? keep_[c][i] : i];
        return (g < nLocal_) ? mesh_.C()[g] : centreTail_[g - nLocal_];
    }

    //- True when stencil entry i of cell c is a PHYSICAL boundary FACE rather
    //  than a cell centre. The face may belong to another rank: the patch faces
    //  of the own rank have the compact indices [nLocal_, nLocal_ +
    //  nBoundaryFaces), and a patch face of another rank arrives in the halo
    //  range like a remote cell. faceTail_ carries the flag for both (see
    //  buildCentreTail). OpenFOAM never puts coupled or empty patch faces into
    //  a cell-to-cell stencil.
    inline bool stencilIsBoundaryFace(const label c, const label i) const
    {
        const label g =
            stencil_.stencil()[c][excludeBoundaryFaces_ ? keep_[c][i] : i];
        return (g >= nLocal_) && faceTail_[g - nLocal_];
    }

    //- No-op retained for API compatibility: the per-cell stencil centres are no
    //  longer stored (stencilC() reads mesh_.C()/centreTail_ on demand), so there
    //  is nothing to free. Kept so existing callers compile unchanged.
    void releaseStencilCentres() {}


public:

    //- Runtime type information
    TypeName("slReconstruction");

    declareRunTimeSelectionTable
    (
        autoPtr,
        slReconstruction,
        Mesh,
        (
            const fvMesh& mesh
        ),
        (mesh)
    );

    // Constructors

        //- Construct from mesh (reads the semiLagrangian sub-dict).
        explicit slReconstruction(const fvMesh& mesh);

    // Selectors

        //- Select from levelSet.semiLagrangian.reconstruction (default
        //  quadraticWeightedLeastSquares).
        static autoPtr<slReconstruction> New(const fvMesh& mesh);

        //- Select an EXPLICITLY named type, independent of any dictionary
        //  entry. Used to build a second fit object that serves the geometry
        //  (curvature / foot-point) path while the transport keeps its own --
        //  see slAdvection's geometryFit. Kept separate from New(mesh) so the
        //  dictionary-driven path above stays the single source of truth for
        //  the transport reconstruction.
        static autoPtr<slReconstruction> New
        (
            const fvMesh& mesh,
            const word& modelType
        );

    //- Destructor
    virtual ~slReconstruction() = default;

    // Member Functions

        Switch clipToStencilBounds() const { return clipToStencilBounds_; }

        //- Where the quasi-monotone clip may act: all | outsideBand.
        const word& clipRegion() const { return clipRegion_; }

        //- Withhold the clip where psi is already its own stencil's extremum.
        Switch clipKeepExtrema() const { return clipKeepExtrema_; }

        //- psiOld in the arrival cell itself (stencil slot 0). Requires a prior
        //  collectStencil in update().
        scalar stencilCellValue(const label c) const;

        //- Min/max of psiOld over the arrival cell's stencil (requires a prior
        //  collectStencil in update()).
        void stencilRange(const label c, scalar& lo, scalar& hi) const;

        //- Max distance from the arrival cell centre to any stencil-cell centre
        //  (the interpolation radius; the SL foot must stay within it). Requires
        //  a prior collectStencil in update().
        scalar stencilRadius(const label c) const;

        //- Distance-cone bounds at x: the intersection over the arrival cell's
        //  stencil of the L-Lipschitz intervals
        //  [psi_j - L|x - x_j|, psi_j + L|x - x_j|]. A signed distance function
        //  is 1-Lipschitz, so for compatible data the exact value at x lies in
        //  every one of those intervals and therefore in their intersection.
        //
        //  Returns FALSE when the intersection is EMPTY beyond round-off, which
        //  happens exactly when the old data already violates the L-Lipschitz
        //  condition between two stencil points -- lo > hi requires
        //  psi_i - psi_k > L(r_i + r_k) >= L|x_i - x_k| by the triangle
        //  inequality through x. The caller must then take a documented recovery
        //  path and COUNT the cell: the crossing fraction measures how far the
        //  level set has drifted from a distance function.
        //
        //  useBoundaryFaces false skips physical boundary-face entries, whose
        //  zeroGradient value is a copy of psi_c placed at about h/2 and is NOT
        //  a sample of the distance function. Slot 0, the arrival cell, is always
        //  used: it carries the one bound that is proved,
        //  |psi^{n+1}_c - psi^n_c| <= L|x - x_c|.
        //
        //  Requires a prior collectStencil in update().
        bool stencilConeRange
        (
            const label c,
            const point& x,
            const scalar L,
            const bool useBoundaryFaces,
            scalar& lo,
            scalar& hi
        ) const;

        //- Largest owner-to-neighbour slope |psi_i - psi_c|/|x_i - x_c| over the
        //  arrival cell's stencil: the measured local Lipschitz constant of the
        //  old data. For an exact signed distance field this is at most 1, so a
        //  value above 1 measures the drift of |grad psi| away from the eikonal
        //  value. O(n) in the stencil size; the all-pairs constant would be
        //  O(n^2) with a square root each and is not worth it (see
        //  lipschitzConeValueBound). Requires a prior collectStencil in update().
        scalar stencilLipschitz(const label c) const;

        //- Prepare the reconstruction for the current step from psiOld
        //  (gradient/Hessian passes or the cached-pseudoinverse coefficients).
        //  Implementations MUST call computeLimiters() at the end.
        virtual void update(const volScalarField& psiOld) = 0;

        //- The fit of a field of CELL AVERAGES (2026-12-30, STATUS 11.50 item
        //  2). The default is update(): the rows of point values, which are
        //  exact for the averages of a quadratic field only if every cell of
        //  the stencil has one size. A class with data of several cell sizes
        //  may override it with the rows of averages.
        virtual void updateAverages(const volScalarField& avg)
        {
            update(avg);
        }

        //- The UNLIMITED reconstruction at point x, using the arrival cell c's
        //  own polynomial. evaluateRaw(c, C[c]) == psiOld[c].
        virtual scalar evaluateRaw(const label c, const point& x) const = 0;

        //- The slope-limited reconstruction used by the advection:
        //  psi_c + phi_[c] * (evaluateRaw(c,x) - psi_c). evaluate(c,C[c]) == psi_c.
        scalar evaluate(const label c, const point& x) const;

        //- Optional post-advection fix-up of the new psi field, called once per
        //  step after the per-cell assignment (e.g. the band model's far-field
        //  signed-distance re-extension). Default: no-op.
        virtual void postAdvect(volScalarField& psi) {}

        //- Advance the boundary state of the reconstruction by one step, called
        //  once per step after the cell update and before postAdvect, while the
        //  reconstruction still holds the fit of psi^n. A model that carries
        //  values at boundary points (face centres, boundary edges, corners) as
        //  advected unknowns moves them here, from their own departure points;
        //  uNew and uOld are the two trajectory-velocity levels of the step and
        //  dt the step of the scheme. Default: no-op (no boundary state).
        virtual void advanceBoundary
        (
            const volVectorField& uNew,
            const volVectorField& uOld,
            const scalar dt,
            volScalarField& psi
        )
        {}

        //- Keep the boundary state of the present time level (psi^n). A solver
        //  that moves psi again from psi^n in every outer iteration calls this
        //  where it keeps psi^n. Default: no-op (no boundary state).
        virtual void storeBoundaryState() {}

        //- Set the boundary state back to the level of storeBoundaryState().
        //  Called where the solver sets psi back to psi^n. Default: no-op.
        virtual void restoreBoundaryState() {}

        //- Fill kappa (1/length) with the interface mean curvature
        //  kappa = div(grad psi / |grad psi|) evaluated SYMBOLICALLY from the
        //  reconstruction's fit gradient and Hessian (no FVM operators), constant-
        //  extended along the normal via the foot-point. Requires a prior update()
        //  on the current psi. Only the quadratic models provide this.
        virtual void meanCurvature(volScalarField& kappa) const
        {
            NotImplemented;
        }

        //- The SDF-assuming curvature kappa = Laplacian(psi) = tr(H), read from the
        //  fit Hessian. Equal to div(grad psi/|grad psi|) ONLY when psi is a signed
        //  distance (|grad psi| = 1); provided for comparison with meanCurvature.
        virtual void meanCurvatureLaplacian(volScalarField& kappa) const
        {
            NotImplemented;
        }

        //- As meanCurvature (same div(grad psi/|grad psi|) from the fit), but
        //  evaluated AT THE CELL CENTRE -- WITHOUT the foot-point projection, so it
        //  is NOT extended constant along the interface normal. Provided to compare
        //  curvature accuracy with and without the normal extension.
        virtual void meanCurvatureNoExtension(volScalarField& kappa) const
        {
            NotImplemented;
        }

        //- As meanCurvature -- symbolic kappa at the interface foot of the
        //  cell's own quadratic -- but the foot is the TRUE closest point,
        //  found by Newton on the KKT system of min |delta|^2 s.t.
        //  P(delta) = 0 (Jacobian uses the constant fit Hessian), with a
        //  trust region |delta| <= stencilRadius. Falls back per cell to the
        //  cell-centre (NoExtension) value on any guard failure, including
        //  feet beyond the trust region (outer band cells): only the
        //  force-support layer is foot-evaluated.
        virtual void meanCurvatureClosestPoint(volScalarField& kappa) const
        {
            NotImplemented;
        }

        //- True if this reconstruction gives fitDerivatives. A solver or a
        //  test asks this, and never tests the type name of the class, so every
        //  reconstruction with a fit is selectable in the same code path.
        virtual bool providesFitDerivatives() const
        {
            return false;
        }

        //- Fitted gradient and Hessian of the local polynomial AT THE CELL
        //  CENTRE, read from the fit coefficients (no FVM re-differentiation).
        //  Returns the fit order actually available in this cell:
        //    2  full quadratic (g and H valid),
        //    1  linear fallback (g valid, H = 0),
        //    0  constant fallback (g = H = 0).
        //  Requires a prior update() on the current psi. Only the quadratic
        //  value-fit models provide this; used by the normal-projected SL
        //  scheme, which consults the fit for directions and geometry only.
        virtual label fitDerivatives
        (
            const label c,
            vector& g,
            symmTensor& H
        ) const
        {
            NotImplemented;
            return 0;
        }

        //- Signed geometric offset from the cell centre to the zero set of the
        //  cell's own fit along the normal ray: the stable quadratic root
        //      d_c = 2 psi_c / (|g| + sqrt(D)),  D = |g|^2 - 2 psi_c h_nn,
        //  with h_nn = n.H.n, accepted while D >= offsetBeta*|g|^2 and replaced
        //  by the first-order d_c = psi_c/|g| otherwise (normal-projected SL
        //  design note, Sec. 5). Exactly zero-preserving: psi_c = 0 => d_c = 0.
        //  fallback reports whether the first-order branch was taken. This is
        //  the SINGLE offset-distance definition shared by the nSL transport
        //  and the curvature offsetCorrection quadraticRoot mode, so transport
        //  and curvature never disagree about a cell's offset.
        virtual scalar signedOffset(const label c, bool& fallback) const
        {
            NotImplemented;
            return 0;
        }

        //- Signed geometric distance from the query point p to the iso-surface
        //  {R_c = level} of cell c's own local model, by the STABILIZED
        //  FOOT-POINT algorithm (docs/normal-projected-semi-lagrangian/
        //  stable-foot-point-3d.md): alternating tangent-plane/surfacepoint
        //  projections accelerated by the parabola correction built from the
        //  two step vectors of each cycle -- curvature-aware at the price of
        //  first derivatives only. All evaluations are polynomial arithmetic
        //  in the fit coefficients; no field access. The sign follows the
        //  model gradient at the foot (positive on the +psi side). ok reports
        //  convergence AND the foot staying inside the stencil trust region;
        //  on ok = false the returned value must not be used. This is the
        //  offset engine of nSL Variant (a).
        virtual scalar footPointDistance
        (
            const label c,
            const point& p,
            const scalar level,
            bool& ok
        ) const
        {
            NotImplemented;
            return 0;
        }

        //- The foot point itself: the closest point of p on the zero set of
        //  the fit of cell c. ok = false: not provided, or no foot.
        virtual point interfacePoint
        (
            const label c,
            const point& p,
            bool& ok
        ) const
        {
            ok = false;
            return p;
        }

        //- Mean curvature of the cell's own fit evaluated AT THE FOOT POINT of
        //  an arbitrary query point p: the closest point of p on the fit's
        //  zero set (same stabilized foot-point algorithm as
        //  footPointDistance), with kappa = div(grad R/|grad R|) of the fit at
        //  that point. The returned value belongs to the INTERFACE point
        //  itself -- no parallel-surface conversion is involved and no
        //  assumption about the spacing of the level sets enters. ok = false
        //  on non-convergence, a degenerate gradient, or the foot leaving the
        //  stencil trust region; the value must not be used then.
        virtual scalar curvatureAtFootPoint
        (
            const label c,
            const point& p,
            bool& ok
        ) const
        {
            NotImplemented;
            return 0;
        }
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
