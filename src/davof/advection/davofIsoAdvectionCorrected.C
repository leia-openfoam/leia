/*---------------------------------------------------------------------------*\
    leia :: davof :: davofIsoAdvectionCorrected (see davofIsoAdvectionCorrected.H)
-------------------------------------------------------------------------------
    Copyright (C) 2026 Tomislav Maric, TU Darmstadt
    Carries copies of two functions of OpenFOAM v2606's isoAdvection
    (src/transportModels/geometricVoF/advectionSchemes/isoAdvection,
    isoAdvection.C and isoAdvectionTemplates.C):
    Copyright (C) 2016-2017 DHI
    Modified code Copyright (C) 2016-2022 OpenCFD Ltd.
    Modified code Copyright (C) 2019-2020 DLR
    Modified code Copyright (C) 2018, 2021 Johan Roenby
-------------------------------------------------------------------------------
License
    This file is part of leia, which is free software: you can redistribute
    it and/or modify it under the terms of the GNU General Public License as
    published by the Free Software Foundation, either version 3 of the
    License, or (at your option) any later version.

    leia is distributed in the hope that it will be useful, but WITHOUT ANY
    WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
    FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
    details.

    You should have received a copy of the GNU General Public License along
    with leia.  If not, see <http://www.gnu.org/licenses/>.
\*---------------------------------------------------------------------------*/

#include "davofIsoAdvectionCorrected.H"
#include "volFields.H"
#include "interpolationCellPoint.H"
#include "fvcSurfaceIntegrate.H"
#include "upwind.H"
#include "cyclicPolyPatch.H"
#include "zeroField.H"
#include "profiling.H"

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<>
void Foam::isoAdvection::advect
<
    Foam::davofCorrectedFlux,
    Foam::davofCorrectedFlux
>
(
    const davofCorrectedFlux& corrected,
    const davofCorrectedFlux&
)
{
    addProfilingInFunction(geometricVoF);

    // The face integration that replaces advectFace_
    davofCutFaceAdvect& advectFace = corrected.face;

    // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - //
    // OpenFOAM v2606, isoAdvection.C lines 241-421, isoAdvection::
    // timeIntegratedFlux(), with advectFace_ replaced by advectFace (lines
    // 337 and 387)
    auto timeIntegratedFluxCorrected = [this, &advectFace]()
    {
        addProfiling
        (
            geometricVoFFlux,
            "void Foam::isoAdvection::timeIntegratedFlux()"
        );
        // Get time step
        const scalar dt = mesh_.time().deltaTValue();

        // Create object for interpolating velocity to isoface centres
        interpolationCellPoint<vector> UInterp(U_);

        // For each downwind face of each surface cell we "isoadvect" to find
        // dVf
        label nSurfaceCells = 0;

        // Clear out the data for re-use and reset list containing information
        // whether cells could possibly need bounding
        clearIsoFaceData();

        // Get necessary references
        const scalarField& phiIn = phi_.primitiveField();
        const scalarField& magSfIn = mesh_.magSf().primitiveField();
        scalarField& dVfIn = dVf_.primitiveFieldRef();

        // Get necessary mesh data
        const cellList& cellFaces = mesh_.cells();
        const labelList& own = mesh_.faceOwner();


        // Storage for isoFace points. Only used if writeIsoFacesToFile_
        DynamicList<List<point>> isoFacePts;
        const labelUList& interfaceLabels = surf_->interfaceLabels();

        // Calculating isoface normal velocity
        scalarField Un0(interfaceLabels.size());
        forAll(Un0, i)
        {
            const label celli = interfaceLabels[i];
            const point x0(surf_->centre()[celli]);
            const vector n0(normalised(-surf_->normal()[celli]));
            Un0[i] = UInterp.interpolate(x0, celli) & n0;
        }

        // Taking acount of porosity if enabled
        if (porosityEnabled_)
        {
            forAll(Un0, i)
            {
                const label celli = interfaceLabels[i];
                Un0[i] /= porosityPtr_->primitiveField()[celli];
            }
        }

        // Loop through cells
        forAll(interfaceLabels, i)
        {
            const label celli = interfaceLabels[i];
            if (mag(surf_->normal()[celli]) != 0)
            {

                // This is a surface cell, increment counter, append and mark
                // cell
                nSurfaceCells++;
                surfCells_.append(celli);
                const point x0(surf_->centre()[celli]);
                const vector n0(normalised(-surf_->normal()[celli]));

                DebugInfo
                    << "\n------------ Cell " << celli << " with alpha1 = "
                    << alpha1In_[celli] << " and 1-alpha1 = "
                    << 1.0 - alpha1In_[celli] << " ------------"
                    << endl;

                // Estimate time integrated flux through each downwind face
                // Note: looping over all cell faces - in reduced-D, some of
                //       these faces will be on empty patches
                const cell& celliFaces = cellFaces[celli];
                for (const label facei : celliFaces)
                {
                    if (mesh_.isInternalFace(facei))
                    {
                        bool isDownwindFace = false;

                        if (celli == own[facei])
                        {
                            if (phiIn[facei] >= 0)
                            {
                                isDownwindFace = true;
                            }
                        }
                        else
                        {
                            if (phiIn[facei] < 0)
                            {
                                isDownwindFace = true;
                            }
                        }

                        if (isDownwindFace)
                        {
                            dVfIn[facei] = advectFace.timeIntegratedFaceFlux
                            (
                                facei,
                                x0,
                                n0,
                                Un0[i],
                                dt,
                                phiIn[facei],
                                magSfIn[facei]
                            );
                        }

                    }
                    else
                    {
                        bsFaces_.append(facei);
                        bsx0_.append(x0);
                        bsn0_.append(n0);
                        bsUn0_.append(Un0[i]);

                        // Note: we must not check if the face is on the
                        // processor patch here.
                    }
                }
            }
        }

        // Get references to boundary fields
        const polyBoundaryMesh& boundaryMesh = mesh_.boundaryMesh();
        const surfaceScalarField::Boundary& phib = phi_.boundaryField();
        const surfaceScalarField::Boundary& magSfb =
            mesh_.magSf().boundaryField();
        surfaceScalarField::Boundary& dVfb = dVf_.boundaryFieldRef();

        // Loop through boundary surface faces
        forAll(bsFaces_, i)
        {
            // Get boundary face index (in the global list)
            const label facei = bsFaces_[i];
            const label patchi = boundaryMesh.patchID(facei);

            if (!phib[patchi].empty())
            {
                const label patchFacei = boundaryMesh[patchi].whichFace(facei);

                const scalar phiP = phib[patchi][patchFacei];

                if (phiP >= 0)
                {
                    const scalar magSf = magSfb[patchi][patchFacei];

                    dVfb[patchi][patchFacei] =
                        advectFace.timeIntegratedFaceFlux
                        (
                            facei,
                            bsx0_[i],
                            bsn0_[i],
                            bsUn0_[i],
                            dt,
                            phiP,
                            magSf
                        );

                    // Handling upwind cyclic boundary patches
                    const polyPatch& pp = boundaryMesh[patchi];
                    const cyclicPolyPatch* cpp = isA<cyclicPolyPatch>(pp);
                    if (cpp)
                    {
                        const label neiPatchID(cpp->neighbPolyPatchID());
                        dVfb[neiPatchID][patchFacei] =
                            -dVfb[patchi][patchFacei];
                    }

                    // Check if the face is on processor patch and append it
                    // to the list if necessary
                    checkIfOnProcPatch(facei);
                }
            }
        }

        // Synchronize processor patches
        syncProcPatches(dVf_, phi_);

        writeIsoFaces(isoFacePts);

        DebugInfo << "Number of isoAdvector surface cells = "
            << returnReduce(nSurfaceCells, sumOp<label>()) << endl;
    };

    // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - //
    // OpenFOAM v2606, isoAdvectionTemplates.C lines 429-515, isoAdvection::
    // advect(Sp, Su), with timeIntegratedFlux() replaced by the copy above
    auto advectCorrected =
        [this, &timeIntegratedFluxCorrected](const auto& Sp, const auto& Su)
    {
        DebugInFunction << endl;

        if (mesh_.topoChanging())
        {
            setProcessorPatches();
        }

        scalar advectionStartTime = mesh_.time().elapsedCpuTime();

        const scalar rDeltaT = 1.0/mesh_.time().deltaTValue();

        // reconstruct the interface
        surf_->reconstruct();

        if (timeIndex_ < mesh_.time().timeIndex())
        {
            timeIndex_= mesh_.time().timeIndex();
            surf_->normal().oldTime() = surf_->normal();
            surf_->centre().oldTime() = surf_->centre();
        }

        // Initialising dVf with upwind values
        // i.e. phi[facei]*alpha1[upwindCell[facei]]*dt
        dVf_ = upwind<scalar>(mesh_, phi_).flux(alpha1_)*mesh_.time().deltaT();

        // Do the isoAdvection on surface cells
        timeIntegratedFluxCorrected();

        // Adjust alpha for mesh motion
        if (mesh_.moving())
        {
            alpha1In_ *= (mesh_.Vsc0()/mesh_.Vsc());
        }

        // Advect the free surface
        if (porosityEnabled_)
        {
            // Should Su and Sp also be divided by porosity?
            alpha1_.primitiveFieldRef() =
            (
                alpha1_.oldTime().primitiveField()*rDeltaT + Su.field()
              - fvc::surfaceIntegrate(dVf_)().primitiveField()*rDeltaT
                /porosityPtr_->primitiveField()
            )/(rDeltaT - Sp.field());
        }
        else
        {
            alpha1_.primitiveFieldRef() =
            (
                alpha1_.oldTime().primitiveField()*rDeltaT
              + Su.field()
              - fvc::surfaceIntegrate(dVf_)().primitiveField()*rDeltaT
            )/(rDeltaT - Sp.field());
        }

        alpha1_.correctBoundaryConditions();

        // Adjust dVf for unbounded cells
        this->limitFluxes(Sp, Su);

        {
            auto limits = gMinMax(alpha1In_);

            Info<< "isoAdvection: After conservative bounding:"
                << " min(alpha) = " << limits.min()
                << ", max(alpha) = 1 + " << (limits.max()-1) << endl;
        }

        // Apply non-conservative bounding mechanisms (clipping and snapping)
        // Note: We should be able to write out alpha before this is done!
        applyBruteForceBounding();

        // Write surface cell set and bound cell set if required by user
        writeSurfaceCells();

        advectionTime_ += (mesh_.time().elapsedCpuTime() - advectionStartTime);
        DebugInfo
            << "isoAdvection: time consumption = "
            << label(100*advectionTime_/(mesh_.time().elapsedCpuTime() + SMALL))
            << "%" << endl;

        alphaPhi_ = dVf_/mesh_.time().deltaT();
    };

    // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - //

    if (corrected.SpPtr && corrected.SuPtr)
    {
        advectCorrected(*corrected.SpPtr, *corrected.SuPtr);
    }
    else
    {
        zeroField Sp;
        zeroField Su;
        advectCorrected(Sp, Su);
    }
}


// ************************************************************************* //
