/*---------------------------------------------------------------------------*\
    leia :: davof :: davofIsoAdvectionCorrected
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

Class
    Foam::davofCorrectedFlux

Description
    OpenFOAM's isoAdvection with the corrected flux integration of
    davofCutFaceAdvect (fluxIntegration corrected of isoAdvectorScheme).

    isoAdvection holds its cutFaceAdvect as a private member object
    (advectFace_) and calls it from the private, non-virtual function
    timeIntegratedFlux(), so a corrected face integration can neither be
    passed to it nor reached by derivation. The public member template

        template<class SpType, class SuType>
        void isoAdvection::advect(const SpType& Sp, const SuType& Su)

    is specialised here for the argument type davofCorrectedFlux. The
    specialisation is a member of isoAdvection: it works on the same object
    and the same private data (dVf_, alphaPhi_, the reconstruction scheme,
    the lists of the processor patches) and calls the same functions of
    libgeometricVoF for the bounding (limitFluxes, boundFlux,
    syncProcPatches, applyBruteForceBounding). Its body is a copy of

        isoAdvection::advect              isoAdvectionTemplates.C 429-515
        isoAdvection::timeIntegratedFlux  isoAdvection.C          241-421

    of OpenFOAM v2606 in which advectFace_ is replaced by the
    davofCutFaceAdvect the argument carries (two calls, isoAdvection.C lines
    337 and 387). Nothing else differs. The copy of the whole class
    (isoAdvection.H, isoAdvection.C, isoAdvectionTemplates.C, 1670 lines) is
    the alternative, with a second object of the dVf_ and alphaPhi_ fields
    and of the reconstruction scheme in the registry.

    To be removed, with davofCutFaceAdvect, when the three statements of
    cutFaceAdvect.C are corrected in OpenFOAM.

SourceFiles
    davofIsoAdvectionCorrected.C

\*---------------------------------------------------------------------------*/

#ifndef davofIsoAdvectionCorrected_H
#define davofIsoAdvectionCorrected_H

#include "isoAdvection.H"
#include "davofCutFaceAdvect.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     Class davofCorrectedFlux Declaration
\*---------------------------------------------------------------------------*/

//- The argument that selects the specialisation: the corrected face
//  integration and the source terms of the step (both null: no sources,
//  zeroField as in isoAdvection::advect<zeroField, zeroField>)
struct davofCorrectedFlux
{
    davofCutFaceAdvect& face;
    const volScalarField::Internal* SpPtr;
    const volScalarField::Internal* SuPtr;
};


//- isoAdvection::advect with the face integration of the argument (the
//  second argument is not read)
template<>
void isoAdvection::advect<davofCorrectedFlux, davofCorrectedFlux>
(
    const davofCorrectedFlux& corrected,
    const davofCorrectedFlux&
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
