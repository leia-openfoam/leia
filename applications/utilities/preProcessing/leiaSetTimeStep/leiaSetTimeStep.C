/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2021 Tomislav Maric, TU Darmstadt 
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

Application
    leiaSetTimeStep

Description
    The constant time step of a two-phase case, computed before the run from
    the mesh, the fluids and the velocity. A step must satisfy every limit, so
    the step is the smallest limit:

      capillary   dt = capillaryFactor*sqrt((rho1 + rho2) h^3/(2 pi sigma)),
                  the limit of an explicit surface tension force (Brackbill et
                  al. 1992; tension.h of Basilisk),
      advective   dt = maxCourant*h/u, u the largest normal velocity on the
                  faces of the initial field or referenceSpeed, whichever is
                  larger. The wall operator of the semi-Lagrangian transport is
                  made for wall-normal Courant numbers of at most 1/2, and
                  Basilisk uses 1/2 as well.

    h is the size of the finest cell that the run can have: V^(1/3) in 3D and
    (V/thickness)^(1/2) in 2D, divided by 2 for every level that dynamic
    refinement (maxRefinement in constant/dynamicMeshDict) can still add.

    A flow that starts at rest and accelerates (a rising bubble) needs
    referenceSpeed, the largest speed expected: the initial field cannot show it.

    system/timeStepRule holds the entries

        rule             smallestLimit;   // none: the case keeps its step
        capillaryFactor  1;
        maxCourant       0.5;
        referenceSpeed   0;

    The utility replaces the values of deltaT and maxDeltaT in
    system/controlDict, six significant digits, and changes no other text. It
    writes the limits to leiaSetTimeStep.csv. It runs in serial.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "labelIOList.H"
#include "emptyPolyPatch.H"

#include <fstream>
#include <iomanip>
#include <regex>
#include <sstream>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

//- The size of the finest cell that the run can have.
scalar finestCellSize(const fvMesh& mesh)
{
    scalar thickness = 1;
    const label nD = mesh.nGeometricD();
    if (nD == 2)
    {
        for (direction d = 0; d < vector::nComponents; ++d)
        {
            if (mesh.geometricD()[d] == -1)
            {
                thickness = mesh.bounds().span()[d];
            }
        }
    }
    else if (nD != 3)
    {
        FatalErrorInFunction
            << "The mesh has " << nD << " dimensions; 2 or 3 are supported."
            << exit(FatalError);
    }

    label maxLevel = 0;
    IOdictionary meshDict
    (
        IOobject
        (
            "dynamicMeshDict",
            mesh.time().constant(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        )
    );
    if (meshDict.getOrDefault<word>("dynamicFvMesh", "staticFvMesh") != "staticFvMesh")
    {
        maxLevel = meshDict.getOrDefault<label>("maxRefinement", 0);
    }

    // Levels that the mesh has already do not count again.
    labelIOList level
    (
        IOobject
        (
            "cellLevel",
            mesh.facesInstance(),
            polyMesh::meshSubDir,
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        ),
        labelList()
    );
    if (level.size() && level.size() != mesh.nCells())
    {
        FatalErrorInFunction
            << "cellLevel has " << level.size() << " values for "
            << mesh.nCells() << " cells." << exit(FatalError);
    }

    scalar h = GREAT;
    forAll(mesh.V(), c)
    {
        const label more = max(label(0), maxLevel - (level.size() ? level[c] : 0));
        const scalar hc = Foam::pow(mesh.V()[c]/thickness, 1.0/nD);
        h = min(h, hc/Foam::pow(scalar(2), more));
    }
    return h;
}


//- The largest normal velocity on the faces, boundary faces included.
scalar largestFaceSpeed(const volVectorField& U)
{
    const fvMesh& mesh = U.mesh();
    const surfaceScalarField un(mag(fvc::interpolate(U) & mesh.Sf())/mesh.magSf());

    scalar u = un.primitiveField().empty() ? 0 : max(un.primitiveField());
    forAll(un.boundaryField(), p)
    {
        const scalarField& up = un.boundaryField()[p];
        if (up.size() && !isA<emptyPolyPatch>(mesh.boundaryMesh()[p]))
        {
            u = max(u, max(up));
        }
    }
    return u;
}


//- Replace the value of deltaT and maxDeltaT in the text of system/controlDict.
void writeStep(const fileName& path, const std::string& step)
{
    std::ifstream in(path);
    std::ostringstream out;
    std::string line;
    label nDeltaT = 0;
    const std::regex entry("^(\\s*)(deltaT|maxDeltaT)(\\s+)[^;]*;");
    while (std::getline(in, line))
    {
        std::smatch m;
        if (std::regex_search(line, m, entry))
        {
            if (m[2] == "deltaT") ++nDeltaT;
            line = m[1].str() + m[2].str() + m[3].str() + step + ";" + m.suffix().str();
        }
        out << line << '\n';
    }
    in.close();

    if (nDeltaT != 1)
    {
        FatalErrorInFunction
            << path << " has " << nDeltaT << " lines with deltaT; one is needed."
            << exit(FatalError);
    }
    std::ofstream(path) << out.str();
}


int main(int argc, char *argv[])
{
    argList::noParallel();
    argList::addNote("Compute the constant time step from the capillary and the advective limit.");

    #include "setRootCase.H"
    #include "createTime.H"

    const IOdictionary ruleDict
    (
        IOobject
        (
            "timeStepRule",
            runTime.system(),
            runTime,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );
    const word rule(ruleDict.get<word>("rule"));
    if (rule == "none")
    {
        Info<< "leiaSetTimeStep: rule none, the case keeps its step "
            << runTime.deltaTValue() << nl << "End\n" << endl;
        return 0;
    }
    if (rule != "smallestLimit")
    {
        FatalIOErrorInFunction(ruleDict)
            << "Unknown rule " << rule << ". Valid rules: none smallestLimit"
            << exit(FatalIOError);
    }
    const scalar factor = ruleDict.get<scalar>("capillaryFactor");
    const scalar maxCo = ruleDict.get<scalar>("maxCourant");
    const scalar speedRef = ruleDict.get<scalar>("referenceSpeed");
    if (factor <= 0 || maxCo <= 0 || speedRef < 0)
    {
        FatalIOErrorInFunction(ruleDict)
            << "capillaryFactor and maxCourant must be positive, referenceSpeed "
            << "must not be negative." << exit(FatalIOError);
    }

    #include "createMesh.H"

    const IOdictionary fluids
    (
        IOobject
        (
            "transportProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );
    const wordList phases(fluids.get<wordList>("phases"));
    if (phases.size() != 2)
    {
        FatalIOErrorInFunction(fluids)
            << "Two phases are needed, found " << phases << exit(FatalIOError);
    }
    const scalar rhoSum =
        dimensionedScalar("rho", dimDensity, fluids.subDict(phases[0])).value()
      + dimensionedScalar("rho", dimDensity, fluids.subDict(phases[1])).value();
    const scalar sigma =
        dimensionedScalar("sigma", dimForce/dimLength, fluids).value();

    const volVectorField U
    (
        IOobject("U", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::NO_WRITE),
        mesh
    );

    const scalar h = finestCellSize(mesh);
    const scalar speed = max(largestFaceSpeed(U), speedRef);

    const scalar dtCapillary =
        sigma > 0
      ? factor*Foam::sqrt(rhoSum*pow3(h)/(constant::mathematical::twoPi*sigma))
      : GREAT;
    const scalar dtAdvective = speed > VSMALL ? maxCo*h/speed : GREAT;
    const scalar dt = min(dtCapillary, dtAdvective);
    if (dt >= GREAT)
    {
        FatalErrorInFunction
            << "No limit: sigma is 0 and no velocity is known. Set referenceSpeed "
            << "in system/timeStepRule." << exit(FatalError);
    }
    const word binding(dtCapillary <= dtAdvective ? "capillary" : "advective");

    std::ostringstream step;
    step << std::setprecision(6) << dt;
    writeStep(runTime.globalPath()/runTime.system()/"controlDict", step.str());

    OFstream csv(runTime.globalPath()/"leiaSetTimeStep.csv");
    csv.precision(10);
    csv << "H_FINEST,SPEED,DT_CAPILLARY,DT_ADVECTIVE,DT,LIMIT\n"
        << h << ',' << speed << ',' << dtCapillary << ',' << dtAdvective << ','
        << step.str().c_str() << ',' << binding << nl;

    Info<< "leiaSetTimeStep: finest cell " << h << " m, speed " << speed
        << " m/s, capillary limit " << dtCapillary << " s, advective limit ";
    if (dtAdvective < GREAT) Info<< dtAdvective << " s"; else Info<< "none";
    Info<< "; deltaT " << step.str().c_str() << " s (" << binding << ")" << nl
        << "End\n" << endl;

    return 0;
}


// ************************************************************************* //
