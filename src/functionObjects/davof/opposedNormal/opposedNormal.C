/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | www.openfoam.com
    \\  /    A nd           |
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

\*---------------------------------------------------------------------------*/

#include "opposedNormal.H"
#include "addToRunTimeSelectionTable.H"

#include "davofAdvectionScheme.H"
#include "reconstructionSchemes.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "gaussGrad.H"
#include "linear.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace functionObjects
{
    defineTypeNameAndDebug(opposedNormal, 0);
    addToRunTimeSelectionTable(functionObject, opposedNormal, dictionary);
}
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::functionObjects::opposedNormal::writeFileHeader(Ostream& os) const
{
    writeHeader(os, "opposedNormal ");
    writeCommented(os, "Time");
    writeTabbed(os, "nPlanes");
    writeTabbed(os, "nOpposed");
    writeTabbed(os, "nRegular");
    writeTabbed(os, "nSliver");
    writeTabbed(os, "nMist");
    writeTabbed(os, "liquidVolume");
    writeTabbed(os, "minorityVolume");
    writeTabbed(os, "nGradZero");
    writeTabbed(os, "nAlpha_1e-8_1e-6");
    writeTabbed(os, "nAlpha_1e-6_1e-2");
    writeTabbed(os, "nPartial");
    os  << endl;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::functionObjects::opposedNormal::opposedNormal
(
    const word& name,
    const Time& runTime,
    const dictionary& dict
)
:
    fvMeshFunctionObject(name, runTime, dict),
    writeFile(obr_, name, typeName, dict),
    fieldName_(),
    printCells_(false)
{
    read(dict);

    writeFileHeader(file());
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::functionObjects::opposedNormal::read(const dictionary& dict)
{
    fvMeshFunctionObject::read(dict);
    writeFile::read(dict);

    fieldName_ = dict.get<word>("field");
    printCells_ = dict.getOrDefault<bool>("printCells", false);

    return true;
}


bool Foam::functionObjects::opposedNormal::execute()
{
    if (!mesh_.foundObject<davofAdvectionScheme>("davofAdvectionScheme"))
    {
        return true;
    }
    davofAdvectionScheme& adv =
        mesh_.lookupObjectRef<davofAdvectionScheme>("davofAdvectionScheme");
    const reconstructionSchemes& surf = adv.surf();
    const volVectorField& normal = surf.normal();

    const volScalarField& alpha = lookupObject<volScalarField>(fieldName_);

    // alpha at the old time level (the state of the step's reconstruction),
    // with its boundary values evaluated again, and its Gauss linear gradient
    volScalarField aOld("opposedNormal:alphaOld", alpha.oldTime());
    aOld.correctBoundaryConditions();
    tmp<surfaceScalarField> taf(linearInterpolate(aOld));
    tmp<volVectorField> tgrad
    (
        fv::gaussGrad<scalar>::gradf(taf(), "opposedNormal:gradAlpha")
    );
    const vectorField& g = tgrad().primitiveField();

    const scalarField& V = mesh_.V();
    const vectorField& C = mesh_.cellCentres();
    const scalarField& aO = aOld.primitiveField();
    const scalarField& aN = alpha.primitiveField();
    const scalar t = mesh_.time().value();

    label nPl = 0, nOpp = 0, nReg = 0, nSl = 0, nMist = 0, nGZero = 0;
    label nA86 = 0, nA62 = 0, nPart = 0;
    scalar volLiq = 0, volMinor = 0;

    forAll(aO, celli)
    {
        const scalar an = aN[celli];
        if (an > 1e-8 && an <= 1e-6) ++nA86;
        if (an > 1e-6 && an <= 1e-2) ++nA62;
        if (an > 1e-8 && an < 1 - 1e-8) ++nPart;

        const scalar nMag = mag(normal[celli]);
        if (!(nMag > 0)) continue;
        ++nPl;
        const scalar gMag = mag(g[celli]);
        if (!(gMag > 0))
        {
            ++nGZero;
            continue;
        }
        const scalar c = (normal[celli] & g[celli])/(nMag*gMag);
        if (c < 0)
        {
            const scalar a = aO[celli];
            const scalar aMinor = min(a, 1 - a);
            ++nOpp;
            if (aMinor >= 1e-3) { ++nReg; }
            else if (aMinor >= 1e-6) { ++nSl; }
            else { ++nMist; }
            volLiq += a*V[celli];
            volMinor += aMinor*V[celli];
            if (printCells_)
            {
                Pout<< "OPPC " << mesh_.time().timeIndex() << ' ' << t
                    << ' ' << celli
                    << ' ' << C[celli].x() << ' ' << C[celli].y()
                    << ' ' << C[celli].z()
                    << ' ' << a << ' ' << 1 - a << ' ' << an << ' ' << 1 - an
                    << ' ' << c << ' ' << gMag*Foam::cbrt(V[celli])
                    << ' ' << normal[celli].x()/nMag
                    << ' ' << normal[celli].y()/nMag
                    << ' ' << normal[celli].z()/nMag << endl;
            }
        }
    }

    reduce(nPl, sumOp<label>());
    reduce(nOpp, sumOp<label>());
    reduce(nReg, sumOp<label>());
    reduce(nSl, sumOp<label>());
    reduce(nMist, sumOp<label>());
    reduce(nGZero, sumOp<label>());
    reduce(nA86, sumOp<label>());
    reduce(nA62, sumOp<label>());
    reduce(nPart, sumOp<label>());
    reduce(volLiq, sumOp<scalar>());
    reduce(volMinor, sumOp<scalar>());

    if (Pstream::master())
    {
        writeCurrentTime(file());
        file()
            << token::TAB << nPl
            << token::TAB << nOpp
            << token::TAB << nReg
            << token::TAB << nSl
            << token::TAB << nMist
            << token::TAB << volLiq
            << token::TAB << volMinor
            << token::TAB << nGZero
            << token::TAB << nA86
            << token::TAB << nA62
            << token::TAB << nPart
            << endl;
    }

    return true;
}


bool Foam::functionObjects::opposedNormal::write()
{
    return true;
}


// ************************************************************************* //
