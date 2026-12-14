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

Class
    Foam::functionObjects::opposedNormal

Description
    A read-out that needs no exact solution (investigation flipnormal,
    2026-12-15): at every time step the count of the cells whose interface
    plane has a normal opposed to the gradient of the volume fraction, for
    any reconstruction scheme of the davofAdvectionScheme (davof, plicRDF).

    The plane normals of the reconstruction schemes point into the liquid
    (cutCellPLIC, the direction of +grad alpha), so a cell is counted when
    n_k . grad alpha_k < 0. The planes held by the scheme at the end of a
    step are those of the reconstruction at the start of the step, that is
    of alpha at the old time level, so the gradient is the Gauss linear
    gradient of alpha.oldTime(). The object must be the FIRST entry of the
    functions dictionary: an object that reconstructs at a write time
    (areaFractionError) replaces the planes by those of the new alpha.

    Classes of a counted cell by a = min(alpha, 1 - alpha) at the old time:
    regular (a >= 1e-3), sliver (1e-6 <= a < 1e-3), mist (a < 1e-6).

    Dictionary:
        type        opposedNormal;
        libs        ("libleiaDavofFunctionObjects.so");
        field       alpha.water;
        printCells  false;      // true: one OPPC line per counted cell (Pout)

    Output columns (postProcessing/<name>/<time>/opposedNormal.dat):
        Time nPlanes nOpposed nRegular nSliver nMist liquidVolume
        minorityVolume nGradZero nAlpha_1e-8_1e-6 nAlpha_1e-6_1e-2 nPartial
    (the last three from alpha at the new time: cells with alpha in
    (1e-8, 1e-6], in (1e-6, 1e-2] and in (1e-8, 1 - 1e-8)).

SourceFiles
    opposedNormal.C

\*---------------------------------------------------------------------------*/

#ifndef functionObjects_opposedNormal_H
#define functionObjects_opposedNormal_H

#include "fvMeshFunctionObject.H"
#include "writeFile.H"
#include "volFieldsFwd.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace functionObjects
{

/*---------------------------------------------------------------------------*\
                        Class opposedNormal Declaration
\*---------------------------------------------------------------------------*/

class opposedNormal
:
    public fvMeshFunctionObject,
    public writeFile
{
    // Private Data

        word fieldName_;

        bool printCells_;


    // Private Member Functions

        //- File header information
        virtual void writeFileHeader(Ostream& os) const;

        //- No copy construct
        opposedNormal(const opposedNormal&) = delete;

        //- No copy assignment
        void operator=(const opposedNormal&) = delete;


public:

    //- Runtime type information
    TypeName("opposedNormal");


    // Constructors

        //- Construct from Time and dictionary
        opposedNormal
        (
            const word& name,
            const Time& runTime,
            const dictionary& dict
        );


    //- Destructor
    virtual ~opposedNormal() = default;


    // Member Functions

        //- Read the dictionary
        virtual bool read(const dictionary&);

        //- Count and write one line
        virtual bool execute();

        //- Do nothing
        virtual bool write();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace functionObjects
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
