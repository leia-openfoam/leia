/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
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
    Foam::nestedTraceLocator

Description
    A locator of the family tracePointLocator that works on the result or on
    the input of another locator names it with the entry `inner` of its own
    dictionary (STATUS.md 11.52, 2026-12-30):

        traceLocator
        {
            type    interfaceBandFilled;
            inner   (exactFlowLevelSet gradientLineStiffExact);
            ...     // the entries of all locators of the chain
        }

    The first word of the list is the type of the locator inside. It gets the
    same dictionary with this type and with the rest of the list as its own
    `inner`. A word `none` in the list is skipped: `inner (none none)` is the inert
    default of the two case tokens, and a locator that needs a locator inside
    refuses a list without a type.

\*---------------------------------------------------------------------------*/

#ifndef nestedTraceLocator_H
#define nestedTraceLocator_H

#include "dictionary.H"
#include "wordList.H"
#include "DynamicList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

//- The dictionary of the locator inside the locator of this dictionary
inline dictionary nestedTraceLocatorDict(const dictionary& dict)
{
    // the words `none` are the inert defaults of the case tokens
    DynamicList<word> chain;
    for (const word& w : dict.get<wordList>("inner"))
    {
        if (w != "none") { chain.append(w); }
    }
    if (chain.empty())
    {
        FatalIOErrorInFunction(dict)
            << "traceLocator " << dict.get<word>("type")
            << " needs a locator inside: inner (<type> ...)"
            << exit(FatalIOError);
    }
    dictionary d(dict);
    d.set("type", chain[0]);
    wordList rest(max(label(1), chain.size() - 1), word("none"));
    for (label i = 1; i < chain.size(); ++i) { rest[i - 1] = chain[i]; }
    d.set("inner", rest);
    return d;
}

} // End namespace Foam

#endif

// ************************************************************************* //
