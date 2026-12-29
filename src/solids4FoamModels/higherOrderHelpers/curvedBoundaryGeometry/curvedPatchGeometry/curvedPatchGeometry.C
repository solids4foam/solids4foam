/*---------------------------------------------------------------------------*\
License
    This file is part of solids4foam.

    solids4foam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation, either version 3 of the License, or (at your
    option) any later version.

    solids4foam is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with solids4foam.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "curvedPatchGeometry.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(curvedPatchGeometry, 0);
defineRunTimeSelectionTable(curvedPatchGeometry, dictionary);


// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * * //

autoPtr<curvedPatchGeometry> curvedPatchGeometry::New
(
    const polyPatch& patch,
    const dictionary& dict
)
{
    const word geometryType(dict.lookup("type"));

#ifdef OPENFOAM_COM
    auto* ctorPtr = dictionaryConstructorTable(geometryType);

    if (!ctorPtr)
    {
        FatalIOErrorInLookup
        (
            dict,
            "curvedPatchGeometry",
            geometryType,
            *dictionaryConstructorTablePtr_
        )   << exit(FatalIOError);
    }
#else
    dictionaryConstructorTable::iterator cstrIter =
        dictionaryConstructorTablePtr_->find(geometryType);

    if (cstrIter == dictionaryConstructorTablePtr_->end())
    {
        FatalErrorIn
        (
            "curvedPatchGeometry::New(const polyPatch&, const dictionary&)"
        )
            << "Unknown curved patch geometry type " << geometryType
            << nl << nl
            << "Valid curved patch geometry types are:" << nl
            << dictionaryConstructorTablePtr_->toc()
            << exit(FatalError);
    }

    auto* ctorPtr = cstrIter();
#endif

    return autoPtr<curvedPatchGeometry>(ctorPtr(patch, dict));
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
