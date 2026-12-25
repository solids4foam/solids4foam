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

#include "highOrderPatchRemap.H"

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
Foam::tmp<Foam::Field<Type>> Foam::highOrderPatchRemap::transfer
(
    const Field<Type>& fromField
) const
{
    if (fromField.size() != from_.size())
    {
        FatalErrorInFunction
            << "The field has " << fromField.size() << " values but the "
            << "patch has " << from_.size() << " faces" << abort(FatalError);
    }

    tmp<Field<Type>> tresult(new Field<Type>(to_.size(), pTraits<Type>::zero));
    Field<Type>& result = tresult.ref();

    forAll(result, faceI)
    {
        const labelList& addr = addressing_[faceI];
        const scalarList& w = weights_[faceI];

        forAll(addr, k)
        {
            result[faceI] += w[k]*fromField[addr[k]];
        }
    }

    return tresult;
}


// ************************************************************************* //
