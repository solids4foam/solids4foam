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

Typedef
    Foam::labelSymmTensor3rdOrder

Description
    SymmTensor3rdOrder of labels.

SourceFiles
    labelSymmTensor3rdOrder.C

\*---------------------------------------------------------------------------*/

#ifndef labelSymmTensor3rdOrder_H
#define labelSymmTensor3rdOrder_H

#include "SymmTensor3rdOrderTemplate.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

typedef SymmTensor3rdOrder<label> labelSymmTensor3rdOrder;

// Declare the explicit specialisations of the static data members, which are
// defined in labelSymmTensor3rdOrder.C, so that no translation unit can use
// the generic members before seeing them. See symmTensor3rdOrder.H.
template<>
const char* const labelSymmTensor3rdOrder::typeName;

template<>
const char* labelSymmTensor3rdOrder::componentNames[];

template<>
const labelSymmTensor3rdOrder labelSymmTensor3rdOrder::zero;

template<>
const labelSymmTensor3rdOrder labelSymmTensor3rdOrder::one;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
