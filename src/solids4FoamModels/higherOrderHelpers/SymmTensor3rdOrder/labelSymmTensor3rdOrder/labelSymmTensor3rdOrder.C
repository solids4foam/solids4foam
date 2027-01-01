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

Based on
    src/foam/primitives/SymmTensor/labelSymmTensor/labelSymmTensor.C
    of foam-extend-3.1, whose header says:
        For copyright notice see file Copyright
    It is distributed under the GNU General Public License, version 3 or
    (at your option) any later version.
    It was modified for solids4foam.

\*---------------------------------------------------------------------------*/

#include "labelSymmTensor3rdOrder.H"
#include "mathematicalConstants.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

template<>
const char* const labelSymmTensor3rdOrder::typeName = "labelSymmTensor3rdOrder";

template<>
const char* labelSymmTensor3rdOrder::componentNames[] =
{
    "xxx",
    "xxy",
    "xxz",
    "xyy",
    "xyz",
    "xzz",
    "yyy",
    "yyz",
    "yzz",
    "zzz"
};

template<>
const labelSymmTensor3rdOrder labelSymmTensor3rdOrder::zero
(
   0, 0, 0, 0, 0, 0, 0, 0, 0, 0
);

template<>
const labelSymmTensor3rdOrder labelSymmTensor3rdOrder::one
(
    1, 1, 1, 1, 1, 1, 1, 1, 1, 1
);


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
