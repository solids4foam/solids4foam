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

Class
    componentMixedPointPatchVectorField

Description

SourceFiles
    componentMixedPointPatchVectorField.C

Based on
    FluidSolidInteraction/src/fluidSolidInteraction/solidSolvers/solidModels/
        fvPatchFields/componentMixed/componentMixedPointPatchFields.H
    of the FluidSolidInteraction toolbox, whose header says:
        For copyright notice see file Copyright
    It is distributed under the GNU General Public License, version 3 or
    (at your option) any later version.
    It was modified for solids4foam.

\*---------------------------------------------------------------------------*/

#ifndef componentMixedPointPatchVectorField_H
#define componentMixedPointPatchVectorField_H

#include "pointPatchField.H"
#include "ComponentMixedPointPatchVectorField.H"
#include "fieldTypes.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

typedef ComponentMixedPointPatchVectorField
<
    pointPatchField,
    pointMesh,
    pointPatch,
    DummyMatrix
> componentMixedPointPatchVectorField;


// makePointPatchFieldTypedefs
// (
//     componentMixed,
//     ComponentMixed,
//     pointMesh,
//     pointPatch,
//     pointPatch,
//     DummyMatrix,
//     PointPatch
// );


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
