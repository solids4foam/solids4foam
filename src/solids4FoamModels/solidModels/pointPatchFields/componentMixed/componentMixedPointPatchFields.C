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
    FluidSolidInteraction/src/fluidSolidInteraction/solidSolvers/solidModels/
        fvPatchFields/componentMixed/componentMixedPointPatchFields.C
    of the FluidSolidInteraction toolbox, whose header says:
        For copyright notice see file Copyright
    It is distributed under the GNU General Public License, version 3 or
    (at your option) any later version.
    It was modified for solids4foam.

\*---------------------------------------------------------------------------*/

#ifdef FOAMEXTEND

#include "componentMixedPointPatchFields.H"
#include "pointPatchFields.H"
#include "pointBoundaryMesh.H"
#include "pointMesh.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

makeTemplatePointPatchTypeField                                               \
(                                                                             \
    pointPatchVectorField,                                                    \
    componentMixedPointPatchVectorField                                       \
);                                                                            \

// makePointPatchFields(componentMixed, pointPatch, PointPatch);
// makePointPatchFields(slip, pointPatch, PointPatch);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

#endif // FOAMEXTEND

// ************************************************************************* //
