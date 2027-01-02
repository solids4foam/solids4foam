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

InNamespace
    Foam

Function
    initialMeshPoints

Description
    Points of a solid mesh at the start of the simulation, at which positions
    given in the initial configuration can be searched.

    These are the current mesh points, unless a solid model that moves its mesh
    is restarted. The mesh is then in the deformed configuration, and the
    initial points are the points file next to the faces file of the mesh. If
    this file is not consistent with the total displacement of the points
    (pointD), e.g. as the topology has changed, the displacement is subtracted
    from the current points, which is accurate to the written precision.

SourceFiles
    initialMeshPoints.C

\*---------------------------------------------------------------------------*/

#ifndef initialMeshPoints_H
#define initialMeshPoints_H

#include "fvMesh.H"
#include "pointFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

//- Return the points of the solid mesh in its initial configuration
tmp<pointField> initialMeshPoints(const fvMesh& mesh);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
