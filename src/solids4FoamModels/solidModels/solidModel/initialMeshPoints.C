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

#include "initialMeshPoints.H"
#include "solidModel.H"
#include "pointIOField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

tmp<pointField> initialMeshPoints(const fvMesh& mesh)
{
    tmp<pointField> tresult(new pointField(mesh.points()));

    // The solid model of this mesh, if it has one
    const objectRegistry& obReg = mesh;
    const word modelName("solidModel_" + obReg.name());
    const solidModel* modelPtr = NULL;
    if (obReg.foundObject<solidModel>(modelName))
    {
        modelPtr = &obReg.lookupObject<solidModel>(modelName);
    }
    else if (obReg.parent().foundObject<solidModel>(modelName))
    {
        modelPtr = &obReg.parent().lookupObject<solidModel>(modelName);
    }

    if (modelPtr == NULL || !modelPtr->movingMesh())
    {
        return tresult;
    }

    const vectorField& pointD = modelPtr->pointD();
    const scalar maxD = gMax(mag(pointD));

    // Decide the same on all processors, here and below
    const bool sizesDiffer =
        returnReduce(pointD.size() != mesh.points().size(), orOp<bool>());

    if (sizesDiffer || maxD < VSMALL)
    {
        return tresult;
    }

    // The mesh has moved: subtract the total displacement
#ifdef OPENFOAM_NOT_EXTEND
    pointField& result = tresult.ref();
#else
    pointField& result = tresult();
#endif
    result -= pointD;

    // Prefer the points that were read or written with the faces of the mesh,
    // which do not have the round-off of the subtraction
    const pointIOField initialPoints
    (
        IOobject
        (
            "points",
            mesh.facesInstance(),
            polyMesh::meshSubDir,
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE,
            false
        )
    );

    scalar maxDifference = GREAT;

    if (initialPoints.size() == result.size())
    {
        maxDifference = 0;

        forAll(result, pointI)
        {
            maxDifference =
                max(maxDifference, mag(initialPoints[pointI] - result[pointI]));
        }
    }

    if (returnReduce(maxDifference, maxOp<scalar>()) < 1e-3*maxD)
    {
        result = initialPoints;
    }

    return tresult;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
