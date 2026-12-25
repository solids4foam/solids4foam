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

#include "curvedBoundaryGeometry.H"
#include "IOdictionary.H"
#include "mapPolyMesh.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(curvedBoundaryGeometry, 0);


// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

dictionary curvedBoundaryGeometry::readDict(const fvMesh& mesh)
{
    return IOdictionary
    (
        IOobject
        (
            "curvedBoundaryDict",
            mesh.time().constant(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE,
            false
        )
    );
}


pointField curvedBoundaryGeometry::patchPoints(const label patchI) const
{
    return pointField
    (
        mesh().points(),
        mesh().boundaryMesh()[patchI].meshPoints()
    );
}


void curvedBoundaryGeometry::setGeometries() const
{
    const polyBoundaryMesh& patches = mesh().boundaryMesh();

    patchGeometries_.clear();
    patchGeometries_.setSize(patches.size());

    fixedPatchPoints_.clear();
    fixedPatchPoints_.setSize(patches.size());

    const wordList patchNames(dict_.toc());

    forAll(patchNames, nameI)
    {
        const word& patchName = patchNames[nameI];
        const label patchI = patches.findPatchID(patchName);

        // An unknown name stops here, so that a misspelt patch name does not
        // silently leave the patch flat
        if (patchI == -1)
        {
            FatalIOErrorInFunction(dict_)
                << "The entry " << patchName << " is not a patch of the mesh"
                << nl << nl
                << "The patches of the mesh are:" << nl << patches.names()
                << exit(FatalIOError);
        }

        if (!dict_.isDict(patchName))
        {
            FatalIOErrorInFunction(dict_)
                << "The entry of patch " << patchName
                << " is not a dictionary" << exit(FatalIOError);
        }

        patchGeometries_.set
        (
            patchI,
            curvedPatchGeometry::New
            (
                patches[patchI],
                dict_.subDict(patchName)
            ).ptr()
        );

        if (patchGeometries_[patchI].fixedInSpace())
        {
            fixedPatchPoints_[patchI] = patchPoints(patchI);
        }
    }
}


void curvedBoundaryGeometry::checkFixedPatches() const
{
    // Round-off tolerance for the position of a point
    const scalar tolerance = 1e-10*mesh().bounds().mag();

    forAll(fixedPatchPoints_, patchI)
    {
        const pointField& points0 = fixedPatchPoints_[patchI];

        if (points0.empty())
        {
            continue;
        }

        const pointField points(patchPoints(patchI));

        scalar maxMove = 0;

        forAll(points, pointI)
        {
            maxMove = max(maxMove, mag(points[pointI] - points0[pointI]));
        }

        if (maxMove > tolerance)
        {
            FatalErrorInFunction
                << "The points of patch "
                << mesh().boundaryMesh()[patchI].name()
                << " have moved by up to " << maxMove << ", but its "
                << patchGeometries_[patchI].type() << " geometry is fixed in"
                << " space." << nl
                << "A curved patch geometry that is fixed in space cannot be"
                << " used on a patch that moves" << exit(FatalError);
        }
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

curvedBoundaryGeometry::curvedBoundaryGeometry(const fvMesh& mesh)
:
#ifdef FOAMEXTEND
    MeshObject<fvMesh, curvedBoundaryGeometry>(mesh),
#else
    MeshObject
    <
        fvMesh,
        UpdateableMeshObject,
        curvedBoundaryGeometry
    >(mesh),
#endif
    dict_(readDict(mesh)),
    patchGeometries_(),
    fixedPatchPoints_()
{
    setGeometries();
}


curvedBoundaryGeometry::curvedBoundaryGeometry
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
#ifdef FOAMEXTEND
    MeshObject<fvMesh, curvedBoundaryGeometry>(mesh),
#else
    MeshObject
    <
        fvMesh,
        UpdateableMeshObject,
        curvedBoundaryGeometry
    >(mesh),
#endif
    dict_(dict),
    patchGeometries_(),
    fixedPatchPoints_()
{
    setGeometries();
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

curvedBoundaryGeometry::~curvedBoundaryGeometry()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

#ifdef FOAMEXTEND
bool curvedBoundaryGeometry::movePoints() const
#else
bool curvedBoundaryGeometry::movePoints()
#endif
{
    checkFixedPatches();

    return true;
}


#ifdef FOAMEXTEND
bool curvedBoundaryGeometry::updateMesh(const mapPolyMesh&) const
#else
void curvedBoundaryGeometry::updateMesh(const mapPolyMesh&)
#endif
{
    // The patches and their points may have changed
    setGeometries();

#ifdef FOAMEXTEND
    return true;
#endif
}


#ifdef FOAMEXTEND
bool curvedBoundaryGeometry::deleteObject() const
{
    // foam-extend calls MeshObject<fvMesh, Type>::deleteObject() from the
    // polyMesh destructor, after the fvMesh lifetime has ended. Its generic
    // implementation dispatches through fvMesh::thisDb(), which is invalid at
    // that point with modern Clang. The regIOobject database is still valid.
    return db().checkOut
    (
        const_cast<curvedBoundaryGeometry&>(*this)
    );
}
#endif


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
