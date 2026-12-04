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

Application
    writeTangentialTraction

Description
    Writes a traction of constant magnitude that is tangential to a surface of
    revolution: for each face of a patch, a vector in the circumferential
    direction about an axis at the centre of the face.

    The solidTraction boundary condition takes the traction as a vector in the
    global coordinate system, so a traction that follows a curved surface needs
    a vector for each face. The traction is written to
    $FOAM_CASE/constant/<patch>Traction as the entry

        traction        nonuniform List<vector> ...;

    which the patch entry of the displacement field can include:

        outer
        {
            type            solidTraction;
            #include        "../constant/outerTraction"
            pressure        uniform 0;
            value           uniform (0 0 0);
        }

    The inputs are defined in $FOAM_CASE/system/tangentialTractionDict: the
    name of the patch, the magnitude of the traction, a point on the axis and
    the direction of the axis. A positive traction acts in the direction of a
    right-handed rotation about the axis.

Author
    Ivan Batistic, FSB Zagreb.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "OFstream.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::noParallel();

#   include "setRootCase.H"
#   include "createTime.H"
#   include "createMesh.H"

    // Read dictionary
    Info<< "Reading tangentialTractionDict dictionary" << nl << endl;
    IOdictionary tractionDict
    (
        IOobject
        (
            "tangentialTractionDict",
            runTime.system(),
            runTime,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    // Read inputs
    const word patchName(tractionDict.lookup("patch"));
    const scalar tractionMagnitude
    (
        readScalar(tractionDict.lookup("traction"))
    );
    const point origin(tractionDict.lookup("origin"));
    vector axis(tractionDict.lookup("axis"));

    if (mag(axis) < SMALL)
    {
        FatalErrorIn(args.executable())
            << "The axis has zero length" << abort(FatalError);
    }

    axis /= mag(axis);

    const label patchID = mesh.boundaryMesh().findPatchID(patchName);

    if (patchID == -1)
    {
        FatalErrorIn(args.executable())
            << "Patch " << patchName << " not found" << abort(FatalError);
    }

    // Calculate the traction of each face
    const vectorField& Cf = mesh.boundary()[patchID].Cf();
    vectorField traction(Cf.size(), vector::zero);

    forAll(traction, faceI)
    {
        // Radial vector from the axis to the face centre
        vector r = Cf[faceI] - origin;
        r -= axis*(axis & r);

        if (mag(r) < SMALL)
        {
            FatalErrorIn(args.executable())
                << "Face " << faceI << " of patch " << patchName
                << " is on the axis" << abort(FatalError);
        }

        // The circumferential direction is the axis crossed with the radial
        // direction
        traction[faceI] = tractionMagnitude*(axis ^ r)/mag(r);
    }

    // Write the traction as a dictionary entry
    const word tractionName(patchName + "Traction");
    const fileName tractionFile
    (
        runTime.path()/runTime.constant()/tractionName
    );

    Info<< "Writing the traction of the " << traction.size()
        << " faces of patch " << patchName << " to " << tractionFile << endl;

    OFstream os(tractionFile);

    IOobject
    (
        tractionName,
        runTime.constant(),
        runTime,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ).writeHeader(os, "dictionary");

    os  << "traction        nonuniform List<vector>" << nl << traction
        << token::END_STATEMENT << nl << nl;

    IOobject::writeEndDivider(os);

    Info<< nl << "End" << nl << endl;

    return 0;
}


// ************************************************************************* //
