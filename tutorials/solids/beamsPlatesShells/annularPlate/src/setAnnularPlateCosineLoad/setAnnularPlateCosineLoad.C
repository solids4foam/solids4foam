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
    setAnnularPlateCosineLoad

Description
    Sets the load of the annularPlate tutorial to p = p0 cos(phi), where phi
    is the circumferential angle of the finite area face centre about the
    z axis and p0 is the uniform load that the finite area field p holds
    when it is read.

    Only the internal field is set; the boundary conditions are kept as
    read. The finite area mesh has no field-expression utility, so the load,
    which varies over the faces, is written by this utility. Run it after
    makeFaMesh.

Usage
    setAnnularPlateCosineLoad

Author
    Ivan Batistic, FSB.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "faCFD.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    faMesh aMesh(mesh);

    Info<< "Reading p" << endl;
    areaScalarField p
    (
        IOobject
        (
            "p",
            runTime.timeName(),
            aMesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        ),
        aMesh
    );

    const vectorField& C = aMesh.areaCentres().primitiveField();

    scalarField& pI = p.primitiveFieldRef();

    forAll(pI, faceI)
    {
        pI[faceI] *= Foam::cos(Foam::atan2(C[faceI].y(), C[faceI].x()));
    }

    Info<< nl << "Writing p to " << runTime.timeName() << endl;
    p.write();

    Info<< nl << "End" << nl << endl;

    return 0;
}


// ************************************************************************* //
