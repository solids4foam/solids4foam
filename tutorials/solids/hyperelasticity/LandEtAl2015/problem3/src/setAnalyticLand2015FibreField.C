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
    setAnalyticLand2015FibreField

Description
    Set the transmural coordinate t and the fibre direction f0 (cell and face
    values) of problem 3 of Land et al. (2015), evaluated directly from the
    ellipsoid parametrisation of the problem definition, without a Laplace
    solve (analyticLand2015FibreField.H, which lists the entries of
    system/setAnalyticLand2015FibreFieldDict).

    It runs in serial only, before decomposePar: the evaluation is pointwise,
    but a decomposed run has not been compared with a serial one.

Author
    Aaron Mullen-Hales, UCD.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "analyticLand2015FibreField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "setRootCase.H"

    if (Pstream::parRun())
    {
        FatalErrorIn(args.executable())
            << "setAnalyticLand2015FibreField runs in serial only: run it "
            << "before decomposePar" << exit(FatalError);
    }

    #include "createTime.H"
    #include "createMesh.H"

    const IOdictionary dict
    (
        IOobject
        (
            "setAnalyticLand2015FibreFieldDict",
            runTime.system(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    analyticLand2015::setFibreField(mesh, dict);

    Info<< "\nEnd\n" << endl;

    return 0;
}


// ************************************************************************* //
