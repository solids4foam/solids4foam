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
    Test-checkConvergence

Description
    Calls checkConvergence, with stopOnError off, with the norms of one of
    these cases:
    - residual: NaN residual norm and zero step norm, the state a linear solver
      leaves behind when it returns the solution unchanged. It meets the step
      tolerance, so only the check of the residual norm can detect it;
    - step: NaN step norm;
    - solution: infinite solution norm;
    - finite: finite norms, with a zero step norm.

    Two further cases take the residual norm from solveResidualNorm, for an
    equation on the mesh of the case it is run in:
    - overflow: the coefficients of the equation are finite, but its residual
      overflows in one component. The step norm is zero;
    - large: the equation is in balance, and its source is finite but too large
      to be squared.

    The first three cases and overflow must stop with an error that names the
    norm, and the others must not. The caller checks the message, as FatalError
    cannot be caught when it aborts.

Usage
    Test-checkConvergence residual|step|solution|finite|overflow|large

\*---------------------------------------------------------------------------*/

#include "checkConvergence.H"
#include "fvm.H"
#include "OSspecific.H"
#include <limits>

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// Residual norm of the equation coeff*D = source, with D and the source along x
scalar equationResidualNorm
(
    const scalar coeff,
    const scalar Dx,
    const scalar sourceX
)
{
    Time runTime
    (
        Time::controlDictName,
        cwd().path(),
        cwd().name(),
        word("system"),
        word("constant"),
        false
    );

    fvMesh mesh
    (
        IOobject
        (
            fvMesh::defaultRegion,
            runTime.timeName(),
            runTime,
            IOobject::MUST_READ
        )
    );

    volVectorField D
    (
        IOobject("D", runTime.timeName(), mesh),
        mesh,
        dimensionedVector("D", dimLength, vector(Dx, 0, 0)),
        "calculated"
    );

    fvVectorMatrix eqn
    (
        fvm::Sp(dimensionedScalar("coeff", dimless, coeff), D)
    );
    eqn.source() = vector(sourceX, 0, 0)*mesh.V();

    // Zero off-diagonal coefficients, so that the linear solver of D is used
    eqn.upper() = 0.0;

    return solveResidualNorm(eqn);
}


int main(int argc, char *argv[])
{
    const word caseName(argc == 2 ? argv[1] : "");

    // Finite norms, which meet the step tolerance
    scalar residualNorm = 0.5;
    scalar deltaXNorm = 0.0;
    scalar xNorm = 1.0;

    if (caseName == "residual")
    {
        residualNorm = std::numeric_limits<scalar>::quiet_NaN();
    }
    else if (caseName == "step")
    {
        deltaXNorm = std::numeric_limits<scalar>::quiet_NaN();
    }
    else if (caseName == "solution")
    {
        xNorm = std::numeric_limits<scalar>::infinity();
    }
    else if (caseName == "overflow")
    {
        residualNorm = equationResidualNorm(1e200, 1e200, 0);
    }
    else if (caseName == "large")
    {
        residualNorm = equationResidualNorm(1, 1e160, 1e160);
    }
    else if (caseName != "finite")
    {
        Info<< "Usage: Test-checkConvergence "
            << "residual|step|solution|finite|overflow|large" << endl;
        return 1;
    }

    dictionary dict;
    dict.add("stopOnError", "no");
    const convergenceParameters param(readConvergenceParameters(dict));

    const bool stop =
        checkConvergence(residualNorm, 1.0, deltaXNorm, xNorm, 2, param);

    Info<< "checkConvergence returned " << Switch(stop) << endl;

    return 0;
}


// ************************************************************************* //
