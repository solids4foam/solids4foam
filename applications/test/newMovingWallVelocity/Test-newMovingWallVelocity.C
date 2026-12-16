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
    Test-newMovingWallVelocity

Description
    Checks the wall velocity and acceleration of newMovingWallVelocity
    against their exact values, with the ddt scheme of ddt(U) from
    system/fvSchemes (Euler, backward or BDF).

    The mesh of the case (a 2-D box) is translated rigidly every step by
    d(t) = (A sin(omega t), B sin(omega t), 0), so that the top wall slides
    in its own plane and moves along its normal. The tangential velocity of
    the condition comes from its face-centre history and the normal velocity
    from the mesh flux. The wall velocity of U is set to the exact d'(0) at
    the start, and the condition is evaluated on every step, as a solver
    does. The largest errors of the velocity and of acceleration() against
    d'(t) and d''(t), over the wall faces and over the second half of the
    run (after the order has ramped up), are printed.

    With -static the mesh does not move, and the velocity and acceleration
    must be zero. The condition is also evaluated once at the loaded time,
    before the first step, as a solver may evaluate it when it reads the
    case. Run from a time written by an earlier -static run with BDF 3 or
    above, this checks a restart on a static mesh, which resumes at the full
    order of the scheme before the condition has advanced a step.

    Usage: Test-newMovingWallVelocity [-deltaT dt] [-endTime T] [-static]
    prints one line; see case/regressionTest.sh for the checks.

\*---------------------------------------------------------------------------*/

#ifdef OPENFOAM_COM
    #include "fvCFD.H"
    #include "newMovingWallVelocityFvPatchVectorField.H"
#else
    #include "IOstreams.H"
#endif

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
#ifdef OPENFOAM_COM

    argList::addOption("deltaT", "scalar", "time step (default: controlDict)");
    argList::addOption("endTime", "scalar", "end time (default: controlDict)");
    argList::addBoolOption
    (
        "static",
        "do not move the mesh, and evaluate the condition at the loaded time"
    );

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    if (args.found("deltaT"))
    {
        runTime.setDeltaT(args.get<scalar>("deltaT"));
    }
    if (args.found("endTime"))
    {
        runTime.setEndTime(args.get<scalar>("endTime"));
    }
    const bool staticMesh = args.found("static");

    const scalar deltaT = runTime.deltaTValue();
    const scalar startTime = runTime.value();
    const scalar endTime = runTime.endTime().value();

    // Rigid translation d(t) = (A sin(omega t), B sin(omega t), 0)
    const vector amplitude(0.05, 0.02, 0);
    const scalar omega = 2*constant::mathematical::pi;

    auto d = [&](const scalar t)
    {
        return staticMesh ? vector::zero : amplitude*Foam::sin(omega*t);
    };
    auto v = [&](const scalar t)
    {
        return
            staticMesh
          ? vector::zero
          : amplitude*omega*Foam::cos(omega*t);
    };
    auto a = [&](const scalar t)
    {
        return
            staticMesh
          ? vector::zero
          : -amplitude*sqr(omega)*Foam::sin(omega*t);
    };

    volVectorField U
    (
        IOobject
        (
            "U",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    );

    const label patchi = mesh.boundaryMesh().findPatchID("top");

    if (patchi < 0)
    {
        FatalErrorInFunction
            << "No patch top" << exit(FatalError);
    }

    auto wall = [&]() -> const newMovingWallVelocityFvPatchVectorField&
    {
        return
            refCast<const newMovingWallVelocityFvPatchVectorField>
            (
                U.boundaryField()[patchi]
            );
    };

    // The largest errors against the exact values over the wall faces
    auto velocityError = [&](const scalar t)
    {
        const vectorField err(wall() - v(t));
        return gMax(mag(err)());
    };
    auto accelerationError = [&](const scalar t)
    {
        const vectorField err(wall().acceleration() - a(t));
        return gMax(mag(err)());
    };

    const pointField X(mesh.points() - d(startTime));

    scalar loadVelocityErr = 0;
    scalar loadAccelerationErr = 0;

    if (staticMesh)
    {
        // Evaluated at the loaded time, before the first step
        U.correctBoundaryConditions();
        loadVelocityErr = velocityError(startTime);
        loadAccelerationErr = accelerationError(startTime);
    }
    else
    {
        // The exact wall velocity at the start, which the acceleration of
        // the first step is taken from
        U.boundaryFieldRef()[patchi] == v(startTime);
    }

    scalar velocityErr = 0;
    scalar accelerationErr = 0;
    label nSteps = 0;

    while (runTime.value() < endTime - 0.5*deltaT)
    {
        ++runTime;
        ++nSteps;
        const scalar t = runTime.value();

        if (!staticMesh)
        {
            mesh.movePoints(X + d(t));
        }

        U.correctBoundaryConditions();

        if (staticMesh || t > 0.5*(startTime + endTime))
        {
            velocityErr = max(velocityErr, velocityError(t));
            accelerationErr = max(accelerationErr, accelerationError(t));
        }
    }

    runTime.writeNow();

    Info<< "deltaT " << deltaT << " steps " << nSteps
        << (staticMesh ? " static" : "")
        << " velocity error " << velocityErr
        << " acceleration error " << accelerationErr;

    if (staticMesh)
    {
        Info<< " load velocity error " << loadVelocityErr
            << " load acceleration error " << loadAccelerationErr;
    }

    Info<< nl << nl << "End" << nl << endl;

#else

    Info<< "Test-newMovingWallVelocity: the BDF ddt scheme requires"
        << " OpenFOAM.com" << nl << endl;

#endif

    return 0;
}


// ************************************************************************* //
