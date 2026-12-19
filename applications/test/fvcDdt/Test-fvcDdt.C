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
    Test-fvcDdt

Description
    Checks the order of accuracy and the time-level handling of the BDF ddt
    scheme, for orders 1 to 6, on the mesh of the case:

    - Start-up and exactness: from a fresh start the order ramps 1, 2, ...,
      q. On a step of order m, fvc::ddt is exact for a time polynomial of
      degree m but not m + 1. Checked with a constant step and with steps
      that vary between 0.6 and 1.4 times the mean.
    - Convergence: dy/dt = lambda y, integrated with fvm::ddt from a supplied
      history, has an observed order of q as the step is halved, with a
      constant step and on a smooth non-uniform grid.
    - Restart: stopping, writing and reading back the old-time fields
      reproduces an uninterrupted run, also when the run is restarted
      again from a time written after the first restart.
    - Restart with a variable step: BDF 6 restarted in a new Time and mesh,
      with a changed deltaT, from the old-time fields and the time steps
      written by the stopped run, keeps the exact steps and reproduces an
      uninterrupted run. Checked with an ASCII and a binary writeFormat,
      and with a binary writeFormat at a writePrecision of 3, at which
      uniform/time rounds the steps. The time steps are written exactly at
      a write precision of 6.
    - A rho without stored history: fvc::ddt(rho, U) is exact for a rho
      linear in time, rather than weighting its copied levels.
    - Fluxes without stored history: the ddtCorr flux corrections keep the
      order of U and reconstruct the missing flux levels from U.

    The scheme is built for OpenFOAM.com only, so the test is skipped for
    other versions.

\*---------------------------------------------------------------------------*/

#ifdef OPENFOAM_COM
    #include "fvCFD.H"
    #include "bdfDdtTimeSteps.H"
#else
    #include "IOstreams.H"
#endif

using namespace Foam;

#ifdef OPENFOAM_COM

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace
{

label failures = 0;

void check(const bool pass, const string& message)
{
    Info<< (pass ? "PASS: " : "FAIL: ") << message.c_str() << endl;

    if (!pass)
    {
        ++failures;
    }
}


//- The BDF scheme of order q, with an optional ddtPhiCoeff
template<class Type>
tmp<fv::ddtScheme<Type>> bdf
(
    const fvMesh& mesh,
    const label q,
    const scalar ddtPhiCoeff = -1
)
{
    OStringStream os;
    os  << "BDF " << q;
    if (ddtPhiCoeff >= 0)
    {
        os  << ' ' << ddtPhiCoeff;
    }

    IStringStream is(os.str());

    return fv::ddtScheme<Type>::New(mesh, is);
}


//- Start a new run at t0 with step dt. The time index keeps increasing, so
//  that fields created now start a fresh history.
void startRun(Time& runTime, const scalar t0, const scalar dt)
{
    runTime.setTime(t0, runTime.timeIndex());
    runTime.setDeltaT(dt, false);
}


scalar relativeError(const scalarField& a, const scalarField& b)
{
    return gMax(mag(a - b))/max(gMax(mag(b)), VSMALL);
}


volScalarField scalarField0(const fvMesh& mesh, const word& name)
{
    return volScalarField
    (
        IOobject
        (
            name,
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimless, Zero)
    );
}


//- Set y = exp(lambda t), the solution of dy/dt = lambda y with y(0) = 1
void setDecay(volScalarField& y, const scalar lambda)
{
    y.oldTime();
    y.primitiveFieldRef() = Foam::exp(lambda*y.time().value());
    y.correctBoundaryConditions();
}


//- Advance dy/dt = lambda y with fvm::ddt to tEnd. The matrix is diagonal,
//  so it is solved directly.
void advanceDecay
(
    Time& runTime,
    volScalarField& y,
    fv::ddtScheme<scalar>& scheme,
    const scalar lambda,
    const scalar tEnd
)
{
    const dimensionedScalar lambdaDim(inv(dimTime), lambda);

    while (runTime.value() < tEnd - 0.5*runTime.deltaTValue())
    {
        ++runTime;

        fvScalarMatrix eqn(scheme.fvmDdt(y));
        eqn -= fvm::Sp(lambdaDim, y);

        y.primitiveFieldRef() = eqn.source()/eqn.diag();
        y.correctBoundaryConditions();
    }
}


//- Start dy/dt = lambda y at t0 - (q - 1) dt and prescribe the exact
//  solution up to t0, so that the scheme has a full history at t0
void prescribeDecay
(
    Time& runTime,
    volScalarField& y,
    fv::ddtScheme<scalar>& scheme,
    const scalar lambda,
    const label q
)
{
    setDecay(y, lambda);

    for (label i = 1; i < q; ++i)
    {
        ++runTime;
        setDecay(y, lambda);

        // Create and fill the old levels
        scheme.fvcDdt(y);
    }
}


//- The size of step i of a non-uniform sequence, which cycles through 0.6 to
//  1.4 times dt in steps of 0.1, so that the times stay round decimals and
//  Time does not raise the precision of their names
scalar variableStep(const label i, const scalar dt)
{
    return dt*(1 + 0.1*((4*i) % 9 - 4));
}


//- The time of point s of a smooth non-uniform grid, whose steps vary by
//  +-20% over each unit of time, so that the ratio of two consecutive steps
//  tends to one as the grid is refined
scalar gridTime(const scalar s)
{
    const scalar twoPi = constant::mathematical::twoPi;

    return s + 0.2*Foam::sin(twoPi*s)/twoPi;
}


//- Advance by one step to time t, solving dy/dt = lambda y with fvm::ddt
void stepDecay
(
    Time& runTime,
    volScalarField& y,
    fv::ddtScheme<scalar>& scheme,
    const scalar lambda,
    const scalar t
)
{
    const dimensionedScalar lambdaDim(inv(dimTime), lambda);

    runTime.setDeltaT(t - runTime.value(), false);
    ++runTime;

    fvScalarMatrix eqn(scheme.fvmDdt(y));
    eqn -= fvm::Sp(lambdaDim, y);

    y.primitiveFieldRef() = eqn.source()/eqn.diag();
    y.correctBoundaryConditions();
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void testStartUpAndExactness
(
    Time& runTime,
    const fvMesh& mesh,
    const bool variable
)
{
    Info<< nl << "Start-up and exactness, "
        << (variable ? "variable" : "constant") << " time step" << endl;

    const scalarField magC(mag(mesh.C().primitiveField()));
    const scalarField f(1 + 0.5*magC/gMax(magC));
    const scalar dt = 0.1;
    const word stepName(variable ? " with a variable step" : "");

    for (label q = 1; q <= 6; ++q)
    {
        tmp<fv::ddtScheme<scalar>> scheme(bdf<scalar>(mesh, q));

        startRun(runTime, 0, dt);

        // y_d = (1 + t)^d f, for d = 1 to q + 1
        PtrList<volScalarField> y(q + 1);
        forAll(y, i)
        {
            y.set
            (
                i,
                new volScalarField
                (
                    scalarField0
                    (
                        mesh,
                        word(variable ? "yv" : "y") + "q" + Foam::name(q)
                      + "d" + Foam::name(i + 1)
                    )
                )
            );
            y[i].primitiveFieldRef() = f;
        }

        bool rampOk = true;
        bool exactOk = true;

        for (label step = 1; step <= q + 2; ++step)
        {
            if (variable)
            {
                runTime.setDeltaT(variableStep(step, dt), false);
            }

            ++runTime;
            const scalar t = runTime.value();

            forAll(y, i)
            {
                y[i].oldTime();
                y[i].primitiveFieldRef() = Foam::pow(1 + t, i + 1)*f;
                y[i].correctBoundaryConditions();
            }

            // On this step the order should be m: exact for degree m, not
            // for degree m + 1
            const label m = min(step, q);

            forAll(y, i)
            {
                const label d = i + 1;
                const scalar error = relativeError
                (
                    scheme.ref().fvcDdt(y[i])().primitiveField(),
                    d*Foam::pow(1 + t, d - 1)*f
                );

                if (d <= m && error > 1e-10)
                {
                    (step <= q ? rampOk : exactOk) = false;
                    Info<< "    q = " << q << ", step " << step
                        << ": degree " << d << " error " << error << endl;
                }
                else if (d == m + 1 && error < 1e-6)
                {
                    rampOk = false;
                    Info<< "    q = " << q << ", step " << step
                        << ": degree " << d << " unexpectedly exact" << endl;
                }
            }
        }

        check
        (
            rampOk,
            "BDF " + Foam::name(q) + " start-up ramps the order 1 to "
          + Foam::name(q) + stepName
        );
        check
        (
            exactOk,
            "BDF " + Foam::name(q) + " is exact for degree " + Foam::name(q)
          + " polynomials" + stepName
        );
    }
}


void testConvergence(Time& runTime, const fvMesh& mesh)
{
    Info<< nl << "Convergence of dy/dt = lambda y, lambda = -1, to t = 1"
        << endl;

    const scalar lambda = -1;
    const scalar tEnd = 1;
    const scalarList dts({0.05, 0.025, 0.0125});

    for (label q = 1; q <= 6; ++q)
    {
        tmp<fv::ddtScheme<scalar>> scheme(bdf<scalar>(mesh, q));

        scalarList errors(dts.size());

        forAll(dts, j)
        {
            const scalar dt = dts[j];

            startRun(runTime, -(q - 1)*dt, dt);

            volScalarField y
            (
                scalarField0(mesh, "yConv" + Foam::name(q) + Foam::name(j))
            );

            prescribeDecay(runTime, y, scheme.ref(), lambda, q);
            advanceDecay(runTime, y, scheme.ref(), lambda, tEnd);

            errors[j] = gMax
            (
                mag
                (
                    y.primitiveField()
                  - Foam::exp(lambda*runTime.value())
                )
            );
        }

        const scalar observed =
            Foam::log(errors[1]/errors[2])/Foam::log(dts[1]/dts[2]);

        Info<< "    BDF " << q << ": errors " << errors
            << ", observed order " << observed << endl;

        check
        (
            mag(observed - q) < 0.2,
            "BDF " + Foam::name(q) + " observed order "
          + Foam::name(observed)
        );
    }
}


void testVariableStepConvergence(Time& runTime, const fvMesh& mesh)
{
    Info<< nl << "Convergence of dy/dt = lambda y, lambda = -1, to t = 1, on a"
        << " smooth non-uniform grid" << endl;

    const scalar lambda = -1;
    const scalarList dss({0.05, 0.025, 0.0125});

    for (label q = 1; q <= 6; ++q)
    {
        tmp<fv::ddtScheme<scalar>> scheme(bdf<scalar>(mesh, q));

        scalarList errors(dss.size());

        forAll(dss, j)
        {
            const scalar ds = dss[j];
            const label nSteps = label(std::round(1/ds));

            startRun(runTime, gridTime(-(q - 1)*ds), ds);

            volScalarField y
            (
                scalarField0(mesh, "yGrid" + Foam::name(q) + Foam::name(j))
            );

            // The exact solution up to t = 0, so that the scheme has a full
            // history there
            setDecay(y, lambda);

            for (label i = -(q - 2); i <= 0; ++i)
            {
                runTime.setDeltaT(gridTime(i*ds) - runTime.value(), false);
                ++runTime;
                setDecay(y, lambda);
                scheme.ref().fvcDdt(y);
            }

            for (label i = 1; i <= nSteps; ++i)
            {
                stepDecay(runTime, y, scheme.ref(), lambda, gridTime(i*ds));
            }

            errors[j] = gMax
            (
                mag
                (
                    y.primitiveField()
                  - Foam::exp(lambda*runTime.value())
                )
            );
        }

        const scalar observed =
            Foam::log(errors[1]/errors[2])/Foam::log(dss[1]/dss[2]);

        Info<< "    BDF " << q << ": errors " << errors
            << ", observed order " << observed << endl;

        check
        (
            mag(observed - q) < 0.2,
            "BDF " + Foam::name(q) + " observed order "
          + Foam::name(observed) + " on a non-uniform grid"
        );
    }
}


void testRestart(Time& runTime, const fvMesh& mesh)
{
    Info<< nl << "Restart" << endl;

    // Away from the times of the case, so as not to overwrite its results
    const scalar t0 = 100;
    const scalar lambda = -1;
    const scalar dt = 0.05;
    const label q = 3;

    tmp<fv::ddtScheme<scalar>> scheme(bdf<scalar>(mesh, q));

    // Uninterrupted
    startRun(runTime, t0 - (q - 1)*dt, dt);
    volScalarField yCont(scalarField0(mesh, "yCont"));
    prescribeDecay(runTime, yCont, scheme.ref(), lambda, q);
    advanceDecay(runTime, yCont, scheme.ref(), lambda, t0 + 1);

    // Write to full precision, so that the restarts can be exact
    IOstream::defaultPrecision(17);

    // Stopped and written half way
    startRun(runTime, t0 - (q - 1)*dt, dt);
    fileName writeDir1;
    {
        volScalarField y
        (
            IOobject
            (
                "yRestart",
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            mesh,
            dimensionedScalar(dimless, Zero)
        );
        prescribeDecay(runTime, y, scheme.ref(), lambda, q);
        advanceDecay(runTime, y, scheme.ref(), lambda, t0 + 0.5);

        runTime.writeNow();
        writeDir1 = runTime.timePath();
    }

    // Read back, with the old-time fields, continued and written again. The
    // old levels read back must be written again too, for a restart from
    // this later time to be exact as well.
    fileName writeDir2;
    {
        volScalarField y
        (
            IOobject
            (
                "yRestart",
                runTime.timeName(),
                mesh,
                IOobject::MUST_READ,
                IOobject::AUTO_WRITE
            ),
            mesh
        );
        advanceDecay(runTime, y, scheme.ref(), lambda, t0 + 0.75);

        runTime.writeNow();
        writeDir2 = runTime.timePath();
    }

    // Read back from the second write time and continue
    volScalarField y
    (
        IOobject
        (
            "yRestart",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        ),
        mesh
    );
    advanceDecay(runTime, y, scheme.ref(), lambda, t0 + 1);

    check
    (
        isFile(writeDir1/"yRestart_0") && isFile(writeDir1/"yRestart_0_0"),
        "BDF 3 writes the old-time fields yRestart_0 and yRestart_0_0"
    );

    check
    (
        isFile(writeDir2/"yRestart_0") && isFile(writeDir2/"yRestart_0_0"),
        "BDF 3 writes them again after a restart"
    );

    const scalar error =
        relativeError(y.primitiveField(), yCont.primitiveField());
    check
    (
        error < 1e-12,
        "BDF 3 restarted twice reproduces the uninterrupted run, relative "
        "difference " + Foam::name(error)
    );

    rmDir(writeDir1);
    rmDir(writeDir2);
}


void testVariableStepRestart
(
    Time& runTime,
    const fvMesh& mesh,
    const argList& args,
    const IOstreamOption::streamFormat format,
    const unsigned int precision
)
{
    const string formatName
    (
        "writeFormat " + word(IOstreamOption::formatNames[format])
      + ", writePrecision " + Foam::name(label(precision))
    );

    Info<< nl << "Restart with a variable time step, " << formatName.c_str()
        << endl;

    // Away from the times of the case, so as not to overwrite its results.
    // The steps, of 0.6 to 1.4 dt, have three decimals, so that the times
    // keep exact names. The last step before the stop, 1.4 dt = 1.722, has
    // four digits, so that a writePrecision of 3 rounds it in uniform/time.
    const scalar t0 = 200;
    const scalar lambda = -0.04;
    const scalar dt = 1.23;
    const label q = 6;
    const label nStop = 11;
    const label nEnd = 20;

    tmp<fv::ddtScheme<scalar>> scheme(bdf<scalar>(mesh, q));

    // Uninterrupted. Step i ends at t0 + sum of variableStep(1..i); the
    // first q - 1 steps prescribe the exact solution as the history.
    startRun(runTime, t0, dt);
    volScalarField yCont(scalarField0(mesh, "yVarCont"));
    setDecay(yCont, lambda);

    for (label i = 1; i <= nEnd; ++i)
    {
        const scalar t = runTime.value() + variableStep(i, dt);

        if (i < q)
        {
            runTime.setDeltaT(t - runTime.value(), false);
            ++runTime;
            setDecay(yCont, lambda);
            scheme.ref().fvcDdt(yCont);
        }
        else
        {
            stepDecay(runTime, yCont, scheme.ref(), lambda, t);
        }
    }

    // The same run stopped and written after step nStop, in the given
    // format and precision. The old-time fields read back are exact if they
    // are binary or written to 17 digits. The time steps are written in
    // ASCII and to full precision whatever the format and precision.
    const unsigned int oldPrecision = IOstream::defaultPrecision(precision);
    const IOstreamOption::streamFormat oldFormat = runTime.writeFormat(format);

    startRun(runTime, t0, dt);
    fileName writeDir;
    {
        volScalarField y
        (
            IOobject
            (
                "yVarRestart",
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            mesh,
            dimensionedScalar(dimless, Zero)
        );
        setDecay(y, lambda);

        for (label i = 1; i <= nStop; ++i)
        {
            const scalar t = runTime.value() + variableStep(i, dt);

            if (i < q)
            {
                runTime.setDeltaT(t - runTime.value(), false);
                ++runTime;
                setDecay(y, lambda);
                scheme.ref().fvcDdt(y);
            }
            else
            {
                stepDecay(runTime, y, scheme.ref(), lambda, t);
            }
        }

        runTime.writeNow();
        writeDir = runTime.timePath();
    }

    const fileName historyFile(writeDir/"uniform"/"bdfDdtTimeSteps");

    check
    (
        isFile(historyFile),
        "the time steps are written to uniform/bdfDdtTimeSteps, " + formatName
    );

    // The steps up to the stop, newest first
    const scalarList stepsAtStop(fv::bdfDdtTimeSteps::New(runTime).deltaTs());

    // Restart from the written time, as a new run would: a new Time, whose
    // controlDict deltaT differs from the steps of the history, and a new
    // mesh, with the field and its old levels read back
    scalar error = GREAT;
    bool stepsKept = false;
    {
        // dictionary::set writes a scalar at the default precision, so the
        // start time is set at full precision
        IOstream::defaultPrecision(17);

        dictionary controlDict(runTime.controlDict());
        controlDict.set("startFrom", "startTime");
        controlDict.set("startTime", runTime.value());
        controlDict.set("deltaT", 0.3*dt);
        controlDict.set("adjustTimeStep", false);

        Time restartTime
        (
            controlDict,
            args.rootPath(),
            args.caseName(),
            false,
            false
        );

        fvMesh restartMesh
        (
            IOobject
            (
                polyMesh::defaultRegion,
                restartTime.timeName(),
                restartTime,
                IOobject::MUST_READ
            )
        );

        tmp<fv::ddtScheme<scalar>> restartScheme
        (
            bdf<scalar>(restartMesh, q)
        );

        volScalarField y
        (
            IOobject
            (
                "yVarRestart",
                restartTime.timeName(),
                restartMesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            ),
            restartMesh
        );

        for (label i = nStop + 1; i <= nEnd; ++i)
        {
            stepDecay
            (
                restartTime,
                y,
                restartScheme.ref(),
                lambda,
                restartTime.value() + variableStep(i, dt)
            );

            if (i == nStop + 1)
            {
                const scalarList& h =
                    fv::bdfDdtTimeSteps::New(restartTime).deltaTs();

                stepsKept = (h.size() == stepsAtStop.size());

                for (label k = 1; k < h.size(); ++k)
                {
                    stepsKept = stepsKept && h[k] == stepsAtStop[k - 1];
                }
            }
        }

        error = relativeError(y.primitiveField(), yCont.primitiveField());
    }

    check
    (
        stepsKept,
        "the first step after the restart keeps the exact earlier steps, "
      + formatName
    );

    check
    (
        error < 1e-12,
        "BDF 6 restarted with a variable step reproduces the uninterrupted"
        " run, " + formatName + ", relative difference " + Foam::name(error)
    );

    // The history keeps the exact steps when the fields are written with
    // the default precision of 6 digits
    IOstream::defaultPrecision(6);
    {
        const fv::bdfDdtTimeSteps& steps = fv::bdfDdtTimeSteps::New(runTime);
        steps.write();

        const fv::bdfDdtTimeSteps stepsRead
        (
            IOobject
            (
                fv::bdfDdtTimeSteps::typeName,
                runTime.timeName(),
                "uniform",
                runTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                IOobject::NO_REGISTER
            )
        );

        check
        (
            stepsRead.timeIndex() == steps.timeIndex()
         && stepsRead.deltaTs() == steps.deltaTs(),
            "the time steps are read back exactly at a write precision of 6,"
            " after a run with " + formatName
        );
    }
    IOstream::defaultPrecision(oldPrecision);
    runTime.writeFormat(oldFormat);

    rmDir(writeDir);
}


void testRhoWithoutHistory(Time& runTime, const fvMesh& mesh)
{
    Info<< nl << "rho without stored history" << endl;

    const scalar dt = 0.1;
    const scalar c = 2;
    const label q = 3;

    tmp<fv::ddtScheme<vector>> scheme(bdf<vector>(mesh, q));

    startRun(runTime, 0, dt);

    volVectorField U
    (
        IOobject
        (
            "URho",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedVector(dimVelocity, vector(1, 0, 0))
    );

    autoPtr<volScalarField> rhoPtr;
    scalar maxError = 0;

    for (label step = 1; step <= 7; ++step)
    {
        ++runTime;
        const scalar t = runTime.value();

        if (!rhoPtr)
        {
            scheme.ref().fvcDdt(U);

            // rho is created at the end of step 3, as a field derived rather
            // than read on a restart, with no old levels
            if (step == 3)
            {
                rhoPtr.reset
                (
                    new volScalarField
                    (
                        IOobject
                        (
                            "rhoNoHistory",
                            runTime.timeName(),
                            mesh,
                            IOobject::NO_READ,
                            IOobject::NO_WRITE
                        ),
                        mesh,
                        dimensionedScalar(dimDensity, 1 + c*t)
                    )
                );
            }

            continue;
        }

        volScalarField& rho = rhoPtr.ref();

        // As a solver's first ddt would, before rho is updated
        rho.oldTime();
        rho.primitiveFieldRef() = 1 + c*t;
        rho.correctBoundaryConditions();

        const scalarField ddtx
        (
            scheme.ref().fvcDdt(rho, U)().primitiveField().component(vector::X)
        );

        maxError = max(maxError, gMax(mag(ddtx - c))/c);
    }

    check
    (
        maxError < 1e-10,
        "ddt(rho, U) is exact for a rho without history, relative error "
      + Foam::name(maxError)
    );
}


void testFluxWithoutHistory(Time& runTime, const fvMesh& mesh)
{
    Info<< nl << "Fluxes without stored history" << endl;

    // With ddtPhiCoeff 1 and each genuine flux level offset from the flux of
    // U by eps |Sf|, ddtCorr/(eps |Sf|/dt) is the sum of -a_k over the
    // genuine flux levels, as reconstructed levels contribute nothing: for
    // BDF 3, 3 and 3 - 3/2, then 11/6 once all are genuine
    const scalar dt = 0.1;
    const scalar eps = 1e-3;
    const label q = 3;
    const scalarList expected({3, 1.5, 11.0/6.0, 11.0/6.0});

    tmp<fv::ddtScheme<vector>> scheme(bdf<vector>(mesh, q, 1));

    const dimensionedScalar one(dimVelocity, 1);
    surfaceVectorField nf("nfTest", mesh.Sf()/mesh.magSf());
    nf.setOriented(false);

    startRun(runTime, 0, dt);

    volVectorField U
    (
        IOobject
        (
            "UFlux",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedVector(dimVelocity, vector(1, 0, 0))
    );

    autoPtr<surfaceScalarField> phiPtr;
    autoPtr<surfaceVectorField> UfPtr;

    scalar maxPhiError = 0;
    scalar maxUfError = 0;

    for (label step = 1; step <= 7; ++step)
    {
        ++runTime;
        const scalar t = runTime.value();

        U.oldTime();
        U == dimensionedVector(dimVelocity, vector(1 + t, 0.5*t*t, 0));

        if (!phiPtr)
        {
            scheme.ref().fvcDdt(U);

            // The fluxes are created at the end of step 3 with no old levels
            if (step == 3)
            {
                phiPtr.reset
                (
                    new surfaceScalarField
                    (
                        "phiNoHistory",
                        mesh.Sf() & (fvc::interpolate(U) + eps*nf*one)
                    )
                );
                UfPtr.reset
                (
                    new surfaceVectorField
                    (
                        "UfNoHistory",
                        fvc::interpolate(U) + eps*nf*one
                    )
                );
            }

            continue;
        }

        surfaceScalarField& phi = phiPtr.ref();
        surfaceVectorField& Uf = UfPtr.ref();

        // As a solver's first ddt would, before the fluxes are updated
        phi.oldTime();
        Uf.oldTime();
        phi = mesh.Sf() & (fvc::interpolate(U) + eps*nf*one);
        Uf = fvc::interpolate(U) + eps*nf*one;

        const scalar e = expected[step - 4];

        const scalar rPhi =
            gAverage
            (
                (scheme.ref().fvcDdtPhiCorr(U, phi)/mesh.magSf())()
               .primitiveField()
            )*dt/eps;
        const scalar rUf =
            gAverage
            (
                (scheme.ref().fvcDdtUfCorr(U, Uf)/mesh.magSf())()
               .primitiveField()
            )*dt/eps;

        Info<< "    step " << step << ": phi " << rPhi << ", Uf " << rUf
            << ", expected " << e << endl;

        maxPhiError = max(maxPhiError, mag(rPhi - e));
        maxUfError = max(maxUfError, mag(rUf - e));
    }

    check
    (
        maxPhiError < 1e-8,
        "ddtCorr(U, phi) reconstructs the missing phi levels"
    );
    check
    (
        maxUfError < 1e-8,
        "ddtCorr(U, Uf) reconstructs the missing Uf levels"
    );
}

} // End anonymous namespace

#endif


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
#ifdef OPENFOAM_COM

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    testStartUpAndExactness(runTime, mesh, false);
    testStartUpAndExactness(runTime, mesh, true);
    testConvergence(runTime, mesh);
    testVariableStepConvergence(runTime, mesh);
    testRestart(runTime, mesh);
    testVariableStepRestart(runTime, mesh, args, IOstreamOption::ASCII, 17);
    testVariableStepRestart(runTime, mesh, args, IOstreamOption::BINARY, 17);
    testVariableStepRestart(runTime, mesh, args, IOstreamOption::BINARY, 3);
    testRhoWithoutHistory(runTime, mesh);
    testFluxWithoutHistory(runTime, mesh);

    Info<< endl;

    if (failures)
    {
        FatalErrorInFunction
            << failures << " checks of the BDF ddt scheme failed"
            << abort(FatalError);
    }

    Info<< "Test-fvcDdt: PASSED" << endl;

#else

    Info<< "Test-fvcDdt: SKIPPED, the BDF ddt scheme is only built for "
        << "OpenFOAM.com" << endl;

#endif

    return 0;
}


// ************************************************************************* //
