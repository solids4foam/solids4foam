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
    Test-bdfDdtMovingMesh

Description
    Checks the BDF ddt scheme of orders 1 to 6 on a moving mesh against the
    exact rate of change of a cell integral.

    The mesh of the case (a box along x) is moved every step by
    x = X + eps L sin(pi X/L) g(t), with g = sin(omega t) (default) or g = t
    (-poly), so that every cell's volume is known in closed form, and the
    field psi_i = f(t) (1 + X_i) is set from the exact function f each step,
    f = 1 + sin(2 t) or, with -poly, a polynomial of degree q - 1 for the
    order q under test. The finite-volume time derivative on a moving mesh
    is that of the cell integral, (1/V) d(V psi)/dt = psi' + psi V'/V, and
    BDFq must reproduce it to order q, exactly when V psi is a polynomial of
    degree q or less. Four things are compared, as maxima over the run
    (the derivative over its second half, after the order has ramped up),
    normalised by the maxima of the quantities themselves, for every order:

      - fvc::ddt(psi) against the exact derivative (relative max error);
      - fvm::ddt(psi) evaluated at psi, (diag psi - source)/V, against
        fvc::ddt(psi): the implicit and explicit forms must agree to
        round-off;
      - fvc::ddt(1) against div(meshPhi): the geometric conservation law,
        which the scheme's mesh flux must satisfy to round-off;
      - fvc::ddt(psi) against the formula applied with the weights of
        fieldWeights(psi) and the scheme's volume levels: the accessor must
        return the weights the scheme used, and its order (printed for the
        final step) must have reached q.

    The old-time chains of psi and of the scheme's volumes are created before
    the first step, as a solver's first call to fvm::ddt does, so the order
    ramps 1, 2, ..., q over the first steps and reaches q by the final step
    (the case has many more steps than 6).

    With -moveAfterDdt the mesh is moved twice on each step: 2% past its
    position (g scaled by 1.02) before the ddt terms are evaluated, and to
    its position after them, as the FSI interfaces' final mesh correction
    (additionalMeshCorrection) moves it after the last ddt call of a step.
    The volumes a step ends with are then not those of its last ddt call.
    The ddt error is not measured, as the evaluation position is not the
    exact one, but the implicit form and the geometric conservation law
    must still hold to round-off.

    With -ddtBeforeMove, ddt terms are also evaluated before the mesh is
    moved on each step, as a function object or a solver may evaluate them
    before the mesh update. The scheme is first used on the second step,
    before the move, so that the volume history is created then, while
    fvMesh's V0 still holds older volumes. On every other step the mesh
    flux is also read (fvMesh::phi()) before those evaluations, which marks
    the mesh as moved on the step before it has moved. The evaluations
    before the move are not measured, but the results after it must be
    those of a run without them.

    With -lateMeshPhi, meshPhi is first called in the second half of the
    run, after the order of the ddt terms has ramped up, and the
    conservation law is measured from then on. The mesh flux must then have
    a genuine history as deep as the volumes', or meshPhi would weight
    copied levels as older fluxes, or fall to a lower order than fvc::ddt(1)
    on its first steps.

    With -variableStep the time step cycles through 0.6 to 1.4 times deltaT
    in steps of 0.1, over 9 steps, so that the weights of BDF 3 to BDF 6
    are those of a variable step and the mesh flux of meshPhi combines old
    fluxes of steps of different sizes. All the checks above still apply:
    BDFq is still of order q, and exact for the polynomial motion and field.

    Usage: Test-bdfDdtMovingMesh [-deltaT dt] [-endTime T] [-poly]
    [-moveAfterDdt] [-ddtBeforeMove] [-lateMeshPhi] [-variableStep] prints
    one line per order; see case/regressionTest.sh for the convergence
    study.

\*---------------------------------------------------------------------------*/

#ifdef OPENFOAM_COM
    #include "fvCFD.H"
    #include "bdfDdtScheme.H"
    #include "fvcDiv.H"
    #include "IStringStream.H"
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
        "poly",
        "polynomial motion and fields: BDFq must be exact for order q"
    );
    argList::addBoolOption
    (
        "moveAfterDdt",
        "evaluate the ddt terms 2% past the mesh position, then move the mesh"
        " to it: checks the implicit form and the conservation law only"
    );
    argList::addBoolOption
    (
        "ddtBeforeMove",
        "also evaluate the ddt terms before the mesh is moved on each step,"
        " first on the second step"
    );
    argList::addBoolOption
    (
        "lateMeshPhi",
        "call meshPhi only from the second half of the run, and measure the"
        " conservation law from then on"
    );
    argList::addBoolOption
    (
        "variableStep",
        "vary the time step through 0.6 to 1.4 times deltaT, in a cycle of 9"
        " steps"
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
    const bool poly = args.found("poly");
    const bool moveAfterDdt = args.found("moveAfterDdt");
    const bool ddtBeforeMove = args.found("ddtBeforeMove");
    const bool lateMeshPhi = args.found("lateMeshPhi");
    const bool variableStep = args.found("variableStep");

    const scalar deltaT = runTime.deltaTValue();
    const label nSteps = round(runTime.endTime().value()/deltaT);

    // Motion x = X + eps L sin(pi X/L) g(t) along x; the box spans 0..L
    const pointField X(mesh.points());
    const scalar L = max(X.component(0)) - min(X.component(0));
    const scalar eps = 0.2;
    const scalar omega = 2*constant::mathematical::pi;

    auto g = [&](const scalar t)
    {
        return poly ? t : Foam::sin(omega*t);
    };
    auto dg = [&](const scalar t)
    {
        return poly ? 1.0 : omega*Foam::cos(omega*t);
    };
    auto shape = [&](const auto& x)
    {
        return eps*L*Foam::sin(constant::mathematical::pi*x/L);
    };

    // Per cell: the x extent of its points at rest, and the cross-section
    const scalarField V0(mesh.V());
    scalarField xlo(mesh.nCells(), GREAT), xhi(mesh.nCells(), -GREAT);
    forAll(mesh.cells(), celli)
    {
        for (const label pointi : mesh.cellPoints()[celli])
        {
            xlo[celli] = min(xlo[celli], X[pointi].x());
            xhi[celli] = max(xhi[celli], X[pointi].x());
        }
    }
    const scalarField Ayz(V0/(xhi - xlo));
    const scalarField Xc(mesh.C().primitiveField().component(0));

    // Exact cell volume and its rate
    auto Vexact = [&](const scalar t)
    {
        return Ayz*((xhi + shape(xhi)*g(t)) - (xlo + shape(xlo)*g(t)));
    };
    auto dVexact = [&](const scalar t)
    {
        return Ayz*(shape(xhi) - shape(xlo))*dg(t);
    };

    // The field: psi_i = f(t) (1 + X_i); f polynomial of degree q - 1 with
    // -poly (q from the order under test, so f is set per order below)
    auto f = [&](const scalar t, const label q)
    {
        if (poly)
        {
            scalar s = 0;
            for (label k = 0; k < q; ++k)
            {
                s += Foam::pow(1 + t, scalar(k));
            }
            return s;
        }
        return 1 + Foam::sin(2*t);
    };
    auto df = [&](const scalar t, const label q)
    {
        if (poly)
        {
            scalar s = 0;
            for (label k = 1; k < q; ++k)
            {
                s += k*Foam::pow(1 + t, scalar(k - 1));
            }
            return s;
        }
        return 2*Foam::cos(2*t);
    };

    const label maxOrder = 6;

    // One field per order, so that each has its own polynomial degree
    PtrList<volScalarField> psis(maxOrder);
    for (label q = 1; q <= maxOrder; ++q)
    {
        psis.set
        (
            q - 1,
            new volScalarField
            (
                IOobject("psi" + Foam::name(q), runTime.timeName(), mesh),
                mesh,
                dimensionedScalar(dimless, Zero)
            )
        );
        psis[q - 1].primitiveFieldRef() = f(0, q)*(1 + Xc);
        psis[q - 1].correctBoundaryConditions();

        // The old-time chain, as a solver's first fvm::ddt creates it
        const volScalarField* old = &psis[q - 1];
        for (label k = 0; k < maxOrder; ++k)
        {
            old = &old->oldTime();
        }
    }

    // Absolute maxima over the run, normalised at the end by the maxima of
    // the quantities themselves (the instantaneous ones pass through zero)
    scalarList ddtErr(maxOrder, 0.0);
    scalarList fvmErr(maxOrder, 0.0);
    scalarList gclErr(maxOrder, 0.0);
    scalarList weightsErr(maxOrder, 0.0);
    labelList finalOrder(maxOrder, 0);
    scalarList ddtScale(maxOrder, 0.0);
    scalarList gclScale(maxOrder, 0.0);
    scalar geomErr = 0;

    // Move the mesh to the displacement factor gt
    auto moveMesh = [&](const scalar gt)
    {
        pointField newPoints(X);
        forAll(newPoints, pointi)
        {
            newPoints[pointi].x() = X[pointi].x() + shape(X[pointi].x())*gt;
        }
        mesh.movePoints(newPoints);
    };

    for (label step = 1; step <= nSteps; ++step)
    {
        if (variableStep)
        {
            runTime.setDeltaT(deltaT*(1 + 0.1*((4*step) % 9 - 4)), false);
        }

        ++runTime;
        const scalar t = runTime.value();

        // With -ddtBeforeMove the scheme is first used on the second step,
        // before the move, which creates the volume history then. On the
        // first step only the fields are set.
        if (ddtBeforeMove && step > 1)
        {
            // Reading the mesh flux sets its time index to this step's
            if (step % 2 == 1)
            {
                mesh.phi();
            }

            for (label q = maxOrder; q >= 1; --q)
            {
                IStringStream is(Foam::name(q));
                fv::bdfDdtScheme<scalar> scheme(mesh, is);

                scheme.fvcDdt(psis[q - 1]);
                scheme.fvcDdt(dimensionedScalar(dimless, 1));
            }
        }

        moveMesh(moveAfterDdt ? 1.02*g(t) : g(t));

        const scalarField V(Vexact(t));

        for (label q = maxOrder; q >= 1; --q)
        {
            volScalarField& psi = psis[q - 1];

            // The "solution" of this step; assigning it shifts the old levels
            psi.primitiveFieldRef() = f(t, q)*(1 + Xc);
            psi.correctBoundaryConditions();

            if (ddtBeforeMove && step == 1)
            {
                continue;
            }

            IStringStream is(Foam::name(q));
            fv::bdfDdtScheme<scalar> scheme(mesh, is);

            const scalarField exact
            (
                (df(t, q)*(1 + Xc)*V + f(t, q)*(1 + Xc)*dVexact(t))/V
            );

            // The errors are maxima over the second half of the run (the
            // order has ramped up by then at every step size used), so that
            // a zero crossing of the leading error term at one instant does
            // not hide it
            const bool measure = t > 0.5*runTime.endTime().value();

            const volScalarField ddt(scheme.fvcDdt(psi));
            ddtScale[q - 1] = max(ddtScale[q - 1], gMax(mag(exact)));
            if (measure && !moveAfterDdt)
            {
                ddtErr[q - 1] = max
                (
                    ddtErr[q - 1],
                    gMax(mag(ddt.primitiveField() - exact))
                );
            }

            // fvc::ddt(psi) rebuilt from the weights of fieldWeights and the
            // volume levels the scheme keeps
            const scalarList a(scheme.fieldWeights(psi));
            finalOrder[q - 1] = a.size() - 1;
            const volScalarField& Vs =
                mesh.lookupObject<volScalarField>("bdfDdt:V");
            scalarField VPsi(a[0]*mesh.V()*psi.primitiveField());
            const volScalarField* psik = &psi;
            const volScalarField* Vk = &Vs;
            for (label k = 1; k < a.size(); ++k)
            {
                psik = &psik->oldTime();
                Vk = &Vk->oldTime();
                VPsi += a[k]*Vk->primitiveField()*psik->primitiveField();
            }
            weightsErr[q - 1] = max
            (
                weightsErr[q - 1],
                gMax
                (
                    mag
                    (
                        VPsi/(runTime.deltaTValue()*mesh.V())
                      - ddt.primitiveField()
                    )
                )
            );

            const fvScalarMatrix M(scheme.fvmDdt(psi));
            const scalarField fvmDdt
            (
                (M.diag()*psi.primitiveField() - M.source())/mesh.V()
            );
            fvmErr[q - 1] = max
            (
                fvmErr[q - 1],
                gMax(mag(fvmDdt - ddt.primitiveField()))
            );

            if (lateMeshPhi && !measure)
            {
                continue;
            }

            const volScalarField ddtOne
            (
                scheme.fvcDdt(dimensionedScalar(dimless, 1))
            );
            const volScalarField divMeshPhi(fvc::div(scheme.meshPhi(psi)));
            gclScale[q - 1] =
                max(gclScale[q - 1], gMax(mag(divMeshPhi.primitiveField())));
            gclErr[q - 1] = max
            (
                gclErr[q - 1],
                gMax(mag(ddtOne.primitiveField() - divMeshPhi.primitiveField()))
            );
        }

        // The position of the step, after its last ddt call
        if (moveAfterDdt)
        {
            moveMesh(g(t));
        }

        geomErr = max(geomErr, gMax(mag(V - mesh.V()))/gMax(V));
    }

    for (label q = 1; q <= maxOrder; ++q)
    {
        ddtErr[q - 1] /= max(ddtScale[q - 1], SMALL);
        fvmErr[q - 1] /= max(ddtScale[q - 1], SMALL);
        weightsErr[q - 1] /= max(ddtScale[q - 1], SMALL);
        gclErr[q - 1] /= max(gclScale[q - 1], SMALL);
    }

    Info<< "deltaT " << deltaT << " steps " << nSteps
        << " motion " << (poly ? "polynomial" : "smooth")
        << (moveAfterDdt ? ", moved after the ddt terms" : "")
        << (ddtBeforeMove ? ", ddt terms before the move" : "")
        << (lateMeshPhi ? ", meshPhi first called late" : "")
        << (variableStep ? ", variable step" : "")
        << " geometry error " << geomErr << nl;

    for (label q = 1; q <= maxOrder; ++q)
    {
        Info<< "BDF " << q << ":";

        if (!moveAfterDdt)
        {
            Info<< " ddt error " << ddtErr[q - 1];
        }

        Info<< " fvm-fvc " << fvmErr[q - 1]
            << " GCL " << gclErr[q - 1]
            << " weights " << weightsErr[q - 1]
            << " order " << finalOrder[q - 1] << nl;
    }

    Info<< nl << "End" << nl << endl;

#else

    Info<< "Test-bdfDdtMovingMesh: the BDF ddt scheme requires OpenFOAM.com"
        << nl << endl;

#endif

    return 0;
}


// ************************************************************************* //
