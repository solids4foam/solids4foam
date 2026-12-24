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

#include "thermalLinGeomSolid.H"
#include "fvm.H"
#include "fvc.H"
#include "fvMatrices.H"
#include "addToRunTimeSelectionTable.H"
#include "thermalRobinFvPatchScalarField.H"
#include "IOmanip.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace solidModels
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(thermalLinGeomSolid, 0);
addToRunTimeSelectionTable(solidModel, thermalLinGeomSolid, dictionary);


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

thermalLinGeomSolid::thermalLinGeomSolid
(
    Time& runTime,
    const word& region
)
:
    solidModel(typeName, runTime, region),
    thermal_(mesh()),
    rhoC_
    (
        IOobject
        (
            "rhoC",
            runTime.timeName(),
            mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        thermal_.C()*initialRho()
    ),
    k_(thermal_.k()),
    T_
    (
        IOobject
        (
            "T",
            runTime.timeName(),
            mesh(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh()
    ),
    gradT_
    (
        IOobject
        (
            "grad(T)",
            runTime.timeName(),
            mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh(),
        dimensionedVector("0", dimTemperature/dimLength, vector::zero)
    ),
    impK_(makeImpK()),
    impKf_(makeImpKf()),
    rImpK_(1.0/impK_)
{
    refuseTimeStepIndependentPressureStabilisation();

    DisRequired();

    // A multi-material run needs a material-aware gradient
    checkFrameworkGradScheme(D().name());

    // Stop rather than silently run with the default tolerances
    if
    (
        solidModelDict().found("solutionTolerance")
     || solidModelDict().found("alternativeTolerance")
     || solidModelDict().found("absoluteTemperatureTolerance")
    )
    {
        FatalIOErrorInFunction(solidModelDict())
            << "solutionTolerance, alternativeTolerance and "
            << "absoluteTemperatureTolerance are no longer used by "
            << typeName << "." << nl
            << "Set the convergence tolerances with rTol, aTol and sTol "
            << "instead, for example:" << nl << nl
            << "    rTol    1e-06;" << nl
            << "    aTol    1e-50;" << nl
            << "    sTol    1e-10;" << nl
            << exit(FatalIOError);
    }

    // Store T old time
    T_.oldTime();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //


void thermalLinGeomSolid::correctStress()
{
    // The framework is a pure function of the displacement gradient and the
    // old-time state, so the gradient is passed explicitly rather than looked
    // up from the registry, and the old-time state is rolled over by the
    // manager rather than by a separate call
    mechanicalManager().updateStressSmallStrain
    (
        gradD(),
        gradD().oldTime(),
        mesh().time().deltaTValue(),
        sigma()
    );
}


Foam::tmp<Foam::volScalarField> thermalLinGeomSolid::makeImpK() const
{
    return lawImpK(mechanicalManager(), tangentRequest::scalar);
}


Foam::tmp<Foam::surfaceScalarField> thermalLinGeomSolid::makeImpKf() const
{
    // The framework has no separate face tangent: the face value is the
    // interpolate of the cell one
    return fvc::interpolate(makeImpK()());
}



bool thermalLinGeomSolid::evolve()
{
    Info<< "Evolving thermal solid solver" << endl;

    // Refresh time-varying loads before assembling the explicit face traction
    D().correctBoundaryConditions();

    int iCorr = 0;
    bool stop = false;
    scalar residualNormT = 0;
    scalar initialResidualNormT = 0;
    scalar deltaXNormT = 0;
    scalar xNormT = 0;
    scalar residualNormD = 0;
    scalar initialResidualNormD = 0;
    scalar deltaXNormD = 0;
    scalar xNormD = 0;
    const convergenceParameters convParam =
        readConvergenceParameters(solidModelDict());

    // T and D are checked separately and silently; the residuals of both are
    // written together below
    convergenceParameters fieldConvParam = convParam;
    fieldConvParam.writeResidualFrequency_ = 0;
    fieldConvParam.writeConvergedReason_ = false;
#ifdef OPENFOAM_NOT_EXTEND
    SolverPerformance<scalar>::debug = 0;
    SolverPerformance<vector>::debug = 0;
#else
    blockLduMatrix::debug = 0;
#endif

    Info<< "Solving coupled energy and displacements equation for T and D"
        << endl;

    // Momentum-energy coupling outer loop
    do
    {
        // Store fields for under-relaxation and residual calculation
        T().storePrevIter();

        // Heat equation
        fvScalarMatrix TEqn
        (
            rhoC_*fvm::ddt(T_)
         == fvm::laplacian(k_, T_, "laplacian(k,T)")
          + (sigma() && fvc::grad(U()))
        );

        // Under-relaxation the linear system
        TEqn.relax();

        // Solve the linear system and store the residual
        residualNormT = mag(TEqn.solve().initialResidual());

        // Norms of the T correction and of T
        deltaXNormT =
            sqrt
            (
                gSum
                (
                    magSqr
                    (
#ifdef OPENFOAM_NOT_EXTEND
                        T_.primitiveField() - T_.prevIter().primitiveField()
#else
                        T_.internalField() - T_.prevIter().internalField()
#endif
                    )
                )
            );
#ifdef OPENFOAM_NOT_EXTEND
        xNormT = sqrt(gSum(magSqr(T_.primitiveField())));
#else
        xNormT = sqrt(gSum(magSqr(T_.internalField())));
#endif

        // Under-relax the field
        T_.relax();

        // Update gradient of temperature
        gradT_ = fvc::grad(T_);

        // Update the stress with the new temperature, so that the momentum
        // equation sees the thermal load in this iteration rather than in the
        // next; otherwise the first iteration may see no load at all
        correctStress();

        // Store fields for under-relaxation and residual calculation
        D().storePrevIter();

        updateMomentumStabilisation(D(), gradD());

        const surfaceVectorField n(mesh().Sf()/mesh().magSf());
        // linearInterpolate is deliberate: it reproduces the Gauss linear
        // div(sigma) scheme these models used, without requiring a new
        // interpolate(sigma) entry in fvSchemes
        surfaceVectorField traction(n & linearInterpolate(sigma()));

        // Add stabilisation before enforcing the traction condition so that
        // its boundary contribution is also replaced by the prescribed load
        traction += impKf_*momentumStabilisation().faceVector();
        enforceTractionBoundaries(traction, D(), n);

        // Linear momentum equation total displacement form
        // Assemble the RHS in stages.
        tmp<fvVectorMatrix> tRhsEqn
        (
            fvm::laplacian(impKf_, D(), "laplacian(DD,D)")
        );
        tmpRef(tRhsEqn) -= fvc::laplacian(impKf_, D(), "laplacian(DD,D)");
        tmpRef(tRhsEqn) += fvc::div(mesh().magSf()*traction);
        tmpRef(tRhsEqn) += rho()*g();

        fvVectorMatrix DEqn
        (
            rho()*fvm::d2dt2(D()) == tRhsEqn
        );

        // Under-relaxation the linear system
        DEqn.relax();

        // Enforce any cell displacements
        solidModel::setCellDisps(DEqn);

        // Solve the linear system and store the residual
        residualNormD = solveResidualNorm(DEqn);

        // Norms of the D correction and of D
        deltaXNormD =
            sqrt
            (
                gSum
                (
                    magSqr
                    (
#ifdef OPENFOAM_NOT_EXTEND
                        D().primitiveField() - D().prevIter().primitiveField()
#else
                        D().internalField() - D().prevIter().internalField()
#endif
                    )
                )
            );
#ifdef OPENFOAM_NOT_EXTEND
        xNormD = sqrt(gSum(magSqr(D().primitiveField())));
#else
        xNormD = sqrt(gSum(magSqr(D().internalField())));
#endif

        // Store the initial residuals
        if (iCorr == 0)
        {
            initialResidualNormT = residualNormT;
            initialResidualNormD = residualNormD;
            Info<< "Initial Residual Norm (T, D) = " << initialResidualNormT
                << ", " << initialResidualNormD << nl
                << "Initial Solution Norm (T, D) = " << xNormT
                << ", " << xNormD << endl;
        }

        // Under-relax the field
        relaxField(D(), iCorr);

        // Update increment of displacement
        DD() = D() - D().oldTime();

        // Update velocity
        U() = fvc::ddt(D());

        // Update gradient of displacement
        gradD() = fvc::grad(D());

        // Update gradient of displacement increment
        gradDD() = gradD() - gradD().oldTime();

        // Calculate the stress using run-time selectable mechanical law
        correctStress();

        // Update impKf to improve convergence
        // Note: impK and rImpK are not updated as they are used for traction
        // boundaries
        if (iCorr % 10 == 0)
        {
            impKf_ = makeImpKf();
        }

        ++iCorr;

        if (convParam.writeResidualFrequency_ > 0)
        {
            if (iCorr == 1)
            {
                Info<< setw(10) << "Iteration"
                    << setw(20) << "Residual Norm (T)"
                    << setw(20) << "Step Norm (T)"
                    << setw(20) << "Residual Norm (D)"
                    << setw(20) << "Step Norm (D)" << endl;
            }

            if (iCorr % convParam.writeResidualFrequency_ == 0)
            {
                Info<< setw(10) << iCorr
                    << setw(20) << residualNormT
                    << setw(20) << deltaXNormT
                    << setw(20) << residualNormD
                    << setw(20) << deltaXNormD << endl;
            }
        }

        // Evaluate both checks, so that either field can stop the run on
        // divergence or at nCorrectors
        const bool stopT =
            checkConvergence
            (
                residualNormT,
                initialResidualNormT,
                deltaXNormT,
                xNormT,
                iCorr,
                fieldConvParam
            );
        const bool stopD =
            checkConvergence
            (
                residualNormD,
                initialResidualNormD,
                deltaXNormD,
                xNormD,
                iCorr,
                fieldConvParam
            );
        stop = stopT && stopD;

        if
        (
            stop
         && convParam.writeConvergedReason_
         && iCorr < convParam.maxIterations_
        )
        {
            Info<< setw(10) << iCorr
                << ": Converged - T and D tolerances met." << endl;
        }
    }
    while (!stop);

    // Interpolate cell displacements to vertices
    interpolatePointDisplacement(D(), gradD(), pointD());

    // Increment of displacement
    DD() = D() - D().oldTime();

    // Increment of point displacement
    pointDD() = pointD() - pointD().oldTime();

#ifdef OPENFOAM_NOT_EXTEND
    SolverPerformance<scalar>::debug = 1;
    SolverPerformance<vector>::debug = 1;
#else
    blockLduMatrix::debug = 1;
#endif

    return true;
}


tmp<vectorField> thermalLinGeomSolid::tractionBoundarySnGrad
(
    const vectorField& traction,
    const scalarField& pressure,
    const fvPatch& patch
) const
{
    // Patch index
    const label patchID = patch.index();

    // Patch mechanical property
    const scalarField& impK = impK_.boundaryField()[patchID];

    // Patch reciprocal implicit stiffness field
    const scalarField& rImpK = rImpK_.boundaryField()[patchID];

    // Patch gradient
    const tensorField& pGradD = gradD().boundaryField()[patchID];

    // Patch stress
    const symmTensorField& pSigma = sigma().boundaryField()[patchID];

    // Patch unit normals
    const vectorField n(patch.nf());

    // Return patch snGrad
    return tmp<vectorField>
    (
        new vectorField
        (
            (
                (traction - n*pressure)
              - (n & (pSigma - impK*pGradD))
            )*rImpK
        )
    );
}


void thermalLinGeomSolid::writeFields(const Time& runTime)
{
    Info<< "Max T = " << max(T_).value() << nl
        << "Min T = " << min(T_).value() << endl;

    // Heat flux
    volVectorField heatFlux
    (
        IOobject
        (
            "heatFlux",
            runTime.timeName(),
            mesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
       -k_*gradT_
    );

    Info<< "Max magnitude of heat flux = " << max(mag(heatFlux)).value()
        << endl;

    solidModel::writeFields(runTime);
}


void thermalLinGeomSolid::setTemperatureAndHeatFlux
(
    fvPatchScalarField& temperaturePatch,
    const scalarField& temperature,
    const scalarField& heatFlux
)
{
    if (temperaturePatch.type() == thermalRobinFvPatchScalarField::typeName)
    {
        thermalRobinFvPatchScalarField& patchT =
            refCast<thermalRobinFvPatchScalarField>(temperaturePatch);

        patchT.temperature() = temperature;
        patchT.heatFlux() = heatFlux;
    }
    else
    {
        FatalErrorIn
        (
            "void thermalSolid::setTemperatureAndHeatFlux\n"
            "(\n"
            "    fvPatchScalarField& temperaturePatch,\n"
            "    const scalarField& temperature,\n"
            "    const scalarField& heatFlux\n"
            ")"
        )   << "Boundary condition "
            << temperaturePatch.type()
            << " for patch " << temperaturePatch.patch().name()
            << " should instead be type "
            << thermalRobinFvPatchScalarField::typeName
            << abort(FatalError);
    }
}


void thermalLinGeomSolid::setTemperatureAndHeatFlux
(
    const label interfaceI,
    const label patchID,
    const scalarField& faceZoneTemperature,
    const scalarField& faceZoneHeatFlux
)
{
    const scalarField patchTemperature
    (
        globalPatches()[interfaceI].globalFaceToPatch(faceZoneTemperature)
    );

    const scalarField patchHeatFlux
    (
        globalPatches()[interfaceI].globalFaceToPatch(faceZoneHeatFlux)
    );

#ifdef OPENFOAM_NOT_EXTEND
    setTemperatureAndHeatFlux
    (
        T_.boundaryFieldRef()[patchID],
        patchTemperature,
        patchHeatFlux
    );
#else
    setTemperatureAndHeatFlux
    (
        T_.boundaryField()[patchID],
        patchTemperature,
        patchHeatFlux
    );
#endif
}


void thermalLinGeomSolid::setEqInterHeatTransferCoeff
(
    fvPatchScalarField& temperaturePatch,
    const scalarField& HTC
)
{
    if (temperaturePatch.type() == thermalRobinFvPatchScalarField::typeName)
    {
        thermalRobinFvPatchScalarField& patchT =
            refCast<thermalRobinFvPatchScalarField>(temperaturePatch);

        patchT.eqInterHeatTransferCoeff() = HTC;
    }
    else
    {
        FatalErrorIn
        (
            "void thermalSolid::setEqInterHeatTransferCoeff\n"
            "(\n"
            "    fvPatchScalarField& temperaturePatch,\n"
            "    const scalarField& HTc\n"
            ")"
        )   << "Boundary condition "
            << temperaturePatch.type()
            << " for patch " << temperaturePatch.patch().name()
            << " should instead be type "
            << thermalRobinFvPatchScalarField::typeName
            << abort(FatalError);
    }
}


void thermalLinGeomSolid::setEqInterHeatTransferCoeff
(
    const label interfaceI,
    const label patchID,
    const scalarField& faceZoneHTC
)
{
    const scalarField patchHTC
    (
        globalPatches()[interfaceI].globalFaceToPatch(faceZoneHTC)
    );

#ifdef OPENFOAM_NOT_EXTEND
    setEqInterHeatTransferCoeff
    (
        T_.boundaryFieldRef()[patchID],
        patchHTC
    );
#else
    setEqInterHeatTransferCoeff
    (
        T_.boundaryField()[patchID],
        patchHTC
    );
#endif
}


tmp<scalarField> thermalLinGeomSolid::faceZoneTemperature
(
    const label interfaceI
) const
{
    return globalPatches()[interfaceI].patchFaceToGlobal
    (
        T_.boundaryField()[globalPatches()[interfaceI].patch().index()]
    );
}


tmp<scalarField> thermalLinGeomSolid::faceZoneHeatFlux
(
    const label interfaceI
) const
{
    const scalarField patchHeatFlux
    (
        k_.boundaryField()[globalPatches()[interfaceI].patch().index()]
       *T_.boundaryField()
        [
            globalPatches()[interfaceI].patch().index()
        ].snGrad()
    );

    return globalPatches()[interfaceI].patchFaceToGlobal(patchHeatFlux);
}


tmp<scalarField> thermalLinGeomSolid::faceZoneHeatTransferCoeff
(
    const label interfaceI
) const
{
    const scalarField& patchDeltaCoeff =
        mesh().deltaCoeffs().boundaryField()
        [
            globalPatches()[interfaceI].patch().index()
        ];

    const scalarField patchHeatTransferCoeff
    (
        (1.0/patchDeltaCoeff)
       /k_.boundaryField()[globalPatches()[interfaceI].patch().index()]
    );

    return globalPatches()[interfaceI].patchFaceToGlobal
    (
        patchHeatTransferCoeff
    );
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solidModels

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
