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

#include "poroLinGeomSolid.H"
#include "fvm.H"
#include "fvc.H"
#include "fvMatrices.H"
#include "addToRunTimeSelectionTable.H"
#include "IOmanip.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace solidModels
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(poroLinGeomSolid, 0);
addToRunTimeSelectionTable(solidModel, poroLinGeomSolid, dictionary);


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

poroLinGeomSolid::poroLinGeomSolid
(
    Time& runTime,
    const word& region
)
:
    solidModel(typeName, runTime, region),
    impK_(makeImpK()),
    impKf_(makeImpKf()),
    rImpK_(1.0/impK_),
    p_
    (
        IOobject
        (
            // porePressure, not p: a solid model solving a mixed
            // displacement-pressure formulation registers its own pressure as
            // "p", and one field cannot be both. They are different pressures
            // and they now have different names
            "porePressure",
            runTime.timeName(),
            mesh(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh()
    ),
    gradp_
    (
        IOobject
        (
            "grad(" + p_.name() + ")",
            runTime.timeName(),
            mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh(),
        dimensionedVector("0", dimPressure/dimLength, vector::zero)
    ),
    hydraulicConductivity_(solidModelDict().lookup("hydraulicConductivity")),
    gammaWater_(solidModelDict().lookup("waterSpecificWeight")),
    porosity_(solidModelDict().lookup("porosity")),
    saturation_(solidModelDict().lookup("degreeOfSaturation")),
    KWater_(solidModelDict().lookup("waterBulkModulus")),
    rKprime_
    (
        (saturation_/KWater_)
      + (1.0 - saturation_)
        /dimensionedScalar("atmosphericPressure", dimPressure, 1e+05)
    )
{
    refuseTimeStepIndependentPressureStabilisation();

    // Store old time of p
    p_.oldTime();

    // A multi-material run needs a material-aware gradient
    checkFrameworkGradScheme(D().name());

    // Stop rather than silently run with the default tolerances
    if
    (
        solidModelDict().found("solutionTolerance")
     || solidModelDict().found("alternativeTolerance")
    )
    {
        FatalIOErrorInFunction(solidModelDict())
            << "solutionTolerance and alternativeTolerance are no longer used "
            << "by " << typeName << "." << nl
            << "Set the convergence tolerances with rTol, aTol and sTol "
            << "instead, for example:" << nl << nl
            << "    rTol    1e-06;" << nl
            << "    aTol    1e-50;" << nl
            << "    sTol    1e-10;" << nl
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //


void poroLinGeomSolid::correctStress()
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


Foam::tmp<Foam::volScalarField> poroLinGeomSolid::makeImpK() const
{
    return lawImpK(mechanicalManager(), tangentRequest::scalar);
}


Foam::tmp<Foam::surfaceScalarField> poroLinGeomSolid::makeImpKf() const
{
    // The framework has no separate face tangent: the face value is the
    // interpolate of the cell one
    return fvc::interpolate(makeImpK()());
}



bool poroLinGeomSolid::evolve()
{
    Info<< "Evolving poro solid solver" << endl;

    // Refresh time-varying loads before assembling the explicit face traction
    D().correctBoundaryConditions();

    int iCorr = 0;
    bool stop = false;
    scalar residualNormp = 0;
    scalar maxResidualNormp = 0;
    scalar deltaXNormp = 0;
    scalar xNormp = 0;
    scalar residualNormD = 0;
    scalar maxResidualNormD = 0;
    scalar deltaXNormD = 0;
    scalar xNormD = 0;
    const convergenceParameters convParam =
        readConvergenceParameters(solidModelDict());

    // p and D are checked separately and silently; the residuals of both are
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

    Info<< "Solving the pressure equation for p and momentum equation for D"
        << endl;

    // Pressure-displacement coupling outer loop
    do
    {
        // Pressure equation

        // Store fields for under-relaxation and residual calculation
        p_.storePrevIter();

        // Pressure equation
        fvScalarMatrix pEqn
        (
            (porosity_*rKprime_)*fvm::ddt(p_)
          + fvc::div(U())
         == (hydraulicConductivity_/gammaWater_)*fvm::laplacian(p_)
        );

        // Under-relaxation the linear system
        pEqn.relax();

        // Solve the linear system and store the residual
        residualNormp = mag(pEqn.solve().initialResidual());

        // Norms of the p correction and of p
        deltaXNormp =
            sqrt
            (
                gSum
                (
                    magSqr
                    (
#ifdef OPENFOAM_NOT_EXTEND
                        p_.primitiveField() - p_.prevIter().primitiveField()
#else
                        p_.internalField() - p_.prevIter().internalField()
#endif
                    )
                )
            );
#ifdef OPENFOAM_NOT_EXTEND
        xNormp = sqrt(gSum(magSqr(p_.primitiveField())));
#else
        xNormp = sqrt(gSum(magSqr(p_.internalField())));
#endif

        // Under-relax the field
        p_.relax();

        // Update gradient of pressure
        gradp_ = fvc::grad(p_);


        // Momentum equation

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
        // TODO: solidTraction patches with setEffectiveTraction set the total
        // traction here, while their gradient enforces the effective traction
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

        // The residuals are measured against the largest of the earlier
        // iterations in this time step, not only the first. Each equation sees
        // the other field's update one iteration late, so a field can have no
        // residual in the first iteration: p in the first time step, where U
        // is still zero, or D when its load comes only from p through the
        // stress. Until a field has a residual, the current one is its
        // reference. The current residual is not part of the maximum, so that
        // divTol can detect a residual that grows
        const scalar refResidualNormp =
            (maxResidualNormp > 0) ? maxResidualNormp : residualNormp;
        const scalar refResidualNormD =
            (maxResidualNormD > 0) ? maxResidualNormD : residualNormD;
        maxResidualNormp = max(maxResidualNormp, residualNormp);
        maxResidualNormD = max(maxResidualNormD, residualNormD);

        if (iCorr == 0)
        {
            Info<< "Initial Residual Norm (p, D) = " << residualNormp
                << ", " << residualNormD << nl
                << "Initial Solution Norm (p, D) = " << xNormp
                << ", " << xNormD << endl;
        }

        // Under-relax the field
        relaxField(D(), iCorr);

        // Update increment of displacement
        DD() = D() - D().oldTime();

        // Update gradient of displacement
        gradD() = fvc::grad(D());

        // Update gradient of displacement increment
        gradDD() = gradD() - gradD().oldTime();

        // Update velocity as it is used in the pEqn
        U() = fvc::ddt(D());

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
                    << setw(20) << "Residual Norm (p)"
                    << setw(20) << "Step Norm (p)"
                    << setw(20) << "Residual Norm (D)"
                    << setw(20) << "Step Norm (D)" << endl;
            }

            if (iCorr % convParam.writeResidualFrequency_ == 0)
            {
                Info<< setw(10) << iCorr
                    << setw(20) << residualNormp
                    << setw(20) << deltaXNormp
                    << setw(20) << residualNormD
                    << setw(20) << deltaXNormD << endl;
            }
        }

        // Evaluate both checks, so that either field can stop the run on
        // divergence or at nCorrectors
        const bool stopp =
            checkConvergence
            (
                residualNormp,
                refResidualNormp,
                deltaXNormp,
                xNormp,
                iCorr,
                fieldConvParam
            );
        const bool stopD =
            checkConvergence
            (
                residualNormD,
                refResidualNormD,
                deltaXNormD,
                xNormD,
                iCorr,
                fieldConvParam
            );
        stop = stopp && stopD;

        if
        (
            stop
         && convParam.writeConvergedReason_
         && iCorr < convParam.maxIterations_
        )
        {
            Info<< setw(10) << iCorr
                << ": Converged - p and D tolerances met." << endl;
        }
    }
    while (!stop);

    // Interpolate cell displacements to vertices
    interpolatePointDisplacement(D(), gradD(), pointD());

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


tmp<vectorField> poroLinGeomSolid::tractionBoundarySnGrad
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


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solidModels

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
