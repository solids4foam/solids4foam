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

#include "nonLinGeomUpdatedLagSolid.H"
#include "fvm.H"
#include "fvc.H"
#include "fvMatrices.H"
#include "addToRunTimeSelectionTable.H"
#include "bound.H"
#include "solidTractionFvPatchVectorField.H"
#include "solidDirectionMixedFvPatchVectorField.H"
#include "fixedDisplacementZeroShearFvPatchVectorField.H"
#include "normalDisplacementZeroShearFvPatchVectorField.H"
#include "basicSymmetryFvPatchFields.H"
#include "compatibilityFunctions.H"
#include "hofvm.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace solidModels
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(nonLinGeomUpdatedLagSolid, 0);
addToRunTimeSelectionTable
(
    solidModel, nonLinGeomUpdatedLagSolid, dictionary
);


// * * * * * * * * * * *  Private Member Functions * * * * * * * * * * * * * //


void nonLinGeomUpdatedLagSolid::predict()
{
    Info<< "Linear predictor" << endl;

    // Predict D using the velocity field
    // Note: the case may be steady-state but U can still be calculated using a
    // transient method
    DD() = U()*runTime().deltaT() + 0.5*sqr(runTime().deltaT())*A_;

    // Update gradient of displacement increment
    gradDD() = fvc::grad(DD());

    // Relative deformation gradient
    relF_ = I + gradDD().T();

    // Inverse relative deformation gradient
    relFinv_ = inv(relF_);

    // Total deformation gradient
    F_ = relF_ & F_.oldTime();

    // Relative Jacobian (Jacobian of relative deformation gradient)
    relJ_ = det(relF_);

    // Jacobian of deformation gradient
    J_ = relJ_*J_.oldTime();

    // Calculate the stress using run-time selectable mechanical law
    correctStress();
}


tmp<volVectorField>
nonLinGeomUpdatedLagSolid::displacementIncrementFromCells() const
{
    tmp<volVectorField> tresult
    (
        new volVectorField
        (
            IOobject
            (
                "DDCells",
                runTime().timeName(),
                mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh(),
            dimensionedVector("zero", dimLength, vector::zero),
            calculatedFvPatchVectorField::typeName
        )
    );
#ifdef OPENFOAM_NOT_EXTEND
    volVectorField& result = tresult.ref();
#else
    volVectorField& result = tresult();
#endif

    const vectorField& DDI = DD();
    primitiveFieldRef(result) = DDI;

    forAll(DD().boundaryField(), patchI)
    {
        const fvPatchVectorField& pDD = DD().boundaryField()[patchI];

        const bool traction = isA<solidTractionFvPatchVectorField>(pDD);
        const bool mixed = isA<solidDirectionMixedFvPatchVectorField>(pDD);

        if (!traction && !mixed)
        {
            boundaryFieldRef(result)[patchI] == pDD;
            continue;
        }

        // Extrapolate from the adjacent cells
        const fvPatch& patch = mesh().boundary()[patchI];
        const vectorField delta(patch.Cf() - patch.Cn());
        vectorField extrapolated
        (
            pDD.patchInternalField()
          + (
                delta
              & gradDD().boundaryField()[patchI].patchInternalField()
            )
        );

        if (mixed)
        {
            // Keep the prescribed components
            const symmTensorField& f =
                refCast<const solidDirectionMixedFvPatchVectorField>
                (
                    pDD
                ).valueFraction();

            // A named field, as the storage of a temporary operand could be
            // reused for the result of the product
            const vectorField difference(pDD - extrapolated);
            extrapolated += f & difference;
        }

        boundaryFieldRef(result)[patchI] == extrapolated;
    }

    return tresult;
}


void nonLinGeomUpdatedLagSolid::makeQuadratureKinematics() const
{
    if (!FQuadOldPtr_.empty() || !gradDTotalQuadPtr_.empty())
    {
        FatalErrorInFunction
            << "pointer already set!" << abort(FatalError);
    }

    auto& faceQuadPts = compactListListCRef
    (
        displacementLeastSquares().quadrature().faceQuadPoints()
    );

    labelList rowSizes(faceQuadPts.size(), 0);
    forAll(faceQuadPts, faceI)
    {
        rowSizes[faceI] = faceQuadPts[faceI].size();
    }

    FQuadOldPtr_.set(new CompactListList<tensor>(rowSizes));
    gradDTotalQuadPtr_.set(new CompactListList<tensor>(rowSizes));

    CompactListList<tensor>& FQuadOld = FQuadOldPtr_();
    CompactListList<tensor>& gradDTotalQuad = gradDTotalQuadPtr_();

    forAll(FQuadOld, faceI)
    {
        forAll(FQuadOld[faceI], qpI)
        {
            FQuadOld[faceI][qpI] = I;
            gradDTotalQuad[faceI][qpI] = tensor::zero;
        }
    }
}


void nonLinGeomUpdatedLagSolid::updateQuadratureKinematics() const
{
    if (FQuadOldPtr_.empty())
    {
        makeQuadratureKinematics();
    }

    // Displacement increment gradient at the face quadrature points, i.e. the
    // gradient relative to the configuration at the start of the time step
    auto& gradDDQuad = compactListListCRef(gradDQuad());

    auto& FQuadOld = compactListListCRef(FQuadOldPtr_());
    CompactListList<tensor>& gradDTotalQuad = gradDTotalQuadPtr_();

    forAll(gradDTotalQuad, faceI)
    {
        const UList<tensor> faceGradDDQuad = gradDDQuad[faceI];
        const UList<tensor> faceFQuadOld = FQuadOld[faceI];
        UList<tensor> faceGradDTotalQuad = gradDTotalQuad[faceI];

        forAll(faceGradDTotalQuad, qpI)
        {
            // Relative deformation gradient
            const tensor relF(I + faceGradDDQuad[qpI].T());

            // Total deformation gradient
            const tensor F(relF & faceFQuadOld[qpI]);

            // The mechanical law reconstructs the total deformation gradient
            // as F = I + gradD.T(), so we pass the equivalent total
            // displacement gradient
            faceGradDTotalQuad[qpI] = (F - I).T();
        }
    }
}


void nonLinGeomUpdatedLagSolid::storeQuadratureKinematicsOldTime() const
{
    if (FQuadOldPtr_.empty())
    {
        makeQuadratureKinematics();
    }

    auto& gradDTotalQuad = compactListListCRef(gradDTotalQuadPtr_());
    CompactListList<tensor>& FQuadOld = FQuadOldPtr_();

    forAll(FQuadOld, faceI)
    {
        const UList<tensor> faceGradDTotalQuad = gradDTotalQuad[faceI];
        UList<tensor> faceFQuadOld = FQuadOld[faceI];

        forAll(faceFQuadOld, qpI)
        {
            faceFQuadOld[qpI] = I + faceGradDTotalQuad[qpI].T();
        }
    }
}


void nonLinGeomUpdatedLagSolid::enforceTractionBoundaries
(
    surfaceVectorField& force,
    const volVectorField& D,
    const surfaceVectorField& nCurrent,
    const surfaceScalarField& magSfCurrent
) const
{
    // Enforce traction conditions
    forAll(D.boundaryField(), patchI)
    {
        vectorField& forceP = boundaryFieldRef(force)[patchI];

        if
        (
            isA<solidTractionFvPatchVectorField>
            (
                D.boundaryField()[patchI]
            )
        )
        {
            const solidTractionFvPatchVectorField& tracPatch =
                refCast<const solidTractionFvPatchVectorField>
                (
                    D.boundaryField()[patchI]
                );

            const vectorField& nPatch = nCurrent.boundaryField()[patchI];

            // Specified traction at the patch faces
            vectorField tracP(nPatch.size(), vector::zero);

            if (highOrderResidual())
            {
                // Face quadrature points weights
                auto& faceQuadWeights = compactListListCRef
                (
                    displacementLeastSquares().quadrature().faceQuadWeights()
                );

                const surfaceScalarField& magSf = mesh().magSf();

                // Get value at patch faces quadrature points
                autoPtr<CompactListList<vector>> patchQuadraturePointsValue =
                    tracPatch.evaluateQuadrature();

                auto& quadratureValues = compactListListCRef
                (
                    patchQuadraturePointsValue()
                );

                forAll(mesh().boundaryMesh()[patchI], faceI)
                {
                    const label start = mesh().boundaryMesh()[patchI].start();

                    // Get global face index
                    const label faceID = faceI + start;

                    // Get the number of quadrature points for this face
                    const label nPoints = faceQuadWeights[faceID].size();

                    // Loop over quadrature points and add their contribution
                    for (label pointI = 0; pointI < nPoints; ++pointI)
                    {
                        tracP[faceI] +=
                            quadratureValues[faceI][pointI]
                           *faceQuadWeights[faceID][pointI];
                    }
                    // Divide with area because we use physical weights
                    tracP[faceI] *=
                        (1.0/(magSf.boundaryField()[patchI][faceI]));
                }

                // The quadrature values hold the pressure along the patch
                // normal, which here is the normal at the start of the time
                // step. Apply the pressure along the deformed normal instead,
                // as the low-order branch and the total-Lagrangian models do
                const vectorField nOld(mesh().boundary()[patchI].nf());
                tracP += (nOld - nPatch)*tracPatch.pressure();
            }
            else
            {
                tracP = tracPatch.boundaryTraction(nPatch);
            }

            if (tracPatch.useUndeformedArea())
            {
                notImplemented("Not implemented for updated Lagrangian");

                // const scalarField& magSfPatch =
                //     D.mesh().boundary()[patchI].magSf();

                // forceP = tracP*magSfPatch;
            }
            else
            {
                const scalarField& magSfCurrentPatch =
                    magSfCurrent.boundaryField()[patchI];

                forceP = tracP*magSfCurrentPatch;
            }
        }
        else if
        (
            isA<fixedDisplacementZeroShearFvPatchVectorField>
            (
                D.boundaryField()[patchI]
            )
         || isA<normalDisplacementZeroShearFvPatchVectorField>
            (
                D.boundaryField()[patchI]
            )
         || isA<basicSymmetryFvPatchVectorField>
            (
                D.boundaryField()[patchI]
            )
        )
        {
            // basicSymmetry covers symmetry, symmetryPlane, solidSymmetry and
            // slip patches
            const vectorField& nPatch = nCurrent.boundaryField()[patchI];

            // Set shear traction to zero
            // traction.boundaryFieldRef()[patchI] =
                // sqr(nPatch) & traction.boundaryField()[patchI];
            forceP = sqr(nPatch) & force.boundaryField()[patchI];
        }
    }
}


bool nonLinGeomUpdatedLagSolid::evolveImplicitSegregated()
{
   Info<< "Evolving solid solver using an implicit segregated approach"
       << endl;

    // Update the DD boundary conditions for the new time, so that the first
    // corrector sees the new loads rather than a zero residual
    DD().correctBoundaryConditions();

    if (predictor_ && newTimeStep())
    {
        predict();
    }

    int iCorr = 0;
    scalar currentResidualNorm = 0;
    scalar initialResidualNorm = 0;
    scalar deltaXNorm = 0;
    scalar xNorm = 0;
    const convergenceParameters convParam =
        readConvergenceParameters(solidModelDict());
#ifdef OPENFOAM_NOT_EXTEND
    SolverPerformance<vector>::debug = 0;
#else
    blockLduMatrix::debug = 0;
#endif

    Info<< "Solving the updated Lagrangian form of the momentum equation for DD"
        << endl;

    // Updated (end of last time step) unit normal vectors at the faces
    const surfaceVectorField n(mesh().Sf()/mesh().magSf());

    // Momentum equation loop
    do
    {
        // Store fields for under-relaxation and residual calculation
        DD().storePrevIter();

        // Calculate deformed area vectors and normals
        const surfaceVectorField SfCurrent
        (
            fvc::interpolate(relJ_*relFinv_.T()) & mesh().Sf()
        );
        const surfaceScalarField magSfCurrent(mag(SfCurrent));
        const surfaceVectorField nCurrent(SfCurrent/magSfCurrent);

        // Traction vectors at the faces
        surfaceVectorField traction(nCurrent & fvc::interpolate(sigma()));

        // Add stabilisation to the traction
        // We add this before enforcing the traction condition as the stabilisation
        // is set to zero on traction boundaries
        updateMomentumStabilisation(DD(), gradDD());
        addMomentumStabilisation(traction);

        // Calculate the force at the faces
        surfaceVectorField force(magSfCurrent*traction);

        // Enforce traction boundary conditions
        enforceTractionBoundaries(force, DD(), nCurrent, magSfCurrent);

        // Momentum equation incremental updated Lagrangian form
        // Assemble the RHS in stages.
        tmp<fvVectorMatrix> tRhsEqn
        (
            fvm::laplacian(impKf_, DD(), "laplacian(DDD,DD)")
        );
        tmpRef(tRhsEqn) -= fvc::laplacian(impKf_, DD(), "laplacian(DDD,DD)");
        tmpRef(tRhsEqn) += fvc::div(force);
        tmpRef(tRhsEqn) += rho_*g();

        fvVectorMatrix DDEqn
        (
            fvm::d2dt2(rho_, DD())
          + fvcD2dt2Compat(rho_, D().oldTime())
         == tRhsEqn
        );

        // Under-relax the linear system
        DDEqn.relax();

        // Enforce any cell displacements
        solidModel::setCellDisps(DDEqn);

        // Solve the linear system and store the residual
        currentResidualNorm = solveResidualNorm(DDEqn);

        // Norm of the solution correction
        deltaXNorm =
            sqrt
            (
                gSum
                (
                    magSqr
                    (
#ifdef OPENFOAM_NOT_EXTEND
                        DD().primitiveField() - DD().prevIter().primitiveField()
#else
                        DD().internalField() - DD().prevIter().internalField()
#endif
                    )
                )
            );

        // Norm of the solution
#ifdef OPENFOAM_NOT_EXTEND
        xNorm = sqrt(gSum(magSqr(DD().primitiveField())));
#else
        xNorm = sqrt(gSum(magSqr(DD().internalField())));
#endif

        if (iCorr == 0)
        {
            initialResidualNorm = currentResidualNorm;
            Info<< "Initial Residual Norm = " << initialResidualNorm << nl
                << "Initial Solution Norm = " << xNorm << endl;
        }

        // Under-relax the DD field using fixed or adaptive under-relaxation
        relaxField(DD(), iCorr);

        // Update the total displacement
        D() = D().oldTime() + DD();

        // Update gradient of displacement increment
        gradDD() = fvc::grad(DD());

        // Relative deformation gradient
        relF_ = I + gradDD().T();

        // Inverse relative deformation gradient
        relFinv_ = inv(relF_);

        // Total deformation gradient
        F_ = relF_ & F_.oldTime();

        // Relative Jacobian (Jacobian of relative deformation gradient)
        relJ_ = det(relF_);

        // Jacobian of deformation gradient
        J_ = relJ_*J_.oldTime();

        // Update the momentum equation inverse diagonal field
        // This may be used by the mechanical law when calculating the
        // hydrostatic pressure
        const volScalarField DEqnA("DEqnA", DDEqn.A());

        // Calculate the stress using run-time selectable mechanical law
        correctStress();
    }
    while
    (
        !checkConvergence
        (
            currentResidualNorm,
            initialResidualNorm,
            deltaXNorm,
            xNorm,
            ++iCorr,
            convParam
        )
    );

    // Displacement increment, with the patch values taken from the cells
    const volVectorField DDCells(displacementIncrementFromCells());

    // Total displacement
    D() = D().oldTime() + DDCells;

    // Update gradient of total displacement
    // Do we need this?
    gradD() = fvc::grad(D());

    // Interpolate cell displacement increments to vertices
    interpolatePointDisplacement(DDCells, gradDD(), pointDD());

    // Total displacement at points
    pointD() = pointD().oldTime() + pointDD();

    // Velocity
    U() = fvc::ddt(D());

    // Acceleration
    A_ = fvc::d2dt2(D());

#ifdef OPENFOAM_NOT_EXTEND
    SolverPerformance<vector>::debug = 1;
#else
    blockLduMatrix::debug = 1;
#endif

    return true;
}


bool nonLinGeomUpdatedLagSolid::evolveSnes()
{
#ifdef USE_PETSC
    Info<< "Solving the momentum equation for DD using PETSc SNES" << endl;

    // Update D boundary conditions
    DD().correctBoundaryConditions();

    // Solution predictor
    if (predictor_ && newTimeStep())
    {
        predict();

        // Use the segregated solver as a predictor
        //evolveImplicitSegregated();

        // Map the DD field to the SNES solution vector
        // Map the D field to the SNES solution vector
        foamPetscSnesHelper::InsertFieldComponents<vector>
        (
            primitiveFieldRef(DD()),
            foamPetscSnesHelper::solution(),
            0, // Location of first component
            solidModel::twoD()
          ? makeList<label>({0,1})
          : makeList<label>({0,1,2})
        );
    }

    // Solve the nonlinear system and check the convergence
    foamPetscSnesHelper::solve();

    // Retrieve the solution
    // Map the PETSc solution to the DD field
    foamPetscSnesHelper::ExtractFieldComponents<vector>
    (
        foamPetscSnesHelper::solution(),
        primitiveFieldRef(DD()),
        0, // Location of first component
        solidModel::twoD()
      ? makeList<label>({0,1})
      : makeList<label>({0,1,2})
    );

    DD().correctBoundaryConditions();

    if (highOrderResidual())
    {
        // Update the kinematic fields using the high-order gradient
        gradDD() = displacementLeastSquares().grad(DD());
        relF_ = I + gradDD().T();
        relFinv_ = inv(relF_);
        relJ_ = det(relF_);
        F_ = relF_ & F_.oldTime();
        J_ = relJ_*J_.oldTime();

        // Update the total deformation gradient at the face quadrature points
        // so that it is consistent with the converged solution
        gradQuad(DD(), gradDQuad());
        updateQuadratureKinematics();

        // Calculate the cell centre stress using run-time selectable
        // mechanical law
        correctStress();
    }

    // Displacement increment, with the patch values taken from the cells
    const volVectorField DDCells(displacementIncrementFromCells());

    // Total displacement
    D() = D().oldTime() + DDCells;

    // Interpolate cell displacements to vertices
    interpolatePointDisplacement(DDCells, gradDD(), pointDD());

    // Total point displacement
    pointD() = pointD().oldTime() + pointDD();

    // Velocity
    U() = fvc::ddt(D());

    // Acceleration
    A_ = fvc::d2dt2(D());

#else

    FatalErrorInFunction
        << "To use PETSc with solids4foam, set the PETSC_DIR to point to your "
        << "PETSC installation directory and re-build solids4foam"
        << exit(FatalError);

#endif

    return true;
}


// The high-order face quadrature does not exist on foam-extend
void Foam::solidModels::nonLinGeomUpdatedLagSolid::correctStressQuad()
{
    // The caller has just accumulated the total displacement gradient at the
    // quadrature points, so the current kinematics follow from it.
    //
    // The old time is FQuadOldPtr_ itself, which the solver stores at the end
    // of each step from the converged total gradient. It is deliberately not
    // derived from anything here: this solver keeps updating its kinematics
    // after the last stress evaluation of a step, so anything derived
    // mid-iteration would give a history-dependent law the wrong reference,
    // which is the same trap as Finv0 at the cell centres
    quadDeformationGradient(gradDTotalQuadPtr_(), FQuadPtr_);
    quadInverseAndJacobian(FQuadPtr_(), FinvQuadPtr_, JQuadPtr_);

    quadInverseAndJacobian(FQuadOldPtr_(), FinvQuad0Ptr_, JQuad0Ptr_);

    mechanicalManager().updateStressFiniteStrain
    (
        mechanicalConstitutiveLawManager::compactLayout::faces,
        FQuadPtr_(),
        FQuadOldPtr_(),
        FinvQuadPtr_(),
        FinvQuad0Ptr_(),
        JQuadPtr_(),
        JQuad0Ptr_(),
        mesh().time().deltaTValue(),
        sigmaQuad()
    );
}


void Foam::solidModels::nonLinGeomUpdatedLagSolid::correctStress()
{
    // Derive the previous inverse from F_.oldTime() so that it corresponds to
    // the converged previous configuration. A separately stored old time of
    // inv(F_) can capture a mid-iteration value because F_ is updated again at
    // the end of the time step
    if (FinvPtr_.empty())
    {
        FinvPtr_.set
        (
            new volTensorField
            (
                IOobject
                (
                    "Finv",
                    mesh().time().timeName(),
                    mesh(),
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                inv(F_)
            )
        );
    }

    volTensorField& Finv = FinvPtr_();
    Finv = inv(F_);

    const volTensorField Finv0(inv(F_.oldTime()));

    // The hydrostatic stress smoothing (solvePressureEqn): the law gives its
    // stress in two parts, and the volumetric part is smoothed before it is
    // added back
    if (smoothHydrostaticStress())
    {
        mechanicalManager().updateStressFiniteStrainSplit
        (
            F_,
            F_.oldTime(),
            Finv,
            Finv0,
            J_,
            J_.oldTime(),
            mesh().time().deltaTValue(),
            sigma(),
            smoothingVolumetricResponse()
        );

        addSmoothedHydrostaticStress(sigma(), impK_, &J_);

        solveImplicitGradientFields();

        return;
    }

    mechanicalManager().updateStressFiniteStrain
    (
        F_,
        F_.oldTime(),
        Finv,
        Finv0,
        J_,
        J_.oldTime(),
        mesh().time().deltaTValue(),
        sigma()
    );

    solveImplicitGradientFields();
}


Foam::tmp<Foam::volScalarField>
Foam::solidModels::nonLinGeomUpdatedLagSolid::makeImpK() const
{
    // The name, dimensions and boundary types are not free: the field is
    // registered under "impK" and looked up by that name by the contact and
    // cohesive zone models
    tmp<volScalarField> tImpK
    (
        new volScalarField
        (
            IOobject
            (
                "impK",
                mesh().time().timeName(),
                mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh(),
            dimensionedScalar("zero", dimForce/dimArea, 0),
            calculatedFvPatchScalarField::typeName
        )
    );

#ifdef OPENFOAM_NOT_EXTEND
    volScalarField& impK = tImpK.ref();
#else
    volScalarField& impK = tImpK();
#endif

    // A tangent query, so it neither writes a stress nor disturbs history.
    // Evaluated at the total deformation gradient, which is the identity on a
    // cold start and the restart value otherwise; impK is frozen at
    // construction.
    //
    // The total F is used rather than the relative one even though this is an
    // updated Lagrangian solver. impK is a material stiffness scale, not an
    // increment, and it is the total configuration that the material is in.
    // This is a construction-time call, so the temporary inverse below is
    // formed once and then released.
    //
    // Finv.oldTime() is a snapshot of inv(F_) rather than inv(F_.oldTime()).
    // At construction the two are the same field - F_ is either the identity
    // or the restart value, and its old time is initialised from it - so this
    // is correct here, and this function is only ever called from the
    // constructor
    const volTensorField Finv(inv(F_));

    mechanicalManager().updateScalarTangentFiniteStrain
    (
        F_,
        F_.oldTime(),
        Finv,
        Finv.oldTime(),
        J_,
        J_.oldTime(),
        mesh().time().deltaTValue(),
        impK,
        tangentRequest::scalar
    );

    Info<< "Implicit stiffness from the mechanicalConstitutiveLaw framework"
        << endl;

    return tImpK;
}


Foam::tmp<Foam::surfaceScalarField>
Foam::solidModels::nonLinGeomUpdatedLagSolid::makeImpKf() const
{
    // Interpolate impK rather than building a second, independent field: the
    // two must describe the same material for the Laplacian term to telescope
    return fvc::interpolate(impK_);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

nonLinGeomUpdatedLagSolid::nonLinGeomUpdatedLagSolid
(
    Time& runTime,
    const word& region
)
:
    solidModel(typeName, runTime, region),
    foamPetscSnesHelper
    (
        "DD",
        fileName
        (
            solidModelDict().lookupOrDefault<fileName>
            (
                "optionsFile", "petscOptions"
            )
        ),
        mesh(),
        solutionLocation::CELLS,
        solidModelDict().lookupOrDefault<Switch>("stopOnPetscError", true),
        bool(solutionAlg() == solutionAlgorithm::PETSC_SNES),
        solidModelDict()
    ),
    F_
    (
        IOobject
        (
            "F",
            runTime.timeName(),
            mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh(),
        dimensionedTensor("I", dimless, I)
    ),
    J_
    (
        IOobject
        (
            "J",
            runTime.timeName(),
            mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        det(F_)
    ),
    relF_
    (
        IOobject
        (
            "relF",
            runTime.timeName(),
            mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        I + gradDD().T()
    ),
    relFinv_
    (
        IOobject
        (
            "relFinv",
            runTime.timeName(),
            mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        inv(relF_)
    ),
    relJ_
    (
        IOobject
        (
            "relJ",
            runTime.timeName(),
            mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        det(relF_)
    ),
    rho_
    (
        IOobject
        (
            "rho",
            runTime.timeName(),
            mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        initialRho()
    ),
    A_
    (
        IOobject
        (
            "A",
            runTime.timeName(),
            mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        mesh(),
        dimensionedVector("zero", dimVelocity/dimTime, vector::zero)
    ),
    impK_(makeImpK()),
    impKf_(makeImpKf()),
    rImpK_(1.0/impK_),
    rKappaPtr_(),
    predictor_(solidModelDict().lookupOrDefault<Switch>("predictor", false)),
    accumulatedStabPtr_(),
    blockSize_
    (
        solvePressure()
      ? label(solidModel::twoD() ? 3 : 4)
      : label(solidModel::twoD() ? 2 : 3)
    )
{
    DDisRequired();

    // Refused here, at construction, rather than at the first residual
    // evaluation, so that a case asking for it stops before it runs.
    // The mixed formulation has not been ported to this model.
    // nonLinGeomTotalLagTotalDispSolid asks each law for its isochoric
    // stress and its volumetric response apart, and replaces the second with
    // the solved pressure; this one asks for a total stress and takes dev()
    // of it, which is the same thing only where what remains is trace free.
    // Refused rather than solved approximately: the difference is a different
    // material rather than a visible error
    if (solvePressure())
    {
        FatalErrorInFunction
            << "solvePressure is not supported by this solid model." << nl
            << nl
            << "    The mixed formulation replaces the law's volumetric "
            << "response with a solved pressure. This model still recovers "
            << "that part by taking dev() of the total stress, which is "
            << "correct only where everything the pressure must not replace "
            << "is trace free - true of an isotropic hyperelastic law and "
            << "false of, for instance, an active tension along a fibre "
            << "direction." << nl << nl
            << "    Use nonLinearGeometryTotalLagrangianTotalDisplacement, "
            << "which asks the law for the two apart, or disable "
            << "solvePressure."
            << abort(FatalError);
    }

    // The total deformation gradient at the face quadrature points is
    // accumulated over the run but is not written, so a continued run would
    // start it again from I while the cell-centred F is read back
    if (highOrderResidual() && runTime.startTimeIndex() > 0)
    {
        FatalErrorInFunction
            << "Continuing from time " << runTime.timeName()
            << " is not supported with highOrderResidual." << nl << nl
            << "    The deformation gradient at the face quadrature points "
            << "is accumulated over the run but is not written, so the "
            << "continued run would start it again from the identity." << nl
            << nl
            << "    Run the case again from its start time, or use "
            << "nonLinearGeometryTotalLagrangianTotalDisplacement, which "
            << "can be continued with highOrderResidual."
            << exit(FatalError);
    }

    // Keep the momentum stabilisation of the earlier time steps
    if
    (
        solidModelDict().lookupOrDefault<Switch>
        (
            "accumulateStabilisation", false
        )
    )
    {
        if (highOrderResidual())
        {
            FatalIOErrorInFunction(solidModelDict())
                << "accumulateStabilisation is not supported with "
                << "highOrderResidual" << exit(FatalIOError);
        }

        Info<< "    accumulateStabilisation is on. This option is experimental"
            << endl;

        // Before the stress is calculated below: a continued run needs the
        // stress that was read
        accumulatedStabPtr_.reset
        (
            new accumulatedStabilisation
            (
                sigma(),
                impK_,
                mechanicalManager().kappa(),
                mechanicalManager().historyCells(),
                restart()
            )
        );
    }

    // A multi-material run needs a material-aware gradient
    checkFrameworkGradScheme(DD().name());

    // Stop rather than silently run with the default tolerances
    if
    (
        solidModelDict().found("solutionTolerance")
     || solidModelDict().found("alternativeTolerance")
    )
    {
        // What controls convergence depends on the solution algorithm
        const char* advice =
            "Set the convergence tolerances with rTol, aTol and sTol, "
            "for example:\n\n"
            "    rTol    1e-06;\n"
            "    aTol    1e-50;\n"
            "    sTol    1e-10;\n\n"
            "For criteria close to those of the removed entries, set aTol to "
            "the\nvalue of solutionTolerance and sTol to that of "
            "alternativeTolerance.\n";

        if (solutionAlg() == solutionAlgorithm::PETSC_SNES)
        {
            advice =
                "With PETScSNES, convergence is controlled by the PETSc "
                "options, for example -snes_rtol and -snes_atol.\n";
        }

        FatalIOErrorInFunction(solidModelDict())
            << "solutionTolerance and alternativeTolerance are no longer used "
            << "by " << typeName << ". Remove them." << nl
            << advice
            << exit(FatalIOError);
    }

    // Force all required old-time fields to be created
    fvm::d2dt2(rho_, DD());
    fvcD2dt2Compat(rho_, D().oldTime());

    if (solutionAlg() == solutionAlgorithm::PETSC_SNES)
    {
        // It is important to call the stress calculation procedure during the
        // constructor to allow it to correctly initialise fields
        correctStress();
    }

    if (solvePressure())
    {
        if (solutionAlg() != solutionAlgorithm::PETSC_SNES)
        {
            FatalErrorInFunction
                << "The solution algorithm must be "
                << solidModel::solutionAlgorithmNames_
                   [
                       solidModel::solutionAlgorithm::PETSC_SNES
                   ]
                << " when solvePressure is enabled" << abort(FatalError);
        }

        // Ensure p is created and the oldTime is stored
        p().oldTime();
    }

    if (predictor_)
    {
        // Check ddt scheme for D is not steadyState
        const word ddtDScheme
        (
#ifdef OPENFOAM_NOT_EXTEND
            mesh().ddtScheme("ddt(" + DD().name() +')')
#else
            mesh().schemesDict().ddtScheme("ddt(" + DD().name() +')')
#endif
        );

        if (ddtDScheme == "steadyState")
        {
            FatalErrorIn(type() + "::" + type())
                << "If predictor is turned on, then the ddt(" << DD().name()
                << ") scheme should not be 'steadyState'!" << abort(FatalError);
        }
    }

    // For consistent restarts, we will update the relative kinematic fields
    DD().correctBoundaryConditions();
    if (restart())
    {
        gradDD() = fvc::grad(DD());
        relF_ = I + gradDD().T();
        relFinv_ = inv(relF_);
        relJ_ = det(relF_);

        F_.storeOldTime();
        J_.storeOldTime();

        // The predictor uses the acceleration of the last step: write it, so
        // that a restart predicts the same first step as the original run
        A_.writeOpt() = IOobject::AUTO_WRITE;

        // The framework restores its own constitutive state through the
        // registered state fields, so there is nothing to tell it here
    }

    // Check the gradScheme
    const word gradDScheme
    (
#ifdef OPENFOAM_NOT_EXTEND
        mesh().gradScheme("grad(" + DD().name() +')')
#else
        mesh().schemesDict().gradScheme("grad(" + DD().name() +')')
#endif
    );

    if (solutionAlg() == solutionAlgorithm::PETSC_SNES)
    {
        if (gradDScheme != "leastSquaresS4f")
        {
            FatalErrorIn(type() + "::" + type())
                << "The `leastSquaresS4f` gradScheme should be used for "
                << "`grad(DD)` when using the "
                << solidModel::solutionAlgorithmNames_
                   [
                       solidModel::solutionAlgorithm::PETSC_SNES
                   ]
                << " solution algorithm" << abort(FatalError);
        }

        enableTractionBoundaryExtrapolation(DD());
    }
}


void nonLinGeomUpdatedLagSolid::makeRKappa() const
{
    if (rKappaPtr_.valid())
    {
        FatalErrorInFunction
            << "Pointer already set!" << abort(FatalError);
    }

    // From the framework, as in nonLinGeomTotalLagTotalDispSolid
    rKappaPtr_.set(new volScalarField(1.0/mechanicalManager().kappa()));
}


const volScalarField& nonLinGeomUpdatedLagSolid::rKappa() const
{
    if (rKappaPtr_.empty())
    {
        makeRKappa();
    }

    return rKappaPtr_();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //


bool nonLinGeomUpdatedLagSolid::evolve()
{
    if (solutionAlg() == solutionAlgorithm::PETSC_SNES)
    {
        return evolveSnes();
    }
    else if (solutionAlg() == solutionAlgorithm::IMPLICIT_SEGREGATED)
    {
        return evolveImplicitSegregated();
    }
    // else if (solutionAlg() == solutionAlgorithm::EXPLICIT)
    // {
    //     return evolveExplicit();
    // }
    else
    {
        FatalErrorIn("bool vertexCentredLinGeomSolid::evolve()")
            << "Unrecognised solution algorithm. Available options are "
            // << solutionAlgorithmNames_.names() << endl;
            << solidModel::solutionAlgorithmNames_
               [
                   solidModel::solutionAlgorithm::PETSC_SNES
               ]
            << solidModel::solutionAlgorithmNames_
               [
                   solidModel::solutionAlgorithm::IMPLICIT_SEGREGATED
               ]
            // << solidModel::solutionAlgorithmNames_
            //    [
            //        solidModel::solutionAlgorithm::EXPLICIT
            //    ]
            << endl;
    }

    // Keep compiler happy
    return true;
}


#ifdef USE_PETSC

label nonLinGeomUpdatedLagSolid::initialiseJacobian(Mat& jac)
{
    if (highOrderJacobian())
    {
        // Note: the non-zero structure is preallocated from the moving least
        // squares stencils on the initial mesh. As this solid model moves the
        // mesh, the stencils are re-calculated each time step (see
        // updateTotalFields) and, if they change, PETSc will report a new
        // non-zero allocation error. This has been verified for rigid motion,
        // where the stencils are unchanged by construction; a case with
        // sufficient mesh deformation to re-order a stencil would require the
        // Jacobian to be re-created after mesh motion
        checkHighOrderMaterials();

        return hofvm::initialiseJacobian
        (
            jac,
            *this,
            displacementLeastSquares(),
            DD(),
            blockSize_
        );
    }

    // Initialise based on compact stencil fvMesh
    return foamPetscSnesHelper::initialiseJacobian(jac, mesh(), blockSize_);
}


label nonLinGeomUpdatedLagSolid::initialiseSolution(Vec& x)
{
    // Initialise based on mesh.nCells()
    return foamPetscSnesHelper::initialiseSolution(x, mesh(), blockSize_);
}


label nonLinGeomUpdatedLagSolid::formResidual
(
    Vec f,
    const Vec x
)
{
    // Copy x into the DD field
    volVectorField& DD = const_cast<volVectorField&>(this->DD());
    vectorField& DDI = DD;
    foamPetscSnesHelper::ExtractFieldComponents<vector>
    (
        x,
        DDI,
        0,                          // Location of first DDI component
        solidModel::twoD()
      ? makeList<label>({0,1})
      : makeList<label>({0,1,2})
    );

    // Enforce the boundary conditions
    DD.correctBoundaryConditions();

    // Update total displacement
    D() = D().oldTime() + DD;

    if (solvePressure() && highOrderResidual())
    {
        FatalErrorInFunction
            << "solvePressure must be disabled when using high order "
            << "residual calculation. Mixed approach not yet supported!"
            << abort(FatalError);
    }

    if (highOrderResidual())
    {
        // Update cell-centre displacement increment gradient
        gradDD() = displacementLeastSquares().grad(DD);

        // Update displacement increment gradient at the face quadrature points
        gradQuad(DD, gradDQuad());
    }
    else
    {
        // Update displacement increment gradient
        gradDD() = fvc::grad(DD);
    }

    // Relative deformation gradient
    relF_ = I + gradDD().T();

    // Inverse relative deformation gradient
    relFinv_ = inv(relF_);

    // Total deformation gradient
    F_ = relF_ & F_.oldTime();

    // Relative Jacobian (Jacobian of relative deformation gradient)
    relJ_ = det(relF_);

    // Jacobian of deformation gradient
    J_ = relJ_*J_.oldTime();

    // Update the momentum equation inverse diagonal field
    // This may be used by the mechanical law when calculating the
    // hydrostatic pressure
    //const volScalarField DEqnA("DEqnA", DDEqn.A());

    if (highOrderResidual())
    {
        // Accumulate the total deformation gradient at the face quadrature
        // points, as the mechanical law expects the total displacement gradient
        updateQuadratureKinematics();

        // Calculate sigma at the face quadrature points
        correctStressQuad();

        // Calculate the cell-centre stress using run-time selectable
        // mechanical law
        // The residual uses the quadrature point stress, but the cell-centre
        // stress is still required by tractionBoundarySnGrad
        correctStress();
    }
    else
    {
        // Calculate the stress using run-time selectable mechanical law
        correctStress();
    }

    if (solvePressure())
    {
        // Copy x into the p field
        volScalarField& p = const_cast<volScalarField&>(this->p());
        scalarField& pI = p;
        foamPetscSnesHelper::ExtractFieldComponents<scalar>
        (
            x, pI, blockSize_ - 1
        );

        // Enforce the boundary conditions
        p.correctBoundaryConditions();

        // Replace the pressure component of stress.
        //
        // The projection, not the declared split. This model has not had the
        // work nonLinGeomTotalLagTotalDispSolid had: it asks the framework
        // for a total stress and takes dev() of it, which is right only where
        // what remains is trace free. That holds for an isotropic
        // hyperelastic law and fails for anything else - an active tension
        // along a fibre direction, say, whose spherical part the projection
        // discards and the pressure does not restore. The combination is
        // refused where the residual is formed - not at construction, as
        // an earlier version of this comment said - rather than solved
        // approximately; see
        // DESIGN-state-io.md section 26
        sigma() = dev(sigma()) - p*I;

        // Calculate the pressure gradient
        const volVectorField gradp(fvc::grad(p));

        // Re-calculate the pressure stabilisation parameter
        updatePressureStabilisation(p, gradp);

        // Dimensional consistency factor
        const dimensionedScalar one
        (
            "one", dimensionSet(-2, 4, 4, 0, 0, 0, 0), 1.0
        );

        // Compute the positive face-interpolated reciprocal of the approximate
        // momentum equation diagonal. This is the solid analogue of rAUf in
        // pressure-velocity coupling and has units of [Pa].
        updateRAUf(impKf_, DD, "laplacian(DDD,DD)");

        // Calculate pressure equation residual
        scalarField pressureResidual
        (
          - p*rKappa()
          + pressureStabilisation().cellScalar(&rAUf(), true)*one
          - 0.5*(pow(J_, 2.0) - 1.0)/J_
        );

        // Make residual extensive
        pressureResidual *= mesh().V();

        // Copy the pressureResidual into the f field as the final equation
        foamPetscSnesHelper::InsertFieldComponents<scalar>
        (
            pressureResidual, f, blockSize_ - 1
        );
    }

    // Enforce the boundary conditions again, now that gradDD, relFinv and sigma
    // have been updated from x, so that conditions that build their boundary
    // value from the stress (tractionBoundarySnGrad), such as
    // fixedDisplacementZeroShear, do not use the stress of the previous
    // residual evaluation
    DD.correctBoundaryConditions();

    // Unit normal vectors at the faces
    const surfaceVectorField n(mesh().Sf()/mesh().magSf());
    const surfaceVectorField SfCurrent
    (
        fvc::interpolate(relJ_*relFinv_.T()) & mesh().Sf()
    );
    const surfaceScalarField magSfCurrent(mag(SfCurrent));
    const surfaceVectorField nCurrent(SfCurrent/magSfCurrent);

    // Traction vectors at the faces
    //surfaceVectorField traction(n & fvc::interpolate(sigma()));
    surfaceVectorField traction(nCurrent & fvc::interpolate(sigma()));

    if (highOrderResidual())
    {
        // Replace the Cauchy traction (force per unit deformed area) with the
        // relative nominal traction (force per unit area in the configuration
        // at the start of the time step, i.e. the current mesh), calculated by
        // integrating the first Piola-Kirchhoff stress over the face
        // quadrature points
        // Note: gradDQuad() holds the displacement increment gradient, so the
        // deformation gradient assembled within surfaceIntegrate is the
        // relative deformation gradient, as required here
        traction = hofvc::surfaceIntegrate(sigmaQuad(), gradDQuad(), mesh());
    }

    // Add stabilisation to the traction
    // We add this before enforcing the traction condition as the stabilisation
    // is set to zero on traction boundaries
    // Note: in the high-order case, the stabilisation is referred to the
    // configuration at the start of the time step; it vanishes on convergence,
    // so this does not change the converged answer
    updateMomentumStabilisation(DD, gradDD());
    addMomentumStabilisation(traction);

    // Calculate the force at the faces
    surfaceVectorField force
    (
        highOrderResidual()
      ? mesh().magSf()*traction
      : magSfCurrent*traction
    );

    // Enforce traction boundary conditions
    enforceTractionBoundaries(force, DD, nCurrent, magSfCurrent);

    // The residual vector is defined as
    // F = div(sigma) + rho*g
    //     - rho*d2dt2(D) - dampingCoeff*rho*ddt(D) + stabilisationTerm
    // where, here, we roll the stabilisationTerm into the div(sigma)
    vectorField residual(fvc::div(force));

    if (highOrderResidual())
    {
        // Inertia and damping: the cell averages of the reconstructed
        // acceleration and velocity (unchanged for cell-average unknowns).
        // The damping term is evaluated only if there is damping
        residual += rho()*(g() - hofvc::d2dt2(D()));

        if (dampingCoeff().value() > SMALL)
        {
            residual -= dampingCoeff()*rho()*hofvc::ddt(D());
        }
    }
    else
    {
        residual +=
            rho()
           *(
                g()
              - fvcD2dt2Compat(D())
              - dampingCoeff()*fvc::ddt(D())
            );
    }

    // Make residual extensive as fvc operators are intensive (per unit volume)
    residual *= mesh().V();

    // fvOptions are not currently applied by this solid model in either the
    // segregated or SNES path. If added, follow linGeomTotalDispSolid, where
    // "residual += V*(M & D)" for the fvOptions matrix M: note that
    // "residual -= M.source()" would give the explicit part only

    // Copy the residual into the f field
    foamPetscSnesHelper::InsertFieldComponents<vector>
    (
        residual,
        f,
        0,                          // Location of first DI component
        solidModel::twoD()
      ? makeList<label>({0,1})
      : makeList<label>({0,1,2})
    );

    return 0;
}


label nonLinGeomUpdatedLagSolid::formJacobian
(
    Mat jac,
    const Vec x
)
{
    // Copy x into the DD field
    volVectorField& DD = const_cast<volVectorField&>(this->DD());
    vectorField& DDI = DD;
    foamPetscSnesHelper::ExtractFieldComponents<vector>
    (
        x,
        DDI,
        0,                          // Location of first DDI component
        solidModel::twoD()
      ? makeList<label>({0,1})
      : makeList<label>({0,1,2})
    );

    // Enforce the boundary conditions
    DD.correctBoundaryConditions();

    if (solvePressure())
    {
        // Copy x into the p field
        volScalarField& p = const_cast<volScalarField&>(this->p());
        scalarField& pI = p;
        foamPetscSnesHelper::ExtractFieldComponents<scalar>
        (
            x, pI, blockSize_ - 1
        );

        // Enforce the boundary conditions
        p.correctBoundaryConditions();

        {
            // Dimensional consistency factor
            const dimensionedScalar one
            (
                "one", dimensionSet(-2, 4, 4, 0, 0, 0, 0), 1.0
            );

            // Compute the positive face-interpolated reciprocal of the
            // approximate momentum equation diagonal (solid analogue of
            // rAUf), [Pa]
            updateRAUf(impKf_, DD, "laplacian(DDD,DD)");

            fvScalarMatrix approxPressureJ
            (
              - fvm::Sp(rKappa(), p)
              + one*pressureStabilisation().scalarJacobian(p, &rAUf())
            );

            // Insert the pressure equation
            foamPetscSnesHelper::InsertFvMatrixIntoPETScMatrix<scalar>
            (
                approxPressureJ, jac, blockSize_ - 1, blockSize_ - 1, 1
            );
        }

        // Insert DD-in-p equation coeffs coming from tr(grad(DD)) == div(DD)
        foamPetscSnesHelper::InsertFvmDivUIntoPETScMatrix
        (
            p,
            DD,
            jac,
            blockSize_ - 1,            // row offset
            0,                         // column offset
            solidModel::twoD() ? 2 : 3 // number of scalar components of DD
        );

        // Insert p-in-DD term
        foamPetscSnesHelper::InsertFvmGradIntoPETScMatrix
        (
            p,
            jac,
            0,                         // row offset
            blockSize_ - 1,            // column offset
            solidModel::twoD() ? 2 : 3 // number of scalar equations to insert
        );
    }

    if (highOrderJacobian())
    {
        // Note: unlike the fallback fvVectorMatrix approxJ path below, we do
        // not currently apply matrix under-relaxation to the high-order
        // Jacobian assembled directly into PETSc. If this becomes important
        // for robustness, an equivalent relaxation step may need to be added.
        // This K is combined with impK_ to recover a shear modulus, so it
        // must come from the framework too
        tmp<volScalarField> tK
        (
            new volScalarField(mechanicalManager().kappa())
        );
        const volScalarField& K = tK();

        tmp<volScalarField> tMu = (impK_ - K)*(3.0/4.0);
        const volScalarField& mu = tMu();

        tmp<volScalarField> tLambda = impK_ - 2.0*mu;
        const volScalarField& lambda = tLambda();

        const leastSquaresScheme& reconstruction =
            displacementLeastSquares();

        hofvm::laplacianIntoPETScMatrix
        (
            jac,
            *this,
            reconstruction,
            DD,
            mu
        );

        hofvm::laplacianTransposeIntoPETScMatrix
        (
            jac,
            *this,
            reconstruction,
            DD,
            mu
        );

        hofvm::laplacianTraceIntoPETScMatrix
        (
            jac,
            *this,
            reconstruction,
            DD,
            lambda
        );

        if (momentumStabilisation().supportsHighOrderResidual())
        {
            hofvm::insertAlphaStabIntoPETScMatrix
            (
                jac,
                *this,
                reconstruction,
                DD,
                impKf_,
                momentumStabilisation().scaleFactor()
            );
        }

        // The residual holds the cell averages of the inertia and damping
        // terms. Their coupling to the stencil cells
        // (hofvm::cellAverageIntoPETScMatrix) is not added to this matrix,
        // as it is in the total Lagrangian and linear geometry models: it
        // has not been verified for the updated Lagrangian model. This
        // affects only the convergence rate of the linear solver
        fvVectorMatrix transientJ
        (
          - rho()*hofvm::d2dt2(DD)
        );

        if (dampingCoeff().value() > SMALL)
        {
            transientJ -= dampingCoeff()*rho()*fvmDdtVectorCompat(DD);
        }

        foamPetscSnesHelper::InsertFvMatrixIntoPETScMatrix
        (
            transientJ, jac, 0, 0, solidModel::twoD() ? 2 : 3
        );
    }
    else
    {
        // Calculate a segregated approximation of the Jacobian
        fvVectorMatrix approxJ
        (
            momentumStabilisation().vectorJacobian(DD, &impKf_)
          - rho()*fvm::d2dt2(DD)
        );

        if (dampingCoeff().value() > SMALL)
        {
            approxJ -= dampingCoeff()*rho()*fvm::ddt(DD);
        }

        // Optional: under-relaxation of the linear system
        approxJ.relax();

        // Convert fvMatrix matrix to PETSc matrix
        foamPetscSnesHelper::InsertFvMatrixIntoPETScMatrix
        (
            approxJ, jac, 0, 0, solidModel::twoD() ? 2 : 3
        );
    }

    return 0;
}


#endif // USE_PETSC

tmp<vectorField> nonLinGeomUpdatedLagSolid::tractionBoundarySnGrad
(
    const vectorField& traction,
    const scalarField& pressure,
    const fvPatch& patch
) const
{
    // Patch index
    const label patchID = patch.index();

    // Patch implicit stiffness field
    const scalarField& impK = impK_.boundaryField()[patchID];

    // Patch reciprocal implicit stiffness field
    const scalarField& rImpK = rImpK_.boundaryField()[patchID];

    // Patch gradient
    const tensorField& pGradDD = gradDD().boundaryField()[patchID];

    // Patch Cauchy stress
    const symmTensorField& pSigma = sigma().boundaryField()[patchID];

    // Patch relative deformation gradient inverse
    const tensorField& relFinv = relFinv_.boundaryField()[patchID];

    // Patch unit normals (updated configuration)
    const vectorField n(patch.nf());

    // Patch unit normals (deformed configuration)
    vectorField nCurrent(relFinv.T() & n);
    nCurrent /= mag(nCurrent);

    // Testing: let us instead calculate the deformed normals by interpolating
    // displacements to the points and calculating the normals on the deformed
    // patch; as this is how we will actually move the mesh, it will be more
    // consistent.
    // This, however, begs the question: is the cell-centred deformation
    // gradient field 'F' consistent with our point displacement field?"
    // i.e. we can calculate the deformed cell volumes two ways (at least):
    //     1. V = J*Vold
    //     2. Move the mesh with pointD and then directly calculate V
    // The answers from 1. and 2. are only approximately equal: this causes a
    // slight inconsistency. The equalavent can be said for the deformed face
    // areas.
    // In Maneeratana, the mesh is never moved, instead method 1. is used for
    // the deformed volumes and areas.

    // standAlonePatch deformedPatch =
    //     standAlonePatch
    //     (
    //         mesh().boundaryMesh()[patchID].localFaces(),
    //         mesh().boundaryMesh()[patchID].localPoints()
    //     );

    // // Calculate the deformed points
    // const pointField deformedPoints =
    //     volToPoint().interpolate
    //     (
    //         mesh().boundaryMesh()[patchID],
    //         DD_
    //     )
    //   + mesh().boundaryMesh()[patchID].localPoints();

    // // Move the standAlonePatch points
    // const_cast<pointField&>(deformedPatch.points()) = deformedPoints;

    // // Patch unit normals (deformed configuration)
    // const vectorField& nCurrent = deformedPatch.faceNormals();

    // Return patch snGrad
    return tmp<vectorField>
    (
        new vectorField
        (
            (
                (traction - nCurrent*pressure)
              - (nCurrent & pSigma)
              + impK*(n & pGradDD)
            )*rImpK
        )
    );
}


void nonLinGeomUpdatedLagSolid::addMomentumStabilisation
(
    surfaceVectorField& traction
) const
{
    if (accumulatedStabPtr_.valid())
    {
        traction += accumulatedStabPtr_->traction
        (
            impKf_*momentumStabilisation().faceVector(), gradDD()
        );
    }
    else
    {
        traction += impKf_*momentumStabilisation().faceVector();
    }
}


void nonLinGeomUpdatedLagSolid::updateTotalFields()
{
    if (accumulatedStabPtr_.valid())
    {
        updateMomentumStabilisation(DD(), gradDD());
        accumulatedStabPtr_->endTimeStep
        (
            impKf_*momentumStabilisation().faceVector(), gradDD(), sigma()
        );
    }

    // Density
    rho_ = rho_.oldTime()/relJ_;

    if (highOrderResidual())
    {
        // Store the total deformation gradient at the face quadrature points:
        // it is the reference for the accumulation in the next time step
        storeQuadratureKinematicsOldTime();
    }

    // Move the mesh to the deformed configuration
#ifdef OPENFOAM_NOT_EXTEND
    const vectorField oldPoints = mesh().points();
#else
    const vectorField oldPoints = mesh().allPoints();
#endif
    moveMesh(oldPoints, pointDD());

    if (accumulatedStabPtr_.valid())
    {
        accumulatedStabPtr_->storeTraction();
    }

    if (highOrderResidual() || highOrderJacobian())
    {
        // The least-squares stencils, quadrature points and reconstruction
        // coefficients are all geometric, so they are re-calculated here on
        // the moved mesh
        //
        // This is the first solid model with a moving mesh to use the
        // high-order approach, so it is the first to face the choice between:
        //   1. building the stencils once on the initial mesh and re-using
        //      them, which is cheaper and keeps the Jacobian sparsity pattern
        //      fixed, but lets the stencils become progressively less
        //      appropriate as the mesh deforms; and
        //   2. re-calculating them after every mesh motion, as done here,
        //      which keeps the stencils consistent with the current mesh at
        //      the cost of rebuilding them each time step.
        //
        // Option 2 is used here because it is the conservative choice: the
        // stencil always matches the mesh it is used on. Note that for a rigid
        // motion the two options are equivalent, since the stencil is
        // distance-sorted and a rigid motion preserves all distances.
        //
        // The distinction is expected to matter more when this approach is
        // extended to fluids, where the mesh may deform far more than in a
        // typical solid case
        //
        // Note: FQuadOldPtr_ and gradDTotalQuadPtr_ are deliberately not
        // cleared, as the quadrature points move with the material
        clearLeastSquaresData();
    }

    // Roll over the constitutive state and the quadrature history
    solidModel::updateTotalFields();
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solidModels

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
