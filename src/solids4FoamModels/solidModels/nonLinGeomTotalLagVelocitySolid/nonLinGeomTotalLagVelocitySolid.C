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

#include "nonLinGeomTotalLagVelocitySolid.H"
#include "fvm.H"
#include "fvc.H"
#include "fvMatrices.H"
#include "addToRunTimeSelectionTable.H"
#include "solidTractionFvPatchVectorField.H"
#include "solidSpringDashpotFvPatchVectorField.H"
#include "fixedDisplacementFvPatchVectorField.H"
#include "fixedDisplacementZeroShearFvPatchVectorField.H"
#include "normalDisplacementZeroShearFvPatchVectorField.H"
#include "symmetryFvPatchFields.H"
#include "slipFvPatchFields.H"
#include "compatibilityFunctions.H"
#include "mechanicalConstitutiveLawManager.H"
#include "hofvc.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace solidModels
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(nonLinGeomTotalLagVelocitySolid, 0);
addToRunTimeSelectionTable
(
    solidModel, nonLinGeomTotalLagVelocitySolid, dictionary
);


// * * * * * * * * * * *  Private Member Functions * * * * * * * * * * * * * //

void nonLinGeomTotalLagVelocitySolid::correctStress()
{
    if (linearGeometryFormulation_)
    {
        mechanicalManager().updateStressSmallStrain
        (
            gradD(),
            gradD().oldTime(),
            mesh().time().deltaTValue(),
            sigma()
        );
    }
    else
    {
        mechanicalManager().updateStressFiniteStrain
        (
            F_,
            F_.oldTime(),
            Finv_,
            Finv_.oldTime(),
            J_,
            J_.oldTime(),
            mesh().time().deltaTValue(),
            sigma()
        );
    }
}


void nonLinGeomTotalLagVelocitySolid::correctStressQuad()
{
    // As in nonLinGeomTotalLagTotalDispSolid: the quadrature points carry
    // their own constitutive state, and the old-time gradient comes from
    // solidModel, which copies gradDQuad() at the end of each time step
    quadDeformationGradient(gradDQuad(), FQuadPtr_);
    quadInverseAndJacobian(FQuadPtr_(), FinvQuadPtr_, JQuadPtr_);

    quadDeformationGradient(gradDQuad0(), FQuad0Ptr_);
    quadInverseAndJacobian(FQuad0Ptr_(), FinvQuad0Ptr_, JQuad0Ptr_);

    mechanicalManager().updateStressFiniteStrain
    (
        mechanicalConstitutiveLawManager::compactLayout::faces,
        FQuadPtr_(),
        FQuad0Ptr_(),
        FinvQuadPtr_(),
        FinvQuad0Ptr_(),
        JQuadPtr_(),
        JQuad0Ptr_(),
        mesh().time().deltaTValue(),
        sigmaQuad()
    );
}


tmp<volVectorField>
nonLinGeomTotalLagVelocitySolid::DImplicitWithDBoundaries() const
{
    // A copy of D keeps its patch types, e.g. fixedDisplacement with its
    // prescribed displacement at the new time; only the cell values, which
    // are those of DImplicit_, are used elsewhere
    tmp<volVectorField> tDI
    (
        new volVectorField
        (
            IOobject
            (
                "DImplicitHighOrder",
                mesh().time().timeName(),
                mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            ),
            D()
        )
    );

#ifdef OPENFOAM_NOT_EXTEND
    tDI.ref().primitiveFieldRef() = DImplicit_.primitiveField();
#else
    tDI().internalField() = DImplicit_.internalField();
#endif

    return tDI;
}


tmp<surfaceVectorField> nonLinGeomTotalLagVelocitySolid::currentSf() const
{
    tmp<surfaceVectorField> tSfCurrent
    (
        new surfaceVectorField
        (
            "SfCurrent",
            fvc::interpolate(J_*Finv_.T()) & mesh().Sf()
        )
    );

    if (!highOrderResidual())
    {
        return tSfCurrent;
    }

    surfaceVectorField& SfCurrent = tmpRef(tSfCurrent);

    const surfaceVectorField& Sf = mesh().Sf();
    const vectorField normal(mesh().faceAreas()/mag(mesh().faceAreas()));
    auto& quadW = compactListListCRef
    (
        displacementLeastSquares().quadrature().faceQuadWeights()
    );
    auto& quadGradD = compactListListCRef(gradDQuad());

    // Only the boundary values are used, for the traction conditions
    forAll(SfCurrent.boundaryField(), patchI)
    {
        vectorField& SfCurrentPatch = boundaryFieldRef(SfCurrent)[patchI];

        forAll(SfCurrentPatch, faceI)
        {
            const label globalFaceID =
                mesh().boundaryMesh()[patchI].start() + faceI;

            if (!quadW[globalFaceID].size())
            {
                SfCurrentPatch[faceI] = Sf.boundaryField()[patchI][faceI];
                continue;
            }

            SfCurrentPatch[faceI] = vector::zero;

            forAll(quadW[globalFaceID], qpI)
            {
                const tensor F(I + quadGradD[globalFaceID][qpI].T());

                // The quadrature weights include the reference area, so
                // Nanson's relation is applied to the reference unit normal
                SfCurrentPatch[faceI] +=
                    quadW[globalFaceID][qpI]
                   *det(F)
                   *(inv(F).T() & normal[globalFaceID]);
            }
        }
    }

    return tSfCurrent;
}


template<class GeoField>
tmp<GeoField> nonLinGeomTotalLagVelocitySolid::readRestartField
(
    const word& name
) const
{
    if (!restart() || mesh().time().startTimeIndex() == 0)
    {
        return tmp<GeoField>();
    }

    IOobject io
    (
        name,
        mesh().time().timeName(),
        mesh(),
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    );

#ifdef OPENFOAM_NOT_EXTEND
    if (!io.typeHeaderOk<GeoField>(true))
#else
    if (!io.headerOk())
#endif
    {
        return tmp<GeoField>();
    }

    Info<< "Reading " << name << " of the start time" << endl;

    return tmp<GeoField>(new GeoField(io, mesh()));
}


tmp<volScalarField> nonLinGeomTotalLagVelocitySolid::makeImpK() const
{
    // The implicit stiffness is frozen at the start of the run, at the
    // deformation of the start time. A restart would evaluate it at the
    // deformation of the restart time instead, so the values of the original
    // run are read, if they were written (with 'restart yes'), as in
    // nonLinGeomTotalLagTotalDispSolid
    {
        tmp<volScalarField> tImpK(readRestartField<volScalarField>("impK"));

        if (tImpK.valid())
        {
            return tImpK;
        }
    }

    const tangentRequest req = tangentRequest::scalar;

    if (linearGeometryFormulation_)
    {
        return lawImpK(mechanicalManager(), req);
    }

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

    // A tangent query at the current deformation gradient, which neither
    // writes a stress nor disturbs history; F_, Finv_ and J_ are declared
    // before impK_, so they are already built
    mechanicalManager().updateScalarTangentFiniteStrain
    (
        F_,
        F_.oldTime(),
        Finv_,
        Finv_.oldTime(),
        J_,
        J_.oldTime(),
        mesh().time().deltaTValue(),
        impK,
        req
    );

    return tImpK;
}


tmp<surfaceScalarField> nonLinGeomTotalLagVelocitySolid::makeImpKf() const
{
    // Frozen with impK (see makeImpK). On a restart of a solid that moves a
    // fluid mesh, the mesh read is the deformed mesh of the start time, so the
    // interpolation weights differ from those of the original run as well.
    // The name is that given by fvc::interpolate, which the scheme names of
    // the terms with impKf are formed from
    tmp<surfaceScalarField> tImpKf
    (
        readRestartField<surfaceScalarField>("interpolate(impK)")
    );

    if (tImpKf.valid())
    {
        // decomposePar of OpenFOAM.org and foam-extend takes every
        // surfaceScalarField for a flux and negates it on the processor faces
        // whose orientation it flips (OpenFOAM.com flips only oriented
        // fields). The implicit stiffness is positive, so its magnitude
        // restores the values of the original run after a change of
        // decomposition, on every fork
        surfaceScalarField& impKf = tmpRef(tImpKf);

        primitiveFieldRef(impKf) = mag(primitiveField(impKf));

        forAll(impKf.boundaryField(), patchI)
        {
            scalarField& pImpKf = boundaryFieldRef(impKf)[patchI];
            pImpKf = mag(pImpKf);
        }

        return tImpKf;
    }

    return fvc::interpolate(impK_);
}


void nonLinGeomTotalLagVelocitySolid::makeVelocityMomentumStabilisationCoeff()
{
    if (!velocityMomentumStabilisationCoeffPtr_.empty())
    {
        FatalErrorInFunction
            << "pointer already set!" << abort(FatalError);
    }

    surfaceScalarField cSqrtRho(sqrt(impKf_*fvc::interpolate(rho())));
#ifdef OPENFOAM_COM
    cSqrtRho.setOriented(false);
#endif

    velocityMomentumStabilisationCoeffPtr_.set
    (
        new surfaceScalarField
        (
            IOobject
            (
                "velocityMomentumStabilisationCoeff",
                runTime().timeName(),
                mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            cSqrtRho/mesh().deltaCoeffs()
        )
    );
#ifdef OPENFOAM_COM
    velocityMomentumStabilisationCoeffPtr_().setOriented(false);
#endif
}


const surfaceScalarField&
nonLinGeomTotalLagVelocitySolid::velocityMomentumStabilisationCoeff()
{
    if (velocityMomentumStabilisationCoeffPtr_.empty())
    {
        makeVelocityMomentumStabilisationCoeff();
    }

    return velocityMomentumStabilisationCoeffPtr_();
}


void nonLinGeomTotalLagVelocitySolid::enforceTractionBoundaries
(
    surfaceVectorField& force,
    const volVectorField& D,
    const surfaceVectorField& nCurrent,
    const surfaceScalarField& magSfCurrent
) const
{
    // Displacement at the new time for the high-order spring traction, made
    // once, for the first patch that needs it
    tmp<volVectorField> tDI;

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

            // The current traction and pressure (set by the boundary
            // condition or the FSI coupling) are applied at the new time, as
            // is the stress; the pressure follows the deformed normal
            const vectorField& trac = tracPatch.traction();
            const scalarField& pressure = tracPatch.pressure();
            const vectorField& nPatch = nCurrent.boundaryField()[patchI];
            const vectorField totalTraction(trac - nPatch*pressure);

            if (highOrderResidual())
            {
                // Integrate the traction over the face quadrature points, as
                // nonLinGeomTotalLagTotalDispSolid does. The quadrature values
                // hold the traction minus the pressure along the reference
                // normal, so the pressure is added back and applied, constant
                // over the face, along the deformed normal
                const bool useUndeformedArea = tracPatch.useUndeformedArea();

                // Face quadrature weights include the reference face area
                auto& faceQuadWeights = compactListListCRef
                (
                    displacementLeastSquares().quadrature().faceQuadWeights()
                );

                auto& faceGradD = compactListListCRef(gradDQuad());

                const vectorField nRef
                (
                    D.mesh().boundary()[patchI].Sf()
                   /D.mesh().boundary()[patchI].magSf()
                );

                const autoPtr<CompactListList<vector>> quadratureValues =
                    tracPatch.evaluateQuadrature();
                auto& tractionPressureQuad = compactListListCRef
                (
                    quadratureValues()
                );
                const scalarField& magSfRef =
                    D.mesh().boundary()[patchI].magSf();
                const scalarField& magSfCurrentPatch =
                    magSfCurrent.boundaryField()[patchI];
                const label start = D.mesh().boundaryMesh()[patchI].start();

                forAll(forceP, faceI)
                {
                    forceP[faceI] =
                       -pressure[faceI]*nPatch[faceI]
                       *(
                            useUndeformedArea
                          ? magSfRef[faceI]
                          : magSfCurrentPatch[faceI]
                        );

                    const label faceID = faceI + start;

                    forAll(faceQuadWeights[faceID], pointI)
                    {
                        const scalar weight = faceQuadWeights[faceID][pointI];
                        const vector traction =
                            tractionPressureQuad[faceI][pointI]
                          + nRef[faceI]*pressure[faceI];

                        if (useUndeformedArea)
                        {
                            forceP[faceI] += weight*traction;
                        }
                        else
                        {
                            const tensor F(I + faceGradD[faceID][pointI].T());
                            const vector areaMap(cof(F) & nRef[faceI]);

                            forceP[faceI] += weight*mag(areaMap)*traction;
                        }
                    }
                }
            }
            else if (tracPatch.useUndeformedArea())
            {
                forceP = totalTraction*D.mesh().boundary()[patchI].magSf();
            }
            else
            {
                forceP = totalTraction*magSfCurrent.boundaryField()[patchI];
            }
        }
        else if
        (
            isA<solidSpringDashpotFvPatchVectorField>
            (
                D.boundaryField()[patchI]
            )
        )
        {
            // As in nonLinGeomTotalLagTotalDispSolid, but with the
            // displacement at the new time given by the velocity, DImplicit,
            // as D holds a predicted value during the solve
            const solidSpringDashpotFvPatchVectorField& springPatch =
                refCast<const solidSpringDashpotFvPatchVectorField>
                (
                    D.boundaryField()[patchI]
                );
            const scalarField& magSfCurrentPatch =
                magSfCurrent.boundaryField()[patchI];
            const vectorField& nPatch = nCurrent.boundaryField()[patchI];

            if (highOrderResidual())
            {
                auto& faceQuadWeights = compactListListCRef
                (
                    displacementLeastSquares().quadrature().faceQuadWeights()
                );
                auto& faceGradD = compactListListCRef(gradDQuad());

                if (!tDI.valid())
                {
                    tDI = DImplicitWithDBoundaries();
                }

                autoPtr<CompactListList<vector>> springTractionPtr
                (
                    springPatch.springDashpotTractionQuadrature(tDI())
                );
                auto& springTraction =
                    compactListListCRef(springTractionPtr());

                const vectorField& addedTraction = springPatch.traction();
                const scalarField& pressure = springPatch.pressure();
                const vectorField nRef(mesh().boundary()[patchI].nf());
                const label start = mesh().boundaryMesh()[patchI].start();

                forAll(forceP, faceI)
                {
                    const label faceID = start + faceI;

                    forceP[faceI] =
                       -pressure[faceI]*nPatch[faceI]*magSfCurrentPatch[faceI];

                    forAll(faceQuadWeights[faceID], pointI)
                    {
                        const tensor F(I + faceGradD[faceID][pointI].T());
                        const vector areaMap(cof(F) & nRef[faceI]);

                        forceP[faceI] +=
                            faceQuadWeights[faceID][pointI]
                           *(
                                springTraction[faceI][pointI]
                              + mag(areaMap)*addedTraction[faceI]
                            );
                    }
                }
            }
            else
            {
                forceP =
                    magSfCurrentPatch
                   *springPatch.springDashpotTraction
                    (
                        DImplicit_.boundaryField()
                        [
                            patchI
                        ].patchInternalField()(),
                        nPatch,
                        D.mesh().boundary()[patchI].magSf()/magSfCurrentPatch
                    );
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
         || isA<symmetryFvPatchVectorField>
            (
                D.boundaryField()[patchI]
            )
         || isA<slipFvPatchVectorField>
            (
                D.boundaryField()[patchI]
            )
        )
        {
            const vectorField& nPatch = nCurrent.boundaryField()[patchI];

            // Set the shear traction to zero
            forceP = sqr(nPatch) & force.boundaryField()[patchI];
        }
    }
}


void nonLinGeomTotalLagVelocitySolid::backwardCoeffs
(
    scalar& coefft,
    scalar& coefft0,
    scalar& coefft00
) const
{
    // The first time-step of a run started from time index 0 has no old-old
    // level, so it is the Euler step. Every later time-step has one, including
    // the first time-step of a restart, which reads the old-time fields
    // written with 'restart yes'. The time index decides this on every fork,
    // as on OpenFOAM.com. The number of stored old-time levels of U cannot,
    // as the old-old level of U is created at construction (see the
    // constructor), and on OpenFOAM.org the backward ddt scheme itself creates
    // it on its first evaluation, so that it would switch to BDF2 with two
    // equal old levels within the first time-step
    if (runTime().timeIndex() < 2)
    {
        coefft = 1;
        coefft0 = 1;
        coefft00 = 0;
        return;
    }

    const scalar deltaT = runTime().deltaTValue();
    const scalar deltaT0 = runTime().deltaT0Value();

    coefft = 1 + deltaT/(deltaT + deltaT0);
    coefft00 = deltaT*deltaT/(deltaT0*(deltaT + deltaT0));
    coefft0 = coefft + coefft00;
}


dimensionedScalar
nonLinGeomTotalLagVelocitySolid::DImplicitVelocityCoeff() const
{
    // Time-step divided by the coefficient of the new time
    scalar coefft, coefft0, coefft00;
    backwardCoeffs(coefft, coefft0, coefft00);

    return runTime().deltaT()/coefft;
}


tmp<volVectorField> nonLinGeomTotalLagVelocitySolid::ddtU
(
    const volVectorField& U
) const
{
    // The backward scheme applied to the velocity, with the coefficients of
    // the displacement update, rather than fvc::ddt(U), whose start-up
    // differs between the forks (see backwardCoeffs)
    scalar coefft, coefft0, coefft00;
    backwardCoeffs(coefft, coefft0, coefft00);

    return tmp<volVectorField>
    (
        new volVectorField
        (
            "ddt(" + U.name() + ')',
            (
                coefft*U
              - coefft0*U.oldTime()
              + coefft00*U.oldTime().oldTime()
            )/runTime().deltaT()
        )
    );
}


void nonLinGeomTotalLagVelocitySolid::updateDImplicit
(
    const volVectorField& U
)
{
    // The backward scheme applied to the displacement,
    //     coefft*D - coefft0*D[n-1] + coefft00*D[n-2] = deltaT*U
    // with the coefficients of ddtU, so that DImplicit_ and ddtU are
    // consistent
    scalar coefft, coefft0, coefft00;
    backwardCoeffs(coefft, coefft0, coefft00);

    DImplicit_ =
        (
            runTime().deltaT()*U
          + coefft0*D().oldTime()
          - coefft00*D().oldTime().oldTime()
        )/coefft;

    // Impose the prescribed displacements, as D holds them at the new time
    forAll(D().boundaryField(), patchI)
    {
        if
        (
            isA<fixedValueFvPatchVectorField>
            (
                D().boundaryField()[patchI]
            )
        )
        {
            boundaryFieldRef(DImplicit_)[patchI] =
                D().boundaryField()[patchI];
        }
    }
}


bool nonLinGeomTotalLagVelocitySolid::evolveSnes()
{
#ifdef USE_PETSC
    Info<< "Solving the momentum equation for U using PETSc SNES" << endl;

    // Update D and U boundary conditions
    D().correctBoundaryConditions();
    U().correctBoundaryConditions();

    // Seed the SNES solution vector from the current velocity on every time
    // step, so that the initial velocity is not overwritten by a stale
    // solution vector
    foamPetscSnesHelper::InsertFieldComponents<vector>
    (
#ifdef OPENFOAM_NOT_EXTEND
        U().primitiveFieldRef(),
#else
        U().internalField(),
#endif
        foamPetscSnesHelper::solution(),
        0, // Location of first component
        solidModel::twoD()
      ? makeList<label>({0, 1})
      : makeList<label>({0, 1, 2})
    );

    // Solve the nonlinear system and check the convergence
    foamPetscSnesHelper::solve();

    // Retrieve the solution
    // Map the PETSc solution to the U field
    vectorField& UI = U();
    foamPetscSnesHelper::ExtractFieldComponents<vector>
    (
        foamPetscSnesHelper::solution(),
        UI,
        0, // Location of first component
        solidModel::twoD()
      ? makeList<label>({0, 1})
      : makeList<label>({0, 1, 2})
    );

    U().correctBoundaryConditions();

    // Update the displacement from the converged velocity
    updateDisplacement();

#else

    FatalErrorInFunction
        << "To use PETSc with solids4foam, set the PETSC_DIR to point to your "
        << "PETSC installation directory and re-build solids4foam"
        << exit(FatalError);

#endif

    return true;
}


word nonLinGeomTotalLagVelocitySolid::modelTypeName()
{
    return typeName;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

nonLinGeomTotalLagVelocitySolid::nonLinGeomTotalLagVelocitySolid
(
    Time& runTime,
    const word& region
)
:
    nonLinGeomTotalLagVelocitySolid(modelTypeName(), runTime, region, false)
{
}


nonLinGeomTotalLagVelocitySolid::nonLinGeomTotalLagVelocitySolid
(
    const word& modelType,
    Time& runTime,
    const word& region,
    const bool linearGeometryFormulation
)
:
    solidModel(modelType, runTime, region),
    foamPetscSnesHelper
    (
        "U",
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
        bool(solutionAlg() == solutionAlgorithm::PETSC_SNES)
    ),
    linearGeometryFormulation_(linearGeometryFormulation),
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
    Finv_
    (
        IOobject
        (
            "Finv",
            runTime.timeName(),
            mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        inv(F_)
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
    impK_(makeImpK()),
    impKf_(makeImpKf()),
    rImpK_(1.0/impK_),
    predictor_(solidModelDict().lookupOrDefault<Switch>("predictor", false)),
    velocityBasedMomentumStabilisation_
    (
        solidModelDict().lookupOrDefault<Switch>
        (
            "velocityBasedMomentumStabilisation",
            false
        )
    ),
    tractionPatchSurfaceGradient_
    (
        solidModelDict().lookupOrDefault<Switch>
        (
            "tractionPatchSurfaceGradient",
            false
        )
    ),
    blockSize_(solidModel::twoD() ? 2 : 3),
    velocityMomentumStabilisationCoeffPtr_(),
    DImplicit_
    (
        IOobject
        (
            "DImplicit",
            runTime.timeName(),
            mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        mesh(),
        dimensionedVector("0", dimLength, vector::zero)
    ),
    useBoundaryFaceValuesDImplicit_
    (
        IOobject
        (
            "useBoundaryFaceValues_DImplicit",
            runTime.constant(),
            mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        boolList(mesh().boundary().size(), false)
    ),
    useBoundaryFaceValuesU_
    (
        IOobject
        (
            "useBoundaryFaceValues_U",
            runTime.constant(),
            mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        boolList(mesh().boundary().size(), false)
    )
{
    Info<< "linearGeometryFormulation = " << linearGeometryFormulation_ << nl
        << "predictor = " << predictor_ << nl
        << "velocityBasedMomentumStabilisation = "
        << velocityBasedMomentumStabilisation_ << nl
        << "tractionPatchSurfaceGradient = "
        << tractionPatchSurfaceGradient_ << endl;

    // The mixed velocity-pressure formulation is not implemented
    if (solvePressure())
    {
        FatalErrorIn(type() + "::" + type())
            << "solvePressure is not implemented for the " << type()
            << " solid model" << abort(FatalError);
    }

    // The momentum stabilisation model dimensions depend on which field is
    // used to update it: DImplicit_ has dimensions [L], while U has [L/T].
    // (solidModel creates it with the dimensions of DImplicit_)
    if (velocityBasedMomentumStabilisation_)
    {
        resetMomentumStabilisation(dimless/dimTime);
    }

    DisRequired();

    // Ensure U is created (and possibly read), with its old-old time level,
    // which ddtU uses after the first time-step. With two old-time levels,
    // U_0 is written with U, so that a restart reads it back
    U().oldTime().oldTime();

    // The model applies the backward (BDF2) scheme itself (ddtU,
    // updateDImplicit), so the ddt(U) scheme must be backward, so that any
    // other evaluation of ddt(U), e.g. by a coupling, agrees with it
    const word ddtUScheme
    (
#ifdef OPENFOAM_NOT_EXTEND
        mesh().ddtScheme("ddt(" + U().name() + ')')
#else
        mesh().schemesDict().ddtScheme("ddt(" + U().name() + ')')
#endif
    );

    if (ddtUScheme != "backward")
    {
        FatalErrorIn(type() + "::" + type())
            << "The " << type() << " solid model integrates the displacement "
            << "with the backward (BDF2) scheme, so the ddt(" << U().name()
            << ") scheme must be backward, not " << ddtUScheme
            << abort(FatalError);
    }

    // A restart needs the old-time displacements of the start time, which
    // are only written with 'restart yes'; without them the first step
    // after the restart is wrong
    if (mesh().time().startTimeIndex() > 0 && !restart())
    {
        FatalErrorIn(type() + "::" + type())
            << "A restart of the " << type() << " solid model needs "
            << "'restart yes;' in solidProperties, so that the old-time "
            << "displacements are written and read" << abort(FatalError);
    }

    // The gradients of DImplicit and U use the same boundary faces as that of
    // D, which include constraint patches such as wedges, whose face values
    // carry the hoop strain
    const boolIOList& useBoundaryFaceValuesD =
        mesh().lookupObject<boolIOList>("useBoundaryFaceValues_D");
    forAll(useBoundaryFaceValuesDImplicit_, patchI)
    {
        useBoundaryFaceValuesDImplicit_[patchI] =
            useBoundaryFaceValuesD[patchI];
        useBoundaryFaceValuesU_[patchI] = useBoundaryFaceValuesD[patchI];
    }

    // Force all required old-time fields to be created
    fvm::d2dt2(D());

    // Store the old time stress
    sigma().storeOldTime();

    // It is important to call the stress calculation procedure during the
    // constructor to allow it to correctly initialise fields
    correctStress();

    if (predictor_)
    {
        // Each SNES solve starts from the velocity of the previous time-step
        WarningIn(type() + "::" + type())
            << "The predictor option has no effect for the " << type()
            << " solid model: the solution is not predicted" << endl;
    }

    // For consistent restarts, we will update the relative kinematic fields
    D().correctBoundaryConditions();
    if (restart())
    {
        DD() = D() - D().oldTime();
        gradD() = fvc::grad(D());
        if (tractionPatchSurfaceGradient_ && !linearGeometryFormulation_)
        {
            correctTractionPatchGradient(D(), gradD());
        }
        gradDD() = gradD() - gradD().oldTime();

        // The linear-geometry formulation keeps F = I, as in an
        // uninterrupted run (see updateDisplacement)
        if (!linearGeometryFormulation_)
        {
            F_ = I + gradD().T();
            Finv_ = inv(F_);
            J_ = det(F_);
        }

        gradD().storeOldTime();

        // The implicit stiffness is frozen at the start of the run: write it,
        // so that a restart uses that of the original run (see makeImpK)
        const_cast<volScalarField&>(impK_).writeOpt() = IOobject::AUTO_WRITE;
        const_cast<surfaceScalarField&>(impKf_).writeOpt() =
            IOobject::AUTO_WRITE;

        // The framework restores its own constitutive state through the
        // registered state fields, so there is nothing to tell it here
    }

    if (solutionAlg() == solutionAlgorithm::PETSC_SNES)
    {
        // The residual takes the gradients of D, of DImplicit and, with the
        // velocity-based stabilisation, of U (the high-order residual
        // computes that of DImplicit itself). Each has its own scheme entry,
        // and each must be leastSquaresS4f, which uses the boundary face
        // flags set above and keeps the stencils of a multi-material case
        // within each material
        DynamicList<word> gradFields;
        gradFields.append(D().name());
        if (!highOrderResidual())
        {
            gradFields.append(DImplicit_.name());
        }
        if (velocityBasedMomentumStabilisation_)
        {
            gradFields.append(U().name());
        }

        forAll(gradFields, fieldI)
        {
            const word gradName("grad(" + gradFields[fieldI] + ')');
            const word gradScheme
            (
#ifdef OPENFOAM_NOT_EXTEND
                mesh().gradScheme(gradName)
#else
                mesh().schemesDict().gradScheme(gradName)
#endif
            );

            if (gradScheme != "leastSquaresS4f")
            {
                FatalErrorIn(type() + "::" + type())
                    << "The `leastSquaresS4f` gradScheme should be used for "
                    << "`" << gradName << "` when using the "
                    << solidModel::solutionAlgorithmNames_
                       [
                           solidModel::solutionAlgorithm::PETSC_SNES
                       ]
                    << " solution algorithm, not `" << gradScheme << "`"
                    << abort(FatalError);
            }
        }

        enableTractionBoundaryExtrapolation(D());
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //


bool nonLinGeomTotalLagVelocitySolid::evolve()
{
    if (solutionAlg() == solutionAlgorithm::PETSC_SNES)
    {
        return evolveSnes();
    }
    else
    {
        FatalErrorIn("bool nonLinGeomTotalLagVelocitySolid::evolve()")
            << "The " << type() << " solid model only supports the "
            << solidModel::solutionAlgorithmNames_
               [
                   solidModel::solutionAlgorithm::PETSC_SNES
               ]
            << " solution algorithm; the selected algorithm is "
            << solidModel::solutionAlgorithmNames_[solutionAlg()] << nl
            << "Add 'solutionAlgorithm "
            << solidModel::solutionAlgorithmNames_
               [
                   solidModel::solutionAlgorithm::PETSC_SNES
               ]
            << ";' to the " << type() << "Coeffs dictionary."
            << abort(FatalError);
    }

    // Keep compiler happy
    return true;
}


void nonLinGeomTotalLagVelocitySolid::updateDisplacement()
{
    // Displacement at the new time from the converged velocity
    updateDImplicit(U());
    D() = volVectorField(D().name(), DImplicit_);
    D().correctBoundaryConditions();

    // Update the gradient of displacement and the stress
    if (highOrderResidual())
    {
        // High-order cell gradient, and the face quadrature gradient of the
        // converged displacement, which solidModel copies to gradDQuad0() at
        // the end of the time step
        gradD() = displacementLeastSquares().grad(D());
        gradQuad(D(), gradDQuad());
    }
    else
    {
        gradD() = fvc::grad(D());

        if (tractionPatchSurfaceGradient_ && !linearGeometryFormulation_)
        {
            correctTractionPatchGradient(D(), gradD());
        }
    }

    if (!linearGeometryFormulation_)
    {
        F_ = I + gradD().T();
        Finv_ = inv(F_);
        J_ = det(F_);
    }

    correctStress();

    // solidSpringDashpot builds its boundary value from the stress, so
    // evaluate it again with that of the converged displacement. The residual
    // does not use this value; the output and pointD do
    forAll(D().boundaryField(), patchI)
    {
        fvPatchVectorField& DP = boundaryFieldRef(D())[patchI];

        if (isA<solidSpringDashpotFvPatchVectorField>(DP))
        {
            DP.evaluate();
        }
    }

    // Increments of the time step, as in the displacement-based models
    DD() = D() - D().oldTime();
    gradDD() = gradD() - gradD().oldTime();

    // Interpolate the cell displacements to the vertices
    interpolatePointDisplacement(D(), gradD(), pointD());
    pointD().correctBoundaryConditions();
    pointDD() = pointD() - pointD().oldTime();
}


#ifdef USE_PETSC

label nonLinGeomTotalLagVelocitySolid::initialiseJacobian(Mat& jac)
{
    // Initialise based on compact stencil fvMesh
    return foamPetscSnesHelper::initialiseJacobian(jac, mesh(), blockSize_);
}


label nonLinGeomTotalLagVelocitySolid::initialiseSolution(Vec& x)
{
    // Initialise based on mesh.nCells()
    return foamPetscSnesHelper::initialiseSolution(x, mesh(), blockSize_);
}


label nonLinGeomTotalLagVelocitySolid::formResidual
(
    Vec f,
    const Vec x
)
{
    const fvMesh& mesh = this->mesh();

    // Copy x into the U field
    volVectorField& U = const_cast<volVectorField&>(this->U());
    vectorField& UI = U;
    foamPetscSnesHelper::ExtractFieldComponents<vector>
    (
        x,
        UI,
        0, // Location of first component
        solidModel::twoD()
      ? makeList<label>({0, 1})
      : makeList<label>({0, 1, 2})
    );

    // Enforce the boundary conditions
    U.correctBoundaryConditions();
    D().correctBoundaryConditions();

    // The stress is evaluated at the new time, with the displacement given by
    // the backward scheme applied to the velocity, consistent with ddt(U)
    updateDImplicit(U);

    if (highOrderResidual())
    {
        if (linearGeometryFormulation_)
        {
            FatalErrorInFunction
                << "The high-order residual is not implemented for "
                << "linearGeometryFormulation" << abort(FatalError);
        }

        // High-order (k-exact least squares) cell gradient, used for the
        // deformed normals and the stabilisation, and the gradient at the
        // face quadrature points, used for the stress
        const tmp<volVectorField> tDI(DImplicitWithDBoundaries());
        gradD() = displacementLeastSquares().grad(tDI());
        gradQuad(tDI(), gradDQuad());

        // Stress at the face quadrature points at the new time
        correctStressQuad();

        F_ = I + gradD().T();
        Finv_ = inv(F_);
        J_ = det(F_);
    }
    else
    {
        // Calculate the gradient of displacement at the new time
        gradD() = fvc::grad(DImplicit_);

        if (tractionPatchSurfaceGradient_ && !linearGeometryFormulation_)
        {
            // DImplicit_ has the values of D on the fixed-value patches
            correctTractionPatchGradient(DImplicit_, gradD());
        }
    }

    if (highOrderResidual())
    {
        // The stress was calculated at the face quadrature points above
    }
    else if (linearGeometryFormulation_)
    {
        // Small strain stress at the new time
        correctStress();
    }
    else
    {
        // Total deformation gradient at the new time
        F_ = I + gradD().T();

        // Inverse of the deformation gradient at the new time
        Finv_ = inv(F_);

        // Jacobian of the deformation gradient at the new time
        J_ = det(F_);

        // Calculate the stress at the new time using run-time selectable
        // mechanical law
        correctStress();
    }

    // Unit normal vectors at the faces
    const surfaceVectorField n(mesh.Sf()/mesh.magSf());

    // Force at the faces at the new time
    autoPtr<surfaceVectorField> forcePtr;

    if (linearGeometryFormulation_)
    {
        // Traction vectors at the faces
        surfaceVectorField traction(n & fvc::interpolate(sigma()));

        // Add stabilisation to the traction. It is added before the traction
        // condition is enforced, as the stabilisation is set to zero on
        // traction boundaries
        if (velocityBasedMomentumStabilisation_)
        {
            const volTensorField gradU("gradU", fvc::grad(U));
            updateMomentumStabilisation(U, gradU);
            traction +=
                velocityMomentumStabilisationCoeff()
               *momentumStabilisation().faceVector();
        }
        else
        {
            updateMomentumStabilisation(DImplicit_, gradD());
            traction += impKf_*momentumStabilisation().faceVector();
        }

        forcePtr.reset(new surfaceVectorField("force", mesh.magSf()*traction));

        // Enforce traction boundary conditions
        enforceTractionBoundaries(forcePtr(), D(), n, mesh.magSf());
    }
    else
    {
        // Calculate the deformed normals at the new time
        const tmp<surfaceVectorField> tSfNew(currentSf());
        const surfaceVectorField& SfNew = tSfNew();
        const surfaceScalarField magSfNew(mag(SfNew));
        const surfaceVectorField nNew(SfNew/magSfNew);

        // Traction vectors at the faces
        surfaceVectorField tractionNew(nNew & fvc::interpolate(sigma()));

        if (highOrderResidual())
        {
            // Nominal traction (force per unit undeformed area), from the
            // first Piola-Kirchhoff stress integrated over the face
            // quadrature points, as in nonLinGeomTotalLagTotalDispSolid
            tractionNew =
                hofvc::surfaceIntegrate(sigmaQuad(), gradDQuad(), mesh);
        }

        // Add stabilisation to the traction. It is added before the traction
        // condition is enforced, as the stabilisation is set to zero on
        // traction boundaries. The stabilisation is formed in the undeformed
        // configuration
        if (velocityBasedMomentumStabilisation_)
        {
            const volTensorField gradU("gradU", fvc::grad(U));
            updateMomentumStabilisation(U, gradU);
            tractionNew +=
                velocityMomentumStabilisationCoeff()
               *momentumStabilisation().faceVector();
        }
        else
        {
            updateMomentumStabilisation(DImplicit_, gradD());
            tractionNew += impKf_*momentumStabilisation().faceVector();
        }

        // The high-order traction is per unit undeformed area
        forcePtr.reset
        (
            new surfaceVectorField
            (
                "force",
                highOrderResidual()
              ? mesh.magSf()*tractionNew
              : magSfNew*tractionNew
            )
        );

        // Enforce traction boundary conditions
        enforceTractionBoundaries(forcePtr(), D(), nNew, magSfNew);
    }

    // The residual vector is defined as
    // F = div(sigma) + rho*g - rho*ddt(U) - dampingCoeff*rho*U
    // where the stabilisation term has been rolled into the div(sigma) term
    vectorField residual(fvc::div(forcePtr()));

    if (highOrderResidual())
    {
        // Inertia and damping: the cell averages of the reconstructed
        // acceleration and velocity (unchanged for cell-average unknowns).
        // The averaging weights are constant, so the average of ddtU(U)
        // equals the backward scheme applied to the cell averages of the
        // velocity. The damping term is evaluated only if there is damping
        const leastSquaresScheme& ls = displacementLeastSquares();

        residual += rho()*(g() - ls.cellAverageValues(ddtU(U)()));

        if (dampingCoeff().value() > SMALL)
        {
            residual -= dampingCoeff()*rho()*ls.cellAverageValues(U);
        }
    }
    else
    {
        residual += rho()*(g() - ddtU(U) - dampingCoeff()*U);
    }

    // Make residual extensive as fvc operators are intensive (per unit volume)
    residual *= mesh.V();

#ifdef OPENFOAM_COM
    // Add optional fvOptions, e.g. a manufactured-solution body force per
    // unit reference volume. They enter with the same sign as rho*g. The
    // fvOptions matrix M represents Su + Sp*U and "M & U" evaluates it per
    // unit volume (as in linGeomTotalDispSolid). The assembled Jacobian
    // omits it; with -snes_mf_operator the matrix-free Jacobian action
    // includes it
    if (fvOptions().optionList::size())
    {
        const tmp<fvVectorMatrix> tfvOptionsEqn
        (
            fvOptions()(rho(), const_cast<volVectorField&>(U))
        );
        residual += mesh.V().field()*(tfvOptionsEqn() & U)().primitiveField();
    }
#endif

    // Copy the residual into the f field
    foamPetscSnesHelper::InsertFieldComponents<vector>
    (
        residual,
        f,
        0, // Location of first component
        solidModel::twoD()
      ? makeList<label>({0, 1})
      : makeList<label>({0, 1, 2})
    );

    return 0;
}


label nonLinGeomTotalLagVelocitySolid::formJacobian
(
    Mat jac,
    const Vec x
)
{
    // Copy x into the U field
    volVectorField& U = const_cast<volVectorField&>(this->U());
    vectorField& UI = U;
    foamPetscSnesHelper::ExtractFieldComponents<vector>
    (
        x,
        UI,
        0, // Location of first component
        solidModel::twoD()
      ? makeList<label>({0, 1})
      : makeList<label>({0, 1, 2})
    );

    // Enforce the boundary conditions
    U.correctBoundaryConditions();

    // The stress is a function of DImplicit_, whose derivative with respect
    // to U is DImplicitVelocityCoeff() (2*deltaT/3 for a constant
    // time-step). Since we use laplacian(impK, D) as an approximation of
    // div(sigma), the implicit Laplacian becomes
    // laplacian(impK*DImplicitVelocityCoeff(), U). The derivative of ddtU
    // with respect to U is coefft/deltaT, whose reciprocal is
    // DImplicitVelocityCoeff()

    // Calculate a segregated approximation of the Jacobian
    fvVectorMatrix approxJ
    (
        fvm::laplacian
        (
            impKf_*DImplicitVelocityCoeff(), U, "laplacian(DU,U)"
        )
      - fvm::Sp(rho()/DImplicitVelocityCoeff(), U)
    );

    if (dampingCoeff().value() > SMALL)
    {
        // Implicit, so that the damping enters the Jacobian coefficients
        approxJ -= fvm::Sp(dampingCoeff()*rho(), U);
    }

    // solidSpringDashpot acts through the traction of the residual and not
    // through a boundary condition of U, so its stiffness is added here, with
    // the cell-to-face stiffness in series. Without it, the matrix of a body
    // that is held by springs only is close to singular when the inertia is
    // small. The mean of the three directions is used, as the matrix has one
    // diagonal coefficient for them
    forAll(D().boundaryField(), patchI)
    {
        if
        (
            isA<solidSpringDashpotFvPatchVectorField>
            (
                D().boundaryField()[patchI]
            )
        )
        {
            const solidSpringDashpotFvPatchVectorField& springPatch =
                refCast<const solidSpringDashpotFvPatchVectorField>
                (
                    D().boundaryField()[patchI]
                );
            const fvPatch& patch = springPatch.patch();
            const labelList& faceCells = patch.faceCells();
            const scalarField springCoeff
            (
                (tr(springPatch.valueFraction())/3.0)
               *impK_.boundaryField()[patchI]
               *patch.deltaCoeffs()*patch.magSf()
               *DImplicitVelocityCoeff().value()
            );

            forAll(springCoeff, faceI)
            {
                approxJ.diag()[faceCells[faceI]] -= springCoeff[faceI];
            }
        }
    }

    // Optional: under-relaxation of the linear system
    approxJ.relax();

    // Convert fvMatrix matrix to PETSc matrix
    foamPetscSnesHelper::InsertFvMatrixIntoPETScMatrix
    (
        approxJ, jac, 0, 0, solidModel::twoD() ? 2 : 3
    );

    return 0;
}

#endif // USE_PETSC


tmp<vectorField> nonLinGeomTotalLagVelocitySolid::tractionBoundarySnGrad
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
    const tensorField& pGradD = gradD().boundaryField()[patchID];

    // Patch Cauchy stress
    const symmTensorField& pSigma = sigma().boundaryField()[patchID];

    // Patch total deformation gradient inverse
    const tensorField& Finv = Finv_.boundaryField()[patchID];

    // Patch unit normals (initial configuration)
    const vectorField n(patch.nf());

    // Patch unit normals (deformed configuration)
    vectorField nCurrent(Finv.T() & n);
    nCurrent /= mag(nCurrent);

    // Return patch snGrad
    return tmp<vectorField>
    (
        new vectorField
        (
            (
                (traction - nCurrent*pressure)
              - (nCurrent & pSigma)
              + impK*(n & pGradD)
            )*rImpK
        )
    );
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solidModels

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
