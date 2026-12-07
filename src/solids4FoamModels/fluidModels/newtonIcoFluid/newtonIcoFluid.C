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

#include "newtonIcoFluid.H"
#include "addToRunTimeSelectionTable.H"
#include "fvc.H"
#include "fvm.H"
#include "findRefCell.H"
#include "compatibilityFunctions.H"
#include "hofvc.H"
#include "emptyFvPatchFields.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace fluidModels
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(newtonIcoFluid, 0);
addToRunTimeSelectionTable(fluidModel, newtonIcoFluid, dictionary);

// * * * * * * * * * * * * * * * Private Members * * * * * * * * * * * * * * //


void newtonIcoFluid::makeRAUf() const
{
    if (rAUfPtr_.valid())
    {
        FatalErrorInFunction
            << "Pointer already set!" << abort(FatalError);
    }

    rAUfPtr_.set
    (
        new surfaceScalarField
        (
            IOobject
            (
                "rAUf",
                runTime().timeName(),
                mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh(),
            dimensionedScalar("0", dimTime, 0.0)
        )
    );
}


const surfaceScalarField& newtonIcoFluid::rAUf() const
{
    if (rAUfPtr_.empty())
    {
        makeRAUf();
    }

    return autoPtrRef(rAUfPtr_);
}


surfaceScalarField& newtonIcoFluid::rAUf()
{
    if (rAUfPtr_.empty())
    {
        makeRAUf();
    }

    return autoPtrRef(rAUfPtr_);
}


template<class Type>
boolList newtonIcoFluid::fixedValuePatchMask
(
    const GeometricField<Type, fvPatchField, volMesh>& field
)
{
    // As in solidModel, the patches that fix the value are in the stencils
    boolList includePatchInStencils(field.boundaryField().size(), false);

    forAll(includePatchInStencils, patchI)
    {
        includePatchInStencils[patchI] =
            field.boundaryField()[patchI].fixesValue();
    }

    return includePatchInStencils;
}


const dictionary& newtonIcoFluid::highOrderCoeffs(const word& fieldRole) const
{
    if
    (
        !fluidProperties().found("highOrderCoeffs")
     || !fluidProperties().subDict("highOrderCoeffs").found(fieldRole)
    )
    {
        FatalErrorInFunction
            << "Expected 'highOrderCoeffs." << fieldRole << "' to be defined."
            << abort(FatalError);
    }

    return fluidProperties().subDict("highOrderCoeffs").subDict(fieldRole);
}


void newtonIcoFluid::highOrderFaceFluxes
(
    const volVectorField& U,
    const volScalarField& p,
    surfaceVectorField& traction,
    surfaceScalarField& flux
) const
{
    const fvMesh& mesh = U.mesh();
    const leastSquaresScheme& ULs = velocityLeastSquares();
    const leastSquaresScheme& pLs = pressureLeastSquares();

    // Quadrature points and weights are indexed by global face labels
    auto& faceQuadPoints =
        compactListListCRef(ULs.quadrature().faceQuadPoints());
    auto& faceQuadWeights =
        compactListListCRef(ULs.quadrature().faceQuadWeights());

    // Velocity gradient at the face quadrature points
    CompactListList<tensor> gradUQuad(faceQuadPoints.sizes());
    hofvc::fGrad(ULs, U, gradUQuad);

    // Kinematic viscosity at the faces
    const surfaceScalarField nuEfff(fvc::interpolate(turbulence_->nuEff()));

    // Kinematic stress at the face quadrature points
    CompactListList<symmTensor> sigmaQuad(faceQuadPoints.sizes());

    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();

    // Face area vectors of all faces, internal and boundary
    const vectorField& faceAreas = mesh.faceAreas();

    flux = dimensionedScalar("0", flux.dimensions(), 0.0);

    // Internal faces: the value is the average of the reconstructions from
    // the two sides of the face
    for (label faceI = 0; faceI < mesh.nInternalFaces(); ++faceI)
    {
        const vector n(faceAreas[faceI]/mag(faceAreas[faceI]));

        forAll(faceQuadPoints[faceI], qI)
        {
            const point& x = faceQuadPoints[faceI][qI];

            const scalar pq =
                0.5
               *(
                    pLs.valueAtPoint(p, own[faceI], x)
                  + pLs.valueAtPoint(p, nei[faceI], x)
                );

            const vector Uq =
                0.5
               *(
                    ULs.valueAtPoint(U, own[faceI], x)
                  + ULs.valueAtPoint(U, nei[faceI], x)
                );

            sigmaQuad[faceI][qI] =
                nuEfff[faceI]*twoSymm(gradUQuad[faceI][qI])
              - pq*symmTensor::I;

            flux[faceI] += faceQuadWeights[faceI][qI]*(Uq & n);
        }
    }

    // Boundary faces: the velocity and the pressure are the boundary
    // condition values on patches that fix them, and the owner reconstruction
    // elsewhere
    forAll(mesh.boundary(), patchI)
    {
        const fvPatch& patch = mesh.boundary()[patchI];

        if (patch.coupled())
        {
            FatalErrorInFunction
                << "Coupled patch " << patch.name() << " is not supported by "
                << "the high-order residual" << exit(FatalError);
        }

        autoPtr<CompactListList<vector>> patchUQuad;
        autoPtr<CompactListList<scalar>> patchPQuad;

        if (U.boundaryField()[patchI].fixesValue())
        {
            patchUQuad = ULs.patchFaceQuadValues(U, patchI);
        }

        if (p.boundaryField()[patchI].fixesValue())
        {
            patchPQuad = pLs.patchFaceQuadValues(p, patchI);
        }

        const labelUList& faceCells = patch.faceCells();
        scalarField& patchFlux = boundaryFieldRef(flux)[patchI];

        forAll(faceCells, i)
        {
            const label faceI = patch.patch().start() + i;
            const vector n(faceAreas[faceI]/mag(faceAreas[faceI]));

            forAll(faceQuadPoints[faceI], qI)
            {
                const point& x = faceQuadPoints[faceI][qI];

                const scalar pq =
                    patchPQuad.valid()
                  ? patchPQuad()[i][qI]
                  : pLs.valueAtPoint(p, faceCells[i], x);

                const vector Uq =
                    patchUQuad.valid()
                  ? patchUQuad()[i][qI]
                  : ULs.valueAtPoint(U, faceCells[i], x);

                sigmaQuad[faceI][qI] =
                    nuEfff.boundaryField()[patchI][i]
                   *twoSymm(gradUQuad[faceI][qI])
                  - pq*symmTensor::I;

                patchFlux[i] += faceQuadWeights[faceI][qI]*(Uq & n);
            }
        }
    }

    traction = hofvc::surfaceIntegrate(ULs, sigmaQuad, mesh, p.dimensions());
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

newtonIcoFluid::newtonIcoFluid
(
    Time& runTime,
    const word& region
)
:
    fluidModel(typeName, runTime, region),
    foamPetscSnesHelper
    (
        "Up",
        fileName
        (
            fluidProperties().lookupOrDefault<fileName>
            (
                "optionsFile", "petscOptions"
            )
        ),
        mesh(),
        solutionLocation::CELLS,
        fluidProperties().lookupOrDefault<Switch>("stopOnPetscError", true),
        true
    ),
    Uf_(),
    rAUfPtr_(),
    pRefCell_(-1),
    pRefValue_(0.0),
    laminarTransport_(U(), phi()),
    turbulence_
    (
#ifdef OPENFOAM_ORG
        incompressible::momentumTransportModel::New
#else
        incompressible::turbulenceModel::New
#endif
        (
            U(), phi(), laminarTransport_
        )
    ),
    rho_(laminarTransport_.lookup("rho")),
    momentumStabilisationPtr_(),
    pressureStabilisationPtr_(),
    blockSize_(fluidModel::twoD() ? 3 : 4),
    convection_(fluidProperties().lookupOrDefault<Switch>("convection", true)),
    highOrderResidual_(false),
    momentumSourcePtr_(),
    tsLogPtr_()
{
    setRefCell(p(), fluidProperties(), pRefCell_, pRefValue_);
    //mesh().setFluxRequired(p().name());

    dictionary defaultMomentumStabSubDict;
    defaultMomentumStabSubDict.add("type", "diffStencilLaplacian");
    defaultMomentumStabSubDict.add("scaleFactor", 0.0);

    dictionary defaultPressureStabSubDict;
    defaultPressureStabSubDict.add("type", "RhieChow");
    defaultPressureStabSubDict.add("scaleFactor", 1.0);

    if (!fluidProperties().found("stabilisation"))
    {
        dictionary stabDict;
        stabDict.add("momentum", defaultMomentumStabSubDict);
        stabDict.add("pressure", defaultPressureStabSubDict);
        fluidProperties().add("stabilisation", stabDict);
    }

    dictionary& stabDict = fluidProperties().subDict("stabilisation");

    if
    (
        (stabDict.found("type") || stabDict.found("scaleFactor"))
     && !stabDict.found("pressure")
    )
    {
        Info<< "Using legacy fluid stabilisation format as pressure "
            << "stabilisation" << endl;

        dictionary legacyPressureStabSubDict;

        if (stabDict.found("type"))
        {
            legacyPressureStabSubDict.add
            (
                "type",
                word(stabDict.lookup("type"))
            );
        }
        else
        {
            legacyPressureStabSubDict.add("type", word("RhieChow"));
        }

        if (stabDict.found("scaleFactor"))
        {
            legacyPressureStabSubDict.add
            (
                "scaleFactor",
                readScalar(stabDict.lookup("scaleFactor"))
            );
        }
        else
        {
            legacyPressureStabSubDict.add("scaleFactor", 1.0);
        }

        if (stabDict.found("omega"))
        {
            legacyPressureStabSubDict.add
            (
                "omega",
                dimensionedScalar(stabDict.lookup("omega"))
            );
        }

        if (stabDict.found("innerScaleFactor"))
        {
            legacyPressureStabSubDict.add
            (
                "innerScaleFactor",
                dimensionedScalar(stabDict.lookup("innerScaleFactor"))
            );
        }

        if (stabDict.found("outerScaleFactor"))
        {
            legacyPressureStabSubDict.add
            (
                "outerScaleFactor",
                dimensionedScalar(stabDict.lookup("outerScaleFactor"))
            );
        }

        stabDict.add("pressure", legacyPressureStabSubDict);
    }

    if (!stabDict.found("momentum"))
    {
        stabDict.add("momentum", defaultMomentumStabSubDict);
    }

    if (!stabDict.found("pressure"))
    {
        stabDict.add("pressure", defaultPressureStabSubDict);
    }

    momentumStabilisationPtr_ =
        stabilisationModel::New
        (
            mesh(),
            stabDict.subDict("momentum"),
            dimVelocity/dimLength
        );

    pressureStabilisationPtr_ =
        stabilisationModel::New
        (
            mesh(),
            stabDict.subDict("pressure"),
            p().dimensions()/dimLength
        );

    if (fluidProperties().found("highOrderCoeffs"))
    {
        highOrderResidual_ =
            fluidProperties().subDict("highOrderCoeffs").lookupOrDefault<Switch>
            (
                "highOrderResidual", false
            );
    }

    if (!convection_)
    {
        Info<< "    The convection term is not included: solving the "
            << "unsteady Stokes equations" << endl;
    }

    if (highOrderResidual_)
    {
        if (convection_)
        {
            FatalErrorInFunction
                << "The high-order residual does not include the convection "
                << "term yet. Set 'convection no' to solve the Stokes "
                << "equations" << exit(FatalError);
        }

        if (Pstream::parRun())
        {
            FatalErrorInFunction
                << "The high-order residual is only implemented in serial"
                << exit(FatalError);
        }

        if (!pressureStabilisation().supportsHighOrderResidual())
        {
            FatalErrorInFunction
                << "The high-order residual needs a pressure stabilisation "
                << "that supports it, e.g. alpha, but "
                << pressureStabilisation().type() << " was selected"
                << exit(FatalError);
        }

        leastSquaresScheme::checkMeshSupported(mesh());

        // Construct the schemes now, so that their settings are checked
        // before the first time step
        const leastSquaresScheme& ULs = velocityLeastSquares();
        const leastSquaresScheme& pLs = pressureLeastSquares();

        // The boundary fluxes take the pressure quadrature values at the
        // velocity quadrature points
        if (ULs.quadrature().faceOrder() != pLs.quadrature().faceOrder())
        {
            FatalErrorInFunction
                << "The velocity and pressure schemes must use the same face "
                << "quadrature, i.e. the same polynomialOrder, but have "
                << "polynomialOrder " << ULs.polynomialOrder() << " and "
                << pLs.polynomialOrder() << exit(FatalError);
        }

        // Where the velocity is not fixed, the boundary fluxes take the
        // velocity and its gradient from the owner reconstruction, so the
        // condition, e.g. a zero gradient or the normal constraint of a
        // symmetry, wedge or slip condition, would not be applied
        forAll(U().boundaryField(), patchI)
        {
            const fvPatchVectorField& pU = U().boundaryField()[patchI];

            if (!pU.fixesValue() && !isA<emptyFvPatchVectorField>(pU))
            {
                FatalErrorInFunction
                    << "The high-order residual needs a velocity condition "
                    << "that fixes the value, but patch " << pU.patch().name()
                    << " has " << pU.type() << exit(FatalError);
            }
        }

        Info<< "    Using the high-order residual" << endl;
    }

    // Optional momentum source per unit mass, e.g. for a manufactured
    // solution. newtonIcoFluid does not use fvOptions, so the source is read
    // as a field (m/s^2) whose cell values are the cell averages of the source
    {
        // The field is written with the other fields, so that a restart from
        // a later time reads it back
        IOobject sourceIO
        (
            "momentumSource",
            runTime.timeName(),
            mesh(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        );

#ifdef OPENFOAM_NOT_EXTEND
        if (sourceIO.typeHeaderOk<volVectorField>(true))
#else
        if (sourceIO.headerOk())
#endif
        {
            Info<< "    Reading momentumSource" << endl;
            momentumSourcePtr_.reset(new volVectorField(sourceIO, mesh()));

            if (momentumSourcePtr_().dimensions() != dimVelocity/dimTime)
            {
                FatalErrorInFunction
                    << "momentumSource is a body force per unit mass and must "
                    << "have the dimensions " << dimVelocity/dimTime
                    << ", not " << momentumSourcePtr_().dimensions()
                    << exit(FatalError);
            }
        }
    }

#ifdef OPENFOAM_NOT_EXTEND
    turbulence_->validate();
#endif

    U().oldTime().oldTime();

    // if (mesh().dynamic())
    // {
    //     Info<< "Constructing face velocity Uf\n" << endl;

        // Uf_.reset
        // (
        //     new surfaceVectorField
        //     (
        //         IOobject
        //         (
        //             "Uf",
        //             runTime.timeName(),
        //             mesh(),
        //             IOobject::READ_IF_PRESENT,
        //             IOobject::AUTO_WRITE
        //         ),
        //         fvc::interpolate(U())
        //     )
        // );

        // Uf_().oldTime();

        // if
        // (
        //     word(mesh().ddtScheme("ddt(" + U().name() +')'))
        //  == fv::backwardDdtScheme<vector>::typeName
        // )
        // {
        //     Uf_().oldTime().oldTime();
        // }
    // }

    const fvMesh& mesh = this->mesh();
    const surfaceScalarField& phi = this->phi();
    #include "CourantNo.H"
}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

const leastSquaresScheme& newtonIcoFluid::velocityLeastSquares() const
{
    return leastSquaresReconstruction::New(mesh()).scheme
    (
        "velocity",
        fixedValuePatchMask(U()),
        highOrderCoeffs("velocity")
    );
}


const leastSquaresScheme& newtonIcoFluid::pressureLeastSquares() const
{
    return leastSquaresReconstruction::New(mesh()).scheme
    (
        "pressure",
        fixedValuePatchMask(p()),
        highOrderCoeffs("pressure")
    );
}


tmp<vectorField> newtonIcoFluid::patchViscousForce(const label patchID) const
{
    tmp<vectorField> tvF
    (
        new vectorField(mesh().boundary()[patchID].size(), vector::zero)
    );

    // Named normal: a tmp normal field would be reused as the storage of
    // the inner product, which aliases an input of the loop and gives
    // wrong results with some -O3 builds (see the 3dTube verification)
    const vectorField nf(mesh().boundary()[patchID].nf());

    tmpRef(tvF) = rho_.value()
       *(
            nf
#ifdef OPENFOAM_ORG
          & (-turbulence_->devTau()().boundaryField()[patchID])
#else
          & (-turbulence_->devReff()().boundaryField()[patchID])
#endif
        );

    return tvF;
}


tmp<scalarField> newtonIcoFluid::patchPressureForce(const label patchID) const
{
    tmp<scalarField> tpF
    (
        new scalarField(mesh().boundary()[patchID].size(), 0)
    );

    tmpRef(tpF) = rho_.value()*p().boundaryField()[patchID];

    return tpF;
}


tmp<vectorField> newtonIcoFluid::patchViscousForce
(
    const label patchID, const solidModel& motion
) const
{
    tmp<vectorField> tvF
    (
        new vectorField(mesh().boundary()[patchID].size(), vector::zero)
    );

    const tensorField Fm(I + motion.gradD().T());
    const scalarField Jm(det(Fm));
    const tensorField invFm(inv(Fm));
    const scalarField nuEff(turbulence_->nuEff()().boundaryField()[patchID]);
    const vectorField& Sf = mesh().boundary()[patchID].Sf();
    const vectorField deformedSf(Jm*invFm.T() & Sf);
    const vectorField deformedNf(deformedSf/mag(deformedSf));
    const tensorField& gradU = this->gradU().boundaryField()[patchID];

    // Named intermediates: a reused tmp would alias an input of the inner
    // products (see pimpleFluid::patchViscousForce)
    const tensorField nuInvFmT(nuEff*invFm.T());
    const tensorField stress(nuInvFmT & gradU);
    const vectorField rhoNf(rho_.value()*deformedNf);
    tmpRef(tvF) = rhoNf & stress;

    // Deformed mesh
    // tmpRef(tvF) = rho_.value()
    //    *(
    //         mesh().boundary()[patchID].nf()
    //       & (-turbulence_->devReff()().boundaryField()[patchID])
    //     );

    return tvF;
}


void newtonIcoFluid::setDeltaT(Time& runTime)
{
#ifdef USE_PETSC
    if
    (
        runTime.controlDict().lookupOrDefault("adjustTimeStep", false)
     && foamPetscSnesHelper::snesHasRun()
    )
    {
        const scalar maxDeltaT =
            readScalar(runTime.controlDict().lookup("maxDeltaT"));
        const scalar minDeltaT =
            readScalar(runTime.controlDict().lookup("minDeltaT"));

        const int minTargetNIter =
            runTime.controlDict().lookupOrDefault<int>("minTargetNIter", 3);
        const int maxTargetNIter =
            runTime.controlDict().lookupOrDefault<int>("maxTargetNIter", 6);

        const Switch enableTimeStepLog =
            runTime.controlDict().lookupOrDefault
            (
                "logTimeStepAdjustments",
                true
            );

        PetscInt numIter;
        SNESGetIterationNumber(foamPetscSnesHelper::snes(), &numIter);

        SNESConvergedReason reason;
        SNESGetConvergedReason(foamPetscSnesHelper::snes(), &reason);

        const scalar currentDeltaT = runTime.deltaTValue();
        scalar newDeltaT = currentDeltaT;

        // if (reason == SNES_DIVERGED_FUNCTION_DOMAIN)
        if (reason < 0)
        {
            // SNES failed to converge
            newDeltaT = max(0.25*currentDeltaT, minDeltaT);
            Info<< nl << "SNES failed to converge: "
                << "reducing timestep to " << newDeltaT << endl;
        }
        else
        {
            // Guard against zero
            if (numIter <= 0)
            {
                numIter = 1;
            }

            scalar factor = 1.0;

            if (numIter > maxTargetNIter)
            {
                factor = max(0.5, 0.9*scalar(maxTargetNIter)/numIter);
            }
            else if (numIter < minTargetNIter)
            {
                factor = min(1.5, 1.1*scalar(maxTargetNIter)/numIter);
            }

            newDeltaT = min(max(factor*currentDeltaT, minDeltaT), maxDeltaT);
        }

        Info<< "Nonlinear iterations = " << numIter << nl
            << "Old time step        = " << currentDeltaT << nl
            << "New time step        = " << newDeltaT << nl << endl;

        runTime.setDeltaT(newDeltaT);

        if (enableTimeStepLog)
        {
            if (tsLogPtr_.empty())
            {
                const fileName timeStepLogFile =
                    runTime.controlDict().lookupOrDefault<fileName>
                    (
                        "timeStepLogFile", "timeStepLog.dat"
                    );

                tsLogPtr_.set(new OFstream(timeStepLogFile));

                tsLogPtr_()
                    << "Time currentDeltaT newDeltaT numIter reason" << endl;
            }

            tsLogPtr_()
                << runTime.timeName() << " "
                << currentDeltaT << " "
                << newDeltaT << " "
                << numIter << " "
                << reason << endl;
        }
    }
#else
    if (runTime.controlDict().lookupOrDefault("adjustTimeStep", false))
    {
        static bool warned = false;

        if (!warned)
        {
            WarningInFunction
                << "Ignoring adjustTimeStep because PETSc support is not "
                << "enabled" << endl;

            warned = true;
        }
    }
#endif
}


bool newtonIcoFluid::evolve()
{
#ifdef USE_PETSC
    Info<< "Evolving fluid model: " << this->type() << endl;

    // Take references
    // const Time& runTime = fluidModel::runTime();
    dynamicFvMesh& mesh = this->mesh();
    volVectorField& U = this->U();
    volScalarField& p = this->p();
    surfaceScalarField& phi = this->phi();
    // autoPtr<surfaceVectorField>& Uf = Uf_;
    //scalar& cumulativeContErr = cumulativeContErr_;
    //const bool correctPhi = correctPhi_;
    //const bool checkMeshCourantNo = checkMeshCourantNo_;
    //const bool moveMeshOuterCorrectors = moveMeshOuterCorrectors_;

    // Update U boundary conditions
    U.correctBoundaryConditions();

    {
        const Time& runTime = mesh.time();
        #include "CourantNo.H"
    }

    // Solution predictor
    const Switch predictor
    (
        fluidProperties().lookupOrDefault<Switch>("predictor", false)
    );

    if (predictor && runTime().timeIndex() > 1) // && newTimeStep())
    {
        Info<< "Applying a linear predictor to velocity" << endl;
        //predict();
        // Applying a linear predictor to velocity
        U = 2.0*U.oldTime() - U.oldTime().oldTime();
        Info<< "Applying a linear predictor to velocity: done" << endl;

        // We could optionally apply a correction to this velocity field to
        // ensure it is divergence free, i.e. solve for potential and apply
        //  the correction

        // Access the raw solution data
        // const PetscScalar *xx;
        // VecGetArray(foamPetscSnesHelper::solution(), &xx);

        // Map the U field to the SNES solution vector
        foamPetscSnesHelper::InsertFieldComponents<vector>
        (
            U,
            foamPetscSnesHelper::solution(),
            blockSize_,
            fluidModel::twoD()
          ? makeList<label>({0,1})
          : makeList<label>({0,1,2})
        );

        // Restore the solution vector
        // VecRestoreArray(foamPetscSnesHelper::solution(), &xx);
    }

    // Update the mesh
#ifdef OPENFOAM_COM
    mesh.controlledUpdate();
#else
    mesh.update();
#endif

    // Update the flux
    phi = fvc::interpolate(U) & mesh.Sf();

    // If the mesh moved, update the flux and make it relative to the mesh
    // motion
    if (mesh.changing())
    {
        // Stop if the backward meshPhi would be inconsistent
        fluidModel::checkBackwardMeshPhi();

        // Make the flux relative to the mesh motion
        fvc::makeRelative(phi, U);
    }

    // Solve the nonlinear system and check the convergence
    Info<< "Solving the fluid for U and p" << endl;
    foamPetscSnesHelper::solve();

    // Access the raw solution data
    const PetscScalar *xx;
    VecGetArrayRead(foamPetscSnesHelper::solution(), &xx);

    // Retrieve the solution
    // Map the PETSc solution to the U field
    foamPetscSnesHelper::ExtractFieldComponents<vector>
    (
        xx,
        U,
        0, // Location of U
        blockSize_,
        fluidModel::twoD()
      ? makeList<label>({0,1})
      : makeList<label>({0,1,2})
    );

    U.correctBoundaryConditions();

    // Map the PETSc solution to the p field
    // p is located in the final component
    foamPetscSnesHelper::ExtractFieldComponents<scalar>
    (
        xx,
        p,
        blockSize_ - 1, // Location of p component
        blockSize_
    );

    p.correctBoundaryConditions();

    // Correct Uf if the mesh is moving
    //fvc::correctUf(Uf, U, phi);

    // Restore the solution vector
    VecRestoreArrayRead(foamPetscSnesHelper::solution(), &xx);

    // Update the flux
    //phi = mesh.Sf() & Uf();
    phi = mesh.Sf() & fvc::interpolate(U);

    if (mesh.changing())
    {
        // Enable: needed for inlet/outlet?
        // #include "correctPhi.esi.H"

        // Make the flux relative to the mesh motion
        fvc::makeRelative(phi, U);
    }

    // Correct transport and turbulence models once per call to evolve
    Info<< nl << "Correcting the transport model" << endl;
    laminarTransport_.correct();

    Info<< nl << "Correcting the turbulence model" << endl;
    turbulence_->correct();

#else

    FatalErrorInFunction
        << "To use PETSc with solids4foam, set the PETSC_DIR to point to your "
        << "PETSC installation directory and re-build solids4foam"
        << exit(FatalError);

#endif

    return 0;
}


void newtonIcoFluid::clearRAUf()
{
    rAUfPtr_.clear();
}


#ifdef USE_PETSC

label newtonIcoFluid::initialiseJacobian(Mat& jac)
{
    // Initialise based on compact stencil fvMesh
    return foamPetscSnesHelper::initialiseJacobian(jac, mesh(), blockSize_);
}


label newtonIcoFluid::initialiseSolution(Vec& x)
{
    // Initialise based on mesh.nCells()
    return foamPetscSnesHelper::initialiseSolution(x, mesh(), blockSize_);
}


label newtonIcoFluid::formResidual
(
    Vec f,         // Residual
    const Vec x    // Solution
)
{
    if (debug)
    {
        InfoInFunction
            << "start" << endl;
    }

    // Take references
    //const Time& runTime = fluidModel::runTime();
    dynamicFvMesh& mesh = this->mesh();
    volVectorField& U = const_cast<volVectorField&>(this->U());
    volScalarField& p = const_cast<volScalarField&>(this->p());
    surfaceScalarField& phi = const_cast<surfaceScalarField&>(this->phi());

    // phi is relative to the mesh motion, so dropping div(phi, U) on a moving
    // mesh would also drop the mesh motion flux
    if (!convection_ && mesh.moving())
    {
        FatalErrorInFunction
            << "'convection no' is only implemented for static meshes"
            << exit(FatalError);
    }

    // Copy x into the U field
    vectorField& UI = U;
    foamPetscSnesHelper::ExtractFieldComponents<vector>
    (
        x,
        UI,
        0, // Location of first UI component
        fluidModel::twoD()
      ? makeList<label>({0,1})
      : makeList<label>({0,1,2})
    );

    // Enforce the boundary conditions
    U.correctBoundaryConditions();

    // Update gradU
    gradU() = fvc::grad(U);

    // Update the flux
    phi = fvc::interpolate(U) & mesh.Sf();

    if (mesh.changing())
    {
        // Make the flux relative to the mesh motion
        fvc::makeRelative(phi, U);
    }

    // Set the flux to zero on walls, including FSI interfaces
    // makeRelative should do this but may not work as expected
    forAll(U.boundaryField(), patchI)
    {
        if (mesh.boundaryMesh()[patchI].type() == "wall")
        {
            boundaryFieldRef(phi)[patchI] = 0.0;
        }
    }

    // Copy x into the p field
    scalarField& pI = p;
    foamPetscSnesHelper::ExtractFieldComponents<scalar>
    (
        x, pI, blockSize_ - 1
    );

    // Enforce the boundary conditions
    p.correctBoundaryConditions();

    // Update the pressure BCs to ensure flux consistency
    // constrainPressure(p, U, phiHbyA, rAtU(), MRF);
    // CHECK
    //constrainPressure(p, U, phiHbyA, rAtU());

    // Update gradp, and replace gradU by the least-squares gradient in the
    // high-order residual
    if (highOrderResidual_)
    {
        if (mesh.moving())
        {
            FatalErrorInFunction
                << "The high-order residual is only implemented for static "
                << "meshes" << exit(FatalError);
        }

        gradp() = pressureLeastSquares().grad(p);
        gradU() = velocityLeastSquares().grad(U);
    }
    else
    {
        gradp() = fvc::grad(p);
    }

    // Correct the transport and turbulence models
    //laminarTransport_.correct();
    //turbulence_->correct();

    // const surfaceScalarField nuEfff(fvc::interpolate(turbulence_->nuEff()));
    // momentumStabilisation().updateVector(U, &gradU());

    // The residual vector is defined as
    // F = div(sigma) - ddt(U) - div(phi*U)
    //   = div(dev(sigma)) - grad(p) - ddt(U) - div(phi*U)
    //   = div(2*nuEff*symm(gradU)) - grad(p) - ddt(U) - div(phi*U)
    //   = laplacian(nuEff,U) + div(nuEff*gradU.T())
    //     - grad(p) - ddt(U) - div(phi*U)
    //
    // Check: do we want to include div(gradU.T).. it makes the stencil
    // larger and should be zero anyway, although it may increase accuracy
    vectorField residual(mesh.nCells(), vector::zero);

    // Face volume flux of the continuity equation
    surfaceScalarField continuityFlux
    (
        IOobject
        (
            "continuityFlux",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("0", phi.dimensions(), 0.0)
    );

    if (highOrderResidual_)
    {
        // Face traction from the stress at the face quadrature points
        surfaceVectorField traction
        (
            IOobject
            (
                "traction",
                mesh.time().timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh,
            dimensionedVector("0", p.dimensions(), vector::zero)
        );

        highOrderFaceFluxes(U, p, traction, continuityFlux);

        residual =
            primitiveField
            (
                (fvc::div(mesh.magSf()*traction) - fvc::ddt(U))()
            );
    }
    else
    {
        residual =
            primitiveField
            (
                (
                    fvc::laplacian(turbulence_->nuEff(), U)
                    //+ fvc::div((turbulence_->nuEff())*dev2(T(fvc::grad(U))))
                  - gradp()
                  - fvc::ddt(U)
                )()
            );

        if (convection_)
        {
            residual -= primitiveField(fvc::div(phi, U)());
        }
    }

    // Add the optional momentum source
    if (momentumSourcePtr_.valid())
    {
        residual += primitiveField(momentumSourcePtr_());
    }

    // Make residual extensive as fvc operators are intensive (per unit volume)
    residual *= mesh.V();

    // Copy the residual into the f field
    foamPetscSnesHelper::InsertFieldComponents<vector>
    (
        residual,
        f,
        0, // Location of first component
        fluidModel::twoD()
      ? makeList<label>({0,1})
      : makeList<label>({0,1,2})
    );

    // Calculate pressure equation residual
    // Fp = stabilisation - div(U)
    //    = stabilisation - tr(grad(U))
    // where stabilisation = laplacian(pD, p) - div(pD*grad(p))
    scalarField pressureResidual(mesh.nCells(), 0.0);

    if (highOrderResidual_)
    {
        pressureResidual = -primitiveField(fvc::div(continuityFlux)());
    }
    else
    {
        pressureResidual = -primitiveField(fvc::div(U)());
    }

    fvVectorMatrix pressureStabUEqn
    (
        fvm::laplacian(turbulence_->nuEff(), U)
      - fvm::ddt(U)
    );

    if (convection_)
    {
        pressureStabUEqn -= fvm::div(phi, U);
    }

    rAUf() = -fvc::interpolate(1.0/pressureStabUEqn.A());

    if (highOrderResidual_)
    {
        pressureStabilisation().updateScalarHighOrder
        (
            p, pressureLeastSquares()
        );
    }
    else
    {
        pressureStabilisation().updateScalar(p, &gradp());
    }

    pressureResidual += pressureStabilisation().cellScalar(&rAUf(), true);

    // Make residual extensive
    pressureResidual *= mesh.V();

    // If required, set pressure reference value
    if (pRefCell_ != -1)
    {
        // Set the residual to zero for the pressure equation in the pRefCell
        // cell
        pressureResidual[pRefCell_] = pRefValue_;

        // Set p in the pRefCell
        p[pRefCell_] = pRefValue_;
    }

    // Copy the pressureResidual into the f field as the final equation
    foamPetscSnesHelper::InsertFieldComponents<scalar>
    (
        pressureResidual, f, blockSize_ - 1
    );

    return 0;
}


label newtonIcoFluid::formResidual
(
    Vec f,         // Residual
    const Vec x,    // Solution
    const solidModel& motion
)
{
    if (debug)
    {
        InfoInFunction
            << "start" << endl;
    }

    if (highOrderResidual_)
    {
        FatalErrorInFunction
            << "The high-order residual is not implemented for a moving "
            << "reference configuration" << exit(FatalError);
    }

    // phi is relative to the motion, so dropping div(phi, U) would also drop
    // the mesh motion flux
    if (!convection_)
    {
        FatalErrorInFunction
            << "'convection no' is not implemented for a moving reference "
            << "configuration" << exit(FatalError);
    }

    // Take references
    //const Time& runTime = fluidModel::runTime();
    dynamicFvMesh& mesh = this->mesh();
    volVectorField& U = const_cast<volVectorField&>(this->U());
    volScalarField& p = const_cast<volScalarField&>(this->p());
    surfaceScalarField& phi = const_cast<surfaceScalarField&>(this->phi());

    // Lookup the motion gradD and calculate the deformation gradient and its
    // determinant
    const volTensorField Fm(I + motion.gradD().T());
    const volScalarField Jm(det(Fm));
    const volTensorField invFm(inv(Fm));
    const surfaceTensorField Fmf(fvc::interpolate(Fm));
    const surfaceScalarField Jmf(det(Fmf));
    const surfaceTensorField invFmf(inv(Fmf));

    // Copy x into the U field
    vectorField& UI = U;
    foamPetscSnesHelper::ExtractFieldComponents<vector>
    (
        x,
        UI,
        0, // Location of first UI component
        fluidModel::twoD()
      ? makeList<label>({0,1})
      : makeList<label>({0,1,2})
    );

    // Enforce the boundary conditions
    U.correctBoundaryConditions();

    // Update the velocity gradient
    gradU() = fvc::grad(U);
    const surfaceTensorField gradUf(fvc::interpolate(gradU()));

    // Calculate the deformed area vectors
    const surfaceVectorField deformedSf(Jmf*invFmf.T() & mesh.Sf());

    // Calculate the relative flux
    //phi = fvc::interpolate(U) & mesh.Sf();
    phi = deformedSf & (fvc::interpolate(U - motion.U()));

    // See comment below
    // if (mesh.changing())
    // {
    //     // Make the flux relative to the mesh motion
    //     fvc::makeRelative(phi, U);
    // }

    const volScalarField nuEff(turbulence_->nuEff());
    const surfaceScalarField nuEfff(fvc::interpolate(nuEff));

    // WIP
    // Set the flux to zero on walls, including FSI interfaces
    // makeRelative should do this but mat not work as expected
    // But this solution may not be right for non-FSI cases, where the mesh is
    // moved at the start of the time step
    // Wait, this is not needed since U == motion.U() at FSI interfaces
    // forAll(U.boundaryField(), patchI)
    // {
    //     if (mesh.boundaryMesh()[patchI].type() == "wall")
    //     {
    //         Info<< "Setting the flux to 0 on patch "
    //             << mesh.boundaryMesh()[patchI].name() << endl;
    //         phi.boundaryFieldRef()[patchI] = 0.0;
    //     }
    // }

    // Copy x into the p field
    scalarField& pI = p;
    foamPetscSnesHelper::ExtractFieldComponents<scalar>
    (
        x, pI, blockSize_ - 1
    );

    // Enforce the boundary conditions
    p.correctBoundaryConditions();

    // Update gradp
    gradp() = fvc::grad(p);

    // Update the pressure BCs to ensure flux consistency
    // constrainPressure(p, U, phiHbyA, rAtU(), MRF);
    // CHECK
    //constrainPressure(p, U, phiHbyA, rAtU());

    // Correct Uf if the mesh is moving
    //fvc::correctUf(Uf, U, phi);

    // Make the fluxes relative to the mesh motion
    //fvc::makeRelative(phi, U);

    // Correct the transport and turbulence models
    // NOTE: these assume the fluid mesh is in the deformed configuration and
    // may not be correct in the reference configuration
    // DISABLED for now
    // laminarTransport_.correct();
    // turbulence_->correct();

    // Deformed configuration
    // The residual vector is defined as
    // F = div(sigma) - ddt(U) - div(phi*U)
    //   = div(dev(sigma)) - grad(p) - ddt(U) - div(phi*U)
    //   = div(2*nuEff*symm(gradU)) - grad(p) - ddt(U) - div(phi*U)
    //   = laplacian(nuEff,U) + div(nuEff*gradU.T())
    //     - grad(p) - ddt(U) - div(phi*U)
    //
    // Check: do we want to include div(gradU.T).. it makes the stencil
    // larger and should be zero anyway, although it may increase accuracy
    // To be checked ...
    // ... ignored below
    //
    // Reference configuration
    // The residual vector is defined as
    // F = div((Jmf*invFmf.T() & Sf) & (nuEff*invFmf.T() & gradUf))
    //     - (Jm*invFm.T() & grad(p))
    //     - Jm*ddt(U)
    //     - div(phi*U)
    //     + Du
    //
    // where phi is calculated in terms of the reference configuration
    // quantities
    // Check: div(phi,U) will use the reference mesh weights but we need the
    // deformed configuration
    // Du is the stabilisation term, where
    // Du = alphaU*laplacian(nuEff,U) - alphaU*div(nuEff*gradU)
    //

    momentumStabilisation().updateVector(U, &gradU());

    // Calculate the residual over the reference configuration
    // Named intermediates: a reused tmp would alias an input of the inner
    // product (see pimpleFluid::patchViscousForce)
    const surfaceTensorField nuInvFmfT(nuEfff*invFmf.T());
    const surfaceTensorField stressf(nuInvFmfT & gradUf);
    vectorField residual
    (
        fvc::div(deformedSf & stressf)
      - (Jm*invFm.T() & gradp())
      - Jm*fvc::ddt(U)
      - fvc::div(phi, U)
      + momentumStabilisation().cellVector(&nuEfff, true)
    );

    // Add the optional momentum source, scaled by the volume ratio of the
    // reference configuration like the inertia term
    if (momentumSourcePtr_.valid())
    {
        residual += primitiveField(Jm)*primitiveField(momentumSourcePtr_());
    }

    // Make residual extensive as fvc operators are intensive (per unit volume)
    residual *= mesh.V();

    // Copy the residual into the f field
    foamPetscSnesHelper::InsertFieldComponents<vector>
    (
        residual,
        f,
        0, // Location of first component
        fluidModel::twoD()
      ? makeList<label>({0,1})
      : makeList<label>({0,1,2})
    );

    // Deformed configuration
    // Calculate pressure equation residual
    // Fp = Dp - div(U) // or Dp - tr(grad(U))
    // where the stabilisation Dp = laplacian(pD, p) - div(pD*grad(p))
    //
    // Reference configuration
    // Fp = Dp - div((Jmf*invFmf.T() & Sf) & Uf)
    //

    // Update rAUf
    // {
    //     const scalar pressureSmoothingCoeff
    //     (
    //         readScalar(fluidProperties().lookup("pressureSmoothingCoeff"))
    //     );
    //     rAUf() = pressureSmoothingCoeff*mesh.magSf()/nuEfff;
    // }

    // const surfaceVectorField n(mesh.Sf()/mesh.magSf());
    // const surfaceVectorField gradpf(fvc::interpolate(fvc::grad(p)));
    // const surfaceScalarField snGradp(fvc::snGrad(p));

    scalarField pressureResidual
    (
      - fvc::div(U)
    );

    fvVectorMatrix pressureStabUEqn
    (
        fvm::laplacian(turbulence_->nuEff(), U)
      - fvm::ddt(U)
      - fvm::div(phi, U)
    );

    rAUf() = -fvc::interpolate(1.0/pressureStabUEqn.A());

    pressureStabilisation().updateScalar(p, &gradp());
    pressureResidual += pressureStabilisation().cellScalar(&rAUf(), true);

    // Make residual extensive
    pressureResidual *= mesh.V();

    // If required, set pressure reference value
    if (pRefCell_ != -1)
    {
        // Set the residual to zero for the pressure equation in the pRefCell
        // cell
        pressureResidual[pRefCell_] = pRefValue_;

        // Set p in the pRefCell
        p[pRefCell_] = pRefValue_;
    }

    // Copy the pressureResidual into the f field as the final equation
    foamPetscSnesHelper::InsertFieldComponents<scalar>
    (
        pressureResidual, f, blockSize_ - 1
    );

    return 0;
}


void newtonIcoFluid::customiseSolver(SNES snes)
{
    if (!highOrderResidual_)
    {
        return;
    }

    // The assembled Jacobian is the second-order one, so with the
    // high-order residual it is only consistent as the preconditioner of a
    // matrix-free operator
    PetscBool mfOperator = PETSC_FALSE;
    PetscBool mf = PETSC_FALSE;
    SNESGetUseMatrixFree(snes, &mfOperator, &mf);

    if (!mfOperator && !mf)
    {
        FatalErrorInFunction
            << "The high-order residual needs snes_mf_operator (or snes_mf) "
            << "in the PETSc options, because the assembled Jacobian is "
            << "second order" << exit(FatalError);
    }
}


label newtonIcoFluid::formJacobian
(
    Mat jac,       // Jacobian
    const Vec x    // Solution
)
{
    if (debug)
    {
        InfoInFunction
            << "start" << endl;
    }

    const fvMesh& mesh = this->mesh();

    // Copy x into the U field
    volVectorField& U = const_cast<volVectorField&>(this->U());
    vectorField& UI = U;
    foamPetscSnesHelper::ExtractFieldComponents<vector>
    (
        x,
        UI,
        0, // Location of first component
        fluidModel::twoD()
      ? makeList<label>({0,1})
      : makeList<label>({0,1,2})
    );

    // Enforce the boundary conditions
    U.correctBoundaryConditions();

    // Update the flux
    phi() = fvc::interpolate(U) & mesh.Sf();

    if (mesh.changing())
    {
        // Make the flux relative to the mesh motion
        fvc::makeRelative(phi(), U);
    }

    // Copy x into the p field
    volScalarField& p = const_cast<volScalarField&>(this->p());
    scalarField& pI = p;
    foamPetscSnesHelper::ExtractFieldComponents<scalar>
    (
        x, pI, blockSize_ - 1
    );

    // Enforce the boundary conditions
    p.correctBoundaryConditions();

    // Debug
    // Info<< nl << "Correcting the turbulence model" << endl;
    // turbulence_->correct();
    // Info<< "Correcting the turbulence model: DONE" << endl;

    // Correct the transport and turbulence models - do not call here
    //laminarTransport_.correct();
    //turbulence_->correct();

    // Calculate the segregated approximatoion of momentum equation Jacobian
    // Note: the nonlinear convection term is added separately below
    //const surfaceScalarField nuEfff(fvc::interpolate(turbulence_->nuEff()));

    fvVectorMatrix UEqn
    (
        fvm::laplacian(turbulence_->nuEff(), U)
      - fvm::ddt(U)
    );

    UEqn.relax();

    if (debug)
    {
        Info<< "Inserting U equation in Afluid" << endl;
    }

    // Convert fvMatrix matrix to PETSc matrix
    foamPetscSnesHelper::InsertFvMatrixIntoPETScMatrix
    (
        UEqn, jac, 0, 0, fluidModel::twoD() ? 2 : 3
    );

    if (convection_)
    {
        // Insert linearisation of convection term
        // The linearisation assumes an upwind discretisation
        foamPetscSnesHelper::InsertFvmDivPhiUIntoPETScMatrix
        (
            U,
            phi(),
            jac,
            0,                         // row offset
            0,                         // column offset
            fluidModel::twoD() ? 2 : 3 // number of scalar equations to insert
        );

        // Add advection term to UEqn to allow the correct central coefficient
        // to be calculated for pressure stabilisation
        UEqn -= fvm::div(phi(), U);
    }

    // Record the reciprocal of the central coefficient
    rAUf() = -fvc::interpolate(1.0/UEqn.A());

    // Calculate pressure equation matrix
    fvScalarMatrix pEqn
    (
        pressureStabilisation().scalarJacobian(p, &rAUf(), true)
    );

    if (debug)
    {
        Info<< "Inserting p equation in Afluid" << endl;
    }

    // If required, set pressure reference value
    if (pRefCell_ != -1)
    {
        // Set the off-diagonal to zero for cell pRefCell
#ifdef OPENFOAM_COM
        pEqn.setValues(labelList(1, pRefCell_), 0.0);
#else
        pEqn.setValues(labelList(1, pRefCell_), scalarField(1, 0.0));
#endif

        // Set the diagonal to unity for cell pRefCell
        pEqn.diag()[pRefCell_] = -1.0;
    }

    // Insert the pressure equation
    foamPetscSnesHelper::InsertFvMatrixIntoPETScMatrix<scalar>
    (
        pEqn, jac, blockSize_ - 1, blockSize_ - 1, 1
    );

    // Calculate U-in-p equation coeffs coming from tr(grad(U)) == div(U)
    foamPetscSnesHelper::InsertFvmDivUIntoPETScMatrix
    (
        p,
        U,
        jac,
        blockSize_ - 1,            // row offset
        0,                         // column offset
        fluidModel::twoD() ? 2 : 3 // number of scalar components of U
    );

    // Insert p-in-U term
    // Insert "-grad(p)" (equivalent to "-div(p*I)") into the U equation
    foamPetscSnesHelper::InsertFvmGradIntoPETScMatrix
    (
        p,
        jac,
        0,                         // row offset
        blockSize_ - 1,            // column offset
        fluidModel::twoD() ? 2 : 3 // number of scalar equations to insert
    );

    if (debug)
    {
        Info<< "End" << endl;
    }

    return 0;
}

#endif // USE_PETSC


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fluidModels
} // End namespace Foam

// ************************************************************************* //
