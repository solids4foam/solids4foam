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

#include "solidModel.H"
#include "mechanicalConstitutiveLawManager.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "symmetryPolyPatch.H"
#include "twoDPointCorrectorS4f.H"
#include "solidTractionFvPatchVectorField.H"
#include "fixedDisplacementZeroShearFvPatchVectorField.H"
#include "normalDisplacementZeroShearFvPatchVectorField.H"
#include "solidSpringDashpotFvPatchVectorField.H"
#include "basicSymmetryFvPatchFields.H"
#include "symmetryFvPatchFields.H"
#ifdef OPENFOAM_NOT_EXTEND
    #include "primitivePatchInterpolation.H"
#endif
#include "fvcGradf.H"
#include "wedgePolyPatch.H"
#include "meshTools.H"
#include "addToRunTimeSelectionTable.H"
#include "compatibilityFunctions.H"
#include "NewmarkBetaD2dt2Scheme.H"
#include "hofvc.H"
#include "cellZoneInterface.H"
#include "processorFvPatch.H"
#ifndef FOAMEXTEND
    #include "PstreamBuffers.H"
#endif
#include "fvm.H"
#include "fvc.H"
#include "fvMatrices.H"
#include "zeroGradientFvPatchFields.H"
#include "fixedValueFvPatchFields.H"
#include "syncTools.H"
#ifdef OPENFOAM_NOT_EXTEND
    #include "enhancedVolPointInterpolation.H"
    #include "pointConstraints.H"
#endif

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(solidModel, 0);
    defineRunTimeSelectionTable(solidModel, dictionary);
    addToRunTimeSelectionTable(physicsModel, solidModel, physicsModel);

#ifdef OPENFOAM_COM
    const Enum<solidModel::solutionAlgorithm>
    solidModel::solutionAlgorithmNames_
    ({
        {
            solidModel::solutionAlgorithm::PETSC_SNES,
            "PETScSNES"
        },
        {
            solidModel::solutionAlgorithm::IMPLICIT_COUPLED,
            "implicitCoupled"
        },
        {
            solidModel::solutionAlgorithm::IMPLICIT_SEGREGATED,
            "implicitSegregated"
        },
        {
            solidModel::solutionAlgorithm::EXPLICIT,
            "explicit"
        },
    });
#else
    template<>
    const char* NamedEnum<solidModel::solutionAlgorithm, 4>::names[] =
    {
        "PETScSNES",
        "implicitCoupled",
        "implicitSegregated",
        "explicit"
    };
#endif

#ifdef OPENFOAM_ORG
    typedef meshFaceZones faceZoneMesh;
#endif
}


#ifndef OPENFOAM_COM
const Foam::NamedEnum<Foam::solidModel::solutionAlgorithm, 4>
    Foam::solidModel::solutionAlgorithmNames_;
#endif


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::solidModel::makeDualMesh() const
{
    if (dualMeshPtr_.valid())
    {
        FatalErrorIn("void Foam::solidModel::makeDualMesh() const")
            << "Pointer already set!" << abort(FatalError);
    }

    Info<< "Creating dualMesh" << endl;

    dualMeshPtr_.set(new meshDual(mesh(), solidModelDict()));
}


void Foam::solidModel::makeRAUf() const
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
            sharedMeshIOobject
            (
                "rAUf",
                runTime().timeName(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh(),
            dimensionedScalar("0", dimPressure, 0.0)
        )
    );
}


const Foam::surfaceScalarField& Foam::solidModel::rAUf() const
{
    if (rAUfPtr_.empty())
    {
        makeRAUf();
    }

    return autoPtrRef(rAUfPtr_);
}


Foam::surfaceScalarField& Foam::solidModel::rAUf()
{
    if (rAUfPtr_.empty())
    {
        makeRAUf();
    }

    return autoPtrRef(rAUfPtr_);
}


void Foam::solidModel::updateRAUf
(
    const surfaceScalarField& impKf,
    const volVectorField& D,
    const word& laplacianName
)
{
    // Dimensional consistency factor
    const dimensionedScalar one
    (
        "one", dimensionSet(-2, 4, 4, 0, 0, 0, 0), 1.0
    );

    fvVectorMatrix approxMomJ(fvm::laplacian(impKf, D, laplacianName));

    if (!timeStepIndependentPressureStabilisation_)
    {
        approxMomJ -= rho()*fvm::d2dt2(D);
    }

    approxMomJ.relax();

    rAUf() = -1.0/(fvc::interpolate(approxMomJ.A())*one);
}


void Foam::solidModel::checkWedges() const
{
    const fvMesh& mesh = this->mesh();

    label nWedgePatches = 0;
    vector wedgeDirVec = vector::zero;

    forAll(mesh.boundaryMesh(), patchI)
    {
        if (isA<wedgePolyPatch>(mesh.boundaryMesh()[patchI]))
        {
            const wedgePolyPatch& wpp = refCast<const wedgePolyPatch>
            (
                mesh.boundaryMesh()[patchI]
            );

            nWedgePatches++;
            wedgeDirVec += cmptMag(wpp.centreNormal());

            // Make sure that solidWedge is used instead of wedge
            if
            (
                DD_.boundaryField()[patchI].type() == "wedge"
             && D_.boundaryField()[patchI].type() == "wedge"
            )
            {
                FatalErrorIn("void Foam::solidModel::checkWedges() const")
                    << "solidWedge should be used on displacement solution "
                    << "field wedge patches as non-orthogonal corrections "
                    << "are important!"
                    << abort(FatalError);
            }
        }
    }

    reduce(nWedgePatches, maxOp<label>());

    if (nWedgePatches)
    {
        if (nWedgePatches != 2)
        {
            FatalErrorIn("void Foam::solidModel::checkWedges() const")
                << "For axisymmetric cases, there should be exactly two wedge "
                << "patches!" << abort(FatalError);
        }

        Info<< nl << "Axisymmetric case: disabling the solution in the "
            << "out-of-plane direction" << endl;

        // We will use const_cast to disable the out-of-lane direction
        Vector<label>& solD = const_cast<Vector<label>&>(mesh.solutionD());

        reduce(wedgeDirVec, sumOp<vector>());

        wedgeDirVec /= mag(wedgeDirVec);

        for (direction cmpt=0; cmpt<vector::nComponents; cmpt++)
        {
            if (wedgeDirVec[cmpt] > 1e-6)
            {
                solD[cmpt] = -1;

                wordList dirs(3);
                dirs[0] = "x";
                dirs[1] = "y";
                dirs[2] = "z";
                Info<< "    out-of-plane direction: " << dirs[cmpt] << nl
                    << endl;
            }
            else
            {
                solD[cmpt] = 1;
            }
        }
    }


    // Check all the face normals are in the same direction on the wedge patches
    // This is to avoid the case where a wedge patch is composed of two
    // disconnected regions with one on the front and one on the back
    forAll(mesh.boundaryMesh(), patchI)
    {
        if (isA<wedgePolyPatch>(mesh.boundaryMesh()[patchI]))
        {
            // Unit face normals on processor
            const vectorField nf = mesh.boundaryMesh()[patchI].faceNormals();

            if (nf.size() == 0)
            {
                FatalErrorIn("void Foam::solidModel::checkWedges() const")
                    << "There are no faces on the wedge patch "
                    << mesh.boundaryMesh()[patchI].name()
                    << " on this processor:"
                    << nl << "Every processor should have at least one face on "
                    << "each wedge patch"
                    << abort(FatalError);
            }

            // Check that all the wedge face normals point in the same direction

            vector firstFaceNOnMasterProc = vector::zero;

            if (Pstream::master())
            {
                firstFaceNOnMasterProc = nf[0];
            }

            // Sync in parallel so that all processors have the master vector
            reduce(firstFaceNOnMasterProc, sumOp<vector>());

            forAll(nf, faceI)
            {
                if ((nf[faceI] & firstFaceNOnMasterProc) < 0)
                {
                    FatalErrorIn("void Foam::solidModel::checkWedges() const")
                        << "On wedge patch "
                        << mesh.boundaryMesh()[patchI].name()
                        << " there are at "
                        << "least two faces with unit normals in the opposite "
                        << "directions" << nl
                        << "Please check that the wedge patches are correctly "
                        << "defined"
                        << abort(FatalError);
                }
            }
        }
    }
}


void Foam::solidModel::makeThermalModel() const
{
    if (!thermalPtr_.empty())
    {
        FatalErrorIn("void Foam::solidModel::makeThermalModel() const")
            << "pointer already set!" << abort(FatalError);
    }

    thermalPtr_.set
    (
        new thermalModel(mesh())
    );
}


void Foam::solidModel::makeMechanicalProperties() const
{
    if (!mechanicalPropertiesPtr_.empty())
    {
        FatalErrorInFunction
            << "pointer already set!" << abort(FatalError);
    }

    mechanicalPropertiesPtr_.set
    (
        new IOdictionary
        (
            IOobject
            (
                "mechanicalProperties",
                mesh().time().constant(),
                mesh(),
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        )
    );
}


void Foam::solidModel::checkRemovedMechanicalModelEntries() const
{
    // The legacy laws under-relaxed their plastic strain increment, so the
    // constitutive update lagged the displacement between outer iterations and
    // its own convergence was tested against materialTolerance. A
    // mechanicalConstitutiveLaw is a pure function of the kinematics and the
    // old-time state, so there is nothing for a material residual to measure,
    // and convergence is governed by the displacement residuals alone
    if (solidModelDict().found("materialTolerance"))
    {
        Info<< "    'materialTolerance' is ignored and can be removed: the "
            << "mechanicalConstitutiveLaw framework has no material residual"
            << endl;
    }

    // The switch chose between the mechanicalConstitutiveLaw framework and the
    // legacy mechanicalModel. The legacy model has been removed, so a case
    // that asks for it must stop rather than silently run on the framework
    // and give different results; one that asks for the framework gets what
    // it asked for, and is only told that the entry is no longer needed
    const word key("useMechanicalConstitutiveLawManager");

    if (!solidModelDict().found(key))
    {
        return;
    }

    if (Switch(solidModelDict().lookup(key)))
    {
        Info<< "    '" << key << " yes' is obsolete and can be removed: the "
            << "mechanicalConstitutiveLaw framework is the only mechanical "
            << "model" << endl;

        return;
    }

    FatalIOErrorInFunction(solidModelDict())
        << "'" << key << " no' selects the legacy mechanicalModel, which has "
        << "been removed from solids4foam." << nl << nl
        << "    The mechanicalConstitutiveLaw framework is now the only "
        << "mechanical model. It reads the same constant/mechanicalProperties, "
        << "and a law it does not provide stops the run at construction. "
        << "Remove '" << key
        << "' from " << type_ << "Coeffs in constant/solidProperties to run "
        << "on it, and check the results: they are not guaranteed to match "
        << "the legacy model's." << nl
        << "    To reproduce a result from the legacy model, use a solids4foam "
        << "release that still contains it."
        << exit(FatalIOError);
}


void Foam::solidModel::makeRho() const
{
    if (!rhoPtr_.empty())
    {
        FatalErrorIn("void Foam::solidModel::makeRho() const")
            << "pointer already set!" << abort(FatalError);
    }

    // Built from a tmp, so the field takes over the tmp's registration as
    // "rho"
    rhoPtr_.set(new volScalarField(initialRho()));
}


void Foam::solidModel::makeU() const
{
    if (!UPtr_.empty())
    {
        FatalErrorIn("void Foam::solidModel::makeU() const")
            << "pointer already set!" << abort(FatalError);
    }

    UPtr_.set
    (
        new volVectorField
        (
            sharedMeshIOobject
            (
                "U",
                runTime().timeName(),
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            mesh(),
            dimensionedVector("0", dimLength/dimTime, vector::zero)
        )
    );
}


void Foam::solidModel::makeP() const
{
    if (!pPtr_.empty())
    {
        FatalErrorIn("void Foam::solidModel::makep() const")
            << "pointer already set!" << abort(FatalError);
    }

    pPtr_.set
    (
        new volScalarField
        (
            sharedMeshIOobject
            (
                "p",
                mesh().time().timeName(),
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            mesh(),
            dimensionedScalar("zero", dimPressure, 0.0),
            "zeroGradient"
        )
    );
}


namespace
{
    template<class Type>
    Foam::boolList fixedValuePatchMask
    (
        const Foam::GeometricField<Type, Foam::fvPatchField, Foam::volMesh>&
            field
    )
    {
        Foam::boolList includePatchInStencils
        (
            field.boundaryField().size(),
            false
        );

        forAll(includePatchInStencils, patchI)
        {
            // solidSpringDashpot reports that it fixes the value, but it is a
            // Robin condition: its value uses the stress of the previous
            // evaluation. Extrapolating to it, as to a traction patch, keeps
            // the high-order residual a function of the cell unknowns only
            includePatchInStencils[patchI] =
                field.boundaryField()[patchI].fixesValue()
             && !Foam::isA<Foam::solidSpringDashpotFvPatchVectorField>
                (
                    field.boundaryField()[patchI]
                );
        }

        return includePatchInStencils;
    }

    // Make the registry hold the old-time levels of a field that are in use.
    // On a restart, OpenFOAM reads each level below the first twice: once
    // when the level above it is read-constructed, and again when that
    // level's readOldTimeIfPresent() replaces it. The replacement is created
    // while the first copy is still registered, so it fails to register.
    // OpenFOAM.com v2412 and later then delete the first copy, leaving the
    // level in use unregistered and never written again, so a later restart
    // from this run finds no D_0_0 and backward d2dt2 falls back to first
    // order. Earlier OpenFOAM.com versions, OpenFOAM.org and foam-extend leak
    // the first copy instead, which stays registered and is written with the
    // values it was read with
    template<class GeoField>
    void registerOldTimeLevels(const GeoField& field)
    {
        const Foam::label nOldTimes = field.nOldTimes();

        const GeoField* levelPtr = &field;

        for (Foam::label levelI = 0; levelI < nOldTimes; ++levelI)
        {
            levelPtr = &levelPtr->oldTime();
            GeoField& level = const_cast<GeoField&>(*levelPtr);

            const Foam::objectRegistry& db = level.db();

            if (db.foundObject<GeoField>(level.name()))
            {
                const GeoField& registered =
                    db.lookupObject<GeoField>(level.name());

                if (&registered == &level)
                {
                    continue;
                }

                // A stale copy holds the name: release it
                const_cast<GeoField&>(registered).checkOut();
            }

            level.checkIn();
        }
    }
}


const Foam::dictionary& Foam::solidModel::highOrderCoeffsDict() const
{
    if (!solidModelDict().found("highOrderCoeffs"))
    {
        return dictionary::null;
    }

    return solidModelDict().subDict("highOrderCoeffs");
}


const Foam::dictionary& Foam::solidModel::displacementHighOrderCoeffs() const
{
    const dictionary& hoDict = highOrderCoeffsDict();

    if (!hoDict.found("displacement"))
    {
        FatalErrorInFunction
            << "Expected 'highOrderCoeffs.displacement' to be defined."
            << abort(FatalError);
    }

    return hoDict.subDict("displacement");
}


const Foam::dictionary& Foam::solidModel::pressureHighOrderCoeffs() const
{
    const dictionary& hoDict = highOrderCoeffsDict();

    if (!hoDict.found("pressure"))
    {
        FatalErrorInFunction
            << "Expected 'highOrderCoeffs.pressure' to be defined."
            << abort(FatalError);
    }

    return hoDict.subDict("pressure");
}


Foam::dictionary& Foam::solidModel::stabilisationDict()
{
    dictionary defaultStabSubDict;
    defaultStabSubDict.add("type", "diffStencilLaplacian");
    defaultStabSubDict.add("scaleFactor", 0.1);

    if (!solidModelDict().found("stabilisation"))
    {
        // If the stabilisation sub-dict is not found, we will add it with
        // default settings
        dictionary stabDict;
        stabDict.add("momentum", defaultStabSubDict);
        stabDict.add("pressure", defaultStabSubDict);

        // Add stabilisation dict
        solidModelDict().add("stabilisation", stabDict);
    }

    dictionary& stabDict = solidModelDict().subDict("stabilisation");

    // Check for previous stabilisation definition
    if (stabDict.found("type") || stabDict.found("scaleFactor"))
    {
        FatalErrorInFunction
            << "Found 'type' or 'scaleFactor' in stabilisation subDict of "
            << "solidProperties: this is the old format. Instead, define a "
            << "stabilisation/momentum sub-dict" << exit(FatalError);
    }

    if (!stabDict.found("momentum"))
    {
        stabDict.add("momentum", defaultStabSubDict);
    }

    if (!stabDict.found("pressure"))
    {
        stabDict.add("pressure", defaultStabSubDict);
    }

    return stabDict;
}


const Foam::leastSquaresScheme&
Foam::solidModel::displacementLeastSquares() const
{
    // Note: the mask is taken from the primary solution field: for incremental
    // solid models this is DD, as it is that field which carries the boundary
    // conditions
    const leastSquaresReconstruction& reconstructions =
        leastSquaresReconstruction::New(mesh());

    return reconstructions.scheme
    (
        "displacement",
        fixedValuePatchMask(incremental() ? DD_ : D_),
        displacementHighOrderCoeffs()
    );
}


const Foam::leastSquaresScheme&
Foam::solidModel::pressureLeastSquares() const
{
    const leastSquaresReconstruction& reconstructions =
        leastSquaresReconstruction::New(mesh());

    return reconstructions.scheme
    (
        "pressure",
        fixedValuePatchMask(p()),
        pressureHighOrderCoeffs()
    );
}


void Foam::solidModel::updateMomentumStabilisation
(
    const volVectorField& D,
    const volTensorField& gradD
) const
{
    const stabilisationModel& stab = momentumStabilisation();

    if (highOrderResidual() && stab.supportsHighOrderResidual())
    {
        stab.updateVectorHighOrder(D, displacementLeastSquares());
    }
    else
    {
        stab.updateVector(D, &gradD);
    }
}


void Foam::solidModel::updatePressureStabilisation
(
    const volScalarField& p,
    const volVectorField& gradp
) const
{
    const stabilisationModel& stab = pressureStabilisation();

    if (highOrderResidual() && stab.supportsHighOrderResidual())
    {
        stab.updateScalarHighOrder(p, pressureLeastSquares());
    }
    else
    {
        stab.updateScalar(p, &gradp);
    }
}


void Foam::solidModel::makeSigmaQuad() const
{
    if (!sigmaQuadPtr_.empty())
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

    sigmaQuadPtr_.set(new CompactListList<symmTensor>(rowSizes));

    CompactListList<symmTensor>& sigmaQuad = sigmaQuadPtr_();
    forAll(sigmaQuad, faceI)
    {
        forAll(sigmaQuad[faceI], qpI)
        {
            sigmaQuad[faceI][qpI] = symmTensor::zero;
        }
    }
}


void Foam::solidModel::makeGradDQuad() const
{
    if (!gradDQuadPtr_.empty())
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

    gradDQuadPtr_.set(new CompactListList<tensor>(rowSizes));

    CompactListList<tensor>& gradDQ = gradDQuadPtr_();
    forAll(gradDQ, faceI)
    {
        forAll(gradDQ[faceI], qpI)
        {
            gradDQ[faceI][qpI] = tensor::zero;
        }
    }
}


const Foam::CompactListList<Foam::tensor>&
Foam::solidModel::gradDQuad0() const
{
    if (gradDQuad0Ptr_.empty())
    {
#ifdef OPENFOAM_NOT_EXTEND
        if (gradDQuadPtr_.empty())
        {
            makeGradDQuad();
        }

        // Build the previous-time store from the previous-time displacement,
        // rather than copying the current gradient into it: on a restart the
        // current gradient is not the previous step's
        gradDQuad0Ptr_.set
        (
            new CompactListList<tensor>(gradDQuadPtr_().sizes())
        );
        hofvc::fGrad(D_.oldTime(), gradDQuad0Ptr_());
#else
        gradDQuad0Ptr_.set(new CompactListList<tensor>());
        copyQuadGradient(gradDQuad(), gradDQuad0Ptr_());
#endif
    }

    return autoPtrRef(gradDQuad0Ptr_);
}


void Foam::solidModel::correctPointDisplacement
(
    pointVectorField& pointD
) const
{
    pointD.correctBoundaryConditions();

    const polyMesh& pMesh = pointD.mesh().mesh();
    vectorField& pointDI = pointD;

#ifdef OPENFOAM_NOT_EXTEND
    // For the parallel synchronisation below: the points whose displacement
    // a boundary condition fixes, and the values before the symmetry planes
    // are applied
    labelList fixedPoint;
    vectorField valueBeforeSymmetry;

    if (Pstream::parRun())
    {
        fixedPoint.setSize(pMesh.nPoints(), 0);

        forAll(pointD.boundaryField(), patchI)
        {
            if (pointD.boundaryField()[patchI].fixesValue())
            {
                const labelList& meshPoints =
                    pointD.boundaryField()[patchI].patch().meshPoints();

                forAll(meshPoints, pointI)
                {
                    fixedPoint[meshPoints[pointI]] = 1;
                }
            }
        }

        valueBeforeSymmetry = pointDI;
    }
#endif

    // The components set to zero on symmetry planes, marked by 1
    vectorField symmetryMask(pMesh.nPoints(), vector::zero);

    forAll(pMesh.boundaryMesh(), patchI)
    {
        if (isA<symmetryPolyPatch>(pMesh.boundaryMesh()[patchI]))
        {
            const polyPatch& patch = pMesh.boundaryMesh()[patchI];

            if (returnReduce(patch.size(), sumOp<int>()) == 0)
            {
                continue;
            }

            const labelList& meshPoints = patch.meshPoints();
            const vector avgN = gAverage(patch.pointNormals());

            forAll(meshPoints, pointI)
            {
                vector& pointValue = pointDI[meshPoints[pointI]];
                vector& mask = symmetryMask[meshPoints[pointI]];

                if (mag(avgN.x()) > 0.95)
                {
                    pointValue.x() = 0;
                    mask.x() = 1;
                }
                else if (mag(avgN.y()) > 0.95)
                {
                    pointValue.y() = 0;
                    mask.y() = 1;
                }
                else if (mag(avgN.z()) > 0.95)
                {
                    pointValue.z() = 0;
                    mask.z() = 1;
                }
            }
        }
    }

#ifdef OPENFOAM_NOT_EXTEND
    // In parallel, a point on a fixed-value or symmetry patch can be shared
    // with a processor that holds none of that patch's faces at the point,
    // e.g. where a processor boundary meets the edge of a patch. That
    // processor keeps the value interpolated from the cells, so the copies of
    // the point differ, and a mesh moved with this field no longer matches
    // across the processor boundary. Every copy is given the same value: the
    // fixed value where any copy has one, otherwise the interpolated value of
    // a copy on a symmetry plane, with the components of every symmetry
    // plane through the point set to zero. This is the value of a serial
    // run, except where fixed-value patches with different values meet at a
    // point shared by processors: the copies then take the value of largest
    // magnitude, whereas a serial run keeps that of the last patch evaluated
    if (Pstream::parRun())
    {
        labelList anyFixed(fixedPoint);
        pointConstraints::syncUntransformedData
        (
            pMesh, anyFixed, maxEqOp<label>()
        );

        // The value before the symmetry planes: the fixed value, from the
        // copies that have it, or else the value of the copies on a symmetry
        // plane. The other copies contribute zero, which the maximum
        // magnitude ignores unless the value is itself zero, e.g. a clamp
        vectorField constrainedValue(pMesh.nPoints(), vector::zero);
        forAll(constrainedValue, pointI)
        {
            if
            (
                anyFixed[pointI]
              ? fixedPoint[pointI] != 0
              : symmetryMask[pointI] != vector::zero
            )
            {
                constrainedValue[pointI] = valueBeforeSymmetry[pointI];
            }
        }

        pointConstraints::syncUntransformedData
        (
            pMesh, constrainedValue, maxMagSqrEqOp<vector>()
        );
        pointConstraints::syncUntransformedData
        (
            pMesh, symmetryMask, maxEqOp<vector>()
        );

        forAll(pointDI, pointI)
        {
            const vector& mask = symmetryMask[pointI];

            if (anyFixed[pointI] || mask != vector::zero)
            {
                vector value = constrainedValue[pointI];

                if (mask.x() > 0.5)
                {
                    value.x() = 0;
                }
                if (mask.y() > 0.5)
                {
                    value.y() = 0;
                }
                if (mask.z() > 0.5)
                {
                    value.z() = 0;
                }

                pointDI[pointI] = value;
            }
        }
    }
#endif

    twoDCorrectPoints(pointDI);
}


const Foam::pointVectorField& Foam::solidModel::pointDorPointDD() const
{
    if (nonLinGeom() == nonLinearGeometry::UPDATED_LAGRANGIAN)
    {
        // Updated Lagrangian approaches move the mesh at the end of each
        // time-step so we use the increment of displacement field to calculate
        // the current deformed face zone points
        return pointDD();
    }
    else
    {
        // As linearGeometry and total Lagrangian approaches do not move the
        // mesh, we use the total displacement field to calculate the current
        // deformed face zone points
        return pointD();
    }
}


void Foam::solidModel::makeSetCellDisps() const
{
    if (setCellDispsPtr_.valid())
    {
        FatalErrorIn(type() + "::makeSetCellDisps() const")
            << "pointer already set!" << abort(FatalError);
    }

    if (solidModelDict().found("cellDisplacements"))
    {
        setCellDispsPtr_.set
        (
            new setCellDisplacements
            (
                mesh(), solidModelDict().subDict("cellDisplacements")
            )
        );
    }
    else
    {
        dictionary dict;
        setCellDispsPtr_.set(new setCellDisplacements(mesh(), dict));
    }
}


const Foam::setCellDisplacements& Foam::solidModel::setCellDisps() const
{
    if (setCellDispsPtr_.empty())
    {
        makeSetCellDisps();
    }

    return setCellDispsPtr_();
}


// * * * * * * * * * * Protected Member Function * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::stabilisationModel> Foam::solidModel::createStabilisation
(
    const word& name,
    const dimensionSet& dims
)
{
    return stabilisationModel::New
    (
        mesh(),
        stabilisationDict().subDict(name),
        dims
    );
}


void Foam::solidModel::resetMomentumStabilisation(const dimensionSet& dims)
{
    momentumStabilisationPtr_ = createStabilisation("momentum", dims);

    // Only stabilisation models that support high-order residual/Jacobian
    // calculation are allowed when high-order is enabled
    if
    (
        (highOrderResidual() || highOrderJacobian())
     && !momentumStabilisationPtr_->supportsHighOrderResidual()
    )
    {
        FatalErrorInFunction
            << "Momentum stabilisation type "
            << momentumStabilisationPtr_->type()
            << " does not support high-order residual or Jacobian "
            << "calculation" << abort(FatalError);
    }
}


void Foam::solidModel::resetPressureStabilisation(const dimensionSet& dims)
{
    pressureStabilisationPtr_ = createStabilisation("pressure", dims);
}


Foam::IOobject Foam::solidModel::sharedMeshIOobject
(
    const word& name,
    const fileName& instance,
    const IOobject::readOption r,
    const IOobject::writeOption w
) const
{
    if (sharedMesh_)
    {
        return IOobject
        (
            name,
            instance,
            mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false  // Do not register
        );
    }

    return IOobject(name, instance, mesh(), r, w);
}


const Foam::meshDual& Foam::solidModel::dualMesh() const
{
    if (dualMeshPtr_.empty())
    {
        makeDualMesh();
    }

    return dualMeshPtr_();
}


Foam::meshDual& Foam::solidModel::dualMesh()
{
    if (dualMeshPtr_.empty())
    {
        makeDualMesh();
    }

    return dualMeshPtr_();
}


Foam::thermalModel& Foam::solidModel::thermal()
{
    if (thermalPtr_.empty())
    {
        makeThermalModel();
    }

    return thermalPtr_();
}


bool Foam::solidModel::newTimeStep() const
{
    if (curTimeIndex_ != runTime().timeIndex())
    {
        curTimeIndex_ = runTime().timeIndex();
        return true;
    }

    return false;
}


Foam::volScalarField& Foam::solidModel::rho()
{
    if (rhoPtr_.empty())
    {
        makeRho();
    }

    return rhoPtr_();
}


void Foam::solidModel::setCellDisps(fvVectorMatrix& DEqn)
{
    if (setCellDisps().cellIDs().size() == 0)
    {
        return;
    }

    if (incremental())
    {
        // Prepare the list of incremental displacements
        const vectorField& Dold = D().oldTime().internalField();
        const vectorField cellDisps = setCellDisps().cellDisps();
        vectorField cellIncrDisps(cellDisps.size(), vector::zero);
        const labelList cellIDs = setCellDisps().cellIDs();
        forAll(cellIncrDisps, cI)
        {
            cellIncrDisps[cI] = cellDisps[cI] - Dold[cellIDs[cI]];
        }

        DEqn.setValues(cellIDs, cellIncrDisps);
    }
    else
    {
        DEqn.setValues(setCellDisps().cellIDs(), setCellDisps().cellDisps());
    }
}


void Foam::solidModel::relaxField(volVectorField& D, int iCorr)
{
    // Hack to avoid expensive copy of residuals. On a shared mesh, only the
    // residuals of D are removed, as the others belong to the mesh's owner
#ifdef OPENFOAM_COM
    dictionary& solverPerf =
        const_cast<dictionary&>(D.mesh().data().solverPerformanceDict());

    if (sharedMesh_)
    {
        solverPerf.remove(D.name());
    }
    else
    {
        solverPerf.clear();
    }
#endif

    if (relaxationMethod_ == "fixed")
    {
        // Fixed under-relaxation
        D.relax();
    }
    else if (relaxationMethod_ == "Aitken")
    {
        // See Aitken method at:
        // http://empire-multiphysics.com/projects/empire/wiki/Aitken_Relaxation
        // and
        // A partitioned solution approach for electro-thermo-
        // problems, Patrick Erbts, Stefan Hartmann, Alexander Duster.

        // Store aitkenResidual previous iteration
        aitkenResidual_.storePrevIter();

        // Calculate new aitkenResidual
        aitkenResidual_ = D.prevIter() - D;

        if (iCorr == 0)
        {
            // Fixed under-relaxation is applied on the first iteration
            aitkenAlpha_ = 1.0;

#ifdef OPENFOAM_NOT_EXTEND
            if (mesh().relaxField(D.name()))
            {
                aitkenAlpha_ =
                    mesh().fieldRelaxationFactor(D.name());
            }
#else
            if (mesh().solutionDict().relaxField(D.name()))
            {
                aitkenAlpha_ =
                    mesh().solutionDict().fieldRelaxationFactor(D.name());
            }
#endif
        }
        else
        {
            const volVectorField aitkenResidualDelta
            (
                aitkenResidual_.prevIter() - aitkenResidual_
            );

            // Update the relaxation factor field
            aitkenAlpha_ =
                aitkenAlpha_*(aitkenResidual_.prevIter() & aitkenResidualDelta)
               /(
                    magSqr(aitkenResidualDelta)
                  + dimensionedScalar("SMALL", dimLength*dimLength, SMALL)
                );

            // Bound alpha between 0.0 and 2.0
            // This may not be necessary but it seems to help convergence
            aitkenAlpha_ = max(0.0, min(2.0, aitkenAlpha_));
        }

        // Relax the field
        D -= aitkenAlpha_*aitkenResidual_;
    }
    else
    {
        FatalErrorIn
        (
            "void Foam::solidModel::relaxField(volVectorField& D, int iCorr)"
        )   << "relaxationMethod '" << relaxationMethod_ << "' unknown!"
            << " Options are fixed or Aitken" << abort(FatalError);
    }
}


Foam::dictionary& Foam::solidModel::solidModelDict()
{
    return solidProperties_.subDict(type_ + "Coeffs");
}


void Foam::solidModel::makeRhoD2dt2D() const
{
    if (rhoD2dt2DPtr_.valid())
    {
        FatalErrorIn("void Foam::solidModel::makeRhoD2dt2D() const")
            << "Pointer already set" << abort(FatalError);
    }

    rhoD2dt2DPtr_.set
    (
        new volVectorField
        (
            IOobject
            (
                "rhoD2dt2D",
                mesh().time().timeName(),
                mesh(),
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            mesh(),
            dimensionedVector("zero", dimForce/dimVolume, vector::zero)
        )
    );
}


Foam::volVectorField& Foam::solidModel::rhoD2dt2D() const
{
    if (rhoD2dt2DPtr_.empty())
    {
        makeRhoD2dt2D();
    }

    return rhoD2dt2DPtr_();
}


Foam::volScalarField& Foam::solidModel::p()
{
    if (pPtr_.empty())
    {
        makeP();
    }

    return autoPtrRef(pPtr_);
}


const Foam::volScalarField& Foam::solidModel::p() const
{
    if (pPtr_.empty())
    {
        makeP();
    }

    return pPtr_();
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solidModel::solidModel
(
    const word& type,
    Time& runTime,
    const word& region
)
:
    physicsModel(type, runTime, region),
    regIOobject // ZT, Jul18: allow for multiple solid regions
    (
        IOobject
        (
            "solidModel_" + region,
            bool(region == dynamicFvMesh::defaultRegion)
          ? fileName(runTime.caseConstant())
          : fileName(runTime.caseConstant()/region),
            runTime,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),
    sharedMesh_(runTime.foundObject<dynamicFvMesh>(region)),
    meshOwnerPtr_
    (
        sharedMesh_
      ? Foam::autoPtr<Foam::dynamicFvMesh>()
      : dynamicFvMesh::New
        (
            IOobject
            (
                region,
                runTime.timeName(),
                runTime,
                IOobject::MUST_READ
            )
        )
    ),
    meshPtr_
    (
        meshOwnerPtr_.valid()
      ? &meshOwnerPtr_()
      : &const_cast<dynamicFvMesh&>(runTime.lookupObject<dynamicFvMesh>(region))
    ),
    dualMeshPtr_(),
    solidProperties_
    (
        // If region == "region0" then read from the main case
        // Otherwise, read from the region/sub-mesh directory e.g.
        // constant/fluid or constant/solid
        bool(region == dynamicFvMesh::defaultRegion)
      ? IOobject
        (
            "solidProperties",
            runTime.caseConstant(),
            runTime,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
      : IOobject
        (
            "solidProperties",
            runTime.caseConstant(),
            region, // using 'local' property of IOobject
            runTime,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),
    type_(type),
    solutionAlgorithm_
    (
        solidModelDict().found("solutionAlgorithm")
#ifdef OPENFOAM_COM
      ? solutionAlgorithmNames_.get("solutionAlgorithm", solidModelDict())
#else
      ? solutionAlgorithmNames_.read
        (
            solidModelDict().lookup("solutionAlgorithm")
        )
#endif
      : solutionAlgorithm::IMPLICIT_SEGREGATED
    ),
    thermalPtr_(),
    useBoundaryFaceValuesD_
    (
        IOobject
        (
            "useBoundaryFaceValues_D",
            runTime.constant(),
            mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        boolList(mesh().boundary().size(), false)
    ),
    useBoundaryFaceValuesDD_
    (
        IOobject
        (
            "useBoundaryFaceValues_DD",
            runTime.constant(),
            mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        boolList(mesh().boundary().size(), false)
    ),
    useBoundaryFaceValuesp_
    (
        sharedMeshIOobject
        (
            "useBoundaryFaceValues_p",
            runTime.constant(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        boolList(mesh().boundary().size(), false)
    ),
    Dheader_("D", runTime.timeName(), mesh(), IOobject::MUST_READ),
    DDheader_("DD", runTime.timeName(), mesh(), IOobject::MUST_READ),
    pointDheader_("pointD", runTime.timeName(), mesh(), IOobject::MUST_READ),
    D_
    (
        IOobject
        (
            "D",
            runTime.timeName(),
            mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh(),
        dimensionedVector("zero", dimLength, vector::zero)
    ),
    DD_
    (
        IOobject
        (
            "DD",
            runTime.timeName(),
            mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh(),
        dimensionedVector("zero", dimLength, vector::zero)
    ),
    UPtr_(),
    pMesh_(pointMesh::New(*meshPtr_)),
    pointD_
    (
        IOobject
        (
            "pointD",
            runTime.timeName(),
            mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        pMesh_,
        dimensionedVector("0", dimLength, vector::zero)
    ),
    pointDD_
    (
        IOobject
        (
            "pointDD",
            runTime.timeName(),
            mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        pMesh_,
        dimensionedVector("0", dimLength, vector::zero)
    ),
    gradD_
    (
        IOobject
        (
            "grad(" + D_.name() + ")",
            runTime.timeName(),
            mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        mesh(),
        dimensionedTensor("0", dimless, tensor::zero)
    ),
    gradDQuadPtr_(),
    gradDD_
    (
        IOobject
        (
            "grad(" + DD_.name() + ")",
            runTime.timeName(),
            mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        mesh(),
        dimensionedTensor("0", dimless, tensor::zero)
    ),
    sigma_
    (
        IOobject
        (
            "sigma",
            runTime.timeName(),
            mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh(),
        dimensionedSymmTensor("zero", dimForce/dimArea, symmTensor::zero)
    ),
    sigmaQuadPtr_(),
    gradDQuadNeiPtr_(),
    gradDQuadNei0Ptr_(),
    sigmaQuadNeiPtr_(),
    materialInterfaceOwnerWeightPtr_(),
    materialInterfaceStabMultiplierPtr_(),
    interfaceTractionWeighting_(-1),
    interfaceStabilisationScale_(-1),
    curTimeIndex_(-1),
    rhoPtr_(),
    g_
    (
        // On a shared mesh, the owner's g, e.g. that of a buoyant fluid, is
        // neither required nor registered over
        IOobject
        (
            "g",
            runTime.constant(),
            mesh(),
            sharedMesh_ ? IOobject::READ_IF_PRESENT : IOobject::MUST_READ,
            IOobject::NO_WRITE,
            !sharedMesh_
        )
    ),
    dampingCoeff_
    (
        solidModelDict().lookupOrAddDefault<dimensionedScalar>
        (
            "dampingCoeff",
            dimensionedScalar("dampingCoeff", dimless/dimTime, 0)
        )
    ),
    momentumStabilisationPtr_(),
    pressureStabilisationPtr_(),
    rAUfPtr_(),
    timeStepIndependentPressureStabilisation_
    (
        solidModelDict().lookupOrDefault<Switch>
        (
            "timeStepIndependentPressureStabilisation", false
        )
    ),
    mixedPressureScale_(1.0),
    infoFrequency_
    (
        solidModelDict().lookupOrAddDefault<int>("infoFrequency", 100)
    ),
    nCorr_(solidModelDict().lookupOrAddDefault<int>("nCorrectors", 10000)),
    writeResidualField_
    (
        solidModelDict().lookupOrAddDefault<Switch>("writeResidualField", false)
    ),
    enforceLinear_(false),
    relaxationMethod_
    (
        solidModelDict().lookupOrAddDefault<word>("relaxationMethod", "fixed")
    ),
    aitkenAlpha_
    (
        IOobject
        (
            "aitkenAlpha",
            runTime.constant(),
            *meshPtr_,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        *meshPtr_,
        dimensionedScalar("one", dimless, 1.0)
    ),
    aitkenResidual_
    (
        IOobject
        (
            "aitkenResidual",
            runTime.constant(),
            *meshPtr_,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        *meshPtr_,
        dimensionedVector("zero", dimLength, vector::zero)
    ),
    globalPatchesPtrList_(),
    setCellDispsPtr_(),
    mechanicalManagerPtr_(),
    jacobianTangentCached_(false),
    jacobianTangent_(tangentRequest::none),
    restartSpecified_(solidModelDict().found("restart")),
    restart_
    (
        solidModelDict().lookupOrAddDefault<Switch>("restart", false)
    ),
    restartKinematicsAvailable_(true),
    rhoD2dt2DPtr_(),
    twoDCorrector_(mesh()),
    twoD_(mesh().nGeometricD() == 2),
    solvePressure_
    (
        solidModelDict().lookupOrDefault<Switch>("solvePressure", false)
    ),
    highOrderJacobian_(false),
    highOrderResidual_(false),
    pPtr_(),
    hydrostaticSmoothingRead_(false),
    hydrostaticSmoothingRequested_(false),
    hydrostaticSmoothingChecked_(false),
    pressureSmoothingScaleFactor_(100.0),
    sigmaHydPtr_(),
    useBoundaryFaceValuesSigmaHydPtr_(),
    gradSigmaHydPtr_(),
    smoothingVolumetricResponsePtr_(),
    implicitGradientFields_()
#ifdef OPENFOAM_COM
    ,
    fvOptions_(fv::options::New(*meshPtr_))
#endif
{
    // As far as the finite volume discretisation is concerned, the solid mesh
    // is not a "moving mesh": the solid models which do update the mesh, e.g.
    // the updated Lagrangian ones, explicitly clear the moving flag after each
    // mesh motion, as the mesh motion is not a flow of material through the
    // faces.
    // On a restart, however, the fvMesh constructor marks the mesh as moving if
    // it finds a 'meshPhi' or 'V0' field in the start time directory, and then,
    // for example, backwardD2dt2Scheme stops with a "not implemented for a
    // moving mesh" error (issue #184). So the flag is cleared here, unless the
    // mesh belongs to another model, e.g. the moving fluid mesh
    if (!sharedMesh_)
    {
        mesh().moving(false);
    }

    checkRemovedMechanicalModelEntries();

    // Set the useBoundaryFaceValues fields
    forAll(useBoundaryFaceValuesD_, patchI)
    {
        if
        (
            isA<solidTractionFvPatchVectorField>
            (
                D_.boundaryField()[patchI]
            )
         || isA<fixedDisplacementZeroShearFvPatchVectorField>
            (
                D_.boundaryField()[patchI]
            )
         || isA<normalDisplacementZeroShearFvPatchVectorField>
            (
                D_.boundaryField()[patchI]
            )
         || isA<solidSpringDashpotFvPatchVectorField>
            (
                D_.boundaryField()[patchI]
            )
        )
        {
            useBoundaryFaceValuesD_[patchI] = false;
        }
        else
        {
            useBoundaryFaceValuesD_[patchI] = true;
        }
    }
    forAll(useBoundaryFaceValuesDD_, patchI)
    {
        if
        (
            isA<solidTractionFvPatchVectorField>
            (
                DD_.boundaryField()[patchI]
            )
         || isA<fixedDisplacementZeroShearFvPatchVectorField>
            (
                DD_.boundaryField()[patchI]
            )
         || isA<normalDisplacementZeroShearFvPatchVectorField>
            (
                DD_.boundaryField()[patchI]
            )
         || isA<solidSpringDashpotFvPatchVectorField>
            (
                DD_.boundaryField()[patchI]
            )
        )
        {
            useBoundaryFaceValuesDD_[patchI] = false;
        }
        else
        {
            useBoundaryFaceValuesDD_[patchI] = true;
        }
    }
    if (pPtr_.valid())
    {
        forAll(useBoundaryFaceValuesp_, patchI)
        {
            if (pPtr_->boundaryField()[patchI].fixesValue())
            {
                useBoundaryFaceValuesp_[patchI] = true;
            }
        }
    }

    // Force old time fields to be stored
    D_.oldTime().oldTime();
    DD_.oldTime().oldTime();
    pointD_.oldTime();
    pointDD_.oldTime();
    gradD_.oldTime();
    gradDD_.oldTime();
    sigma_.oldTime();

    // Re-register the old-time levels read on a restart, so that they are
    // written again (see registerOldTimeLevels)
    registerOldTimeLevels(D_);
    registerOldTimeLevels(DD_);
    registerOldTimeLevels(pointD_);

    // Whether a continued run has the old-time gradient a constitutive
    // history is measured against. Looked for rather than assumed from
    // 'restart yes', since the run that wrote this time may not have asked
    // for it
    if (runTime.startTimeIndex() > 0)
    {
        IOobject gradD0IO
        (
            gradD_.oldTime().name(),
            runTime.timeName(),
            mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        );

#ifdef OPENFOAM_NOT_EXTEND
        restartKinematicsAvailable_ =
            gradD0IO.typeHeaderOk<volTensorField>(false);
#else
        restartKinematicsAvailable_ = gradD0IO.headerOk();
#endif
    }

    if (restart_)
    {
        // Enable writing of fields which are needed for restart
        D_.oldTime().writeOpt() = IOobject::AUTO_WRITE;
        D_.oldTime().oldTime().writeOpt() = IOobject::AUTO_WRITE;
        DD_.writeOpt() = IOobject::AUTO_WRITE;
        DD_.oldTime().writeOpt() = IOobject::AUTO_WRITE;
        DD_.oldTime().oldTime().writeOpt() = IOobject::AUTO_WRITE;
        pointD_.writeOpt() = IOobject::AUTO_WRITE;
        pointD_.oldTime().writeOpt() = IOobject::AUTO_WRITE;
        pointDD_.writeOpt() = IOobject::AUTO_WRITE;
        gradD_.writeOpt() = IOobject::AUTO_WRITE;
        gradD_.oldTime().writeOpt() = IOobject::AUTO_WRITE;
        gradDD_.writeOpt() = IOobject::AUTO_WRITE;

        // The velocity is created on first use, which is otherwise after the
        // first time increment, where there is no U to read: a restart would
        // then predict its first step from zero velocity
        if (runTime.startTimeIndex() > 0)
        {
            U();
        }
    }
    else
    {
        // Starting from a time that is not the first, without having been
        // asked to write what a restart needs. The fields below are switched
        // off in this branch, so the run is about to continue from a state it
        // only partly has: the displacement comes back, the increment and the
        // gradient it is measured against do not.
        //
        // Whether that matters depends on the material. A law written in total
        // strain will not notice; an incremental one reads the whole run's
        // strain as a single step's and is wrong by tens of percent while
        // running happily to the end. That is too quiet a way to be wrong to
        // leave unsaid, and too common a mistake to assume: the flag defaults
        // to off and most cases never set it
        if (runTime.startTimeIndex() > 0)
        {
            // Continuing from a time that is not the first, without having
            // been asked to write what a restart needs. Whether that matters
            // depends on the material: one written in total strain will not
            // notice, while an incremental one reads the whole run's strain as
            // a single step's and is wrong by tens of percent while running
            // happily to the end.
            //
            // The fields may still be there, if the run that produced this
            // time directory did ask for them, so look before complaining
            const bool present = restartKinematicsAvailable_;

            if (!present && !restartSpecified_)
            {
                // The case has not said anything about restarting, and is
                // restarting. Refuse: this is a mistake far more often than it
                // is a choice, and the cost of being wrong is a plausible
                // answer rather than an obvious failure
                FatalErrorInFunction
                    << "Continuing from time " << runTime.timeName()
                    << ", but the fields a consistent restart needs were "
                    << "never written." << nl << nl
                    << "    The displacement increment, the old-time "
                    << "displacement gradient and the point fields are only "
                    << "written when the case asks for them." << nl << nl
                    << "    Either" << nl << nl
                    << "        restart yes;" << nl << nl
                    << "    in the solidModel's coefficients dictionary, and "
                    << "run again from the start; or" << nl << nl
                    << "        restart no;" << nl << nl
                    << "    to say that this material does not need them and "
                    << "continue. A material written in total strain does not; "
                    << "an incremental one does, and without them reads the "
                    << "whole run's strain as one step's."
                    << exit(FatalError);
            }
            else if (!present)
            {
                // Said 'no' deliberately. Their call, said once
                WarningInFunction
                    << "Continuing from time " << runTime.timeName()
                    << " with 'restart no': the displacement increment and "
                    << "old-time gradient were not written, so an incremental "
                    << "material would continue from the wrong strain."
                    << endl;
            }
        }

        D_.oldTime().writeOpt() = IOobject::NO_WRITE;
        D_.oldTime().oldTime().writeOpt() = IOobject::NO_WRITE;
        DD_.writeOpt() = IOobject::NO_WRITE;
        DD_.oldTime().writeOpt() = IOobject::NO_WRITE;
        DD_.oldTime().oldTime().writeOpt() = IOobject::NO_WRITE;
        pointD_.writeOpt() = IOobject::AUTO_WRITE;
        pointD_.oldTime().writeOpt() = IOobject::NO_WRITE;
        pointDD_.writeOpt() = IOobject::NO_WRITE;
        gradD_.writeOpt() = IOobject::NO_WRITE;
        gradD_.oldTime().writeOpt() = IOobject::NO_WRITE;
        gradDD_.writeOpt() = IOobject::NO_WRITE;
    }

    const dictionary& hoDict = highOrderCoeffsDict();

    highOrderJacobian_ =
        hoDict.lookupOrDefault<Switch>("highOrderJacobian", false);

    highOrderResidual_ =
        hoDict.lookupOrDefault<Switch>("highOrderResidual", false);

    if (highOrderJacobian_ || highOrderResidual_)
    {
        if (!hoDict.found("displacement"))
        {
            FatalErrorInFunction
                << "Expected 'highOrderCoeffs.displacement' to be defined."
                << abort(FatalError);
        }

        if (solutionAlg() != solutionAlgorithm::PETSC_SNES)
        {
            FatalErrorInFunction
                << "highOrderResidual/highOrderJacobian are only supported "
                << "with "
                << solidModel::solutionAlgorithmNames_
                   [solidModel::solutionAlgorithm::PETSC_SNES]
                << abort(FatalError);
        }

        leastSquaresScheme::checkMeshSupported(mesh());
    }

    if (highOrderJacobian_ && Pstream::master())
    {
        // The high-order Jacobian sets the shear traction to zero on symmetry
        // and solidSymmetry patches only, where the residual of every solid
        // model does the same (hofvm). On another symmetry-type patch, such
        // as symmetryPlane, it keeps the shear traction
        forAll(D_.boundaryField(), patchI)
        {
            const fvPatchVectorField& DPatch = D_.boundaryField()[patchI];

            if
            (
                isA<basicSymmetryFvPatchVectorField>(DPatch)
             && !isA<symmetryFvPatchVectorField>(DPatch)
            )
            {
                WarningInFunction
                    << "highOrderJacobian with the " << DPatch.type()
                    << " patch " << DPatch.patch().name() << ":" << nl
                    << "    the high-order Jacobian sets the shear traction "
                    << "to zero on symmetry and solidSymmetry patches only. "
                    << "On this patch it can differ from the residual, and "
                    << "the linear solver then needs more iterations; the "
                    << "converged solution does not change." << nl
                    << "    Use a symmetry patch with the symmetry or "
                    << "solidSymmetry condition instead." << endl;
            }
        }
    }

    // Print out the relaxation factor
    Info<< "    under-relaxation method: " << relaxationMethod_ << endl;

    // Create momentum and pressure stabilisation
    resetMomentumStabilisation(dimless);
    resetPressureStabilisation(dimPressure/dimLength);

#ifdef OPENFOAM_COM
    if (!fvOptions_.optionList::size())
    {
        Info<< "No finite volume options present" << endl;
    }
#endif

    // If the case is axisymmetric, we will disable solving in the out-of-plane
    // direction
    // PC, 12-Nov-18: disabling the 3rd direction slows down convergence a lot
    // in some elastic cases: disabled for now
    //checkWedges();
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::solidModel::~solidModel()
{
    thermalPtr_.clear();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::solidModel::enforceTractionBoundaries
(
    surfaceVectorField& traction,
    const volVectorField& D,
    const surfaceVectorField& n
) const
{
    // Enforce traction conditions
    forAll(D.boundaryField(), patchI)
    {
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

            const vectorField& nPatch = n.boundaryField()[patchI];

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
                    boundaryFieldRef(traction)[patchI][faceI] = vector::zero;
                    for (label pointI = 0; pointI < nPoints; ++pointI)
                    {
                        boundaryFieldRef(traction)[patchI][faceI] +=
                            quadratureValues[faceI][pointI]
                           *faceQuadWeights[faceID][pointI];
                    }

                    // Divide with area because we use physical weights
                    boundaryFieldRef(traction)[patchI][faceI] /=
                        magSf.boundaryField()[patchI][faceI];
                }
            }
            else
            {
#ifdef OPENFOAM_NOT_EXTEND
                traction.boundaryFieldRef()[patchI] =
#else
                traction.boundaryField()[patchI] =
#endif
                    tracPatch.boundaryTraction(nPatch);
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
            const solidSpringDashpotFvPatchVectorField& springPatch =
                refCast<const solidSpringDashpotFvPatchVectorField>
                (
                    D.boundaryField()[patchI]
                );

            const vectorField& nPatch = n.boundaryField()[patchI];

#ifdef OPENFOAM_NOT_EXTEND
            traction.boundaryFieldRef()[patchI] =
#else
            traction.boundaryField()[patchI] =
#endif
                springPatch.springDashpotTraction
                (
                    nPatch, scalarField(nPatch.size(), 1.0)
                );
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

            // Unit normals
            const vectorField& nPatch = n.boundaryField()[patchI];

            // Set shear traction to zero
#ifdef OPENFOAM_NOT_EXTEND
            traction.boundaryFieldRef()[patchI] =
                sqr(nPatch) & traction.boundaryField()[patchI];
#else
            traction.boundaryField()[patchI] =
                sqr(nPatch) & traction.boundaryField()[patchI];
#endif
        }
    }
}


void Foam::solidModel::enableTractionBoundaryExtrapolation
(
    volVectorField& D
) const
{
    forAll(D.boundaryField(), patchI)
    {
        if
        (
            isA<solidTractionFvPatchVectorField>
            (
                D.boundaryField()[patchI]
            )
        )
        {
            solidTractionFvPatchVectorField& tracPatch =
                refCast<solidTractionFvPatchVectorField>
                (
                    boundaryFieldRef(D)[patchI]
                );

            Info<< "    Setting `extrapolateValue` to `true` on the "
                << mesh().boundary()[patchI].name() << " patch of the "
                << D.name() << " field" << endl;

            tracPatch.enableExtrapolation();
        }
    }
}


const Foam::volScalarField& Foam::solidModel::rho() const
{
    if (rhoPtr_.empty())
    {
        makeRho();
    }

    return rhoPtr_();
}

const Foam::thermalModel& Foam::solidModel::thermal() const
{
    if (thermalPtr_.empty())
    {
        makeThermalModel();
    }

    return thermalPtr_();
}


const Foam::IOdictionary& Foam::solidModel::mechanicalProperties() const
{
    if (mechanicalPropertiesPtr_.empty())
    {
        makeMechanicalProperties();
    }

    return mechanicalPropertiesPtr_();
}


namespace Foam
{
    // Search a law's dictionary and every sub-dictionary for a smoothing
    // request. A wrapper law - thermoMechanicalLaw, poroMechanicalLaw,
    // electroMechanicalLaw - keeps its inner law in a sub-dictionary, and a
    // case could set solvePressureEqn there, where the inner law read it
    static bool findSmoothingRequest
    (
        const dictionary& dict,
        scalar& scaleFactor
    )
    {
        if (dict.lookupOrDefault<Switch>("solvePressureEqn", false))
        {
            scaleFactor =
                dict.lookupOrDefault<scalar>
                (
                    "pressureSmoothingScaleFactor", 100.0
                );

            return true;
        }

        forAllConstIter(dictionary, dict, iter)
        {
            if
            (
                iter().isDict()
             && findSmoothingRequest(iter().dict(), scaleFactor)
            )
            {
                return true;
            }
        }

        return false;
    }
}


void Foam::solidModel::readHydrostaticSmoothing() const
{
    hydrostaticSmoothingRead_ = true;

    // Read from the law entries, where cases have always set it. It is a
    // solid-model setting in all but location: one equation is solved, with
    // the solid model's own momentum diagonal, so one answer is needed for
    // the whole mesh
    const PtrList<entry> lawEntries
    (
        mechanicalProperties().lookup("mechanical")
    );

    label nRequested = 0;
    word requestingLaw;

    forAll(lawEntries, lawI)
    {
        scalar scaleFactor = 100.0;

        if (findSmoothingRequest(lawEntries[lawI].dict(), scaleFactor))
        {
            nRequested++;
            requestingLaw = lawEntries[lawI].keyword();
            pressureSmoothingScaleFactor_ = scaleFactor;
        }
    }

    if (nRequested == 0)
    {
        return;
    }

    // Not supported for more than one material. One equation over the whole
    // mesh would diffuse the hydrostatic stress across a material interface,
    // where it genuinely jumps
    if (lawEntries.size() > 1)
    {
        FatalIOErrorInFunction(mechanicalProperties())
            << "solvePressureEqn is set for material '" << requestingLaw
            << "', and there are " << lawEntries.size() << " materials."
            << nl << nl
            << "    The hydrostatic stress smoothing is done by the solid "
            << "model, as one equation over the whole mesh, and that would "
            << "smear the hydrostatic stress across the material interfaces, "
            << "where it jumps. It is therefore supported for a single "
            << "material only." << nl
            << "    Remove solvePressureEqn."
            << exit(FatalIOError);
    }

    hydrostaticSmoothingRequested_ = true;
}


bool Foam::solidModel::hydrostaticSmoothingRequested() const
{
    if (!hydrostaticSmoothingRead_)
    {
        readHydrostaticSmoothing();
    }

    return hydrostaticSmoothingRequested_;
}


bool Foam::solidModel::smoothHydrostaticStress() const
{
    if (!hydrostaticSmoothingRequested())
    {
        return false;
    }

    if (hydrostaticSmoothingChecked_)
    {
        return true;
    }

    if (solvePressure())
    {
        FatalErrorInFunction
            << "solvePressureEqn is set in mechanicalProperties and "
            << "solvePressure in the " << type() << " coefficients." << nl
            << "    They are alternatives: the mixed formulation solves for "
            << "the pressure itself, and the smoothing would be applied to a "
            << "volumetric response it has already replaced. Remove one."
            << exit(FatalError);
    }

    if (solutionAlg() != solutionAlgorithm::IMPLICIT_SEGREGATED)
    {
        FatalErrorInFunction
            << "solvePressureEqn is set in mechanicalProperties, and the "
            << type() << " solution algorithm is "
            << solutionAlgorithmNames_[solutionAlg()] << "." << nl
            << "    The hydrostatic stress smoothing is scaled by the diagonal "
            << "of the segregated momentum equation, so it is available with "
            << "the implicitSegregated algorithm only. For another algorithm "
            << "use the mixed formulation (solvePressure) instead."
            << exit(FatalError);
    }

    // Asked by name here rather than left to the split update, whose refusal
    // is written for the mixed formulation
    if (!mechanicalManager().allLawsProvideVolumetricSplit())
    {
        const PtrList<entry> lawEntries
        (
            mechanicalProperties().lookup("mechanical")
        );

        FatalErrorInFunction
            << "solvePressureEqn is set for material '"
            << lawEntries[0].keyword() << "', of type "
            << word(lawEntries[0].dict().lookup("type"))
            << ", and that law cannot separate its isochoric stress from its "
            << "volumetric response." << nl
            << "    The smoothing replaces the volumetric response with a "
            << "smoothed one, so it needs the two apart: taking the trace of "
            << "a total stress would also smooth any spherical stress that "
            << "is not a volumetric response." << nl
            << "    Remove solvePressureEqn, or use a law that separates them."
            << exit(FatalError);
    }

    Info<< type() << ": smoothing the hydrostatic stress (solvePressureEqn), "
        << "with pressureSmoothingScaleFactor " << pressureSmoothingScaleFactor_
        << endl;

    hydrostaticSmoothingChecked_ = true;

    return true;
}


Foam::volScalarField& Foam::solidModel::smoothingVolumetricResponse()
{
    if (smoothingVolumetricResponsePtr_.empty())
    {
        smoothingVolumetricResponsePtr_.set
        (
            new volScalarField
            (
                IOobject
                (
                    "smoothingVolumetricResponse",
                    mesh().time().timeName(),
                    mesh(),
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh(),
                dimensionedScalar("zero", dimPressure, 0.0)
            )
        );
    }

    return smoothingVolumetricResponsePtr_();
}


void Foam::solidModel::addSmoothedHydrostaticStress
(
    volSymmTensorField& sigma,
    const volScalarField& impK,
    const volScalarField* JPtr
)
{
    if (sigmaHydPtr_.empty())
    {
        // Not read, zero-gradient, and written
        sigmaHydPtr_.set
        (
            new volScalarField
            (
                IOobject
                (
                    "sigmaHyd",
                    mesh().time().timeName(),
                    mesh(),
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh(),
                dimensionedScalar("zero", dimPressure, 0.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );

        // Looked up by name by the leastSquaresS4f gradient scheme
        useBoundaryFaceValuesSigmaHydPtr_.set
        (
            new boolIOList
            (
                IOobject
                (
                    "useBoundaryFaceValues_sigmaHyd",
                    mesh().time().constant(),
                    mesh(),
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                boolList(mesh().boundary().size(), false)
            )
        );

        gradSigmaHydPtr_.set
        (
            new volVectorField
            (
                IOobject
                (
                    "grad(sigmaHyd)",
                    mesh().time().timeName(),
                    mesh(),
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh(),
                dimensionedVector("zero", dimPressure/dimLength, vector::zero)
            )
        );
    }

    volScalarField& sigmaHyd = sigmaHydPtr_();
    volVectorField& gradSigmaHyd = gradSigmaHydPtr_();

    // The solid model registers its momentum diagonal under this name for the
    // duration of each outer iteration
    if (!mesh().foundObject<volScalarField>("DEqnA"))
    {
        FatalErrorInFunction
            << "The hydrostatic stress smoothing (solvePressureEqn) needs the "
            << "momentum equation diagonal, DEqnA, and " << type()
            << " has not registered one at this stress update." << nl
            << "    It exists only inside the segregated momentum loop, so "
            << "the smoothing is not available from a stress update outside "
            << "it, such as the linear predictor."
            << exit(FatalError);
    }

    const volScalarField& AD = mesh().lookupObject<volScalarField>("DEqnA");

    // The explicit hydrostatic Kirchhoff stress, J*dU/dJ.
    //
    // Kirchhoff for every law, deliberately. Most of the legacy laws passed
    // their hydrostatic Kirchhoff stress to the smoothing, but GuccioneElastic
    // passed its Cauchy one, and since multiplying by a varying J does not
    // commute with the smoothing, a Guccione case smoothed this way is
    // stabilised a little differently from before. No case combines the two;
    // one measure for all laws is the simpler contract
    const volScalarField& volumetricResponse = smoothingVolumetricResponse();
    const volScalarField sigmaHydExplicit
    (
        "sigmaHydExplicit",
        JPtr ? (*JPtr)*volumetricResponse : 1.0*volumetricResponse
    );

#ifdef OPENFOAM_NOT_EXTEND
    const int oldDebug = SolverPerformance<scalar>::debug;
    SolverPerformance<scalar>::debug = 0;
#endif

    // Store previous iteration to allow relaxation, if needed
    sigmaHyd.storePrevIter();

    // Pressure diffusivity field
    const surfaceScalarField rDAf
    (
        "rDAf",
        pressureSmoothingScaleFactor_*fvc::interpolate
        (
            impK/AD, "interpolate(" + gradSigmaHyd.name() + ")"
        )
    );

    const dimensionedScalar one("one", dimless, 1.0);

    // The fvm and fvc Laplacians agree for a smooth field, and their
    // difference damps the oscillations of one that is not
    fvScalarMatrix sigmaHydEqn
    (
        fvm::Sp(one, sigmaHyd)
      - fvm::laplacian(rDAf, sigmaHyd, "laplacian(rDA,sigmaHyd)")
     ==
        sigmaHydExplicit
      - fvc::div(rDAf*fvc::interpolate(gradSigmaHyd) & mesh().Sf())
    );

    sigmaHydEqn.solve();

    sigmaHyd.relax();

#ifdef OPENFOAM_NOT_EXTEND
    SolverPerformance<scalar>::debug = oldDebug;
#endif

    gradSigmaHyd = fvc::grad(sigmaHyd);

    // Recombine, including on the boundary, where this takes the
    // zero-gradient value of sigmaHyd
    if (JPtr)
    {
        sigma = sigma + (sigmaHyd/(*JPtr))*I;
    }
    else
    {
        sigma = sigma + sigmaHyd*I;
    }
}


#ifdef OPENFOAM_NOT_EXTEND
const Foam::enhancedVolPointInterpolation& Foam::solidModel::volToPoint() const
{
    return enhancedVolPointInterpolation::New(mesh());
}
#else
const Foam::newLeastSquaresVolPointInterpolation&
Foam::solidModel::volToPoint() const
{
    return newLeastSquaresVolPointInterpolation::New(mesh());
}
#endif


void Foam::solidModel::DisRequired()
{
#ifdef OPENFOAM_NOT_EXTEND
    if (!Dheader_.typeHeaderOk<volVectorField>(true))
#else
    if (!Dheader_.headerOk())
#endif
    {
        FatalErrorIn(type() + "::DisRequired()")
            << "This solidModel requires the 'D' field to be specified!"
            << abort(FatalError);
    }
}


void Foam::solidModel::DDisRequired()
{
#ifdef OPENFOAM_NOT_EXTEND
    if (!DDheader_.typeHeaderOk<volVectorField>(true))
#else
    if (!DDheader_.headerOk())
#endif
    {
        FatalErrorIn(type() + "::DDisRequired()")
            << "This solidModel requires the 'DD' field to be specified!"
            << abort(FatalError);
    }

#ifdef OPENFOAM_NOT_EXTEND
    if
    (
        incremental()
     && !restart()
     && Dheader_.typeHeaderOk<volVectorField>(true)
    )
#else
    if (incremental() && !restart() && Dheader_.headerOk())
#endif
    {
        FatalErrorIn(type() + "::DDisRequired()")
            << "This solidModel solves for the displacement increment 'DD', "
            << "but a 'D' field was found at the start time." << nl
            << "Remove 'D' from the initial time directory, or set "
            << "'restart true' for a consistent restart." << abort(FatalError);
    }
}


void Foam::solidModel::pointDisRequired()
{
#ifdef OPENFOAM_NOT_EXTEND
    if (!pointDheader_.typeHeaderOk<pointVectorField>(true))
#else
    if (!pointDheader_.headerOk())
#endif
    {
        FatalErrorIn(type() + "::pointDisRequired()")
            << "This solidModel requires the 'pointD' field to be specified!"
            << abort(FatalError);
    }
}


void Foam::solidModel::makeGlobalPatches
(
    const wordList& patchNames,
    const bool currentConfiguration
) const
{
    globalPatchesPtrList_.setSize(patchNames.size());

    forAll(patchNames, i)
    {
        if (globalPatchesPtrList_.set(i))
        {
            FatalErrorIn
            (
                type() + "::makeGlobalPatches(const wordList&) const"
            )   << "Pointer already set for global patch: "
                << patchNames[i] << "!"
                << abort(FatalError);
        }

        // Lookup patch index
        if (mesh().boundaryMesh().findPatchID(patchNames[i]) == -1)
        {
            FatalErrorIn("void Foam::solidModel::makeGlobalPatches(...)")
                << "Patch " << patchNames[i] << " not found!"
                << abort(FatalError);
        }

        // Create the global patch based on the undeformed mesh
        globalPatchesPtrList_.set
        (
            i,
            new globalPolyPatch(patchNames[i], mesh())
        );

        if (currentConfiguration)
        {
            // Force creation of standAlonePatch, so that its points can be set
            // to the current configuration by syncGlobalPatches() below
            globalPatchesPtrList_[i].globalPatch();
        }
    }

    if (currentConfiguration)
    {
        // The global patches are required in the current (deformed)
        // configuration, so displace their points by pointD/pointDD
        // Note: the global patches are always constructed on the undeformed
        // mesh above and then moved here; previously, the mesh itself was
        // temporarily moved to the deformed configuration while the global
        // patches were constructed, and then moved back. That approach had two
        // undesirable side-effects (issue #184):
        //   - fvMesh::movePoints() creates the mesh motion flux field (meshPhi)
        //     and marks the mesh points as AUTO_WRITE; consequently, meshPhi
        //     and polyMesh/points were written to every time directory, even
        //     though the solid mesh is not moved for linear geometry and total
        //     Lagrangian approaches. On restart, the presence of meshPhi makes
        //     OpenFOAM consider the solid mesh to be moving, e.g. causing
        //     backwardD2dt2Scheme to stop with a "not implemented for a moving
        //     mesh" error, and the reduced-precision points written to the time
        //     directory can break the processor patch face matching checks in
        //     parallel.
        //   - globalPolyPatch merges coincident points across processor
        //     boundaries using exact point coordinate comparisons; the
        //     undeformed point coordinates are bit-identical on either side of
        //     a processor boundary, whereas the deformed ones need not be.
        syncGlobalPatches();
    }
}


const Foam::PtrList<Foam::globalPolyPatch>&
Foam::solidModel::globalPatches() const
{
    if (globalPatchesPtrList_.empty())
    {
        FatalErrorIn(type() + "::globalPatches() const")
            << "makeGlobalPatches(const wordList&) must be called "
            << "before globalPatch can be called!"
            << abort(FatalError);
    }

    return globalPatchesPtrList_;
}


void Foam::solidModel::clearGlobalPatches() const
{
    globalPatchesPtrList_.clear();
}


void Foam::solidModel::syncGlobalPatches() const
{
    forAll(globalPatchesPtrList_, i)
    {
        const polyPatch& ppatch = globalPatchesPtrList_[i].patch();

        const vectorField patchPointDisplacement
        (
            pointDorPointDD().internalField(), ppatch.meshPoints()
        );

        const pointField patchPoints
        (
            ppatch.localPoints() + patchPointDisplacement
        );

        globalPatchesPtrList_[i].syncPoints(patchPoints);
    }
}


Foam::vector Foam::solidModel::pointU(const label pointID) const
{
    pointVectorField pointU
    (
        IOobject
        (
            "pointU",
            runTime().timeName(),
            mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        pMesh_,
        dimensionedVector("0", dimVelocity, vector::zero)
    );

    volToPoint().interpolate(U(), pointU);

    return pointU.internalField()[pointID];
}


Foam::tmp<Foam::vectorField>
Foam::solidModel::faceZonePointDisplacementIncrement
(
    const label interfaceI
) const
{
    // Create patch point field
    const vectorField patchPointDispIncr
    (
        pointDD().internalField(),
        globalPatches()[interfaceI].patch().meshPoints()
    );

    // Return the global patch field
    return globalPatches()[interfaceI].patchPointToGlobal(patchPointDispIncr);
}


Foam::tmp<Foam::vectorField>
Foam::solidModel::faceZonePointDisplacementOld
(
    const label interfaceI
) const
{
    // Create patch point field
    const vectorField patchPointDispOld
    (
        pointD().oldTime().internalField(),
        globalPatches()[interfaceI].patch().meshPoints()
    );

    // Return the global patch field
    return globalPatches()[interfaceI].patchPointToGlobal(patchPointDispOld);
}


Foam::tmp<Foam::vectorField> Foam::solidModel::faceZoneAcceleration
(
    const label interfaceI
) const
{
    // Pass physical acceleration, not the Bossak-weighted inertia residual,
    // using the same scheme dictionary as the momentum equation
    const volVectorField a
    (
        fv::NewmarkBetaD2dt2Scheme<vector>::physicalAcceleration
        (
            D(),
            d2dt2SchemeCompat(mesh(), "d2dt2(" + D().name() + ')')
        )
    );

    return globalPatches()[interfaceI].patchFaceToGlobal
    (
        a.boundaryField()[globalPatches()[interfaceI].patch().index()]
    );
}


void Foam::solidModel::rollOverQuadratureHistory()
{
    // The gradients at the face quadrature points become the previous-time
    // ones, on the owner side and on the neighbour side of the faces between
    // two materials
    if (gradDQuadPtr_.valid())
    {
        if (gradDQuad0Ptr_.empty())
        {
            gradDQuad0Ptr_.set(new CompactListList<tensor>());
        }

        copyQuadGradient(gradDQuad(), gradDQuad0Ptr_());
    }

    if (gradDQuadNeiPtr_.valid())
    {
        if (gradDQuadNei0Ptr_.empty())
        {
            gradDQuadNei0Ptr_.set(new CompactListList<tensor>());
        }

        copyQuadGradient(gradDQuadNei(), gradDQuadNei0Ptr_());
    }
}


void Foam::solidModel::updateTotalFields()
{
    // Here rather than in each solid model because every model needs it
    mechanicalManager().endTimeStep();

    // A model overriding this must call rollOverQuadratureHistory() itself
    rollOverQuadratureHistory();
}


// The high-order face quadrature does not run on foam-extend, but these
// helpers are portable and the models that call them are compiled there
void Foam::solidModel::quadDeformationGradient
(
    const CompactListList<tensor>& gradD,
    autoPtr<CompactListList<tensor>>& FPtr
)
{
    if (FPtr.empty())
    {
        FPtr.set(new CompactListList<tensor>());
    }

    FPtr().setSize(gradD.sizes());

    const List<tensor>& gradDv = gradD.m();
    List<tensor>& F = FPtr().m();

    forAll(gradDv, i)
    {
        F[i] = I + gradDv[i].T();
    }
}


void Foam::solidModel::quadInverseAndJacobian
(
    const CompactListList<tensor>& F,
    autoPtr<CompactListList<tensor>>& FinvPtr,
    autoPtr<CompactListList<scalar>>& JPtr
)
{
    if (FinvPtr.empty())
    {
        FinvPtr.set(new CompactListList<tensor>());
        JPtr.set(new CompactListList<scalar>());
    }

    FinvPtr().setSize(F.sizes());
    JPtr().setSize(F.sizes());

    const List<tensor>& Fv = F.m();
    List<tensor>& Finv = FinvPtr().m();
    List<scalar>& J = JPtr().m();

    forAll(Fv, i)
    {
        Finv[i] = inv(Fv[i]);
        J[i] = det(Fv[i]);
    }
}


void Foam::solidModel::correctTractionPatchGradient
(
    const volVectorField& D,
    volTensorField& gradD
) const
{
    const fvMesh& mesh = this->mesh();

    bool foundTractionPatch = false;
    forAll(D_.boundaryField(), patchI)
    {
        if (isA<solidTractionFvPatchVectorField>(D_.boundaryField()[patchI]))
        {
            foundTractionPatch = true;
        }
    }

    // The point values are synchronised, so all processors must take part
    if (!returnReduce(foundTractionPatch, orOp<bool>()))
    {
        return;
    }

    const pointField& points = mesh.points();
    const faceList& faces = mesh.faces();
    const vectorField& C = mesh.C();

    // Weighted sums of the displacement at the points: from the adjacent
    // fixed-value faces, whose values are the prescribed displacements, and
    // from the cells next to the adjacent traction faces, each extrapolated to
    // the point with the gradient of the cell next to the face, so that an
    // affine displacement is reproduced exactly. Only fixedValue patches count
    // as prescribed: the free components of partially fixed patches, e.g.
    // fixedDisplacementZeroShear, depend on the previous stress evaluation,
    // and the residual must be a function of the current unknowns alone
    vectorField fixedSum(mesh.nPoints(), vector::zero);
    scalarField fixedWeight(mesh.nPoints(), 0.0);
    vectorField tractionSum(mesh.nPoints(), vector::zero);
    scalarField tractionWeight(mesh.nPoints(), 0.0);

    forAll(D_.boundaryField(), patchI)
    {
        const fvPatch& fp = mesh.boundary()[patchI];

        if (fp.coupled())
        {
            continue;
        }

        const bool tractionPatch =
            isA<solidTractionFvPatchVectorField>(D_.boundaryField()[patchI]);

        if
        (
            !tractionPatch
         && !isA<fixedValueFvPatchVectorField>(D_.boundaryField()[patchI])
        )
        {
            continue;
        }

        const label start = fp.patch().start();
        const vectorField& Cf = fp.Cf();
        const labelUList& faceCells = fp.faceCells();
        const vectorField& DPatch = D.boundaryField()[patchI];

        forAll(fp, faceI)
        {
            const face& curFace = faces[start + faceI];
            const label cellI = faceCells[faceI];

            forAll(curFace, fpI)
            {
                const label pointI = curFace[fpI];
                const scalar w =
                    1.0/max(mag(points[pointI] - Cf[faceI]), SMALL);

                if (tractionPatch)
                {
                    tractionSum[pointI] +=
                        w
                       *(
                            D[cellI]
                          + ((points[pointI] - C[cellI]) & gradD[cellI])
                        );
                    tractionWeight[pointI] += w;
                }
                else
                {
                    fixedSum[pointI] +=
                        w
                       *(
                            DPatch[faceI]
                          + ((points[pointI] - Cf[faceI]) & gradD[cellI])
                        );
                    fixedWeight[pointI] += w;
                }
            }
        }
    }

#ifdef OPENFOAM_NOT_EXTEND
    syncTools::syncPointList
    (
        mesh, fixedSum, plusEqOp<vector>(), vector::zero
    );
    syncTools::syncPointList
    (
        mesh, fixedWeight, plusEqOp<scalar>(), scalar(0)
    );
    syncTools::syncPointList
    (
        mesh, tractionSum, plusEqOp<vector>(), vector::zero
    );
    syncTools::syncPointList
    (
        mesh, tractionWeight, plusEqOp<scalar>(), scalar(0)
    );
#else
    // The point sums are not synchronised across processor or cyclic patches
    forAll(mesh.boundary(), patchI)
    {
        if (mesh.boundary()[patchI].coupled())
        {
            FatalErrorInFunction
                << "correctTractionPatchGradient is not implemented on "
                << "foam-extend for meshes with coupled (processor or cyclic) "
                << "patches" << exit(FatalError);
        }
    }
#endif

    // Surface gradient over each traction face from the point values, by the
    // Gauss theorem over the face edges (exact for a linear field on a planar
    // face), and the normal row of the adjacent cell
    forAll(D_.boundaryField(), patchI)
    {
        if (!isA<solidTractionFvPatchVectorField>(D_.boundaryField()[patchI]))
        {
            continue;
        }

        const fvPatch& fp = mesh.boundary()[patchI];
        const label start = fp.patch().start();
        const vectorField nf(fp.nf());
        const scalarField& magSf = fp.magSf();
        const labelUList& faceCells = fp.faceCells();
        tensorField& gradDPatch = boundaryFieldRef(gradD)[patchI];

        forAll(fp, faceI)
        {
            const face& curFace = faces[start + faceI];
            const vector& n = nf[faceI];

            tensor surfaceGradD(tensor::zero);

            forAll(curFace, fpI)
            {
                const label p0 = curFace[fpI];
                const label p1 = curFace.nextLabel(fpI);

                const vector D0
                (
                    fixedWeight[p0] > 0
                  ? fixedSum[p0]/fixedWeight[p0]
                  : tractionSum[p0]/tractionWeight[p0]
                );
                const vector D1
                (
                    fixedWeight[p1] > 0
                  ? fixedSum[p1]/fixedWeight[p1]
                  : tractionSum[p1]/tractionWeight[p1]
                );

                // Outward in-plane edge normal times the edge length
                surfaceGradD += ((points[p1] - points[p0]) ^ n)*0.5*(D0 + D1);
            }

            gradDPatch[faceI] =
                n*(n & gradD[faceCells[faceI]]) + surfaceGradD/magSf[faceI];
        }
    }
}


Foam::mechanicalConstitutiveLawManager&
Foam::solidModel::mechanicalManager() const
{
    if (mechanicalManagerPtr_.empty())
    {
        Info<< "Creating the mechanicalConstitutiveLawManager" << endl;

        mechanicalManagerPtr_.set
        (
            new mechanicalConstitutiveLawManager(mesh(), mechanicalProperties())
        );

        mechanicalManagerPtr_->setRestartKinematicsAvailable
        (
            restartKinematicsAvailable_
        );

        makeImplicitGradientFields();
    }

    return mechanicalManagerPtr_();
}


void Foam::solidModel::makeImplicitGradientFields() const
{
    const wordList names
    (
        mechanicalManagerPtr_->implicitGradientFieldNames()
    );

    implicitGradientFields_.setSize(names.size());

    forAll(names, fieldI)
    {
        // Read on a restart, and otherwise zero, with zero flux on every
        // boundary that is not a constraint
        implicitGradientFields_.set
        (
            fieldI,
            new volScalarField
            (
                IOobject
                (
                    names[fieldI],
                    mesh().time().timeName(),
                    mesh(),
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh(),
                dimensionedScalar("zero", dimless, 0.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );

        Info<< "Solving the implicit-gradient field " << names[fieldI]
            << " for the mechanical constitutive laws" << endl;
    }
}


void Foam::solidModel::solveImplicitGradientFields()
{
    forAll(implicitGradientFields_, fieldI)
    {
        volScalarField& phi = implicitGradientFields_[fieldI];

        volScalarField source
        (
            IOobject
            (
                phi.name() + "Source",
                mesh().time().timeName(),
                mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            ),
            mesh(),
            dimensionedScalar("zero", phi.dimensions(), 0.0),
            zeroGradientFvPatchScalarField::typeName
        );

        volScalarField lengthSqr
        (
            IOobject
            (
                phi.name() + "LengthSqr",
                mesh().time().timeName(),
                mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            ),
            mesh(),
            dimensionedScalar("zero", dimArea, 0.0),
            zeroGradientFvPatchScalarField::typeName
        );

        volScalarField coefficient
        (
            IOobject
            (
                phi.name() + "Coefficient",
                mesh().time().timeName(),
                mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            ),
            mesh(),
            dimensionedScalar("one", dimless, 1.0),
            zeroGradientFvPatchScalarField::typeName
        );

        mechanicalManager().implicitGradientSource
        (
            phi.name(),
            primitiveFieldRef(source),
            primitiveFieldRef(lengthSqr),
            primitiveFieldRef(coefficient)
        );

        // The processor and other coupled patches take the neighbours' values
        lengthSqr.correctBoundaryConditions();

        // The harmonic mean, which is zero where either cell's is
        surfaceScalarField lengthSqrf
        (
            IOobject
            (
                phi.name() + "LengthSqrf",
                mesh().time().timeName(),
                mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            ),
            mesh(),
            dimensionedScalar("zero", dimArea, 0.0)
        );

        const labelUList& own = mesh().owner();
        const labelUList& nei = mesh().neighbour();
        const scalarField& lengthSqrI = lengthSqr.internalField();
        scalarField& lengthSqrfI = primitiveFieldRef(lengthSqrf);

        forAll(lengthSqrfI, faceI)
        {
            const scalar a = lengthSqrI[own[faceI]];
            const scalar b = lengthSqrI[nei[faceI]];

            lengthSqrfI[faceI] = a + b > 0 ? 2.0*a*b/(a + b) : 0.0;
        }

        forAll(lengthSqrf.boundaryField(), patchI)
        {
            const fvPatchScalarField& pLengthSqr =
                lengthSqr.boundaryField()[patchI];

            const scalarField a(pLengthSqr.patchInternalField());
            scalarField b(a);

            if (pLengthSqr.coupled())
            {
                b = pLengthSqr.patchNeighbourField();
            }

            scalarField& pLengthSqrf = boundaryFieldRef(lengthSqrf)[patchI];

            forAll(pLengthSqrf, faceI)
            {
                const scalar s = a[faceI] + b[faceI];

                pLengthSqrf[faceI] =
                    s > 0 ? 2.0*a[faceI]*b[faceI]/s : 0.0;
            }
        }

        fvScalarMatrix phiEqn
        (
            fvm::Sp(coefficient, phi)
          - fvm::laplacian(lengthSqrf, phi, "laplacian(" + phi.name() + ")")
         == source
        );

        phiEqn.solve();
    }
}


void Foam::solidModel::interpolatePointDisplacement
(
    const volVectorField& D,
    const volTensorField& gradD,
    pointVectorField& pointD
)
{
#ifdef OPENFOAM_NOT_EXTEND
    enhancedVolPointInterpolation::New(mesh()).interpolate(D, gradD, pointD);
#else
    if (mechanicalManager().nLaws() > 1)
    {
        // The least squares fit below would straddle a material interface,
        // where the displacement is continuous but its gradient jumps, and
        // smear it. Instead each cell's value is extrapolated with its own
        // gradient, which the material-aware leastSquaresS4f scheme keeps to
        // one material, as the other forks do for any number of materials
        volToPoint().interpolate(D, gradD, pointD);
    }
    else
    {
        volToPoint().interpolate(D, pointD);
    }
#endif

    correctPointDisplacement(pointD);
}


Foam::tmp<Foam::volScalarField> Foam::solidModel::initialRho() const
{
    // A registered copy, so that a field built from it takes over the
    // registration. The manager's own cache is not registered, and a plain
    // copy of it would not be either; an unregistered field is not mapped
    // when the mesh topology changes
    return tmp<volScalarField>
    (
        new volScalarField
        (
            sharedMeshIOobject
            (
                "rho",
                mesh().time().timeName(),
                IOobject::READ_IF_PRESENT,
                IOobject::NO_WRITE
            ),
            mechanicalManager().rho()
        )
    );
}


void Foam::solidModel::gradQuad
(
    const volVectorField& D,
    CompactListList<tensor>& gradDQuad
) const
{
    checkHighOrderMaterials();

    // With more than one material the least-squares stencils keep to one
    // material, and a face between two materials is reconstructed from its
    // owner's (its neighbour's side: gradQuadInterfaceNeighbour)
    hofvc::fGrad(D, gradDQuad);
}


void Foam::solidModel::checkHighOrderMaterials() const
{
    if (mechanicalManager().nLaws() < 2)
    {
        return;
    }

    // With more than one material, hofvm assembles both sides of an internal
    // interface face into the high-order Jacobian, each with its own stencil
    // and material stiffness, weighted as the interface traction is;
    // processor interface faces are assembled from this processor's side.
    // The weights and the interface stabilisation come from the high-order
    // residual
    if (highOrderJacobian() && !highOrderResidual())
    {
        FatalErrorInFunction
            << "highOrderJacobian with more than one material needs "
            << "highOrderResidual true" << exit(FatalError);
    }

    if
    (
        highOrderJacobian()
     && !displacementLeastSquares().interfaceNeighbourFaceGradCoeffsPtr()
    )
    {
        FatalErrorInFunction
            << "highOrderJacobian is not supported with more than one "
            << "material by this reconstruction scheme: it provides no "
            << "neighbour-side coefficients for the material interface "
            << "faces." << nl
            << "    Set highOrderJacobian false, or use movingLeastSquares, "
            << "kExactLeastSquares or pointLeastSquares"
            << exit(FatalError);
    }

    if (highOrderResidual() && !supportsMaterialInterfaceQuad())
    {
        FatalErrorInFunction
            << "The " << type() << " solid model does not support more "
            << "than one material with the high-order face quadrature"
            << exit(FatalError);
    }
}


bool Foam::solidModel::materialInterfaceQuad() const
{
    return highOrderResidual() && mechanicalManager().nLaws() > 1;
}


Foam::CompactListList<Foam::tensor>& Foam::solidModel::gradDQuadNei() const
{
    if (gradDQuadNeiPtr_.empty())
    {
        // One row per face, sized as the face's quadrature points on a face
        // between two materials and empty on every other face
        auto& faceQuadPts = compactListListCRef
        (
            displacementLeastSquares().quadrature().faceQuadPoints()
        );
        auto& interfaceStencils = compactListListCRef
        (
            displacementLeastSquares().stencil()
           .interfaceNeighbourFacesStencil()
        );

        labelList rowSizes(faceQuadPts.size(), 0);
        for (label faceI = 0; faceI < mesh().nInternalFaces(); ++faceI)
        {
            if (interfaceStencils[faceI].size() > 0)
            {
                rowSizes[faceI] = faceQuadPts[faceI].size();
            }
        }

        // Built from its row sizes, which sets the row count on every fork
        // (OpenFOAM.org stores it apart from the offsets), so that sizes()
        // of this list and of its copies holds one entry per face
        gradDQuadNeiPtr_.set(new CompactListList<tensor>(rowSizes));
        gradDQuadNeiPtr_().m() = tensor::zero;
    }

    return autoPtrRef(gradDQuadNeiPtr_);
}


const Foam::CompactListList<Foam::tensor>&
Foam::solidModel::gradDQuadNei0() const
{
    if (gradDQuadNei0Ptr_.empty())
    {
        // From the previous-time displacement, as gradDQuad0() is, so that a
        // restart starts from the right history
        gradDQuadNei0Ptr_.set
        (
            new CompactListList<tensor>(gradDQuadNei().sizes())
        );
        gradQuadInterfaceNeighbour(D_.oldTime(), gradDQuadNei0Ptr_());
    }

    return autoPtrRef(gradDQuadNei0Ptr_);
}


Foam::CompactListList<Foam::symmTensor>&
Foam::solidModel::sigmaQuadNei() const
{
    if (sigmaQuadNeiPtr_.empty())
    {
        sigmaQuadNeiPtr_.set
        (
            new CompactListList<symmTensor>(gradDQuadNei().sizes())
        );
        sigmaQuadNeiPtr_().m() = symmTensor::zero;
    }

    return autoPtrRef(sigmaQuadNeiPtr_);
}


void Foam::solidModel::gradQuadInterfaceNeighbour
(
    const volVectorField& D,
    CompactListList<tensor>& gradDQuadNei
) const
{
    displacementLeastSquares().fGradInterfaceNeighbour(D, gradDQuadNei);
}


const Foam::integrationPointTopology&
Foam::solidModel::interfaceNeighbourTopology() const
{
    return mechanicalManager().interfaceNeighbourTopologyFor(gradDQuadNei());
}


namespace
{
    // The interface traction weightings, in the order of their indices
    const char* const interfaceWeightingNames[] =
    {
        "average", "harmonic", "stiffnessWeighted", "stiffer", "softer"
    };
    const Foam::label nInterfaceWeightings = 5;
    enum interfaceWeighting
    {
        averageWeighting,
        harmonicWeighting,
        stiffnessWeighting,
        stifferWeighting,
        softerWeighting
    };

    // The owner side's weight on a face between two materials, from the two
    // sides' stiffness scales. Every weighting is symmetric in the two
    // sides, so that the result does not depend on which is the owner, nor
    // on the order of the materials
    Foam::scalar interfaceOwnWeight
    (
        const Foam::label weighting,
        const Foam::scalar aOwn,
        const Foam::scalar aNei
    )
    {
        if (weighting == harmonicWeighting)
        {
            // The more compliant side counts more
            return aNei/(aOwn + aNei);
        }
        else if (weighting == stiffnessWeighting)
        {
            // The stiffer side counts more
            return aOwn/(aOwn + aNei);
        }
        else if (weighting == stifferWeighting && aOwn != aNei)
        {
            return (aOwn > aNei) ? 1.0 : 0.0;
        }
        else if (weighting == softerWeighting && aOwn != aNei)
        {
            return (aOwn < aNei) ? 1.0 : 0.0;
        }

        return 0.5;
    }


    // Replace each processor face's value in boundaryValues (indexed by
    // boundary face, from nInternalFaces) by the value of the same face on
    // the other processor. Every rank sends on every processor patch, then
    // receives on every one, so this cannot deadlock however the patches are
    // ordered, and is collective-safe whether or not a rank has any
    // material interface
    template<class Type>
    void swapProcessorFaceValues
    (
        const Foam::fvMesh& mesh,
        Foam::Field<Type>& boundaryValues
    )
    {
        using namespace Foam;

        const label nInternalFaces = mesh.nInternalFaces();

#ifdef FOAMEXTEND
        // foam-extend has no PstreamBuffers: send on every patch with a
        // blocking (buffered) send, then receive
        forAll(mesh.boundary(), patchI)
        {
            const fvPatch& patch = mesh.boundary()[patchI];

            if (isA<processorFvPatch>(patch))
            {
                const label start = patch.patch().start() - nInternalFaces;

                Field<Type> sendValues(patch.size());
                forAll(sendValues, i)
                {
                    sendValues[i] = boundaryValues[start + i];
                }

                refCast<const processorFvPatch>(patch).send
                (
                    Pstream::commsTypes::blocking,
                    sendValues
                );
            }
        }

        forAll(mesh.boundary(), patchI)
        {
            const fvPatch& patch = mesh.boundary()[patchI];

            if (isA<processorFvPatch>(patch))
            {
                const label start = patch.patch().start() - nInternalFaces;

                Field<Type> receiveValues(patch.size());
                refCast<const processorFvPatch>(patch).receive
                (
                    Pstream::commsTypes::blocking,
                    receiveValues
                );

                forAll(receiveValues, i)
                {
                    boundaryValues[start + i] = receiveValues[i];
                }
            }
        }
#else
        PstreamBuffers pBufs(Pstream::commsTypes::nonBlocking);

        forAll(mesh.boundary(), patchI)
        {
            const fvPatch& patch = mesh.boundary()[patchI];

            if (isA<processorFvPatch>(patch))
            {
                const label start = patch.patch().start() - nInternalFaces;

                Field<Type> sendValues(patch.size());
                forAll(sendValues, i)
                {
                    sendValues[i] = boundaryValues[start + i];
                }

                UOPstream os
                (
                    refCast<const processorFvPatch>(patch).neighbProcNo(),
                    pBufs
                );
                os << sendValues;
            }
        }

        pBufs.finishedSends();

        forAll(mesh.boundary(), patchI)
        {
            const fvPatch& patch = mesh.boundary()[patchI];

            if (isA<processorFvPatch>(patch))
            {
                const label start = patch.patch().start() - nInternalFaces;

                UIPstream is
                (
                    refCast<const processorFvPatch>(patch).neighbProcNo(),
                    pBufs
                );
                Field<Type> receiveValues(is);

                forAll(receiveValues, i)
                {
                    boundaryValues[start + i] = receiveValues[i];
                }
            }
        }
#endif
    }


    // The cell stiffness and the normal distance from the cell centre to the
    // face of every boundary face's own side, and the same of the other side
    // for processor faces, exchanged, so that both processors of a face
    // hold the same pair
    void processorFaceSides
    (
        const Foam::fvMesh& mesh,
        const Foam::scalarField& K,
        Foam::scalarField& ownK,
        Foam::scalarField& ownDelta,
        Foam::scalarField& otherK,
        Foam::scalarField& otherDelta
    )
    {
        using namespace Foam;

        const label nBoundaryFaces = mesh.nFaces() - mesh.nInternalFaces();

        ownK.setSize(nBoundaryFaces, 0.0);
        ownDelta.setSize(nBoundaryFaces, 0.0);

        forAll(mesh.boundary(), patchI)
        {
            const fvPatch& patch = mesh.boundary()[patchI];

            if (!isA<processorFvPatch>(patch))
            {
                continue;
            }

            const label start = patch.patch().start() - mesh.nInternalFaces();
            const labelUList& faceCells = patch.faceCells();
            const vectorField& Cf = patch.Cf();
            const vectorField nf(patch.nf());
            const vectorField& C = mesh.C();

            forAll(patch, i)
            {
                ownK[start + i] = K[faceCells[i]];
                ownDelta[start + i] =
                    max(mag(nf[i] & (Cf[i] - C[faceCells[i]])), VSMALL);
            }
        }

        otherK = ownK;
        otherDelta = ownDelta;
        swapProcessorFaceValues(mesh, otherK);
        swapProcessorFaceValues(mesh, otherDelta);
    }
}


Foam::label Foam::solidModel::interfaceTractionWeighting() const
{
    if (interfaceTractionWeighting_ == -1)
    {
        const word weighting
        (
            highOrderCoeffsDict().lookupOrDefault<word>
            (
                "interfaceTractionWeighting",
                "average"
            )
        );

        for (label i = 0; i < nInterfaceWeightings; ++i)
        {
            if (weighting == interfaceWeightingNames[i])
            {
                interfaceTractionWeighting_ = i;
            }
        }

        if (interfaceTractionWeighting_ == -1)
        {
            FatalIOErrorInFunction(highOrderCoeffsDict())
                << "Unknown interfaceTractionWeighting '" << weighting << "'."
                << nl << "    Valid weightings are average, harmonic, "
                << "stiffnessWeighted, stiffer and softer"
                << exit(FatalIOError);
        }
    }

    return interfaceTractionWeighting_;
}


void Foam::solidModel::combineInterfaceTraction
(
    surfaceVectorField& traction,
    const surfaceVectorField& neighbourTraction,
    const volScalarField& impK
) const
{
    const label weighting = interfaceTractionWeighting();

    // The internal interface faces are those with neighbour-side points
    const labelList rowSizes(gradDQuadNei().sizes());
    const labelUList& own = mesh().owner();
    const labelUList& nei = mesh().neighbour();
    const vectorField& Cf = mesh().faceCentres();
    const vectorField& C = mesh().C();
    const vectorField& Sf = mesh().faceAreas();
    const scalarField& K = impK;

    vectorField& tractionI = primitiveFieldRef(traction);
    const vectorField& neiTractionI = neighbourTraction;

    // The owner weight of each interface face, which the high-order Jacobian
    // (hofvm) is given so that it combines the two sides alike
    if (materialInterfaceOwnerWeightPtr_.empty())
    {
        materialInterfaceOwnerWeightPtr_.set
        (
            new surfaceScalarField
            (
                IOobject
                (
                    "materialInterfaceOwnerWeight",
                    mesh().time().timeName(),
                    mesh(),
                    IOobject::NO_READ,
                    IOobject::NO_WRITE,
                    false
                ),
                mesh(),
                dimensionedScalar("half", dimless, 0.5)
            )
        );
    }
    surfaceScalarField& ownWeightField = materialInterfaceOwnerWeightPtr_();
    ownWeightField = dimensionedScalar("half", dimless, 0.5);
    scalarField& ownWeightI = primitiveFieldRef(ownWeightField);

    for (label faceI = 0; faceI < mesh().nInternalFaces(); ++faceI)
    {
        if (rowSizes[faceI] == 0)
        {
            continue;
        }

        // Each side's stiffness scale: K over the normal distance from its
        // cell centre to the face
        const vector n(Sf[faceI]/mag(Sf[faceI]));
        const label ownCellI = own[faceI];
        const label neiCellI = nei[faceI];
        const scalar aOwn =
            K[ownCellI]/max(mag(n & (Cf[faceI] - C[ownCellI])), VSMALL);
        const scalar aNei =
            K[neiCellI]/max(mag(n & (C[neiCellI] - Cf[faceI])), VSMALL);

        const scalar ownWeight = interfaceOwnWeight(weighting, aOwn, aNei);
        ownWeightI[faceI] = ownWeight;

        tractionI[faceI] =
            ownWeight*tractionI[faceI]
          + (1.0 - ownWeight)*neiTractionI[faceI];
    }

    // Processor faces between two materials: each processor holds its own
    // side's traction; the other side's is exchanged, negated as the other
    // processor's face normal is opposite. Both processors take the weights
    // from the same pair of exchanged values, and the processor with the
    // lower number computes them, so that the two tractions are exactly
    // opposite. The exchange is collective: every rank takes part, including
    // one with no faces, whose interface face list is empty
    const boolList& interfaceFace =
        displacementLeastSquares().stencil().materialInterfaceFace();

    const label nInternalFaces = mesh().nInternalFaces();
    vectorField otherTraction
    (
        mesh().nFaces() - nInternalFaces,
        vector::zero
    );

    forAll(mesh().boundary(), patchI)
    {
        const label start = mesh().boundary()[patchI].patch().start();

        forAll(traction.boundaryField()[patchI], i)
        {
            otherTraction[start - nInternalFaces + i] =
                traction.boundaryField()[patchI][i];
        }
    }

    swapProcessorFaceValues(mesh(), otherTraction);

    scalarField ownK, ownDelta, otherK, otherDelta;
    processorFaceSides(mesh(), K, ownK, ownDelta, otherK, otherDelta);

    forAll(mesh().boundary(), patchI)
    {
        const fvPatch& patch = mesh().boundary()[patchI];

        if (!isA<processorFvPatch>(patch))
        {
            continue;
        }

        const bool lowerProc =
            Pstream::myProcNo()
          < refCast<const processorFvPatch>(patch).neighbProcNo();
        const label start = patch.patch().start();
        vectorField& patchTraction = boundaryFieldRef(traction)[patchI];
        scalarField& patchOwnWeight = boundaryFieldRef(ownWeightField)[patchI];

        forAll(patch, i)
        {
            if (!interfaceFace[start + i])
            {
                continue;
            }

            const label bI = start - nInternalFaces + i;
            const scalar aOwn = ownK[bI]/ownDelta[bI];
            const scalar aOther = otherK[bI]/otherDelta[bI];

            // The lower processor's side weight, the same on both
            const scalar lowerWeight =
                lowerProc
              ? interfaceOwnWeight(weighting, aOwn, aOther)
              : interfaceOwnWeight(weighting, aOther, aOwn);

            // This processor's side weight, which the high-order Jacobian
            // applies to this side's coefficients
            const scalar sideWeight =
                lowerProc ? lowerWeight : 1.0 - lowerWeight;
            patchOwnWeight[i] = sideWeight;

            patchTraction[i] =
                sideWeight*patchTraction[i]
              - (1.0 - sideWeight)*otherTraction[bI];
        }
    }
}


void Foam::solidModel::interfaceSeriesStiffness
(
    surfaceScalarField& impKf,
    const volScalarField& impK
) const
{
    const labelList material(cellMaterialID(mesh()));
    const labelUList& own = mesh().owner();
    const labelUList& nei = mesh().neighbour();
    const vectorField& Cf = mesh().faceCentres();
    const vectorField& C = mesh().C();
    const vectorField& Sf = mesh().faceAreas();
    const scalarField& K = impK;

    scalarField& impKfI = primitiveFieldRef(impKf);

    for (label faceI = 0; faceI < mesh().nInternalFaces(); ++faceI)
    {
        const label ownCellI = own[faceI];
        const label neiCellI = nei[faceI];

        if (material[ownCellI] == material[neiCellI])
        {
            continue;
        }

        const vector n(Sf[faceI]/mag(Sf[faceI]));
        const scalar deltaOwn = mag(n & (Cf[faceI] - C[ownCellI]));
        const scalar deltaNei = mag(n & (C[neiCellI] - Cf[faceI]));

        impKfI[faceI] =
            (deltaOwn + deltaNei)
           /max(deltaOwn/K[ownCellI] + deltaNei/K[neiCellI], VSMALL);
    }

    // Processor faces between two materials, from the exchanged pair of
    // stiffnesses and distances: the sums are symmetric in the two sides, so
    // both processors compute the same value
    // cellZoneInterfaceCoupled sizes the row of every patch, so a processor
    // patch's row has one entry per face
    const List<boolList> coupledInterface(cellZoneInterfaceCoupled(mesh()));

    scalarField ownK, ownDelta, otherK, otherDelta;
    processorFaceSides(mesh(), K, ownK, ownDelta, otherK, otherDelta);

    forAll(mesh().boundary(), patchI)
    {
        const fvPatch& patch = mesh().boundary()[patchI];

        if (!isA<processorFvPatch>(patch))
        {
            continue;
        }

        const label start = patch.patch().start() - mesh().nInternalFaces();
        scalarField& patchImpKf = boundaryFieldRef(impKf)[patchI];

        forAll(patch, i)
        {
            if (!coupledInterface[patchI][i])
            {
                continue;
            }

            const label bI = start + i;

            patchImpKf[i] =
                (ownDelta[bI] + otherDelta[bI])
               /max
                (
                    ownDelta[bI]/ownK[bI] + otherDelta[bI]/otherK[bI],
                    VSMALL
                );
        }
    }
}


Foam::scalar Foam::solidModel::interfaceStabilisationScale() const
{
    if (interfaceStabilisationScale_ < 0)
    {
        if (momentumStabilisation().type() == "multiple")
        {
            FatalErrorInFunction
                << "The multiple momentum stabilisation is not supported "
                << "with more than one material and the high-order face "
                << "quadrature: on the faces between two materials its "
                << "penalty would be rescaled by its outer scaleFactor "
                << "alone." << nl
                << "    With high order it can combine only alpha models, "
                << "which is the same as one alpha model whose scaleFactor "
                << "is the outer scaleFactor times the sum of theirs: use "
                << "that" << exit(FatalError);
        }

        const scalar interfaceScale
        (
            highOrderCoeffsDict().lookupOrDefault<scalar>
            (
                "interfaceStabilisationScaleFactor",
                1.0
            )
        );
        const scalar scale = momentumStabilisation().scaleFactor();

        if (interfaceScale <= 0 || scale <= 0)
        {
            FatalIOErrorInFunction(highOrderCoeffsDict())
                << "With more than one material, the momentum stabilisation "
                << "is all that holds the two sides of a material interface "
                << "together, so its scaleFactor (" << scale << ") and "
                << "interfaceStabilisationScaleFactor (" << interfaceScale
                << ") must be positive" << exit(FatalIOError);
        }

        interfaceStabilisationScale_ = interfaceScale;
    }

    return interfaceStabilisationScale_;
}


void Foam::solidModel::addInterfaceStabilisation
(
    surfaceVectorField& traction,
    const surfaceScalarField& impKf
) const
{
    const scalar interfaceScale = interfaceStabilisationScale();
    const scalar scale = momentumStabilisation().scaleFactor();

    // faceVector holds scale times a term that does not depend on scale, for
    // every stabilisation type but multiple, which is refused in
    // interfaceStabilisationScale(): add the difference
    const scalar extra = interfaceScale/scale - 1.0;

    // The factor interfaceScale/scale on the interface faces, which the
    // high-order Jacobian (hofvm::insertAlphaStabIntoPETScMatrix) is given so
    // that it scales those faces alike
    {
        if (materialInterfaceStabMultiplierPtr_.empty())
        {
            materialInterfaceStabMultiplierPtr_.set
            (
                new surfaceScalarField
                (
                    IOobject
                    (
                        "materialInterfaceStabMultiplier",
                        mesh().time().timeName(),
                        mesh(),
                        IOobject::NO_READ,
                        IOobject::NO_WRITE,
                        false
                    ),
                    mesh(),
                    dimensionedScalar("one", dimless, 1.0)
                )
            );
        }
        surfaceScalarField& mult = materialInterfaceStabMultiplierPtr_();
        mult = dimensionedScalar("one", dimless, 1.0);
        const boolList& interfaceFaces =
            displacementLeastSquares().stencil().materialInterfaceFace();
        scalarField& mI = primitiveFieldRef(mult);
        forAll(mI, faceI)
        {
            if (!interfaceFaces.empty() && interfaceFaces[faceI])
            {
                mI[faceI] = interfaceScale/scale;
            }
        }

        // Processor faces between two materials, which the residual scales
        // below as well
        if (!interfaceFaces.empty())
        {
            forAll(mesh().boundary(), patchI)
            {
                const fvPatch& patch = mesh().boundary()[patchI];

                if (!isA<processorFvPatch>(patch))
                {
                    continue;
                }

                const label start = patch.patch().start();
                scalarField& patchMult = boundaryFieldRef(mult)[patchI];

                forAll(patchMult, i)
                {
                    if (interfaceFaces[start + i])
                    {
                        patchMult[i] = interfaceScale/scale;
                    }
                }
            }
        }
    }

    if (mag(interfaceScale - scale) < SMALL*scale)
    {
        return;
    }

    // The interface faces are those with neighbour-side points
    const labelList rowSizes(gradDQuadNei().sizes());
    const vectorField& stabI = momentumStabilisation().faceVector();
    const scalarField& impKfI = impKf;
    vectorField& tractionI = primitiveFieldRef(traction);

    for (label faceI = 0; faceI < mesh().nInternalFaces(); ++faceI)
    {
        if (rowSizes[faceI] > 0)
        {
            tractionI[faceI] += extra*impKfI[faceI]*stabI[faceI];
        }
    }

    // Processor faces between two materials. impKf is the same on both
    // processors and the jump is opposite, so the two stay opposite
    const boolList& interfaceFace =
        displacementLeastSquares().stencil().materialInterfaceFace();

    if (interfaceFace.empty())
    {
        return;
    }

    const surfaceVectorField& stab = momentumStabilisation().faceVector();

    forAll(mesh().boundary(), patchI)
    {
        const fvPatch& patch = mesh().boundary()[patchI];

        if (!isA<processorFvPatch>(patch))
        {
            continue;
        }

        const label start = patch.patch().start();
        const scalarField& patchImpKf = impKf.boundaryField()[patchI];
        const vectorField& patchStab = stab.boundaryField()[patchI];
        vectorField& patchTraction = boundaryFieldRef(traction)[patchI];

        forAll(patch, i)
        {
            if (interfaceFace[start + i])
            {
                patchTraction[i] += extra*patchImpKf[i]*patchStab[i];
            }
        }
    }
}


const Foam::surfaceScalarField*
Foam::solidModel::materialInterfaceOwnerWeight() const
{
    return
        materialInterfaceOwnerWeightPtr_.empty()
      ? nullptr
      : &materialInterfaceOwnerWeightPtr_();
}


const Foam::surfaceScalarField*
Foam::solidModel::materialInterfaceStabMultiplier() const
{
    return
        materialInterfaceStabMultiplierPtr_.empty()
      ? nullptr
      : &materialInterfaceStabMultiplierPtr_();
}


void Foam::solidModel::checkFrameworkGradScheme(const word& fieldName) const
{
    if (mechanicalManager().nLaws() < 2)
    {
        return;
    }

    const word gradScheme
    (
#ifdef OPENFOAM_NOT_EXTEND
        mesh().gradScheme("grad(" + fieldName + ')')
#else
        mesh().schemesDict().gradScheme("grad(" + fieldName + ')')
#endif
    );

    if (gradScheme != "leastSquaresS4f")
    {
        FatalErrorInFunction
            << "More than one material needs a material-aware gradient for "
            << "grad(" << fieldName << "), and `" << gradScheme << "` is not "
            << "one." << nl << nl
            << "    One gradient is computed on the whole mesh, which only "
            << "works if the scheme keeps a cell's stencil within its own "
            << "material. Set "
            << "`grad(" << fieldName << ") leastSquaresS4f;` in fvSchemes."
            << abort(FatalError);
    }
}


Foam::tmp<Foam::volScalarField> Foam::solidModel::lawImpK
(
    mechanicalConstitutiveLawManager& manager,
    const tangentRequest req,
    const word& fieldName
) const
{
    tmp<volScalarField> tImpK
    (
        new volScalarField
        (
            IOobject
            (
                fieldName,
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

    // Evaluate the tangent at zero gradient against a state with no history.
    // impK is formed once and kept, so this gives the same elastic
    // preconditioner on a cold start and on a restart without disturbing the
    // stored constitutive state
    const volTensorField zeroGradD
    (
        IOobject
        (
            "zeroGradD",
            mesh().time().timeName(),
            mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh(),
        dimensionedTensor("zero", gradD().dimensions(), tensor::zero)
    );

    manager.updateScalarTangent
    (
        zeroGradD,
        zeroGradD,
        mesh().time().deltaTValue(),
        impK,
        req,
        true        // evaluate against a state with no history
    );

    return tImpK;
}


void Foam::solidModel::setMixedPressureScale(const volScalarField& impK)
{
    // With the PETSc pressure unknown pHat = p/s and the pressure rows of the
    // residual multiplied by s, F(D, p) = (F_D, F_p) = 0 becomes
    // (F_D(D, s*pHat), s*F_p(D, s*pHat)) = 0, which has the same roots: the
    // converged D and p are unchanged, while the conditioning and the norm
    // of the nonlinear stopping test change. The assembled blocks become
    // A_DD, s*A_Dp, s*A_pD and s*s*A_pp. impK has the dimensions of a
    // stress, so pHat is a strain-like unknown, as the displacement gradient
    // is: the scaling balances magnitudes, it does not nondimensionalise
    const scalarField& impKI = impK;
    const scalarField& V = mesh().V();

    scalar impKV = 0;
    scalar Vtot = 0;
    forAll(impKI, cellI)
    {
        impKV += impKI[cellI]*V[cellI];
        Vtot += V[cellI];
    }
    reduce(impKV, sumOp<scalar>());
    reduce(Vtot, sumOp<scalar>());

    mixedPressureScale_ = impKV/max(Vtot, VSMALL);

    if (!(mixedPressureScale_ > VSMALL) || mixedPressureScale_ > VGREAT)
    {
        FatalErrorInFunction
            << "The volume average of the implicit stiffness impK, "
            << mixedPressureScale_ << ", is not a finite positive scale for "
            << "the mixed displacement-pressure system" << abort(FatalError);
    }

    Info<< "Mixed system pressure scale (volume average of impK): "
        << mixedPressureScale_ << endl;

    // One scale serves the whole mesh. Where impK varies, e.g. between
    // materials, the stiffer and softer regions are not balanced equally
    const scalar minImpK = gMin(impKI);
    const scalar maxImpK = gMax(impKI);

    if (maxImpK > 2.0*minImpK)
    {
        WarningInFunction
            << "impK varies from " << minImpK << " to " << maxImpK
            << ", but the mixed displacement-pressure system is scaled by"
            << " its volume average only." << nl
            << "    If the nonlinear or linear solves converge poorly, this"
            << " single scale is a possible cause" << endl;
    }
}


Foam::tmp<Foam::volScalarField> Foam::solidModel::shearModulus() const
{
    // The deviatoric scalar tangent is (4/3)*mu
    tmp<volScalarField> tmu;

    if (nonLinGeom() == nonLinearGeometry::LINEAR_GEOMETRY)
    {
        tmu =
            lawImpK
            (
                mechanicalManager(),
                tangentRequest::scalarDeviatoric,
                "shearModulus"
            );
    }
    else
    {
        // Finite-strain laws may not implement the small-strain tangent, so
        // evaluate the finite-strain tangent in the undeformed configuration
        tmu =
            tmp<volScalarField>
            (
                new volScalarField
                (
                    IOobject
                    (
                        "shearModulus",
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

        const volTensorField identity
        (
            IOobject
            (
                "identityF",
                mesh().time().timeName(),
                mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh(),
            dimensionedTensor("I", dimless, tensor::I)
        );

        const volScalarField one
        (
            IOobject
            (
                "identityJ",
                mesh().time().timeName(),
                mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh(),
            dimensionedScalar("one", dimless, 1.0)
        );

        mechanicalManager().updateScalarTangentFiniteStrain
        (
            identity,
            identity,
            identity,
            identity,
            one,
            one,
            mesh().time().deltaTValue(),
#ifdef OPENFOAM_NOT_EXTEND
            tmu.ref(),
#else
            tmu(),
#endif
            tangentRequest::scalarDeviatoric
        );
    }

#ifdef OPENFOAM_NOT_EXTEND
    tmu.ref() *= 0.75;
#else
    tmu() *= 0.75;
#endif

    return tmu;
}


void Foam::solidModel::end()
{
    solidProperties_.rename
    (
        solidProperties().IOobject::name() + ".withDefaultValues"
    );
    solidProperties_.regIOobject::write();

    if (!thermalPtr_.empty())
    {
        thermal().rename
        (
            thermal().IOobject::name() + ".withDefaultValues"
        );
        static_cast<const IOdictionary>(thermal()).regIOobject::write();
    }

    physicsModel::end();
}


Foam::tmp<Foam::volTensorField> Foam::solidModel::couplingField
(
    const word& fieldName
) const
{
    FatalErrorInFunction
        << "Coupling field \"" << fieldName
        << "\" requested from solidModel type " << type() << nl
        << "This solidModel does not support coupling fields." << nl
        << "Override couplingField() in the derived class to enable coupling."
        << abort(FatalError);

    // Keep compiler happy
    return tmp<volTensorField>(nullptr);
}


Foam::autoPtr<Foam::solidModel> Foam::solidModel::New
(
    Time& runTime,
    const word& region
)
{

    // It is possible to run a single region of a multi-region case (e.g., to
    // check the convergence of that single region) by setting it in
    // physicsProperties and in the controlDict under the subDict 'solid'.
    // This also allows the region name not to be 'region0'
    // or 'solid' but user defined.
    // See https://github.com/solids4foam/solids4foam/pull/83
    const word runRegion
    (
        runTime.controlDict().subOrEmptyDict("solid").lookupOrDefault<word>
        (
            "region", region
        )
    );

    // NB: dictionary must be unregistered to avoid adding to the database

    IOdictionary props
    (
        IOobject
        (
            "solidProperties",
            bool(runRegion == dynamicFvMesh::defaultRegion)
          ? fileName(runTime.caseConstant())
          : fileName(runTime.caseConstant()/runRegion),
            runTime,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false  // Do not register
        )
    );

    const word modelType(props.lookup("solidModel"));

    Info<< "Selecting solidModel " << modelType << endl;

#ifdef OPENFOAM_COM
    auto* ctorPtr = dictionaryConstructorTable(modelType);

    if (!ctorPtr)
    {
        FatalIOErrorInLookup
        (
            props,
            "solidModel",
            modelType,
            *dictionaryConstructorTablePtr_
        ) << exit(FatalIOError);
    }

#else
    dictionaryConstructorTable::iterator cstrIter =
        dictionaryConstructorTablePtr_->find(modelType);

    if (cstrIter == dictionaryConstructorTablePtr_->end())
    {
        FatalErrorIn
        (
            "solidModel::New(Time&, const word&)"
        )   << "Unknown solidModel type " << modelType
            << endl << endl
            << "Valid solidModel types are :" << endl
            << dictionaryConstructorTablePtr_->toc()
            << exit(FatalError);
    }

    auto* ctorPtr = cstrIter();
#endif

    autoPtr<solidModel> modelPtr(ctorPtr(runTime, runRegion));

    // Asked here, once the model is fully constructed and its override can be
    // seen, so that a solid model which cannot do this refuses the option
    // rather than silently ignoring it
    if (modelPtr->timeStepIndependentPressureStabilisation_)
    {
        if (!modelPtr->supportsTimeStepIndependentPressureStabilisation())
        {
            FatalErrorIn("solidModel::New(Time&, const word&)")
                << "timeStepIndependentPressureStabilisation is set in the "
                << modelType << " coefficients, and this solid model does "
                << "not support it." << nl
                << "    It is supported by the total Lagrangian and linear "
                << "geometry total displacement models, with solvePressure. "
                << "Remove timeStepIndependentPressureStabilisation, or use "
                << "one of those."
                << exit(FatalError);
        }

        if (!modelPtr->solvePressure())
        {
            FatalErrorIn("solidModel::New(Time&, const word&)")
                << "timeStepIndependentPressureStabilisation requires the "
                << "mixed displacement-pressure formulation. Set "
                << "solvePressure in the " << modelType << " coefficients, "
                << "or remove timeStepIndependentPressureStabilisation."
                << exit(FatalError);
        }

        Info<< "    The pressure stabilisation does not depend on the time "
            << "step" << endl;
    }

    // Asked here, once the model is fully constructed and its override can be
    // seen, so that a solid model which cannot smooth the hydrostatic stress
    // refuses a case that asks for it rather than silently ignoring it. A
    // model that can has the request validated here too, rather than at the
    // first stress update: a model running the mixed formulation returns from
    // its stress update before reaching the smoothing, so solvePressure with
    // solvePressureEqn would otherwise be accepted and the smoothing silently
    // ignored.
    //
    // Of every case that has a mechanicalProperties, whether or not the model
    // has read it or built the framework manager yet: both are made on first
    // use, so gating on either would let a model that makes them lazily skip
    // the check
    IOobject mechPropsIO
    (
        "mechanicalProperties",
        runTime.constant(),
        modelPtr->mesh(),
        IOobject::NO_READ,
        IOobject::NO_WRITE
    );

#ifdef OPENFOAM_NOT_EXTEND
    const bool hasMechProps = mechPropsIO.typeHeaderOk<IOdictionary>(true);
#else
    const bool hasMechProps = mechPropsIO.headerOk();
#endif

    if (hasMechProps && modelPtr->hydrostaticSmoothingRequested())
    {
        if (!modelPtr->supportsHydrostaticSmoothing())
        {
            FatalErrorIn("solidModel::New(Time&, const word&)")
                << "solvePressureEqn is set in mechanicalProperties, and "
                << "solid model " << modelType << " cannot smooth the "
                << "hydrostatic stress." << nl
                << "    It is supported by the updated Lagrangian, total "
                << "Lagrangian and linear geometry total displacement "
                << "models. Remove solvePressureEqn, or use one of those."
                << exit(FatalError);
        }

        modelPtr->smoothHydrostaticStress();
    }

    // Likewise for the implicit-gradient fields: a model that does not solve
    // them would leave them at their initial values
    if
    (
        hasMechProps
     && modelPtr->mechanicalManager().implicitGradientFieldNames().size()
    )
    {
        const wordList names
        (
            modelPtr->mechanicalManager().implicitGradientFieldNames()
        );

        if (!modelPtr->supportsImplicitGradientFields())
        {
            FatalErrorIn("solidModel::New(Time&, const word&)")
                << "The mechanical constitutive laws read the "
                << "implicit-gradient fields " << names << ", and solid model "
                << modelType << " cannot solve them." << nl
                << "    They are solved by the updated Lagrangian, total "
                << "Lagrangian and linear geometry total displacement "
                << "models, with the cell-centred stress."
                << exit(FatalError);
        }

        if
        (
            modelPtr->solutionAlg()
         != solutionAlgorithm::IMPLICIT_SEGREGATED
        )
        {
            FatalErrorIn("solidModel::New(Time&, const word&)")
                << "The mechanical constitutive laws read the "
                << "implicit-gradient fields " << names << ", and the "
                << modelType << " solution algorithm is "
                << solutionAlgorithmNames_[modelPtr->solutionAlg()] << "."
                << nl
                << "    The fields are solved once per outer iteration, "
                << "lagged, which only the implicitSegregated algorithm "
                << "converges."
                << exit(FatalError);
        }
    }

    return modelPtr;
}


void Foam::solidModel::setTraction
(
    fvPatchVectorField& tractionPatch,
    const vectorField& traction
)
{
    if (tractionPatch.type() == solidTractionFvPatchVectorField::typeName)
    {
        solidTractionFvPatchVectorField& patchD =
            refCast<solidTractionFvPatchVectorField>(tractionPatch);

        patchD.setTraction(traction);
    }
    else
    {
        FatalErrorIn
        (
            "void Foam::solidModel::setTraction\n"
            "(\n"
            "    fvPatchVectorField& tractionPatch,\n"
            "    const vectorField& traction\n"
            ")"
        )   << "Boundary condition "
            << tractionPatch.type()
            << " for patch " << tractionPatch.patch().name()
            << " should instead be type "
            << solidTractionFvPatchVectorField::typeName
            << abort(FatalError);
    }
}

void Foam::solidModel::setTractionQuadrature
(
    fvPatchVectorField& tractionPatch,
    const CompactListList<vector>& traction
)
{
    if (tractionPatch.type() == solidTractionFvPatchVectorField::typeName)
    {
        solidTractionFvPatchVectorField& patchD =
            refCast<solidTractionFvPatchVectorField>(tractionPatch);

        patchD.setTractionQuadrature(traction);
    }
    else
    {
        FatalErrorInFunction
            << "Boundary condition " << tractionPatch.type() << " for patch "
            << tractionPatch.patch().name() << " should instead be type "
            << solidTractionFvPatchVectorField::typeName << abort(FatalError);
    }
}


void Foam::solidModel::setTraction
(
    const label interfaceI,
    const label patchID,
    const vectorField& faceZoneTraction
)
{
    const vectorField patchTraction
    (
        globalPatches()[interfaceI].globalFaceToPatch(faceZoneTraction)
    );

    setTraction(boundaryFieldRef(solutionD())[patchID], patchTraction);
}


void Foam::solidModel::setPressure
(
    fvPatchVectorField& tractionPatch,
    const scalarField& pressure
)
{
    if (tractionPatch.type() == solidTractionFvPatchVectorField::typeName)
    {
        solidTractionFvPatchVectorField& patchD =
            refCast<solidTractionFvPatchVectorField>(tractionPatch);

        patchD.pressure() = pressure;
    }
    else
    {
        FatalErrorIn
        (
            "void Foam::solidModel::setTraction\n"
            "(\n"
            "    fvPatchVectorField& tractionPatch,\n"
            "    const vectorField& traction\n"
            ")"
        )   << "Boundary condition "
            << tractionPatch.type()
            << " for patch " << tractionPatch.patch().name()
            << " should instead be type "
            << solidTractionFvPatchVectorField::typeName
            << abort(FatalError);
    }
}


void Foam::solidModel::setPressure
(
    const label interfaceI,
    const label patchID,
    const scalarField& faceZonePressure
)
{
    const scalarField patchPressure
    (
        globalPatches()[interfaceI].globalFaceToPatch(faceZonePressure)
    );

    setPressure(boundaryFieldRef(solutionD())[patchID], patchPressure);
}


void Foam::solidModel::recalculateRho()
{
    rhoPtr_.clear();
    makeRho();
}


void Foam::solidModel::clearLeastSquaresData()
{
    gradDQuadPtr_.clear();
    sigmaQuadPtr_.clear();
    gradDQuadNeiPtr_.clear();
    gradDQuadNei0Ptr_.clear();
    sigmaQuadNeiPtr_.clear();
    materialInterfaceOwnerWeightPtr_.clear();
    materialInterfaceStabMultiplierPtr_.clear();
    leastSquaresReconstruction::New(mesh()).clear();
}


Foam::Switch& Foam::solidModel::checkEnforceLinear(const volScalarField& J)
{
    scalar minJ = min(J).value();
    reduce(minJ, minOp<scalar>());

    scalar maxJ = max(J).value();
    reduce(maxJ, maxOp<scalar>());

    if ((minJ < 0.01) || (maxJ > 100))
    {
        Info<< "Enforcing linear geometry: "
            << "minJ: " << minJ << ", maxJ: " << maxJ << endl;

        // Enable enforce linear to try improve convergence
        enforceLinear() = true;
    }

    return enforceLinear();
}


Foam::Switch& Foam::solidModel::checkEnforceLinear(const surfaceScalarField& J)
{
    scalar minJ = min(J).value();
    reduce(minJ, minOp<scalar>());

    scalar maxJ = max(J).value();
    reduce(maxJ, maxOp<scalar>());

    if ((minJ < 0.01) || (maxJ > 100))
    {
        Info<< "Enforcing linear geometry: "
            << "minJ: " << minJ << ", maxJ: " << maxJ << endl;

        // Enable enforce linear to try improve convergence
        enforceLinear() = true;
    }

    return enforceLinear();
}


void Foam::solidModel::writeFields(const Time& runTime)
{
    // Write strain fields
    // Currently only defined for linear geometry
    if (nonLinGeom() == nonLinearGeometry::LINEAR_GEOMETRY)
    {
        // Total strain
        volSymmTensorField epsilon("epsilon", symm(gradD()));
        epsilon.write();

        // Equivalent strain
        volScalarField epsilonEq
        (
            "epsilonEq", sqrt((2.0/3.0)*magSqr(dev(epsilon)))
        );
        epsilonEq.write();

        Info<< "Max epsilonEq = " << gMax(epsilonEq) << endl;
    }

    // Calculate equivalent (von Mises) stress
    volScalarField sigmaEq
    (
        "sigmaEq", sqrt((3.0/2.0)*magSqr(dev(sigma())))
    );
    sigmaEq.write();

    Info<< "Max sigmaEq (von Mises stress) = " << gMax(sigmaEq) << endl;

    // The constitutive history, such as the plastic strain, as fields that
    // can be viewed. The restart files hold it in a form ParaView cannot read
    if (mechanicalManagerPtr_.valid())
    {
        mechanicalManagerPtr_->writeStateFields();
    }

    // If asked, write the residual field
    if (writeResidualField_)
    {
        const volVectorField& D = solutionD();
#ifdef OPENFOAM_NOT_EXTEND
        scalar denom =
            gMax(mag(D.primitiveField() - D.oldTime().primitiveField()));
        if (denom < SMALL)
        {
            denom = max(gMax(mag(D.primitiveField())), SMALL);
        }
#else
        scalar denom =
            gMax(mag(D.internalField() - D.oldTime().internalField()));
        if (denom < SMALL)
        {
            denom = max(gMax(mag(D.internalField())), SMALL);
        }
#endif

        const volVectorField residualD
        (
            "residualD",
            (D - D.prevIter())/denom
        );

        Info<< "Writing residualD field" << endl;
        residualD.write();
    }

    physicsModel::writeFields(runTime);
}


void Foam::solidModel::twoDCorrectPoints(vectorField& points) const
{
    // Collective: every processor calls it, including those holding no
    // points of this region
    twoDCorrector_.correctPoints(points);
}


void Foam::solidModel::moveMesh
(
    const pointField& oldPoints,
    const pointVectorField& pointDD
)
{
    Info<< "Moving the mesh to the deformed configuration" << nl << endl;

    const vectorField& pointDDI = pointDD;

    // Calculate the new points and apply 2-D corrections
    vectorField newPoints(oldPoints + pointDDI);
    twoDCorrectPoints(newPoints);

    // Move the mesh
    mesh().movePoints(newPoints);
    mesh().V00();
    mesh().moving(false);
#ifdef FOAMEXTEND
    mesh().changing(false);
#endif
#ifdef OPENFOAM_COM
    {
        auto tmeshPhi(mesh().setPhi());
        if (tmeshPhi)
        {
            tmeshPhi.ref().writeOpt(IOobject::NO_WRITE);
        }
    }
#else
    mesh().setPhi().writeOpt() = IOobject::NO_WRITE;
#endif
}


const Foam::dictionary& Foam::solidModel::solidModelDict() const
{
    return solidProperties_.subDict(type_ + "Coeffs");
}


Foam::tangentRequest Foam::solidModel::jacobianTangent
(
    const tangentRequest deflt
) const
{
    if (jacobianTangentCached_)
    {
        return jacobianTangent_;
    }

    const dictionary& dict = solidModelDict();

    if (dict.found("approximateJacobian"))
    {
        if (dict.found("jacobianTangent"))
        {
            FatalIOErrorInFunction(dict)
                << "Both 'approximateJacobian' and 'jacobianTangent' are set."
                << nl
                << "'approximateJacobian' is deprecated: use "
                << "'jacobianTangent' only."
                << exit(FatalIOError);
        }

        const Switch approximate(dict.lookup("approximateJacobian"));

        jacobianTangent_ =
            approximate
          ? tangentRequest::scalar
          : tangentRequest::fourthOrder;

        WarningInFunction
            << "'approximateJacobian' is deprecated. Replace it with "
            << "'jacobianTangent " << tangentRequestName(jacobianTangent_)
            << ";'" << endl;
    }
    else if (dict.found("jacobianTangent"))
    {
        jacobianTangent_ =
            tangentRequestNamed(word(dict.lookup("jacobianTangent")));
    }
    else
    {
        jacobianTangent_ = deflt;
    }

    jacobianTangentCached_ = true;

    return jacobianTangent_;
}

// ************************************************************************* //
