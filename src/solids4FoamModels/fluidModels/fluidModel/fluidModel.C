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

#include "fluidModel.H"
#include "volFields.H"
#include "fv.H"
#include "fvc.H"
#include "elasticWallPressureFvPatchScalarField.H"
#include "elasticSlipWallVelocityFvPatchVectorField.H"
#include "elasticWallVelocityFvPatchVectorField.H"
#include "EulerDdtScheme.H"
#include "backwardDdtScheme.H"
#include "bdfFsiCheck.H"
#include "addToRunTimeSelectionTable.H"
#include "fluxCorrectedVelocityFvPatchVectorField.H"
#include "compatibilityFunctions.H"
#ifdef OPENFOAM_NOT_EXTEND
    #include "extrapolatedCalculatedFvPatchFields.H"
#endif

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(fluidModel, 0);
    defineRunTimeSelectionTable(fluidModel, dictionary);
    addToRunTimeSelectionTable(physicsModel, fluidModel, physicsModel);

    namespace
    {
        word resolvedFluidRegion(const Time& runTime, const word& region)
        {
            return runTime.controlDict().subOrEmptyDict("fluid")
                .lookupOrDefault<word>("region", region);
        }


        // Make a fluid field and its old-time levels the objects registered
        // under their names. A solid model that moves the fluid mesh (e.g.
        // meshMotionSolidModelFvMotionSolver) lives in the fluid region and is
        // created with the mesh, before the fluid fields. On a restart with
        // 'restart yes' it creates its velocity "U" in its constructor, which
        // reads the fluid's U file and takes the names "U" and "U_0"; the
        // fluid's U then fails to register. Function objects (e.g. forces)
        // and boundary conditions that look up "U" then see the mesh motion
        // velocity, and the fluid's U is no longer written: the "U" of later
        // times holds the mesh motion velocity. A solid model on the fluid
        // mesh now creates these fields unregistered
        // (solidModel::sharedMeshIOobject), so this is a safeguard: nothing
        // is taken back in the ringAddedMass restart test
        template<class GeoField>
        void takeRegistryNames(const GeoField& field)
        {
            const label nOldTimes = field.nOldTimes();

            const GeoField* levelPtr = &field;

            for (label levelI = 0; levelI <= nOldTimes; ++levelI)
            {
                if (levelI > 0)
                {
                    levelPtr = &levelPtr->oldTime();
                }

                GeoField& level = const_cast<GeoField&>(*levelPtr);

                const objectRegistry& db = level.db();

                if (db.foundObject<regIOobject>(level.name()))
                {
                    const regIOobject& registered =
                        db.lookupObject<regIOobject>(level.name());

                    if (&registered == &level)
                    {
                        continue;
                    }

                    // Another object holds the name: release it
                    const_cast<regIOobject&>(registered).checkOut();
                }

                level.checkIn();
            }
        }


        // Minimal concrete regIOobject, used to read a field file as a
        // dictionary through the file handler, so that the collated and
        // distributed cases are handled and the stream format is taken from
        // the header. Note: regIOobject is abstract, and localIOdictionary,
        // which serves the same purpose, is not available in foam-extend
        class fieldFileReader
        :
            public regIOobject
        {
        public:

            fieldFileReader(const IOobject& io)
            :
                regIOobject(io)
            {}

            //- Never called: the file is only read
            virtual bool writeData(Ostream&) const
            {
                return false;
            }
        };


        // Restore the fluxCorrectedVelocity boundary values of an old-time
        // level of U from the "value" entries written to disk
        // The condition is derived from zeroGradient and so discards the
        // "value" entry that it writes when the field is read: the normal
        // component of the patch value is replaced by the zero-gradient
        // extrapolation. Unlike for the current time level, the value cannot
        // be re-derived from phi, as the old-time levels of phi are not
        // written. Nothing is restored, and no error is raised, if the field
        // was not read from disk or if the entries are not available: the
        // old-time level is then a synthesised copy of the current level
        void restoreWrittenFluxCorrectedVelocity(volVectorField& U)
        {
            IOobject fieldIO
            (
                U.name(),
                U.instance(),
                U.db(),
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false // do not register
            );

#ifdef OPENFOAM_NOT_EXTEND
            if (!fieldIO.typeHeaderOk<volVectorField>(false))
#else
            if (!fieldIO.headerOk())
#endif
            {
                return;
            }

            fieldFileReader fieldReader(fieldIO);
            const dictionary fieldDict
            (
                fieldReader.readStream(volVectorField::typeName)
            );
            fieldReader.close();

            if (!fieldDict.found("boundaryField"))
            {
                return;
            }

            const dictionary& boundaryDict = fieldDict.subDict("boundaryField");

            forAll(U.boundaryField(), patchI)
            {
                fvPatchVectorField& Up = boundaryFieldRef(U)[patchI];

                if (!isA<fluxCorrectedVelocityFvPatchVectorField>(Up))
                {
                    continue;
                }

                const word& patchName = Up.patch().name();

                if (!boundaryDict.found(patchName))
                {
                    WarningIn
                    (
                        "Foam::restoreWrittenFluxCorrectedVelocity"
                        "(volVectorField&)"
                    )   << "No entry for patch " << patchName << " in "
                        << U.name() << ": the "
                        << fluxCorrectedVelocityFvPatchVectorField::typeName
                        << " history of this patch is not restored" << endl;

                    continue;
                }

                const dictionary& patchDict = boundaryDict.subDict(patchName);

                if (!patchDict.found("value"))
                {
                    WarningIn
                    (
                        "Foam::restoreWrittenFluxCorrectedVelocity"
                        "(volVectorField&)"
                    )   << "No value entry for patch " << patchName << " in "
                        << U.name() << ": the "
                        << fluxCorrectedVelocityFvPatchVectorField::typeName
                        << " history of this patch is not restored" << endl;

                    continue;
                }

                Up == vectorField("value", patchDict, Up.size());
            }
        }
    }
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::fluidModel::makePisoControl() const
{
    if (!pisoPtr_.empty())
    {
        FatalErrorIn("void Foam::fluidModel::makePisoControl() const")
            << "pointer already set" << abort(FatalError);
    }

    pisoPtr_.set
    (
        new pisoControl
        (
            const_cast<fvMesh&>
            (
                refCast<const fvMesh>(mesh())
            )
        )
    );
}


void Foam::fluidModel::makePimpleControl() const
{
    if (!pimplePtr_.empty())
    {
        FatalErrorIn("void Foam::fluidModel::makePimpleControl() const")
            << "pointer already set" << abort(FatalError);
    }

    pimplePtr_.set
    (
        new pimpleControl
        (
            const_cast<fvMesh&>
            (
                refCast<const fvMesh>(mesh())
            )
        )
    );
}


void Foam::fluidModel::correctFluxCorrectedVelocityBoundaries()
{
    volVectorField& U = UPtr_();
    const surfaceScalarField& phi = phiPtr_();

    // Check if any patch uses the fluxCorrectedVelocity condition
    bool fluxCorrectedFound = false;
    forAll(U.boundaryField(), patchI)
    {
        if
        (
            isA<fluxCorrectedVelocityFvPatchVectorField>
            (
                U.boundaryField()[patchI]
            )
        )
        {
            fluxCorrectedFound = true;
            break;
        }
    }

    if (!fluxCorrectedFound)
    {
        return;
    }

    // The current time level is re-derived from phi, which does persist its
    // boundary values. When phi is a mass flux, the density is required to
    // convert it to a velocity; rho is created by the derived fluidModel, i.e.
    // after this function is called, so the correction is skipped in that case
    // and the derived model is free to correct the values once rho is
    // available. Note that this is a no-op on a fresh start, where phi is
    // calculated from U
    if (phi.dimensions() == dimVolume/dimTime)
    {
        forAll(U.boundaryField(), patchI)
        {
            fvPatchVectorField& Up = boundaryFieldRef(U)[patchI];

            if (!isA<fluxCorrectedVelocityFvPatchVectorField>(Up))
            {
                continue;
            }

            // As in fluxCorrectedVelocityFvPatchVectorField::evaluate(): a
            // zero-gradient extrapolation with the normal component replaced
            // by the flux
            const fvPatch& p = Up.patch();
            const vectorField n(p.nf());
            const vectorField UzeroGrad(Up.patchInternalField());

            Up == vectorField
            (
                UzeroGrad
              - n*(n & UzeroGrad)
              + n*phi.boundaryField()[patchI]/p.magSf()
            );
        }
    }
    else
    {
        WarningIn("Foam::fluidModel::correctFluxCorrectedVelocityBoundaries()")
            << "The " << phi.name() << " field is not a volumetric flux: the "
            << fluxCorrectedVelocityFvPatchVectorField::typeName
            << " boundary values of " << U.name() << " are not corrected"
            << endl;
    }

    // The old-time levels of phi are not written, so the old-time levels of U
    // cannot be re-derived in the same way; instead, the "value" entries
    // written by the fluxCorrectedVelocity condition are read back
    volVectorField* UOldPtr = &U;

    for (label levelI = 0; levelI < U.nOldTimes(); levelI++)
    {
        UOldPtr = &(UOldPtr->oldTime());

        restoreWrittenFluxCorrectedVelocity(*UOldPtr);
    }
}


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

void Foam::fluidModel::updateRobinFsiInterface
(
    const volScalarField& p,
    const volVectorField& U,
    surfaceScalarField& phi,
    surfaceScalarField& rAUf
)
{
    forAll(p.boundaryField(), patchI)
    {
        if
        (
            (
                isA<elasticWallPressureFvPatchScalarField>
                (
                    p.boundaryField()[patchI]
                )
             && isA<elasticSlipWallVelocityFvPatchVectorField>
                (
                    U.boundaryField()[patchI]
                )
            )
         || (
                isA<elasticWallPressureFvPatchScalarField>
                (
                    p.boundaryField()[patchI]
                )
             && isA<elasticWallVelocityFvPatchVectorField>
                (
                    U.boundaryField()[patchI]
                )
            )
        )
        {
            const word ddtScheme =
#ifdef OPENFOAM_NOT_EXTEND
                word(mesh().ddtScheme("ddt(" + U.name() +')'));
#else
                mesh().schemesDict().ddtScheme("ddt(" + U.name() +')');
#endif

            bdfFsiCheck
            (
                mesh(),
                U.name(),
                "fluidModel::updateRobinFsiInterface"
            );

            if (ddtScheme == fv::EulerDdtScheme<vector>::typeName)
            {
#ifdef OPENFOAM_NOT_EXTEND
                phi.boundaryFieldRef()[patchI] =
                    phi.oldTime().boundaryField()[patchI];
                rAUf.boundaryFieldRef()[patchI] = runTime().deltaT().value();
#else
                phi.boundaryField()[patchI] =
                    phi.oldTime().boundaryField()[patchI];
                rAUf.boundaryField()[patchI] = runTime().deltaT().value();
#endif
            }
            else if (ddtScheme == fv::backwardDdtScheme<vector>::typeName)
            {
                if (runTime().timeIndex() == 1)
                {
#ifdef OPENFOAM_NOT_EXTEND
                    phi.boundaryFieldRef()[patchI] =
                        phi.oldTime().boundaryField()[patchI];
                    rAUf.boundaryFieldRef()[patchI] =
                        runTime().deltaT().value();
#else
                    phi.boundaryField()[patchI] =
                        phi.oldTime().boundaryField()[patchI];
                    rAUf.boundaryField()[patchI] = runTime().deltaT().value();
#endif

                    phi.oldTime().oldTime();
                }
                else
                {
                    scalar deltaT = runTime().deltaT().value();
                    scalar deltaT0 = runTime().deltaT0().value();

                    scalar Cn = 1 + deltaT/(deltaT + deltaT0);
                    scalar Coo = deltaT*deltaT/(deltaT0*(deltaT + deltaT0));
                    scalar Co = Cn + Coo;

#ifdef OPENFOAM_NOT_EXTEND
                    phi.boundaryFieldRef()[patchI] =
                        (Co/Cn)*phi.oldTime().boundaryField()[patchI]
                      - (Coo/Cn)
                       *phi.oldTime().oldTime().boundaryField()[patchI];

                    rAUf.boundaryFieldRef()[patchI] =
                        runTime().deltaT().value()/Cn;
#else
                    phi.boundaryField()[patchI] =
                        (Co/Cn)*phi.oldTime().boundaryField()[patchI]
                      - (Coo/Cn)
                       *phi.oldTime().oldTime().boundaryField()[patchI];

                    rAUf.boundaryField()[patchI] =
                        runTime().deltaT().value()/Cn;
#endif
                }
            }
        }
    }
}


void Foam::fluidModel::CourantNo
(
    scalar& CoNum,
    scalar& meanCoNum,
    scalar& velMag
) const
{
    if (mesh().nInternalFaces())
    {
        surfaceScalarField magPhi(mag(phi()));

        if (phi().dimensions() == dimVelocity*dimArea*dimDensity)
        {
            const volScalarField& rho =
                mesh().lookupObject<volScalarField>("rho");

            magPhi /= fvc::interpolate(rho);
        }

        const surfaceScalarField SfUfbyDelta
        (
            mesh().surfaceInterpolation::deltaCoeffs()*magPhi
        );

        const scalar deltaT = runTime().deltaT().value();

        CoNum = max(SfUfbyDelta/mesh().magSf()).value()*deltaT;

        meanCoNum = (sum(SfUfbyDelta)/sum(mesh().magSf())).value()*deltaT;

        velMag = max(magPhi/mesh().magSf()).value();
    }

    Info<< "Courant Number mean: " << meanCoNum
        << " max: " << CoNum
        << " velocity magnitude: " << velMag
        << endl;
}


void Foam::fluidModel::CourantNo() const
{
    scalar CoNum = 0.0;
    scalar meanCoNum = 0.0;
    scalar velMag = 0.0;
    CourantNo(CoNum, meanCoNum, velMag);
}


void Foam::fluidModel::checkBackwardMeshPhi(const word& ddtName) const
{
#if FOAMEXTEND
    // foam-extend's backwardDdtScheme::meshPhi weights the old-time mesh flux
    // by deltaT^2/(deltaT0*(deltaT + deltaT0)). The weight consistent with
    // the backward ddt of the cell volumes, as used by OpenFOAM.com, is
    // deltaT/(deltaT + deltaT0). The two agree only when deltaT == deltaT0:
    // when the time-step changes, the mesh flux no longer matches the swept
    // volumes. This affects fvc::makeRelative and the moving-wall velocity
    // conditions. The optional fix that corrected this was removed, so the
    // case is stopped instead.
    if (!mesh().moving())
    {
        return;
    }

    const word ddtKey =
        ddtName.empty() ? word("ddt(" + U().name() + ')') : ddtName;

    const word ddtScheme(mesh().schemesDict().ddtScheme(ddtKey));

    if (ddtScheme != fv::backwardDdtScheme<vector>::typeName)
    {
        return;
    }

    // As in backwardDdtScheme::deltaT0_(vf), the scheme uses Euler weights
    // until U has a distinct old-old time level
    if
    (
        U().nOldTimes() < 2
     || U().oldTime().timeIndex() == U().oldTime().oldTime().timeIndex()
    )
    {
        return;
    }

    const scalar deltaT = runTime().deltaT().value();
    const scalar deltaT0 = runTime().deltaT0().value();

    // The relative tolerance allows for the time-step written to and read
    // from the time directory with limited precision on a restart
    if (mag(deltaT - deltaT0) > 1e-5*deltaT)
    {
        FatalErrorIn("void Foam::fluidModel::checkBackwardMeshPhi() const")
            << "The time-step changed from " << deltaT0 << " to " << deltaT
            << " on a moving fluid mesh, with the backward ddt scheme ("
            << ddtKey << ")." << nl
            << "On foam-extend, the backward meshPhi does not conserve the"
            << " cell volumes when the time-step changes." << nl
            << "Use a constant time-step (adjustTimeStep no, and the same"
            << " deltaT when restarting), the Euler ddt scheme, or"
            << " OpenFOAM.com or OpenFOAM.org."
            << abort(FatalError);
    }
#endif
}

#if FOAMEXTEND
void Foam::fluidModel::oversetCourantNo
(
    scalar& CoNum,
    scalar& meanCoNum,
    scalar& velMag
) const
{
    if (mesh().nInternalFaces())
    {
        const surfaceScalarField magPhi = mag(osMesh().sGamma()*phi());

        const surfaceScalarField SfUfbyDelta =
            mesh().surfaceInterpolation::deltaCoeffs()*magPhi;

        const scalar deltaT = runTime().deltaT().value();

        CoNum = max(SfUfbyDelta/mesh().magSf()).value()*deltaT;

        meanCoNum = (sum(SfUfbyDelta)/sum(mesh().magSf())).value()*deltaT;

        velMag = max(magPhi/mesh().magSf()).value();
    }

    Info<< "Courant Number mean: " << meanCoNum
        << " max: " << CoNum
        << " velocity magnitude: " << velMag
        << endl;
}


void Foam::fluidModel::oversetCourantNo() const
{
    scalar CoNum = 0.0;
    scalar meanCoNum = 0.0;
    scalar velMag = 0.0;
    oversetCourantNo(CoNum, meanCoNum, velMag);
}
#endif


void Foam::fluidModel::continuityErrs()
{
    const volScalarField contErr(fvc::div(phi()));

    const scalar sumLocalContErr = runTime().deltaT().value()*
        mag(contErr)().weightedAverage(mesh().V()).value();

    const scalar globalContErr = runTime().deltaT().value()*
        contErr.weightedAverage(mesh().V()).value();

    cumulativeContErr_ += globalContErr;

    Info<< "time step continuity errors : sum local = "
        << sumLocalContErr << ", global = " << globalContErr
        << ", cumulative = " << cumulativeContErr_
        << endl;
}

#if FOAMEXTEND
void Foam::fluidModel::oversetContinuityErrs()
{
    const volScalarField contErr = osMesh().gamma()*fvc::div(phi());

    const scalar sumLocalContErr = runTime().deltaT().value()*
        mag(contErr)().weightedAverage(mesh().V()).value();

    const scalar globalContErr = runTime().deltaT().value()*
        contErr.weightedAverage(mesh().V()).value();

    cumulativeContErr_ += globalContErr;

    Info<< "time step continuity errors : sum local = "
        << sumLocalContErr << ", global = " << globalContErr
        << ", cumulative = " << cumulativeContErr_
        << endl;
}
#endif

void Foam::fluidModel::boundPU
(
    volScalarField& p,
    volVectorField& U
) const
{
    // Bound the pressure
    dimensionedScalar p1 = min(p);
    dimensionedScalar p2 = max(p);

    if (p1 < pMin_ || p2 > pMax_)
    {
        Info<< "p: " << p1.value() << " " << p2.value()
            << ".  Bounding." << endl;

        p.max(pMin_);
        p.min(pMax_);
        p.correctBoundaryConditions();
    }

    // Bound the velocity
    volScalarField magU(mag(U));
    dimensionedScalar U1(max(magU));

    if (U1 > UMax_)
    {
        Info<< "U: " << U1.value() << ".  Bounding." << endl;

        volScalarField Ulimiter
        (
            pos(magU - UMax_)*UMax_/(magU + smallU_) + neg(magU - UMax_)
        );
        Ulimiter.max(scalar(0));
        Ulimiter.min(scalar(1));

        U *= Ulimiter;
        U.correctBoundaryConditions();
    }
}

#ifdef OPENFOAM_COM
Foam::meshObjects::gravity Foam::fluidModel::readG() const
#else
Foam::uniformDimensionedVectorField Foam::fluidModel::readG() const
#endif
{
    // Note: READ_IF_PRESENT is incorreclty implemented within the
    // uniformDimensionedField constructor so we will use a work-around here

    // Check if waveProperties was read from disk; if so, then g must be read
    // from disk
    IOobject wavePropertiesHeader
    (
        "waveProperties",
        runTime().caseConstant(),
        mesh(),
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        false // do not register
    );

    // Check if g exists on disk
    IOobject gHeader
    (
        "g",
        runTime().caseConstant(),
        mesh(),
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        false // do not register
    );

#ifdef OPENFOAM_NOT_EXTEND
    if
    (
        wavePropertiesHeader.typeHeaderOk<IOdictionary>(true)
     && !gHeader.typeHeaderOk<uniformDimensionedVectorField>(true)
    )
#else
    if (wavePropertiesHeader.headerOk() && !gHeader.headerOk())
#endif
    {
        FatalErrorIn(type() + "::readG() const")
            << "g field not found in the constant directory: the g field "
            << "must be specified when the waveProperties dictionary is "
            << "present!" << abort(FatalError);
    }

    // The if-else-if structure is broken to keep the compiler happy with the
    // lack of a return statement above

#ifdef OPENFOAM_NOT_EXTEND
    if
    (
        wavePropertiesHeader.typeHeaderOk<IOdictionary>(true)
     || gHeader.typeHeaderOk<uniformDimensionedVectorField>(true)
    )
#else
    if (wavePropertiesHeader.headerOk() || gHeader.headerOk())
#endif
    {
        Info<< "Reading g from constant directory" << endl;
#ifdef OPENFOAM_COM
        return meshObjects::gravity(runTime());
#else
        return uniformDimensionedVectorField
        (
            IOobject
            (
                "g",
                runTime().caseConstant(),
                mesh(),
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        );
#endif
    }
    else
    {
        Info<< "g field not found in constant directory: initialising to zero"
            << endl;
#ifdef OPENFOAM_COM
        return meshObjects::gravity(runTime());
#else
        return uniformDimensionedVectorField
        (
            IOobject
            (
                "g",
                runTime().caseConstant(),
                mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            dimensionedVector("zero", dimAcceleration, vector::zero)
        );
#endif
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::fluidModel::fluidModel
(
    const word& type,
    Time& runTime,
    const word& region,
    const bool constructNull
)
:
    physicsModel(type, runTime, region),
    IOdictionary
    (
        // If region == "region0" then read from the main case
        // Otherwise, read from the region/sub-mesh directory e.g.
        // constant/fluid or constant/solid
        bool(region == dynamicFvMesh::defaultRegion)
      ? IOobject
        (
            "fluidProperties",
            runTime.caseConstant(),
            runTime,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
      : IOobject
        (
            "fluidProperties",
            runTime.caseConstant(),
            region, // using 'local' property of IOobject
            runTime,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),
    meshPtr_
    (
        dynamicFvMesh::New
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
    fluidProperties_(subDict(type + "Coeffs")),
    pisoPtr_(),
    pimplePtr_(),
    waveProperties_
    (
        IOobject
        (
            "waveProperties",
            runTime.constant(),
            mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        )
    ),
    g_(readG()),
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
    ),
    useBoundaryFaceValuesp_
    (
        IOobject
        (
            "useBoundaryFaceValues_p",
            runTime.constant(),
            mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        boolList(mesh().boundary().size(), false)
    ),
    Uheader_("U", runTime.timeName(), mesh(), IOobject::MUST_READ),
    pheader_("p", runTime.timeName(), mesh(), IOobject::MUST_READ),
    UPtr_
    (
        constructNull
      ? nullptr
      : new volVectorField
        (
            IOobject
            (
                "U",
                runTime.timeName(),
                mesh(),
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            mesh(),
            dimensionedVector("zero", dimVelocity, vector::zero)
        )
    ),
    pPtr_
    (
        constructNull
      ? nullptr
      : new volScalarField
        (
            IOobject
            (
                "p",
                runTime.timeName(),
                mesh(),
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            mesh(),
            dimensionedScalar("zero", dimPressure, 0.0)
        )
    ),
    gradUPtr_
    (
        constructNull
      ? nullptr
      : new volTensorField
        (
            IOobject
            (
                "grad(U)",
                runTime.timeName(),
                mesh()
            ),
            mesh(),
            dimensionedTensor("zero", dimVelocity/dimLength, tensor::zero)
            // The patch type of the fields created by the gradient schemes,
            // as the gradient cache updates this field when grad(U) is cached
#ifdef OPENFOAM_NOT_EXTEND
          , extrapolatedCalculatedFvPatchTensorField::typeName
#endif
        )
    ),
    gradpPtr_
    (
        constructNull
      ? nullptr
      : new volVectorField
        (
            IOobject
            (
                "grad(p)",
                runTime.timeName(),
                mesh()
            ),
            mesh(),
            dimensionedVector("zero", p().dimensions()/dimLength, vector::zero)
#ifdef OPENFOAM_NOT_EXTEND
          , extrapolatedCalculatedFvPatchVectorField::typeName
#endif
        )
    ),
    phiPtr_
    (
        constructNull
      ? nullptr
      : new surfaceScalarField
        (
            IOobject
            (
                "phi",
                runTime.timeName(),
                mesh(),
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            fvc::interpolate(U()) & mesh().Sf()
        )
    ),
    APtr_
    (
        constructNull
      ? nullptr
      : new volVectorField
        (
            IOobject
            (
                "A",
                runTime.timeName(),
                mesh(),
                IOobject::READ_IF_PRESENT,
                IOobject::NO_WRITE
            ),
            fvc::ddt(UPtr_())
        )
    ),
    dpdtPtr_
    (
        constructNull
      ? nullptr
      : new volScalarField
        (
            IOobject
            (
                "dpdt",
                runTime.timeName(),
                mesh(),
                IOobject::READ_IF_PRESENT,
                IOobject::NO_WRITE
            ),
            fvc::ddt(pPtr_())
        )
    ),
    adjustTimeStep_
    (
        runTime.controlDict().lookupOrDefault<Switch>("adjustTimeStep", false)
    ),
    maxCo_
    (
        runTime.controlDict().lookupOrDefault<scalar>("maxCo", 1.0)
    ),
    maxDeltaT_
    (
        runTime.controlDict().lookupOrDefault<scalar>("maxDeltaT", GREAT)
    ),
    pMin_("pMin", dimPressure, 0),
    pMax_("pMax", dimPressure, 0),
    UMax_("UMax", dimVelocity, 0),
    smallU_("smallU", dimVelocity, 1e-10),
    cumulativeContErr_(0.0),
    twoD_(mesh().nGeometricD() == 2),
#ifdef OPENFOAM_ORG
    fvModels_(fvModels::New(mesh())),
    fvConstraints_(fvConstraints::New(mesh())),
#elif defined(OPENFOAM_COM)
    fvOptions_(fv::options::New(mesh())),
#endif
    fsiMeshUpdate_(false),
    fsiMeshUpdateChanged_(false),
    fsiCoupled_(false),
    globalPatchesPtrList_()
{
    // Set the useBoundaryFaceValues fields
    if (UPtr_.valid())
    {
        forAll(useBoundaryFaceValuesU_, patchI)
        {
            if (UPtr_->boundaryField()[patchI].fixesValue())
            {
                useBoundaryFaceValuesU_[patchI] = true;
            }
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

    if (!constructNull)
    {
        // The fluid fields own the names "U" and "p" in the fluid region
        // (see takeRegistryNames)
        takeRegistryNames(UPtr_());
        takeRegistryNames(pPtr_());

        // Restore the fluxCorrectedVelocity boundary values, which are lost
        // when U and its old-time levels are read on restart; performed before
        // the gradients are calculated so that they see the corrected values
        correctFluxCorrectedVelocityBoundaries();

        // The gradient fields are registered with the names that the gradient
        // cache uses, so a cached gradient is this class's field
#if defined(OPENFOAM_COM) && (OPENFOAM >= 2512)
        // The cache updates a cached gradient in place, unless it is newer
        // than its field. The gradient fields were created after U and p, so
        // mark their initial zero values as out of date
        gradUPtr_().eventNo() = UPtr_().eventNo();
        gradpPtr_().eventNo() = pPtr_().eventNo();
#else
        // The cache deletes a stale cached gradient, which this class owns
        if
        (
#ifdef OPENFOAM_NOT_EXTEND
            mesh().cache(gradUPtr_().name())
         || mesh().cache(gradpPtr_().name())
#else
            mesh().solutionDict().cache(gradUPtr_().name())
         || mesh().solutionDict().cache(gradpPtr_().name())
#endif
        )
        {
            FatalErrorIn("Foam::fluidModel::fluidModel(...)")
                << "Caching " << gradUPtr_().name() << " or "
                << gradpPtr_().name() << " is only supported by the fluid "
                << "models with OpenFOAM.com v2512 and later. Please remove "
                << "them from the cache sub-dictionary of fvSolution"
                << abort(FatalError);
        }
#endif

        gradUPtr_() = fvc::grad(UPtr_());
        gradpPtr_() = fvc::grad(pPtr_());

        pMin_.dimensions().reset(p().dimensions());
        pMax_.dimensions().reset(p().dimensions());
        if (mesh().solutionDict().found("fieldBounds"))
        {
            dictionary fieldBounds =
                mesh().solutionDict().subDict("fieldBounds");
            fieldBounds.lookup(p().name())
                >> pMin_.value() >> pMax_.value();
            fieldBounds.lookup(U().name())
                >> UMax_.value();
        }
    }

#ifdef OPENFOAM_ORG
    // Check if any finite volume models is present
    if (!fvModels_.PtrListDictionary<fvModel>::size())
    {
        Info<< "No fvModels present" << endl;
    }

    // Check if any finite volume constrains is present
    if (!fvConstraints_.PtrListDictionary<fvConstraint>::size())
    {
        Info<< "No fvConstraints present" << endl;
    }
#elif defined(OPENFOAM_COM)
    // Check if any finite volume option is present
    if (!fvOptions_.optionList::size())
    {
        Info<< "No finite volume options present\n" << endl;
    }
#endif
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::fluidModel::~fluidModel()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::pisoControl& Foam::fluidModel::piso()
{
    if (pisoPtr_.empty())
    {
        makePisoControl();
    }

    return pisoPtr_();
}


Foam::pimpleControl& Foam::fluidModel::pimple()
{
    if (pimplePtr_.empty())
    {
        makePimpleControl();
    }

    return pimplePtr_();
}

#if FOAMEXTEND
const Foam::oversetMesh& Foam::fluidModel::osMesh() const
{
    return oversetMesh::New(mesh());
}
#endif

Foam::tmp<Foam::vectorField> Foam::fluidModel::faceZoneViscousForce
(
    const label interfaceI
) const
{
    const vectorField patchVF
    (
        patchViscousForce(globalPatches()[interfaceI].patch().index())
    );

    return globalPatches()[interfaceI].patchFaceToGlobal(patchVF);
}


Foam::tmp<Foam::scalarField> Foam::fluidModel::faceZonePressureForce
(
    const label interfaceI
) const
{
    const scalarField patchPF
    (
        patchPressureForce(globalPatches()[interfaceI].patch().index())
    );

    return globalPatches()[interfaceI].patchFaceToGlobal(patchPF);
}


Foam::tmp<Foam::scalarField> Foam::fluidModel::faceZoneTemperature
(
    const label interfaceI
) const
{
    const scalarField patchT
    (
        patchTemperature(globalPatches()[interfaceI].patch().index())
    );

    return globalPatches()[interfaceI].patchFaceToGlobal(patchT);
}


Foam::tmp<Foam::scalarField> Foam::fluidModel::faceZoneHeatFlux
(
    const label interfaceI
) const
{
    const scalarField patchHF
    (
        patchHeatFlux(globalPatches()[interfaceI].patch().index())
    );

    return globalPatches()[interfaceI].patchFaceToGlobal(patchHF);
}


Foam::tmp<Foam::scalarField> Foam::fluidModel::faceZoneHeatTransferCoeff
(
    const label interfaceI
) const
{
    const scalarField patchHTC
    (
        patchHeatTransferCoeff(globalPatches()[interfaceI].patch().index())
    );

    return globalPatches()[interfaceI].patchFaceToGlobal(patchHTC);
}


void Foam::fluidModel::UisRequired()
{
#ifdef OPENFOAM_NOT_EXTEND
    if (!Uheader_.typeHeaderOk<volVectorField>(true))
#else
    if (!Uheader_.headerOk())
#endif
    {
        FatalErrorIn(type() + "::UisRequired()")
            << "This fluidModel requires the 'U' field to be specified!"
            << abort(FatalError);
    }
}


void Foam::fluidModel::pisRequired()
{
#ifdef OPENFOAM_NOT_EXTEND
    if (!pheader_.typeHeaderOk<volScalarField>(true))
#else
    if (!pheader_.headerOk())
#endif
    {
        FatalErrorIn(type() + "::pisRequired()")
            << "This fluidModel requires the 'p' field to be specified!"
            << abort(FatalError);
    }
}

void Foam::fluidModel::makeGlobalPatches(const wordList& patchNames) const
{
    globalPatchesPtrList_.setSize(patchNames.size());

    forAll(patchNames, i)
    {
        if (globalPatchesPtrList_.set(i))
        {
            FatalErrorIn
            (
                type() + "::makeGlobalPatches(const wordList&) const"
            )
                << "Pointer already set for global patch: "
                << patchNames[i] << "!"
                << abort(FatalError);
        }

        // An interface without a fluid patch (an immersed interface) has no
        // global patch
        if (patchNames[i] == "none")
        {
            continue;
        }

        globalPatchesPtrList_.set
        (
            i,
            new globalPolyPatch(patchNames[i], mesh())
        );
    }
}


const Foam::PtrList<Foam::globalPolyPatch>&
Foam::fluidModel::globalPatches() const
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


void Foam::fluidModel::clearGlobalPatches() const
{
    globalPatchesPtrList_.clear();
}


void Foam::fluidModel::syncGlobalPatches() const
{
    forAll(globalPatchesPtrList_, i)
    {
        if (globalPatchesPtrList_.set(i))
        {
            globalPatchesPtrList_[i].syncPoints();
        }
    }
}


void Foam::fluidModel::setDeltaT(Time& runTime)
{
    if (adjustTimeStep_)
    {
        // Calculate the maximum Courant number
        // Careful to use the relative flux in the calculation
        // We have to be careful when we call makeRelative and makeAbsolute
        scalar CoNum = 0.0;
        scalar meanCoNum = 0.0;
        scalar velMag = 0.0;
        fvc::makeRelative(phi(), U());
        CourantNo(CoNum, meanCoNum, velMag);
        fvc::makeAbsolute(phi(), U());

        scalar maxDeltaTFact = maxCo_/(CoNum + SMALL);
        scalar deltaTFact =
            min(min(maxDeltaTFact, 1.0 + 0.1*maxDeltaTFact), 1.2);

        runTime.setDeltaT
        (
            min
            (
                deltaTFact*runTime.deltaT().value(),
                maxDeltaT_
            )
        );

        Info<< "deltaT = " <<  runTime.deltaT().value() << endl;
    }
}


Foam::autoPtr<Foam::fluidModel> Foam::fluidModel::New
(
    Time& runTime,
    const word& region
)
{
    const word runRegion(resolvedFluidRegion(runTime, region));

    // NB: dictionary must be unregistered to avoid adding to the database

    IOdictionary props
    (
        IOobject
        (
            "fluidProperties",
            bool(runRegion == dynamicFvMesh::defaultRegion)
          ? fileName(runTime.caseConstant())
          : fileName(runTime.caseConstant()/runRegion),
            runTime,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false  // Do not register
        )
    );

    const word modelType(props.lookup("fluidModel"));

    Info<< nl << "Selecting fluidModel " << modelType << endl;

#ifdef OPENFOAM_COM
    auto* ctorPtr = dictionaryConstructorTable(modelType);

    if (!ctorPtr)
    {
        FatalIOErrorInLookup
        (
            props,
            "fluidModel",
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
            "fluidModel::New(Time&, const word&)"
        )   << "Unknown fluidModel type " << modelType
            << endl << endl
            << "Valid fluidModel types are :" << endl
            << dictionaryConstructorTablePtr_->toc()
            << exit(FatalError);
    }

    auto* ctorPtr = cstrIter();
#endif

    return autoPtr<fluidModel>(ctorPtr(runTime, runRegion));
}


void Foam::fluidModel::writeFields(const Time& runTime)
{
    physicsModel::writeFields(runTime);
}


bool Foam::fluidModel::read()
{
    if (regIOobject::read())
    {
        fluidProperties_ = subDict(type() + "Coeffs");

        return true;
    }
    else
    {
        return false;
    }
}

void Foam::fluidModel::end()
{
    this->IOobject::rename(this->IOobject::name()+".withDefaultValues");
    this->regIOobject::write();
}
// ************************************************************************* //
