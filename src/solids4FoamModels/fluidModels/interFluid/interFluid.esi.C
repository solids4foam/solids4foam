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

Partly based on
    applications/solvers/multiphase/interFoam/interFoam.C
    of OpenFOAM-v2012, whose header says:
        Copyright (C) 2011-2017 OpenFOAM Foundation
        Copyright (C) 2020 OpenCFD Ltd.
    It is distributed under the GNU General Public License, version 3 or
    (at your option) any later version.

\*---------------------------------------------------------------------------*/

#include "interFluid.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "fvm.H"
#include "fvc.H"
#include "fvMatrices.H"
#include "findRefCell.H"
#include "constrainHbyA.H"
#include "constrainPressure.H"
#include "elasticSlipWallVelocityFvPatchVectorField.H"
#include "elasticWallVelocityFvPatchVectorField.H"
#include "elasticWallPressureFvPatchScalarField.H"
#include "movingWallPressureFvPatchScalarField.H"
#include "EulerDdtScheme.H"
#include "backwardDdtScheme.H"
#include "bdfFsiCheck.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace fluidModels
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(interFluid, 0);
addToRunTimeSelectionTable(fluidModel, interFluid, dictionary);

// * * * * * * * * * * * * * * * Private Members * * * * * * * * * * * * * * //

void interFluid::updateRobinFsiInterfacePhi
(
    surfaceScalarField& phiHbyA,
    const surfaceScalarField& phig,
    const volScalarField& p,
    const volVectorField& U,
    const volScalarField& rAU
) const
{
    // Mesh flux subtracted from the absolute flux by fvc::makeRelative
    tmp<surfaceScalarField> tmeshPhi;
    if
    (
        mesh().moving()
     && mesh().solutionDict().subDict("PIMPLE").lookupOrDefault
        (
            "robinKinematicConsistency", true
        )
    )
    {
        tmeshPhi = fvc::meshPhi(U);
    }

    forAll(p.boundaryField(), patchI)
    {
        const bool isElasticSlipWall =
            isA<elasticWallPressureFvPatchScalarField>
            (
                p.boundaryField()[patchI]
            )
         && isA<elasticSlipWallVelocityFvPatchVectorField>
            (
                U.boundaryField()[patchI]
            );

        const bool isElasticWall =
            isA<elasticWallPressureFvPatchScalarField>
            (
                p.boundaryField()[patchI]
            )
         && isA<elasticWallVelocityFvPatchVectorField>
            (
                U.boundaryField()[patchI]
            );

        if (isElasticSlipWall || isElasticWall)
        {
            const word ddtScheme
            (
                mesh().ddtScheme("ddt(" + U.name() +')')
            );

            bdfFsiCheck
            (
                mesh(),
                U.name(),
                "interFluid::updateRobinFsiInterfacePhi"
            );

            if (ddtScheme == fv::EulerDdtScheme<vector>::typeName)
            {
                phiHbyA.boundaryFieldRef()[patchI] =
                    (
                        U.oldTime().boundaryField()[patchI]
                      & mesh().Sf().boundaryField()[patchI]
                    )
                  + phig.boundaryField()[patchI];
            }
            else if (ddtScheme == fv::backwardDdtScheme<vector>::typeName)
            {
                FatalErrorInFunction
                    << "Not implemented for backward scheme"
                    << exit(FatalError);
            }

            // Kinematic consistency: at a converged Robin state the pressure
            // equals the previous-iteration pressure, so the Robin condition
            // fixes the normal pressure gradient, snGrad(p_rgh) =
            // gSrc - rho*a_s, where phig = gSrc*rAU*|Sf|. Choosing phiHbyA
            // such that the resulting interface flux,
            // phiHbyA - rAU*snGrad(p_rgh)*|Sf|, equals the mesh flux removes
            // the leakage through the moving wall without changing the Robin
            // condition itself
            elasticWallPressureFvPatchScalarField& pRobin =
                const_cast<elasticWallPressureFvPatchScalarField&>
                (
                    refCast<const elasticWallPressureFvPatchScalarField>
                    (
                        p.boundaryField()[patchI]
                    )
                );

            // Only if the mesh follows the solid: with under-relaxation or
            // interface acceleration the mesh lags the solid during the
            // iterations and must not enter the flux
            const bool consistent =
                tmeshPhi.valid() && pRobin.fluidMeshFollowsSolid();

            if (consistent)
            {
                const scalarField& rhoB =
                    mesh().lookupObject<volScalarField>
                    (
                        "rho"
                    ).boundaryField()[patchI];

                phiHbyA.boundaryFieldRef()[patchI] =
                    tmeshPhi().boundaryField()[patchI]
                  + phig.boundaryField()[patchI]
                  - rAU.boundaryField()[patchI]
                   *mesh().magSf().boundaryField()[patchI]
                   *rhoB*pRobin.prevNormalAcceleration();
            }

            pRobin.setKinematicConsistency(consistent);

            // With the viscous term the Robin condition imposes
            // snGrad(p_rgh) = gSrc + rho*(V - a_n), with V the normal viscous
            // term: rAU*rho*V*|Sf| is added here, so that the converged flux
            // is unchanged. The condition is updated first, so that the
            // pressure equation uses the same V
            if (pRobin.viscousTerm())
            {
                pRobin.updateCoeffs();

                const scalarField& rhoB =
                    mesh().lookupObject<volScalarField>
                    (
                        "rho"
                    ).boundaryField()[patchI];

                phiHbyA.boundaryFieldRef()[patchI] +=
                    rAU.boundaryField()[patchI]
                   *mesh().magSf().boundaryField()[patchI]
                   *rhoB*pRobin.viscousNormal();
            }
        }
        else if
        (
            isA<movingWallPressureFvPatchScalarField>
            (
                p.boundaryField()[patchI]
            )
        )
        {
            // Update the prescribed gradient first, as in pimpleFluid, so
            // that this flux and the pressure equation use the same
            // gradient. The legacy condition (viscousTerm no, with a
            // fixed-pressure boundary) keeps the gradient of the previous
            // update, as before
            movingWallPressureFvPatchScalarField& pMovingWall =
                const_cast<movingWallPressureFvPatchScalarField&>
                (
                    refCast<const movingWallPressureFvPatchScalarField>
                    (
                        p.boundaryField()[patchI]
                    )
                );

            if (p.needReference() || pMovingWall.viscousTerm())
            {
                pMovingWall.updateCoeffs();
            }

            phiHbyA.boundaryFieldRef()[patchI] +=
                rAU.boundaryField()[patchI]
               *p.boundaryField()[patchI].snGrad()
               *mesh().magSf().boundaryField()[patchI];
        }
    }
}


void interFluid::updateRobinFsiInterfaceRAU
(
    volScalarField& rAU,
    const volScalarField& p,
    const volVectorField& U,
    const volScalarField& rho
) const
{
    forAll(p.boundaryField(), patchI)
    {
        const bool isElasticSlipWall =
            isA<elasticWallPressureFvPatchScalarField>
            (
                p.boundaryField()[patchI]
            )
         && isA<elasticSlipWallVelocityFvPatchVectorField>
            (
                U.boundaryField()[patchI]
            );

        const bool isElasticWall =
            isA<elasticWallPressureFvPatchScalarField>
            (
                p.boundaryField()[patchI]
            )
         && isA<elasticWallVelocityFvPatchVectorField>
            (
                U.boundaryField()[patchI]
            );

        if (isElasticSlipWall || isElasticWall)
        {
            const word ddtScheme
            (
                mesh().ddtScheme("ddt(" + U.name() +')')
            );

            bdfFsiCheck
            (
                mesh(),
                U.name(),
                "interFluid::updateRobinFsiInterfaceRAU"
            );

            if (ddtScheme == fv::EulerDdtScheme<vector>::typeName)
            {
                rAU.boundaryFieldRef()[patchI] =
                    runTime().deltaT().value()/rho.boundaryField()[patchI];
            }
            else if (ddtScheme == fv::backwardDdtScheme<vector>::typeName)
            {
                FatalErrorInFunction
                    << "Not implemented for backward scheme"
                    << exit(FatalError);
            }
        }
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

interFluid::interFluid
(
    Time& runTime,
    const word& region
)
:
    fluidModel(typeName, runTime, region),
    LTS_(fv::localEulerDdt::enabled(mesh())),
    trDeltaT_(),
    Uf_
    (
        new surfaceVectorField
        (
            IOobject
            (
                "Uf",
                runTime.timeName(),
                mesh(),
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            fvc::interpolate(U())
        )
    ),
    mixture_(U(), phi()),
    rho_
    (
        IOobject
        (
            "rho",
            runTime.timeName(),
            mesh(),
            IOobject::READ_IF_PRESENT
        ),
        mixture_.alpha1()*mixture_.rho1()
      + (scalar(1) - mixture_.alpha1())*mixture_.rho2(),
        mixture_.alpha1().boundaryField().types()
    ),
    rhoPhi_
    (
        IOobject
        (
            "rhoPhi",
            runTime.timeName(),
            mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        fvc::interpolate(rho_)*phi()
    ),
    turbulence_
    (
        new transportModelType
        (
            rho_, U(), phi(), rhoPhi_, mixture_
        )
    ),
    p_rgh_
    (
        IOobject
        (
            "p_rgh",
            runTime.timeName(),
            mesh(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh()
    ),
    hRef_
    (
        IOobject
        (
            "hRef",
            runTime.constant(),
            mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        dimensionedScalar(dimLength, 0)
    ),
    ghRef_(- mag(g())*hRef_),
    gh_("gh", (g() & mesh().C()) - ghRef_),
    ghf_("ghf", (g() & mesh().Cf()) - ghRef_),
    pRefCell_(0.0),
    pRefValue_(0.0),
    rAU_(),
    correctPhi_(pimple().dict().lookupOrDefault("correctPhi", false)),
    checkMeshCourantNo_
    (
        pimple().dict().lookupOrDefault("checkMeshCourantNo", false)
    ),
    moveMeshOuterCorrectors_
    (
        pimple().dict().lookupOrDefault("moveMeshOuterCorrectors", false)
    ),
    cumulativeContErr_(0),
    alphaPhiUn_
    (
        IOobject
        (
            "alphaPhiUn",
            runTime.timeName(),
            mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh(),
        dimensionedScalar(phi().dimensions(), Zero)
    ),
    alphaPhi10Header_
    (
        IOobject::groupName("alphaPhi0", mixture_.alpha1().group()),
        runTime.timeName(),
        mesh(),
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    alphaRestart_(alphaPhi10Header_.typeHeaderOk<surfaceScalarField>()),
    alphaPhi10_
    (
        alphaPhi10Header_,
        phi()*fvc::interpolate(mixture_.alpha1())
    ),
    talphaPhi1Corr0_()
{
    UisRequired();
    Uf_.ref().storeOldTime();

    // Reset p dimensions: we should allow p not to be read!
    Info<< "Resetting the dimensions of p" << endl;
    p().dimensions().reset(dimPressure);
    p() = p_rgh_ + rho_*gh_;

    // Set pressure reference
    if (p_rgh_.needReference())
    {
        p() += dimensionedScalar
        (
            "p",
            p().dimensions(),
            pRefValue_ - getRefCellValue(p(), pRefCell_)
        );
        p_rgh_ = p() - rho_*gh_;
    }

    mesh().setFluxRequired(p_rgh_.name());
    mesh().setFluxRequired(mixture_.alpha1().name());

    // Store old-time rho
    rho_.oldTime();

    {
        volVectorField& U = this->U();
        volScalarField& p_rgh = p_rgh_;
        const dynamicFvMesh& mesh = this->mesh();
        pimpleControl& pimple = this->pimple();
        surfaceScalarField& phi = this->phi();
        const bool correctPhi = correctPhi_;
        const volScalarField& rho = rho_;
        scalar& cumulativeContErr = cumulativeContErr_;
        tmp<volScalarField>& rAU = rAU_;

        #include "initCorrectPhi.esi.H"
    }

    if (alphaRestart_)
    {
        Info<< "Restarting alpha" << endl;
    }

    if (LTS_)
    {
        Info<< "Using LTS" << endl;

        trDeltaT_ = tmp<volScalarField>
        (
            new volScalarField
            (
                IOobject
                (
                    fv::localEulerDdt::rDeltaTName,
                    runTime.timeName(),
                    mesh(),
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh(),
                dimensionedScalar(dimless/dimTime, 1),
                extrapolatedCalculatedFvPatchScalarField::typeName
            )
        );
    }
    else
    {
        const fvMesh& mesh = this->mesh();
        const surfaceScalarField& phi = this->phi();
        #include "CourantNo.H"
    }
}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

tmp<vectorField> interFluid::patchViscousForce(const label patchID) const
{
    tmp<vectorField> tvF
    (
        new vectorField(mesh().boundary()[patchID].size(), vector::zero)
    );

    // Is this the easiest way to do this? Surely it should be possible from
    // the turbulence_ object...
    typedef incompressible::turbulenceModel icoTurbModel;
    const incompressible::turbulenceModel& turb =
        mesh().lookupObject<icoTurbModel>(icoTurbModel::propertiesName);

    // Named normal: a tmp normal field would be reused as the storage of
    // the inner product, which aliases an input of the loop and gives
    // wrong results with some -O3 builds (see the 3dTube verification)
    const vectorField nf(mesh().boundary()[patchID].nf());

    tvF.ref() =
        (
            nf
          & (
               - rho_.boundaryField()[patchID]
                *turb.devReff()().boundaryField()[patchID]
            )
          // & (-turbulence_->devReff()().boundaryField()[patchID])
        );

    return tvF;
}


tmp<scalarField> interFluid::patchPressureForce(const label patchID) const
{
    tmp<scalarField> tpF
    (
        new scalarField(p().boundaryField()[patchID])
    );

    return tpF;
}


tmp<scalarField> interFluid::patchSolutionPressureForce
(
    const label patchID
) const
{
    tmp<scalarField> tpF
    (
        new scalarField(p_rgh_.boundaryField()[patchID])
    );

    return tpF;
}


bool interFluid::evolve()
{
    Info<< "Evolving fluid model: " << this->type() << endl;

    // Take references
    const Time& runTime = fluidModel::runTime();
    dynamicFvMesh& mesh = fluidModel::mesh();
    pimpleControl& pimple = fluidModel::pimple();
    volVectorField& U = this->U();
    volScalarField& p = this->p();
    volScalarField& p_rgh = p_rgh_;
    surfaceScalarField& phi = this->phi();
    autoPtr<transportModelType>& turbulence = turbulence_;
    immiscibleIncompressibleTwoPhaseMixture& mixture = mixture_;
    volScalarField& alpha1 = mixture.alpha1();
    volScalarField& alpha2 = mixture.alpha2();
    volScalarField& rho = rho_;
    surfaceScalarField& rhoPhi = rhoPhi_;
    const dimensionedScalar& rho1 = mixture.rho1();
    const dimensionedScalar& rho2 = mixture.rho2();
    autoPtr<surfaceVectorField>& Uf = Uf_;
    scalar& cumulativeContErr = cumulativeContErr_;
    const label pRefCell = pRefCell_;
    const scalar pRefValue = pRefValue_;
    const bool correctPhi = correctPhi_;
    const bool checkMeshCourantNo = checkMeshCourantNo_;
    const bool moveMeshOuterCorrectors = moveMeshOuterCorrectors_;
    const bool LTS = LTS_;
    const bool alphaRestart = alphaRestart_;
    tmp<surfaceScalarField>& talphaPhi1Corr0 = talphaPhi1Corr0_;
    const uniformDimensionedVectorField g = this->g();
    dimensionedScalar& ghRef = ghRef_;
    volScalarField& gh = gh_;
    surfaceScalarField& ghf = ghf_;
    surfaceScalarField& alphaPhi10 = alphaPhi10_;
    tmp<volScalarField>& rAU = rAU_;

    if (!LTS)
    {
        #include "CourantNo.H"
        #include "alphaCourantNo.H"

        Info<< "maxAlphaCo = " << maxAlphaCo << endl;
    }

    // --- Pressure-velocity PIMPLE corrector loop
    while (pimple.loop())
    {
        if
        (
            pimple.firstIter()
         || moveMeshOuterCorrectors
         || fluidModel::fsiMeshUpdate()
        )
        {
            if (fluidModel::fsiMeshUpdate())
            {
                // The FSI interface is in charge of calling mesh.update()
                fluidModel::fsiMeshUpdateChanged();
            }
            else
            {
                mesh.update();
            }

            if (mesh.changing())
            {
                // Do not apply previous time-step mesh compression flux
                // if the mesh topology changed
                if (mesh.topoChanging())
                {
                    talphaPhi1Corr0.clear();
                }

                gh = (g & mesh.C()) - ghRef;
                ghf = (g & mesh.Cf()) - ghRef;

                // MRF not implemented
                // MRF.update();

                if (correctPhi)
                {
                    // Calculate absolute flux
                    // from the mapped surface velocity
                    phi = mesh.Sf() & Uf();

                    #include "correctPhi.esi.H"

                    // Make the flux relative to the mesh motion
                    fvc::makeRelative(phi, U);

                    mixture.correct();
                }

                if (checkMeshCourantNo)
                {
                    #include "meshCourantNo.H"
                }
            }
        }

        #include "alphaControls.esi.H"
        #include "alphaEqnSubCycle.esi.H"

        mixture.correct();

        if (pimple.frozenFlow())
        {
            continue;
        }

        #include "UEqn.esi.H"

        // --- Pressure corrector loop
        while (pimple.correct())
        {
            #include "pEqn.esi.H"
        }

        if (pimple.turbCorr())
        {
            turbulence->correct();
        }
    }

    return 0;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fluidModels
} // End namespace Foam

// ************************************************************************* //
