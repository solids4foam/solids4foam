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

#include "accumulatedStabilisation.H"
#include "compatibilityFunctions.H"
#include "linear.H"
#include "zeroGradientFvPatchFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace solidModels
{

// * * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * * //

//- Rotation of a time step from the gradient of its displacement increment,
//  from the spin at the middle of the step
static tensor stepRotation(const tensor& gradDD)
{
    const tensor halfW(0.5*skew(gradDD.T()));

    return inv(I - halfW) & (I + halfW);
}


//- Rotate vectors with the steps at their faces
static void rotate(vectorField& t, const tensorField& gradDD)
{
    forAll(t, faceI)
    {
        t[faceI] = stepRotation(gradDD[faceI]) & t[faceI];
    }
}


//- Relax the earlier contributions t, and add those of the increment dt
static void relaxAndAdd
(
    vectorField& t,
    const scalarField& lambda,
    const vectorField& dt
)
{
    forAll(t, faceI)
    {
        const scalar l = lambda[faceI];
        const scalar r = Foam::exp(-l);

        // The series avoids the round-off of 1 - r for a small lambda
        const scalar phi = l > 1e-5 ? (1 - r)/l : 1 - 0.5*l;

        t[faceI] = r*t[faceI] + phi*dt[faceI];
    }
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

IOobject accumulatedStabilisation::restartIO
(
    const word& name,
    const bool write
) const
{
    const Time& runTime = mesh_.time();

    IOobject io
    (
        name,
        runTime.timeName(),
        mesh_,
        IOobject::MUST_READ,
        write ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
    );

#ifdef OPENFOAM_NOT_EXTEND
    const bool present = io.typeHeaderOk<volScalarField>(false);
#else
    const bool present = io.headerOk();
#endif

    if (present)
    {
        // As the constructor that also sets a value reads a field
        io.readOpt() = IOobject::READ_IF_PRESENT;
    }
    else if (runTime.startTimeIndex() == 0)
    {
        // The start of a run
        io.readOpt() = IOobject::NO_READ;
    }
    else
    {
        FatalErrorInFunction
            << "Continuing from time " << runTime.timeName()
            << " with accumulateStabilisation, but the field " << name
            << " is not there." << nl << nl
            << "    accumulateStabilisation keeps the stabilisation of the "
            << "earlier time steps, and a run can only be continued with it. "
            << "It is written if the run that is continued has both" << nl
            << nl
            << "        accumulateStabilisation yes;" << nl
            << "        restart yes;" << nl << nl
            << "    in the coefficients dictionary of the solid model. Run the "
            << "case again from the start with these entries, or continue it "
            << "without accumulateStabilisation."
            << exit(FatalError);
    }

    return io;
}


void accumulatedStabilisation::updateLambda
(
    const volTensorField& gradDD,
    const volSymmTensorField& sigma
)
{
    const tensorField& gradDDI = gradDD;
    const symmTensorField& sigmaI = sigma;
    scalarField& lambdaI = lambda_;

    // Deviatoric Green strain of the time step: it is zero for a rotation
    scalarField magDe(gradDDI.size(), 0.0);
    forAll(magDe, cellI)
    {
        const tensor F(I + gradDDI[cellI].T());
        magDe[cellI] = mag(dev(symm(0.5*((F.T() & F) - I))));
    }

    // Below this, a strain increment is round-off
    const scalar magDeMin = 1e-6*gMax(magDe) + 1e-13;

    forAll(lambdaI, cellI)
    {
        lambdaI[cellI] = 0;

        if
        (
            !historyCells_[cellI]
         || magDe[cellI] < magDeMin
         || mu_[cellI] < VSMALL
        )
        {
            continue;
        }

        // Increment of the deviatoric stress, in the rotated configuration
        const tensor Q(stepRotation(gradDDI[cellI]));
        const symmTensor s(dev(sigmaI[cellI]));
        const symmTensor sOld(symm((Q & dev(sigmaOld_[cellI])) & Q.T()));
        const symmTensor ds(s - sOld);

        // Ratio to the elastic increment: zero if the stress falls while the
        // strain increases, as with damage. The margin keeps small deviations
        // from the elastic modulus, e.g. from finite strains, from relaxing
        scalar ratio = 0;
        if (mag(s) >= mag(sOld) || (ds && symm(gradDDI[cellI])) >= 0)
        {
            const scalar margin = 0.95;
            ratio = min(1.0, mag(ds)/(margin*2*mu_[cellI]*magDe[cellI]));
        }

        // The bound keeps it finite where the stress vanishes, as in failed
        // cells. The earlier contributions are gone well below it
        const scalar maxLambda = 50;
        lambdaI[cellI] =
            min
            (
                maxLambda,
                (1 - ratio)*2*mu_[cellI]*magDe[cellI]/(mag(s) + SMALL)
            );
    }

    lambda_.correctBoundaryConditions();
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

accumulatedStabilisation::accumulatedStabilisation
(
    const volSymmTensorField& sigma,
    const volScalarField& impK,
    const volScalarField& kappa,
    const boolList& historyCells,
    const bool writeRestart
)
:
    mesh_(sigma.mesh()),
    nInternalFaces_(mesh_.nInternalFaces()),
    nFaces_(mesh_.nFaces()),
    historyCells_(historyCells),
    mu_
    (
        0.75
       *(
            static_cast<const scalarField&>(impK)
          - static_cast<const scalarField&>(kappa)
        )
    ),
    sigmaOld_(static_cast<const symmTensorField&>(sigma)),
    tractionOld_
    (
        IOobject
        (
            "stabilisationTractionOld",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedVector("zero", dimPressure, vector::zero)
    ),
    traction_
    (
        restartIO("stabilisationTraction", writeRestart),
        mesh_,
#ifdef OPENFOAM_NOT_EXTEND
        dimensionedTensor("zero", dimPressure, tensor::zero)
#else
        dimensionedVector("zero", dimPressure, vector::zero)
#endif
    ),
    lambda_
    (
        restartIO("stabilisationRelaxation", writeRestart),
        mesh_,
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    )
{
    lambda_.correctBoundaryConditions();

#ifdef OPENFOAM_COM
    // The sign of the traction depends on the orientation of its face
    tractionOld_.setOriented(true);
#endif

#ifdef OPENFOAM_NOT_EXTEND
    // A named field, as the storage of a temporary operand could be reused for
    // the result of the product
    const surfaceVectorField n(mesh_.Sf()/mesh_.magSf());
    tractionOld_ == (traction_ & n);
#else
    tractionOld_ == traction_;
#endif
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

tmp<surfaceVectorField> accumulatedStabilisation::traction
(
    const surfaceVectorField& increment,
    const volTensorField& gradDD
) const
{
    if
    (
        sigmaOld_.size() != mesh_.nCells()
     || nInternalFaces_ != mesh_.nInternalFaces()
     || nFaces_ != mesh_.nFaces()
    )
    {
        FatalErrorInFunction
            << "accumulateStabilisation does not support a change of the mesh "
            << "topology" << exit(FatalError);
    }

    tmp<surfaceVectorField> tresult
    (
        new surfaceVectorField("stabilisationTractionNew", 1.0*tractionOld_)
    );
#ifdef OPENFOAM_NOT_EXTEND
    surfaceVectorField& result = tresult.ref();
#else
    surfaceVectorField& result = tresult();
#endif

    // Rotate the earlier contributions with the material, relax them, and add
    // the contribution of the increment
    const surfaceTensorField gradDDf(linearInterpolate(gradDD));
    const surfaceScalarField lambdaf(linearInterpolate(lambda_));

    vectorField& resultI = result;
    const tensorField& gradDDfI = gradDDf;
    const scalarField& lambdafI = lambdaf;
    const vectorField& incrementI = increment;
    rotate(resultI, gradDDfI);
    relaxAndAdd(resultI, lambdafI, incrementI);

    forAll(result.boundaryField(), patchI)
    {
        vectorField patchResult(result.boundaryField()[patchI]);
        rotate(patchResult, gradDDf.boundaryField()[patchI]);
        relaxAndAdd
        (
            patchResult,
            lambdaf.boundaryField()[patchI],
            increment.boundaryField()[patchI]
        );
        boundaryFieldRef(result)[patchI] == patchResult;
    }

    return tresult;
}


void accumulatedStabilisation::endTimeStep
(
    const surfaceVectorField& increment,
    const volTensorField& gradDD,
    const volSymmTensorField& sigma
)
{
    // With the relaxation that the time step used
    const surfaceVectorField newTraction(traction(increment, gradDD));
    tractionOld_ == newTraction;

    updateLambda(gradDD, sigma);

    const symmTensorField& sigmaI = sigma;
    sigmaOld_ = sigmaI;
}


void accumulatedStabilisation::storeTraction()
{
#ifdef OPENFOAM_NOT_EXTEND
    const surfaceVectorField n(mesh_.Sf()/mesh_.magSf());
    traction_ == tractionOld_*n;
#else
    traction_ == tractionOld_;
#endif
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solidModels

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
