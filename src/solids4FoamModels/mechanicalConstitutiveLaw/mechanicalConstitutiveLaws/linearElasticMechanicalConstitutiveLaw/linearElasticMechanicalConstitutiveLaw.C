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

#include "linearElasticMechanicalConstitutiveLaw.H"
#include "addToRunTimeSelectionTable.H"
#include "mat66.H"
#include "Switch.H"
#include "dimensionedSymmTensor.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(linearElasticMechanicalConstitutiveLaw, 0);
    addToRunTimeSelectionTable
    (
        mechanicalConstitutiveLaw,
        linearElasticMechanicalConstitutiveLaw,
        mechanicalConstitutiveLaw
    );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::linearElasticMechanicalConstitutiveLaw::
linearElasticMechanicalConstitutiveLaw
(
    const dictionary& dict
)
:
    mechanicalConstitutiveLaw(dict),
    rho_(dict.lookup("rho")),
    E_("E", dimPressure, 0.0),
    nu_("nu", dimless, 0.0),
    lambda_("lambda", E_.dimensions(), 0.0),
    mu_("mu", E_.dimensions(), 0.0),
    kappa_("kappa", E_.dimensions(), 0.0),
    thermalKappa_("thermalKappa", E_.dimensions(), 0.0),
    sigma0_(symmTensor::zero),
    sigma0FromDict_(false)
{
    // The material may be given either as E and nu or as mu and K. E and nu
    // are tried first
    if (dict.found("E") && dict.found("nu"))
    {
        E_ = dimensionedScalar(dict.lookup("E"));
        nu_ = dimensionedScalar(dict.lookup("nu"));
    }
    else if (dict.found("mu") && dict.found("K"))
    {
        const dimensionedScalar muIn(dict.lookup("mu"));
        const dimensionedScalar KIn(dict.lookup("K"));

        if (muIn.dimensions() != dimPressure || KIn.dimensions() != dimPressure)
        {
            FatalIOErrorInFunction(dict)
                << "The shear modulus mu and bulk modulus K must both have "
                << "dimensions " << dimPressure
                << exit(FatalIOError);
        }

        // Invert mu = E/(2*(1 + nu)) and K = E/(3*(1 - 2*nu))
        E_ = 9.0*KIn*muIn/(3.0*KIn + muIn);
        nu_ = (3.0*KIn - 2.0*muIn)/(2.0*(3.0*KIn + muIn));
    }
    else
    {
        FatalIOErrorInFunction(dict)
            << "Specify the elastic properties either as 'E' and 'nu' or as "
            << "'mu' and 'K'."
            << exit(FatalIOError);
    }

    if (E_.dimensions() != dimPressure)
    {
        FatalIOErrorInFunction(dict)
            << "Young's modulus E has incorrect dimensions. "
            << "Expected " << dimPressure << " but got "
            << E_.dimensions()
            << exit(FatalIOError);
    }

    if (nu_.dimensions() != dimless)
    {
        FatalIOErrorInFunction(dict)
            << "Poisson's ratio nu must be dimensionless. "
            << "Got " << nu_.dimensions()
            << exit(FatalIOError);
    }

    if (nu_.value() >= 0.5 - SMALL)
    {
        FatalIOErrorInFunction(dict)
            << "Poisson's ratio nu = " << nu_.value()
            << " is too close to 0.5 for linear elasticity. "
            << "This leads to an ill-conditioned bulk modulus."
            << exit(FatalIOError);
    }
    else if (nu_.value() <= -1.0)
    {
        FatalIOErrorInFunction(dict)
            << "Invalid Poisson's ratio nu = " << nu_.value()
            << ". Expected -1 < nu for linear elasticity."
            << exit(FatalIOError);
    }

    // Set mu, lambda and kappa
    // Note: the planeStress entry is injected into this dictionary by the
    // mechanicalConstitutiveLawManager from the top-level entry in
    // mechanicalProperties; it is not given by the user in this sub-dictionary
    const Switch planeStress
    (
        dict.lookupOrDefault<Switch>("planeStress", false)
    );

    mu_ = E_/(2.0*(1.0 + nu_));

    if (planeStress)
    {
        lambda_ = E_*nu_/((1.0 + nu_)*(1.0 - nu_));
    }
    else
    {
        lambda_ = E_*nu_/((1.0 + nu_)*(1.0 - 2.0*nu_));
    }

    // Note: for the three-dimensional case, this is equivalent to
    // E/(3*(1 - 2*nu))
    kappa_ = lambda_ + (2.0/3.0)*mu_;

    // The thermal stress needs the true plane stress bulk modulus: the
    // modified kappa above would overstate it by (1 + 2*nu)/(1 + nu)
    if (planeStress)
    {
        thermalKappa_ = E_/(3.0*(1.0 - nu_));
    }
    else
    {
        thermalKappa_ = kappa_;
    }

    // A uniform initial stress may be given here; a case that needs one that
    // varies in space supplies a sigma0 field instead, which the manager reads
    // and which overrides this
    if (dict.found("sigma0"))
    {
        sigma0_ = dimensionedSymmTensor(dict.lookup("sigma0")).value();
        sigma0FromDict_ = true;

        Info<< "    Uniform initial stress sigma0 = " << sigma0_ << endl;
    }
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::linearElasticMechanicalConstitutiveLaw::declareState
(
    mechanicalConstitutiveLawStateSpec& spec
) const
{
    // A sigma0 field is read if the case has one, but if the law's
    // dictionary also gives sigma0, that is assigned over the whole field:
    // the dictionary wins
    spec.addSymmTensor
    (
        "sigma0",
        sigma0FromDict_
      ? mechanicalConstitutiveLawStateSpec::stateRole::fixed
      : mechanicalConstitutiveLawStateSpec::stateRole::prescribed,
        sigma0_
    );
}


void Foam::linearElasticMechanicalConstitutiveLaw::evaluate
(
    const smallStrainMechanicalConstitutiveLawKinematics& kin,
    const mechanicalConstitutiveLawInputs& inputs,
    mechanicalConstitutiveLawState& state,
    mechanicalConstitutiveLawResponse& response
) const
{
    UIndirectList<symmTensor>& sigma = response.stress();

    const UIndirectList<tensor>& gradD = kin.gradD();

    // Field approach: this creates intermediate temporary fields
    // sigma = mu_*twoSymm(gradD) + lambda_*tr(gradD)*I;

    // Element-by-element approach: faster as it avoid intermediate fields
    const scalar muVal = mu_.value();
    const scalar lambdaVal = lambda_.value();

    // The initial stress is zero in all but the cases that supply one, and
    // adding a zero costs less than branching on it inside the loop. It is
    // read at old time, as a prescribed field always is: see
    // mechanicalConstitutiveLawStateSpec
    const Field<symmTensor>& sigma0 = state.getSymmTensorField0("sigma0");

    // Whether the caller wants the deviatoric stress and the volumetric
    // response separately, as a mixed displacement-pressure formulation does
    const bool wantsSplit = response.wantsVolumetricSplit();
    UIndirectList<scalar>* volumetricPtr =
        wantsSplit ? &response.volumetric() : nullptr;

    const scalar kappaVal = kappa_.value();

    forAll(sigma, i)
    {
        sigma[i] =
            muVal*twoSymm(gradD[i]) + lambdaVal*tr(gradD[i])*I + sigma0[i];

        // A caller that asked for the two apart gets them apart. The
        // volumetric response is K*tr(epsilon), which is what the pressure
        // equation solves for; everything else stays, including the initial
        // stress, whose own spherical part is not the pressure's to replace
        if (wantsSplit)
        {
            const scalar trEps = tr(gradD[i]);

            (*volumetricPtr)[i] = kappaVal*trEps;
            sigma[i] -= (kappaVal*trEps)*symmTensor(I);
        }
    }

    // Scalar tangent, if asked for. The deviatoric one is the Laplacian
    // surrogate for div(dev(sigma)) = mu*lap(D) + (1/3)*mu*grad(div(D));
    // the shear one is 2*mu, the shear modulus mu = E/(2(1 + nu))
    fillScalarTangent
    (
        response,
        2.0*mu_.value() + lambda_.value(),
        (4.0/3.0)*mu_.value(),
        2.0*mu_.value()
    );

    // Fourth-order tangent, analytically or by finite differences
    if
    (
        response.tangentReq()
     == tangentRequest::fourthOrderFiniteDifference
    )
    {
        if (!response.hasFourthOrderTangent())
        {
            FatalErrorInFunction
                << "Finite difference fourth order tangent requested but the "
                << "response was not provided with the field"
                << exit(FatalError);
        }

        // Base-class finite difference implementation
        finiteDifferenceFourthOrder(kin, inputs, state, response);
    }
    else if (response.tangentReq() == tangentRequest::fourthOrder)
    {
        if (!response.hasFourthOrderTangent())
        {
            FatalErrorInFunction
                << "Fourth order tangent requested but the "
                << "response was not provided with the field"
                << exit(FatalError);
        }

        UIndirectList<mat66>& Cfield = response.fourthOrderTangent();

        // Define matrix indices for readability
        const label XX = symmTensor::XX;
        const label YY = symmTensor::YY;
        const label ZZ = symmTensor::ZZ;
        const label XY = symmTensor::XY;
        const label YZ = symmTensor::YZ;
        const label XZ = symmTensor::XZ;

        // Analytically calculate the tangent
        forAll(Cfield, i)
        {
            // Take a reference to C for the current integration point
            mat66& C = Cfield[i];

            // Important: zero everything first as mat66 is not initialised by
            // default
            C.clear();

            // Normal-normal blocks
            C(XX,XX) = lambdaVal + 2.0*muVal;
            C(YY,YY) = lambdaVal + 2.0*muVal;
            C(ZZ,ZZ) = lambdaVal + 2.0*muVal;

            C(XX,YY) = lambdaVal;
            C(XX,ZZ) = lambdaVal;
            C(YY,XX) = lambdaVal;
            C(YY,ZZ) = lambdaVal;
            C(ZZ,XX) = lambdaVal;
            C(ZZ,YY) = lambdaVal;

            // Shear terms (engineering shear)
            C(XY,XY) = muVal;
            C(YZ,YZ) = muVal;
            C(XZ,XZ) = muVal;
        }
    }
}


void Foam::linearElasticMechanicalConstitutiveLaw::evaluateElasticPredictor
(
    const UList<symmTensor>& epsilonETrial,
    const mechanicalConstitutiveLawInputs& inputs,
    mechanicalConstitutiveLawState& state,
    UList<symmTensor>& epsilonE,
    mechanicalConstitutiveLawResponse& response
) const
{
    UIndirectList<symmTensor>& sigma = response.stress();

    const scalar muVal = mu_.value();
    const scalar lambdaVal = lambda_.value();

    // The initial stress is refused here, as logStrain refuses the
    // framework prestress: the elastic history starts at zero, so a sigma0
    // would be a Kirchhoff stress added to a stress-free reference, not the
    // stress of a prestressed one. Each processor checks its own points
    const Field<symmTensor>& sigma0 = state.getSymmTensorField0("sigma0");

    if (sigma0FromDict_ || (sigma0.size() && max(mag(sigma0)) > 0))
    {
        FatalErrorInFunction
            << "An initial stress sigma0 is not supported when "
            << type() << " is driven by an elastic strain, as under "
            << "logStrain. Remove sigma0 from the law's dictionary and "
            << "from the case."
            << exit(FatalError);
    }

    forAll(sigma, i)
    {
        epsilonE[i] = epsilonETrial[i];

        sigma[i] = 2.0*muVal*epsilonE[i] + lambdaVal*tr(epsilonE[i])*I;
    }

    fillScalarTangent
    (
        response,
        2.0*mu_.value() + lambda_.value(),
        (4.0/3.0)*mu_.value()
    );
}


// ************************************************************************* //
