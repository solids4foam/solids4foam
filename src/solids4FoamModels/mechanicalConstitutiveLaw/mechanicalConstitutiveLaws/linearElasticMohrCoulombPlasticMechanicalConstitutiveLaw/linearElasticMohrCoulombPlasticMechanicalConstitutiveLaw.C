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

Author
    Tian Tang, DTU.
    Philip Cardiff, UCD.

\*---------------------------------------------------------------------------*/

#include "linearElasticMohrCoulombPlasticMechanicalConstitutiveLaw.H"
#include "addToRunTimeSelectionTable.H"
#include "Switch.H"
#include "dimensionedSymmTensor.H"
#include "diagTensor.H"
#include "eig3.H"
#ifdef OPENFOAM_NOT_EXTEND
    #include "mathematicalConstants.H"
#else
    #include "mathematicalConstants.H"
#endif

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug
    (
        linearElasticMohrCoulombPlasticMechanicalConstitutiveLaw, 0
    );
    addToRunTimeSelectionTable
    (
        mechanicalConstitutiveLaw,
        linearElasticMohrCoulombPlasticMechanicalConstitutiveLaw,
        mechanicalConstitutiveLaw
    );
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::linearElasticMohrCoulombPlasticMechanicalConstitutiveLaw::
calculateStress
(
    symmTensor& sigma,
    scalar& activeYield
) const
{
    // Principal stresses, and principal directions as the rows of ev. eig3
    // gives orthonormal directions for equal principal stresses as well
    vector sigma_prin = vector::zero;
    tensor ev = tensor::zero;

    activeYield = 0;

    eig3::eigen_decomposition(sigma, ev, sigma_prin);

    // Re-order the principal stresses
    scalar sigma1 = sigma_prin[0];
    scalar sigma2 = sigma_prin[1];
    scalar sigma3 = sigma_prin[2];

    label sigma1_po = 0;
    label sigma2_po = 1;
    label sigma3_po = 2;

    for (int i = 1; i < 3; i++)
    {
        if (sigma_prin[i] > sigma1)
        {
            sigma1 = sigma_prin[i];
            sigma1_po = i;
        }
    }

    for (int i = 1; i >= 0; i--)
    {
        if (sigma_prin[i] < sigma3)
        {
            sigma3 = sigma_prin[i];
            sigma3_po = i;
        }
    }

    for (int i = 0; i < 3; i++)
    {
        if ((i != sigma1_po) && (i != sigma3_po))
        {
            sigma2_po = i;
            sigma2 = sigma_prin[i];
        }
    }

    vector sigmaB = vector(sigma1, sigma2, sigma3);

    // Evaluate the yielding function f
    const scalar f = k_*sigmaB[0] - sigmaB[2] - 2*c_.value()*Foam::sqrt(k_);

    // Check if yielding
    if (f > SMALL)
    {
        // Determine the return type

        // Calculate the boundary planes, from the principal stresses in
        // descending order, for which the edges are defined
        const scalar t1 =
            (r_lg1_ & (invC_ & (sigmaB - sigma_a_)))
            /(r_lg1_ & (invC_ & r_lf1_));

        const scalar t2 =
            (r_lg2_ & (invC_ & (sigmaB - sigma_a_)))
            /(r_lg2_ & (invC_ & r_lf2_));

        const scalar p_12 = (rp_ ^ r_lf1_) & (sigmaB - sigma_a_);

        const scalar p_13 = (rp_ ^ r_lf2_) & (sigmaB - sigma_a_);

        // Compute the stress field based on the correct return type

        if ((t1 > 0) && (t2 > 0))
        {
            // Beyond the apex along both edges: neither the plane nor an
            // edge has an admissible return. If one has, t1 or t2 is not
            // positive
            sigmaB = sigma_a_;
        }
        else if ((p_12 >= 0) && (p_13 <= 0))
        {
            sigmaB -= f*rp_;
        }
        else if ((p_12 < 0) && (p_13 < 0))
        {
            sigmaB = t1*r_lf1_ + sigma_a_;
        }
        else if ((p_12 > 0) && (p_13 > 0))
        {
            sigmaB = t2*r_lf2_ + sigma_a_;
        }
        else
        {
            // At the apex to within round-off
            sigmaB = sigma_a_;
        }

        sigma_prin[sigma1_po] = sigmaB[0];
        sigma_prin[sigma2_po] = sigmaB[1];
        sigma_prin[sigma3_po] = sigmaB[2];

        // Form the diagonal stress
        const diagTensor sigma_diag =
            diagTensor(sigma_prin[0], sigma_prin[1], sigma_prin[2]);

        // Transform the returned stress back into general space
        sigma = symm(ev.T() & sigma_diag & ev);

        activeYield = 1.0;
    }
    else
    {
        activeYield = 0.0;
    }
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::linearElasticMohrCoulombPlasticMechanicalConstitutiveLaw::
linearElasticMohrCoulombPlasticMechanicalConstitutiveLaw
(
    const dictionary& dict
)
:
    mechanicalConstitutiveLaw(dict),
    rho_(dict.lookup("rho")),
    E_(dict.lookup("E")),
    nu_(dict.lookup("nu")),
    lambda_("lambda", E_.dimensions(), 0.0),
    mu_(E_/(2.0*(1.0 + nu_))),
    K_("K", E_.dimensions(), 0.0),
    thermalK_("thermalK", E_.dimensions(), 0.0),
    varPhi_(dict.lookup("frictionAngle")),
    c_(dict.lookup("cohesion")),
    varPsi_(dict.lookup("dilationAngle")),
    k_(0.0),
    m_(0.0),
    a_(vector::zero),
    b_(vector::zero),
    C_(symmTensor::zero),
    invC_(symmTensor::zero),
    rp_(vector::zero),
    r_lf1_(vector::zero),
    r_lf2_(vector::zero),
    r_lg1_(vector::zero),
    r_lg2_(vector::zero),
    sigma_a_(vector::zero)
{
    // planeStress is injected into this dictionary by the manager from the
    // top-level entry in mechanicalProperties; it is not given by the user in
    // this sub-dictionary
    const Switch planeStress
    (
        dict.lookupOrDefault<Switch>("planeStress", false)
    );

    lambda_ =
        planeStress
      ? nu_*E_/((1.0 + nu_)*(1.0 - nu_))
      : nu_*E_/((1.0 + nu_)*(1.0 - 2.0*nu_));

    K_ = lambda_ + (2.0/3.0)*mu_;

    // The thermal stress needs the true plane stress bulk modulus: the
    // modified K above would overstate it by (1 + 2*nu)/(1 + nu)
    thermalK_ = planeStress ? E_/(3.0*(1.0 - nu_)) : K_;

    // The derived parameter k = (1 + sin(varPhi))/(1 - sin(varPhi)) tends to 1
    // as varPhi tends to zero, and the apex stress 2*c*sqrt(k)/(k - 1) then
    // tends to infinity: the apex of the Mohr-Coulomb surface moves to
    // infinity. That limiting, Tresca-like case is not implemented, so it is
    // refused here rather than dividing by zero below, as the legacy law did
    const scalar smallFrictionAngle = 1e-3;

    if (mag(varPhi_.value()) < smallFrictionAngle)
    {
        FatalIOErrorInFunction(dict)
            << "The 'frictionAngle' is " << varPhi_.value() << " degrees, "
            << "which is at or near zero." << nl
            << "As the friction angle tends to zero, the apex of the "
            << "Mohr-Coulomb surface moves to infinity and the law's derived "
            << "parameters become singular." << nl
            << "Give a 'frictionAngle' of at least " << smallFrictionAngle
            << " degrees in magnitude or, for a pressure-independent law, use "
            << "linearElasticMisesPlastic."
            << exit(FatalIOError);
    }

#ifdef OPENFOAM_NOT_EXTEND
    const scalar piBy180 = constant::mathematical::pi/180.0;
#else
    const scalar piBy180 = mathematicalConstant::pi/180.0;
#endif

    k_ =
    (
        (1 + sin(varPhi_*piBy180))/(1 - sin(varPhi_*piBy180))
    ).value();

    m_ =
    (
        (1 + sin(varPsi_*piBy180))/(1 - sin(varPsi_*piBy180))
    ).value();

    a_ = vector(k_, 0, -1);
    b_ = vector(m_, 0, -1);

    C_ = symmTensor
    (
        (K_ + (4.0/3.0)*mu_).value(),
        (K_ - (2.0/3.0)*mu_).value(),
        (K_ - (2.0/3.0)*mu_).value(),
        (K_ + (4.0/3.0)*mu_).value(),
        (K_ - (2.0/3.0)*mu_).value(),
        (K_ + (4.0/3.0)*mu_).value()
    );

    invC_ = inv(C_);
    rp_ = (C_ & b_)/(b_ & (C_ & a_));
    r_lf1_ = vector(1, 1, k_);
    r_lf2_ = vector(1, k_, k_);
    r_lg1_ = vector(1, 1, m_);
    r_lg2_ = vector(1, m_, m_);
    sigma_a_ = (2.0*c_*Foam::sqrt(k_)/(k_ - 1.0)).value()*vector::one;

    Info<< "    Mohr-Coulomb: frictionAngle " << varPhi_.value()
        << ", dilationAngle " << varPsi_.value()
        << ", cohesion " << c_.value() << endl;
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::linearElasticMohrCoulombPlasticMechanicalConstitutiveLaw::
declareState
(
    mechanicalConstitutiveLawStateSpec& spec
) const
{
    // The stress carried as a variation from the initial stress. The trial
    // stress is built on its previous value, so it is history
    spec.addSymmTensor
    (
        "deltaSigma",
        mechanicalConstitutiveLawStateSpec::stateRole::persistent,
        symmTensor::zero
    );

    // Whether the point is yielding. A diagnostic, but carried so that it
    // survives a step like the rest of the history
    spec.addScalar
    (
        "activeYield",
        mechanicalConstitutiveLawStateSpec::stateRole::persistent,
        0.0
    );

    // The initial stress, as for linearElastic
    spec.addSymmTensor
    (
        "sigma0",
        mechanicalConstitutiveLawStateSpec::stateRole::prescribed,
        symmTensor::zero
    );
}


void Foam::linearElasticMohrCoulombPlasticMechanicalConstitutiveLaw::evaluate
(
    const smallStrainMechanicalConstitutiveLawKinematics& kin,
    const mechanicalConstitutiveLawInputs& inputs,
    mechanicalConstitutiveLawState& state,
    mechanicalConstitutiveLawResponse& response
) const
{
    UIndirectList<symmTensor>& sigma = response.stress();

    const UIndirectList<tensor>& gradD = kin.gradD();
    const UIndirectList<tensor>& gradD0 = kin.gradD0();

    // The previous step's stress variation, which the trial stress is built
    // on, and this step's, which is written here
    const Field<symmTensor>& deltaSigma0 =
        state.getSymmTensorField0("deltaSigma");
    Field<symmTensor>& deltaSigma = state.symmTensorField("deltaSigma");

    Field<scalar>& activeYield = state.scalarField("activeYield");

    // Read at old time, as a prescribed field always is: see
    // mechanicalConstitutiveLawStateSpec
    const Field<symmTensor>& sigma0 = state.getSymmTensorField0("sigma0");

    const scalar muVal = mu_.value();
    const scalar lambdaVal = lambda_.value();

    forAll(sigma, i)
    {
        // Strain increment over the step
        const symmTensor DEpsilon(symm(gradD[i]) - symm(gradD0[i]));

        // Trial elastic stress, from Hooke's law
        const symmTensor DSigmaTrial
        (
            2.0*muVal*DEpsilon + lambdaVal*I*tr(DEpsilon)
        );

        // The trial stress is built on the previous step's variation, not on
        // whatever the caller's storage held. That is what lets this law sit
        // under poroMechanicalLaw, where the incoming stress is effective and
        // the pore pressure is subtracted afterwards
        sigma[i] = deltaSigma0[i] + DSigmaTrial + sigma0[i];

        calculateStress(sigma[i], activeYield[i]);

        deltaSigma[i] = sigma[i] - sigma0[i];
    }

    // Scalar tangent, if asked for. The deviatoric one is the Laplacian
    // surrogate for div(dev(sigma)), as for linearElastic
    fillScalarTangent(response, 2.0*muVal + lambdaVal, (4.0/3.0)*muVal);

    // No analytical fourth-order tangent has been derived for this law
    fourthOrderByFiniteDifferenceOnly(kin, inputs, state, response);
}


// ************************************************************************* //
