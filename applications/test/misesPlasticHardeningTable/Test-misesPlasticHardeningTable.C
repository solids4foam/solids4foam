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

Application
    Test-misesPlasticHardeningTable

Description
    Material-point checks of the return mapping of linearElasticMisesPlastic
    and neoHookeanElasticMisesPlastic with a hardening table of two points,
    within the table and past its ends.

    Each law is driven directly, at one point, in isochoric uniaxial
    extension. After a step from the equivalent plastic strain r0 to r, the
    equivalent stress q must satisfy

        q = qTrial - 3 mu (r - r0) = sigmaY(r)

    where sigmaY is the table with outOfBounds applied, evaluated here. For
    the neo-Hookean law q is a Kirchhoff stress, sigmaY is multiplied by J,
    and mu by a third of the trace of the trial elastic left Cauchy-Green
    tensor.

Author
    Philip Cardiff, UCD.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "mechanicalConstitutiveLaw.H"
#include "mechanicalConstitutiveLawTangentRequest.H"
#include "mat66.H"
#include "IStringStream.H"
#include "OStringStream.H"

using namespace Foam;

// * * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * * //

namespace
{

label nPass = 0;
label nFail = 0;

const scalar E = 200e9;
const scalar nu = 0.3;
const scalar mu = E/(2*(1 + nu));
const scalar K = E/(3*(1 - 2*nu));

// The slope of both tables
const scalar H = 10e9;


void check
(
    const bool ok,
    const word& law,
    const string& what,
    const scalar value,
    const scalar tol
)
{
    if (ok)
    {
        ++nPass;
        Info<< "PASS: " << law << ": " << what.c_str() << " (" << value
            << " vs " << tol << ")" << endl;
    }
    else
    {
        ++nFail;
        Info<< "FAIL: " << law << ": " << what.c_str() << " (" << value
            << " vs " << tol << ")" << endl;
    }
}


dictionary lawDict(const word& type, const word& table, const word& bounds)
{
    IStringStream is
    (
        "type " + type + "; "
        "rho rho [1 -3 0 0 0 0 0] 7800; "
        "E E [1 -1 -2 0 0 0 0] 200e9; "
        "nu nu [0 0 0 0 0 0 0] 0.3; "
        "file \"$FOAM_CASE/constant/" + table + "\"; "
        "outOfBounds " + bounds + ";"
    );

    return dictionary(is);
}


scalar equivalentStress(const symmTensor& sigma)
{
    return Foam::sqrt(1.5)*mag(dev(sigma));
}


//- The displacement gradient of a unit engineering strain in Voigt component
//  i, in OpenFOAM's symmTensor order: XX, XY, XZ, YY, YZ, ZZ
tensor unitStrain(const label i)
{
    tensor g(tensor::zero);

    switch (i)
    {
        case symmTensor::XX: g.xx() = 1; break;
        case symmTensor::YY: g.yy() = 1; break;
        case symmTensor::ZZ: g.zz() = 1; break;
        case symmTensor::XY: g.xy() = 0.5; g.yx() = 0.5; break;
        case symmTensor::YZ: g.yz() = 0.5; g.zy() = 0.5; break;
        case symmTensor::XZ: g.xz() = 0.5; g.zx() = 0.5; break;
    }

    return g;
}


/*---------------------------------------------------------------------------*\
                        Class plasticDriver Declaration
\*---------------------------------------------------------------------------*/

//- A plastic law at one point, driven directly so that its state can be read
class plasticDriver
{
    autoPtr<mechanicalConstitutiveLaw> lawPtr_;
    const bool finiteStrain_;
    mechanicalConstitutiveLawState state_;

    //- The displacement gradient of the last step and of the one before
    tensor gradD_;
    tensor gradD0_;

    //- The equivalent stress, the trial equivalent stress and the shear
    //  modulus of the return of the last step
    scalar q_;
    scalar qTrial_;
    scalar muBar_;

public:

    plasticDriver(const word& type, const word& table, const word& bounds)
    :
        lawPtr_(mechanicalConstitutiveLaw::New(lawDict(type, table, bounds))),
        finiteStrain_(type == "neoHookeanElasticMisesPlastic"),
        state_(1),
        gradD_(tensor::zero),
        gradD0_(tensor::zero),
        q_(0),
        qTrial_(0),
        muBar_(mu)
    {
        // The declared defaults, at both times, as the manager applies them
        mechanicalConstitutiveLawStateSpec spec;
        lawPtr_->declareState(spec);

        forAll(spec.entries(), i)
        {
            const mechanicalConstitutiveLawStateSpec::entry& e =
                spec.entries()[i];

            if (e.typeName == pTraits<scalar>::typeName)
            {
                state_.scalarField(e.name) = e.scalarDefault;
                state_.scalarField0(e.name) = e.scalarDefault;
            }
            else
            {
                state_.symmTensorField(e.name) = e.symmTensorDefault;
                state_.symmTensorField0(e.name) = e.symmTensorDefault;
            }
        }
    }

    //- The Cauchy stress at the end of the current step, at gradD, with a
    //  tangent if storage is given
    symmTensor evaluate
    (
        const tensor& gradD,
        scalar* scalarTangentPtr = nullptr,
        mat66* fourthOrderPtr = nullptr
    )
    {
        const labelList pts(1, label(0));

        symmTensorField sigma(1, symmTensor::zero);
        UIndirectList<symmTensor> sigmaView(sigma, pts);

        List<scalar> scalarTangent(1, 0.0);
        UIndirectList<scalar> scalarView(scalarTangent, pts);

        List<mat66> fourthOrder(1);
        UIndirectList<mat66> fourthOrderView(fourthOrder, pts);

        autoPtr<mechanicalConstitutiveLawResponse> responsePtr;

        if (scalarTangentPtr)
        {
            responsePtr.reset
            (
                new mechanicalConstitutiveLawResponse
                (
                    sigmaView, scalarView, tangentRequest::scalar
                )
            );
        }
        else if (fourthOrderPtr)
        {
            responsePtr.reset
            (
                new mechanicalConstitutiveLawResponse
                (
                    sigmaView,
                    fourthOrderView,
                    tangentRequest::fourthOrderFiniteDifference
                )
            );
        }
        else
        {
            responsePtr.reset(new mechanicalConstitutiveLawResponse(sigmaView));
        }

        const mechanicalConstitutiveLawInputs inputs(1.0, 0.0);

        if (finiteStrain_)
        {
            const List<tensor> F(1, I + gradD);
            const List<tensor> F0(1, I + gradD0_);
            const List<tensor> Finv(1, inv(F[0]));
            const List<tensor> Finv0(1, inv(F0[0]));
            const List<scalar> J(1, det(F[0]));
            const List<scalar> J0(1, det(F0[0]));

            const UIndirectList<tensor> FView(F, pts);
            const UIndirectList<tensor> F0View(F0, pts);
            const UIndirectList<tensor> FinvView(Finv, pts);
            const UIndirectList<tensor> Finv0View(Finv0, pts);
            const UIndirectList<scalar> JView(J, pts);
            const UIndirectList<scalar> J0View(J0, pts);

            const finiteStrainMechanicalConstitutiveLawKinematics kin
            (
                FView, F0View, FinvView, Finv0View, JView, J0View
            );

            // As the manager supplies it
            inputs.setConvergenceScale
            (
                lawPtr_->localConvergenceScale(kin, state_)
            );

            lawPtr_->evaluate(kin, inputs, state_, responsePtr());
        }
        else
        {
            const List<tensor> g(1, gradD);
            const List<tensor> g0(1, gradD0_);
            const UIndirectList<tensor> gView(g, pts);
            const UIndirectList<tensor> g0View(g0, pts);

            const smallStrainMechanicalConstitutiveLawKinematics kin
            (
                gView, g0View
            );

            lawPtr_->evaluate(kin, inputs, state_, responsePtr());
        }

        if (scalarTangentPtr)
        {
            *scalarTangentPtr = scalarTangent[0];
        }

        if (fourthOrderPtr)
        {
            *fourthOrderPtr = fourthOrder[0];
        }

        return sigma[0];
    }

    //- Commit the last step and take one to an axial strain e, or a stretch
    //  1 + e, at the volume ratio J
    void step(const scalar e, const scalar J = 1)
    {
        state_.storeOldTime();
        gradD0_ = gradD_;

        if (finiteStrain_)
        {
            const scalar a = Foam::pow(J, 1.0/3.0)*(1 + e);
            const scalar b = Foam::pow(J, 1.0/3.0)/Foam::sqrt(1 + e);

            gradD_ = tensor(a, 0, 0, 0, b, 0, 0, 0, b) - I;

            // The trial elastic left Cauchy-Green tensor, isochoric
            const tensor F(I + gradD_);
            const tensor F0(I + gradD0_);
            const tensor relF(F & inv(F0));
            const tensor relFbar(relF/Foam::pow(det(relF), 1.0/3.0));
            const symmTensor bEbarTrial
            (
                symm
                (
                    relFbar & state_.getSymmTensorField0("bEbar")[0]
                  & relFbar.T()
                )
            );

            qTrial_ = Foam::sqrt(1.5)*mu*mag(dev(bEbarTrial));
            muBar_ = mu*tr(bEbarTrial)/3;
            q_ = J*equivalentStress(evaluate(gradD_));
        }
        else
        {
            gradD_ = tensor(e, 0, 0, 0, -0.5*e, 0, 0, 0, -0.5*e);
            qTrial_ =
                Foam::sqrt(1.5)*2*mu
               *mag
                (
                    dev
                    (
                        symm(gradD_) - state_.getSymmTensorField0("epsilonP")[0]
                    )
                );
            q_ = equivalentStress(evaluate(gradD_));
        }
    }

    const tensor& gradD() const
    {
        return gradD_;
    }

    //- The equivalent stress of the last step; a Kirchhoff stress for the
    //  finite-strain law
    scalar q() const
    {
        return q_;
    }

    scalar qTrial() const
    {
        return qTrial_;
    }

    scalar r() const
    {
        return state_.getScalarField("epsilonPEq")[0];
    }

    //- The largest relative error of the return of the last step, given the
    //  yield stress of the table at the returned plastic strain and the
    //  volume ratio
    scalar error(const scalar sigmaY, const scalar J = 1) const
    {
        const scalar r0 = state_.getScalarField0("epsilonPEq")[0];

        return
            max
            (
                mag(q_ - J*sigmaY)/(J*sigmaY),
                max
                (
                    mag(qTrial_ - 3*muBar_*(r() - r0) - q_)/q_,
                    mag(state_.getScalarField("sigmaY")[0] - sigmaY)/sigmaY
                )
            );
    }
};


//- The yield stress of constant/boundedHardening, clamped
scalar clampedYieldStress(const scalar r)
{
    return 400e6 + H*(min(max(r, 0.002), 0.01) - 0.002);
}

} // End anonymous namespace


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
#   include "setRootCase.H"
#   include "createTime.H"

    FatalError.throwExceptions();

    // Axial strains that end below the table, within it, and past its upper
    // end, twice
    const scalar strains[4] = {0.003, 0.008, 0.015, 0.025};

    wordList laws(2);
    laws[0] = "linearElasticMisesPlastic";
    laws[1] = "neoHookeanElasticMisesPlastic";

    wordList constantBounds(2);
    constantBounds[0] = "clamp";
    constantBounds[1] = "warn";

    forAll(laws, lawI)
    {
        const word& law = laws[lawI];

        Info<< nl << law << endl;

        // 1 and 2. A constant yield stress past the ends of the table
        forAll(constantBounds, boundsI)
        {
            const word& bounds = constantBounds[boundsI];

            plasticDriver stepped(law, "boundedHardening", bounds);

            scalar errStepped = 0;
            scalar errSingle = 0;
            scalarList r(4, 0.0);

            for (label i = 0; i < 4; ++i)
            {
                stepped.step(strains[i]);
                r[i] = stepped.r();

                errStepped =
                    max(errStepped, stepped.error(clampedYieldStress(r[i])));

                plasticDriver single(law, "boundedHardening", bounds);
                single.step(strains[i]);

                const scalar sigmaY = clampedYieldStress(single.r());
                errSingle = max(errSingle, single.error(sigmaY));
            }

            check
            (
                errStepped <= 1e-10
             && r[0] > 0 && r[0] < 0.002
             && r[1] > 0.002 && r[1] < 0.01
             && r[2] > 0.01,
                law,
                "outOfBounds " + bounds + ": steps below, within and past "
                "the table return to its yield stress",
                errStepped, 1e-10
            );

            check
            (
                errSingle <= 1e-10,
                law,
                "outOfBounds " + bounds + ": single steps from the virgin "
                "state return to the yield stress of the table",
                errSingle, 1e-10
            );
        }

        // 3. The table repeated
        {
            plasticDriver driver(law, "shortHardening", "repeat");

            scalar err = 0;

            for (label i = 2; i < 4; ++i)
            {
                driver.step(strains[i]);

                const scalar r = driver.r();
                const scalar sigmaY = 400e6 + H*(r - 0.01*::floor(r/0.01));

                err = max(err, driver.error(sigmaY));
            }

            check
            (
                err <= 1e-10 && driver.r() > 0.02,
                law,
                "outOfBounds repeat: steps past the end of the table return "
                "to the repeated yield stress",
                err, 1e-10
            );
        }

        // 4. Refused past the end of the table
        {
            plasticDriver driver(law, "shortHardening", "error");

            driver.step(strains[1]);

            bool threw = false;

            try
            {
                driver.step(strains[2]);
            }
            catch (const Foam::error&)
            {
                threw = true;
            }

            check
            (
                threw,
                law,
                "outOfBounds error: a step past the end of the table is "
                "refused, and one within it is not",
                threw, 1
            );
        }

        // 5a. The scalar tangent past the end of the table is the elastic one
        // with its deviatoric part scaled as the return scales the stress
        {
            plasticDriver driver(law, "boundedHardening", "clamp");
            driver.step(strains[1]);
            driver.step(strains[2]);

            scalar tangent = 0;
            driver.evaluate(driver.gradD(), &tangent);

            const scalar theta =
                clampedYieldStress(driver.r())/driver.qTrial();
            const scalar expected = theta*(4.0/3.0)*mu + K;
            const scalar err = mag(tangent - expected)/expected;

            check
            (
                err <= 1e-10,
                law,
                "past the end of the table the scalar tangent is that of the "
                "returned stress",
                err, 1e-10
            );
        }
    }

    // 4. A step that ends just short of the end of the table is not refused
    {
        const scalar r = 0.01 - 1e-8;

        plasticDriver driver(laws[0], "shortHardening", "error");
        driver.step(r + (400e6 + H*r)/(3*mu));

        const scalar err = driver.error(400e6 + H*r);

        check
        (
            err <= 1e-10,
            laws[0],
            "outOfBounds error: a step that ends just short of the end of "
            "the table is not refused",
            err, 1e-10
        );
    }

    // 5b. The consistent tangent of the small-strain law. With n the direction
    // of the trial deviatoric stress,
    //     C = K I I + 2 mu theta Idev - 2 mu thetaBar n n
    // where theta = q/qTrial and thetaBar = 1/(1 + H/(3 mu)) - (1 - theta),
    // with H the slope of the table at the returned plastic strain
    {
        plasticDriver driver(laws[0], "boundedHardening", "clamp");

        for (label i = 1; i < 3; ++i)
        {
            driver.step(strains[i]);

            const scalar slope = i == 1 ? H : 0;
            const scalar theta =
                clampedYieldStress(driver.r())/driver.qTrial();
            const scalar thetaBar = 1/(1 + slope/(3*mu)) - (1 - theta);

            // The path is coaxial, so the direction is that of the strain
            const symmTensor n
            (
                dev(symm(driver.gradD()))/mag(dev(symm(driver.gradD())))
            );

            mat66 C;
            driver.evaluate(driver.gradD(), nullptr, &C);

            scalar err = 0;

            for (label j = 0; j < 6; ++j)
            {
                const symmTensor e(symm(unitStrain(j)));
                const symmTensor column
                (
                    K*tr(e)*symmTensor(I)
                  + 2*mu*theta*dev(e)
                  - (2*mu*thetaBar*(n && e))*n
                );

                for (label k = 0; k < 6; ++k)
                {
                    err = max(err, mag(C(k, j) - column[k])/(K + 4*mu/3));
                }
            }

            check
            (
                err <= 1e-5,
                laws[0],
                string("the finite-difference tangent is the consistent one ")
              + (i == 1 ? "within the table" : "past its end"),
                err, 1e-5
            );
        }
    }

    // 6. The neo-Hookean law with a volume change, past the end of the table
    {
        const scalar J = 1.02;

        plasticDriver driver(laws[1], "boundedHardening", "clamp");

        scalar err = 0;

        for (label i = 2; i < 4; ++i)
        {
            driver.step(strains[i], J);
            err = max(err, driver.error(clampedYieldStress(driver.r()), J));
        }

        check
        (
            err <= 1e-10,
            laws[1],
            "with a volume change, steps past the end of the table return to "
            "its yield stress",
            err, 1e-10
        );
    }

    // 7. The neo-Hookean law with a volume change, within the table, where the
    // closed form is used: the yield stress and its slope are multiplied by J
    {
        const scalar volumeRatios[3] = {0.98, 1.003, 1.02};
        const scalar axialStrains[3] = {0.004, 0.006, 0.009};

        for (label ratioI = 0; ratioI < 3; ++ratioI)
        {
            const scalar J = volumeRatios[ratioI];

            plasticDriver driver(laws[1], "shortHardening", "clamp");
            plasticDriver newton(laws[1], "shortHardeningThreePoints", "clamp");

            scalar err = 0;
            scalar diff = 0;

            for (label i = 0; i < 3; ++i)
            {
                driver.step(axialStrains[i], J);
                newton.step(axialStrains[i], J);

                err = max(err, driver.error(400e6 + H*driver.r(), J));

                diff =
                    max
                    (
                        diff,
                        max
                        (
                            mag(driver.q() - newton.q())/newton.q(),
                            mag(driver.r() - newton.r())/newton.r()
                        )
                    );
            }

            OStringStream volumeRatio;
            volumeRatio << "at a volume ratio of " << J << ", ";

            check
            (
                err <= 1e-12 && driver.r() > 0.005 && driver.r() < 0.01,
                laws[1],
                volumeRatio.str()
              + "steps within the table return to its yield stress",
                err, 1e-12
            );

            check
            (
                diff <= 1e-10,
                laws[1],
                volumeRatio.str()
              + "the closed form for two points gives the return of the "
                "Newton loop for three points on the same line",
                diff, 1e-10
            );
        }
    }

    // 8. Tables that make a plain Newton iteration cycle or jump: three steeper
    // than the elastic response, clamped, and one repeated, whose yield
    // stress drops at each end. Single steps from the virgin state, at strains
    // that end across each table
    {
        wordList steepTables(3);
        steepTables[0] = "steepHardening";
        steepTables[1] = "narrowHardening";
        steepTables[2] = "mediumHardening";

        const scalar ends[3] = {0.01, 0.0022, 0.003};
        const scalar slopes[3] = {2000e9, 1000e9, 300e9};
        const label nSteps = 2000;

        forAll(laws, lawI)
        {
            forAll(steepTables, tableI)
            {
                const scalar end = ends[tableI];
                const scalar slope = slopes[tableI];

                // The elastic strains at the two yield stresses
                const scalar eStart = 400e6/(3*mu) + 1e-4;
                const scalar eEnd =
                    1.2*(end + (400e6 + slope*(end - 0.002))/(3*mu));

                // The Newton tolerance, relative to a strain measure of at
                // most mag(I), as an error in the yield stress
                const scalar tol =
                    1e-8*Foam::sqrt(3.0)*(3*mu + slope)/400e6;

                scalar err = 0;

                for (label i = 0; i <= nSteps; ++i)
                {
                    plasticDriver driver
                    (
                        laws[lawI], steepTables[tableI], "clamp"
                    );
                    driver.step(eStart + (eEnd - eStart)*i/nSteps);

                    const scalar r = min(max(driver.r(), 0.002), end);
                    err = max(err, driver.error(400e6 + slope*(r - 0.002)));
                }

                check
                (
                    err <= tol,
                    laws[lawI],
                    "single steps return to the yield stress of the steep "
                    "table " + steepTables[tableI],
                    err, tol
                );
            }

            scalar errRepeat = 0;

            for (label i = 1; i <= 100; ++i)
            {
                plasticDriver driver(laws[lawI], "shortHardening", "repeat");
                driver.step(0.0021 + 0.001*i);

                const scalar r = driver.r();
                errRepeat =
                    max
                    (
                        errRepeat,
                        driver.error(400e6 + H*(r - 0.01*::floor(r/0.01)))
                    );
            }

            check
            (
                errRepeat <= 1e-8,
                laws[lawI],
                "with a repeated table, single steps across its ends return "
                "to its yield stress",
                errRepeat, 1e-8
            );
        }
    }

    // 9. A step with no solution: a softening table, repeated, whose yield
    // stress jumps from 300 to 400 MPa at its end. The trial stress lies
    // between the two there, and the Newton loop warns
    forAll(laws, lawI)
    {
        plasticDriver driver(laws[lawI], "softeningTable", "repeat");
        driver.step(0.01 + 350e6/(3*mu));

        const scalar r = driver.r();

        check
        (
            mag(r - 0.01) <= 1e-4 && driver.q() > 290e6 && driver.q() < 410e6,
            laws[lawI],
            "a step with no solution, at the jump of a repeated softening "
            "table, stops at the jump",
            mag(r - 0.01), 1e-4
        );
    }

    Info<< nl << "Hardening table checks: " << nPass << " passed, " << nFail
        << " failed" << endl;

    return (nFail == 0 ? 0 : 1);
}


// ************************************************************************* //
