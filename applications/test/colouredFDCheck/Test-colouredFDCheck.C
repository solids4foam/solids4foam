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
    Test-colouredFDCheck

Description
    Checks the metric of the directional check of the coloured
    finite-difference Jacobian (colouredFiniteDifferenceJacobian), which
    decides whether a finite-difference block is accepted: the relative error
    nErr/nRef from nErr = |J v - D_h R v| and nRef = |D_h R v|, and the test
    against the tolerance.

    A check that cannot be evaluated must fail: a zero reference (a residual
    that does not change along v), a NaN or infinite norm, or a quotient that
    overflows. These cases come from a broken residual, which a test case
    cannot produce on purpose, so the two functions the solver calls are
    checked here directly, on the norms.

Author
    Sairam Pamulaparthi Venkata, UCD.

\*---------------------------------------------------------------------------*/

#include "colouredFiniteDifferenceJacobian.H"
#include "IOstreams.H"
#include <cmath>
#include <limits>

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
#ifndef USE_PETSC
    Info<< "SKIP: Test-colouredFDCheck needs PETSc" << endl;
    return 0;
#else
    const scalar nan = std::numeric_limits<scalar>::quiet_NaN();
    const scalar inf = std::numeric_limits<scalar>::infinity();
    const scalar tol = 1e-4;

    struct testCase
    {
        const char* name;
        scalar nErr;
        scalar nRef;
        bool expectPass;
        scalar expectErr;   // < 0: expect GREAT
    };

    const testCase cases[] =
    {
        {"finite, error below tolerance", 1e-9, 1.0, true, 1e-9},
        {"finite, error at tolerance", 1e-4, 1.0, true, 1e-4},
        {"finite, error above tolerance", 1e-2, 1.0, false, 1e-2},
        {"zero reference, zero error", 0.0, 0.0, false, -1},
        {"zero reference, nonzero error", 1.0, 0.0, false, -1},
        {"negative reference", 1e-9, -1.0, false, -1},
        {"NaN reference", 1e-9, nan, false, -1},
        {"NaN error", nan, 1.0, false, -1},
        {"NaN reference and error", nan, nan, false, -1},
        {"infinite reference", 1e-9, inf, false, -1},
        {"infinite error", inf, 1.0, false, -1},
        {"overflowing quotient", 1e300, 1e-300, false, -1}
    };

    label nPassed = 0;
    label nFailed = 0;

    for (const testCase& c : cases)
    {
        const scalar relErr =
            colouredFiniteDifferenceJacobian::directionalCheckError
            (
                c.nErr, c.nRef
            );
        const bool passes =
            colouredFiniteDifferenceJacobian::directionalCheckPasses
            (
                relErr, tol
            );

        const bool errOk =
            std::isfinite(relErr)
         && (
                c.expectErr < 0
              ? relErr == GREAT
              : mag(relErr - c.expectErr) <= 1e-12*c.expectErr
            );

        if (passes == c.expectPass && errOk)
        {
            ++nPassed;
            Info<< "PASS: " << c.name << ": error " << relErr
                << (passes ? ", accepted" : ", rejected") << endl;
        }
        else
        {
            ++nFailed;
            Info<< "FAIL: " << c.name << ": error " << relErr
                << (passes ? ", accepted" : ", rejected") << " (expected "
                << (c.expectPass ? "accepted" : "rejected") << ")" << endl;
        }
    }

    // The test itself: a NaN must not pass, whatever produced it
    if (colouredFiniteDifferenceJacobian::directionalCheckPasses(nan, tol))
    {
        ++nFailed;
        Info<< "FAIL: a NaN error passes the tolerance test" << endl;
    }
    else
    {
        ++nPassed;
        Info<< "PASS: a NaN error does not pass the tolerance test" << endl;
    }

    Info<< "Directional check metric: " << nPassed << " passed, " << nFailed
        << " failed" << endl;

    return nFailed ? 1 : 0;
#endif
}


// ************************************************************************* //
