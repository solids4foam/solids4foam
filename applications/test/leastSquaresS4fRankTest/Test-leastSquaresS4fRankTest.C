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
    Test-leastSquaresS4fRankTest

Description
    Checks the rank test leastSquaresS4fVectors::illConditioned, which
    decides whether a cell's face stencil is replaced by the wider
    point-cell stencil.

    The normal matrix dd = sum (1 - w)|Sf|/|d|^2 d d^T is built, as in
    leastSquaresS4fVectors, for a hex cell of a uniform Cartesian mesh of
    spacing h under many rotations, for h from 1e-6 to 1e3:
    - a wall cell beside a traction patch: five neighbours, eigenvalues
      h^2*(0.5, 1, 1), full rank, which must not be flagged and whose
      eigenvalue ratio must be 0.5;
    - a cell with only its four in-plane neighbours: eigenvalues
      h^2*(0, 1, 1), rank-deficient, which must be flagged;
    - the same in-plane cell on a 2-D mesh whose empty direction is the
      normal of the plane, which must not be flagged.
    It also checks a tensor with a repeated eigenvalue,
    (19/3, -1/30, -1/30, 19/3, 1/30, 19/3), with eigenvalues (6.3, 6.3, 6.4).

    eigenValues(symmTensor) gets these wrong, in a way that depends on the
    variant (solids4foam issue #863):
    - OpenFOAM.com misses the rank-deficient cells for h <= 1e-2, where it
      treats the tensor as diagonal, and flags about half of the full-rank
      cells for h >= 0.1, where the repeated eigenvalue gives a complex root;
    - OpenFOAM.org sets a complex root to zero, so it flags about half of the
      full-rank cells at every h, and stops with a fatal error for some
      stencils;
    - foam-extend flags almost every full-rank cell for h <= 1e-3, and about
      half of them for h >= 0.1.

    The application returns a non-zero exit code if any check fails.

\*---------------------------------------------------------------------------*/

#include "leastSquaresS4fVectors.H"
#include "symmTensor.H"
#include "tensor.H"
#include "IOstreams.H"
#include <cmath>

using namespace Foam;

// * * * * * * * * * * * * * * * * Functions * * * * * * * * * * * * * * * * //

// The fractional part of x
static scalar frac(const scalar x)
{
    return x - std::floor(x);
}


// The rotation by angle omega about the unit vector a (Rodrigues' formula)
static tensor rotation(const vector& a, const scalar omega)
{
    const scalar c = std::cos(omega);
    const scalar s = std::sin(omega);

    return tensor
    (
        c + (1 - c)*a.x()*a.x(),
        (1 - c)*a.x()*a.y() - s*a.z(),
        (1 - c)*a.x()*a.z() + s*a.y(),
        (1 - c)*a.y()*a.x() + s*a.z(),
        c + (1 - c)*a.y()*a.y(),
        (1 - c)*a.y()*a.z() - s*a.x(),
        (1 - c)*a.z()*a.x() - s*a.y(),
        (1 - c)*a.z()*a.y() + s*a.x(),
        c + (1 - c)*a.z()*a.z()
    );
}


// The normal matrix of the stencil, in the form used by
// leastSquaresS4fVectors, with weight w = 0.5 and |Sf| = h^2
static void addStencilVector
(
    const vector& d,
    const scalar h,
    symmTensor& dd
)
{
    dd += (0.5*h*h/magSqr(d))*sqr(d);
}


// * * * * * * * * * * * * * * * * * * Main * * * * * * * * * * * * * * * * //

int main()
{
    label nFailed = 0;
    scalar lambdaMin = 0;

    // The tolerance on the eigenvalues returned by the test, relative to the
    // largest. The trigonometric eigenvalues lose about half the digits near
    // a repeated eigenvalue, where acos is evaluated close to 1, so this is
    // far looser than the rounding error. The rank decision itself is
    // checked exactly
    const scalar eigenTol = 1e-6;
    scalar lambdaMax = 0;

    // A tensor with a repeated eigenvalue
    {
        const scalar a = 19.0/3.0;
        const scalar b = 1.0/30.0;
        const symmTensor G(a, -b, -b, a, b, a);

        const bool flagged =
            leastSquaresS4fVectors::illConditioned
            (
                G, symmTensor::zero, lambdaMin, lambdaMax
            );

        const bool pass =
            !flagged
         && mag(lambdaMin - 6.3) < eigenTol*6.4
         && mag(lambdaMax - 6.4) < eigenTol*6.4;

        Info<< (pass ? "PASS" : "FAIL")
            << ": repeated eigenvalue: lambdaMin = " << lambdaMin
            << ", lambdaMax = " << lambdaMax << " (exact: 6.3, 6.4)" << endl;

        if (!pass)
        {
            ++nFailed;
        }
    }

    const scalar pi = std::acos(-1.0);
    const label nRotations = 2000;
    const scalar hs[] = {1e-6, 1e-3, 1e-2, 0.1, 1, 1e3};

    // The empty direction of a 2-D mesh, normal to the in-plane stencil
    symmTensor emptyZ(symmTensor::zero);
    emptyZ.zz() = 1;

    for (const scalar h : hs)
    {
        const vector dirs[5] =
        {
            vector(h, 0, 0),
            vector(-h, 0, 0),
            vector(0, h, 0),
            vector(0, -h, 0),
            vector(0, 0, h)
        };

        label nFullRankFlagged = 0;
        label nWrongRatio = 0;
        scalar maxRatioError = 0;
        label nRankDeficientMissed = 0;
        label nEmptyFlagged = 0;

        for (label i = 0; i < nRotations; ++i)
        {
            // Rotations from a deterministic low-discrepancy sequence, so
            // the result does not depend on the random number generator of
            // each OpenFOAM variant
            const scalar s1 = frac(0.5 + i*0.7548776662466927);
            const scalar s2 = frac(0.5 + i*0.5698402909980532);
            const scalar s3 = frac(0.5 + i*0.6180339887498949);

            const scalar cosTheta = 2*s1 - 1;
            const scalar sinTheta = std::sqrt(max(1 - sqr(cosTheta), 0.0));
            const scalar phi = 2*pi*s2;
            const vector axis
            (
                sinTheta*std::cos(phi),
                sinTheta*std::sin(phi),
                cosTheta
            );
            const tensor R(rotation(axis, pi*s3));

            symmTensor ddWall(symmTensor::zero);
            symmTensor ddPlanar(symmTensor::zero);
            for (label k = 0; k < 5; ++k)
            {
                const vector d(R & dirs[k]);
                addStencilVector(d, h, ddWall);
                if (k < 4)
                {
                    addStencilVector(d, h, ddPlanar);
                }
            }

            if
            (
                leastSquaresS4fVectors::illConditioned
                (
                    ddWall, symmTensor::zero, lambdaMin, lambdaMax
                )
            )
            {
                ++nFullRankFlagged;
            }
            else
            {
                const scalar ratioError = mag(lambdaMin/lambdaMax - 0.5);
                maxRatioError = max(maxRatioError, ratioError);

                if (ratioError > eigenTol)
                {
                    ++nWrongRatio;
                }
            }

            if
            (
                !leastSquaresS4fVectors::illConditioned
                (
                    ddPlanar, symmTensor::zero, lambdaMin, lambdaMax
                )
            )
            {
                ++nRankDeficientMissed;
            }

            // The unrotated in-plane stencil of a 2-D mesh
            if (i == 0)
            {
                symmTensor dd2D(symmTensor::zero);
                for (label k = 0; k < 4; ++k)
                {
                    addStencilVector(dirs[k], h, dd2D);
                }

                if
                (
                    leastSquaresS4fVectors::illConditioned
                    (
                        dd2D, emptyZ, lambdaMin, lambdaMax
                    )
                )
                {
                    ++nEmptyFlagged;
                }
            }
        }

        const bool pass =
            nFullRankFlagged == 0
         && nWrongRatio == 0
         && nRankDeficientMissed == 0
         && nEmptyFlagged == 0;

        Info<< (pass ? "PASS" : "FAIL") << ": h = " << h << ", "
            << nRotations << " rotations: full-rank flagged "
            << nFullRankFlagged << ", wrong eigenvalue ratio " << nWrongRatio
            << " (largest error " << maxRatioError << ")"
            << ", rank-deficient not flagged " << nRankDeficientMissed
            << ", 2-D cell flagged " << nEmptyFlagged << endl;

        if (!pass)
        {
            ++nFailed;
        }
    }

    if (nFailed)
    {
        Info<< nl << "FAILED: " << nFailed << " checks" << endl;
        return 1;
    }

    Info<< nl << "All checks passed" << endl;
    return 0;
}


// ************************************************************************* //
