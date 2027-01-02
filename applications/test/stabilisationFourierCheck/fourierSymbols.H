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

#ifndef fourierSymbols_H
#define fourierSymbols_H

#include "dictionary.H"
#include "vector.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

//- Analytical eigenvalue (Fourier symbol) of a stabilisation model for the
//  mode theta on a uniform Cartesian mesh of spacings h. It is written from
//  the mathematical operators, independently of the model implementations,
//  so that it can verify them.
inline scalar expectedEigenvalue
(
    const dictionary& modelDict,
    const vector& theta,
    const vector& h
)
{
    const word type(modelDict.lookup("type"));
    const scalar s = type == "laplacian"
      ? modelDict.lookupOrDefault<scalar>("scaleFactor", 1.0)
      : readScalar(modelDict.lookup("scaleFactor"));

    vector q;
    for (direction d = 0; d < 3; ++d)
    {
        q[d] = sqr(Foam::sin(theta[d]/2));
    }

    if (type == "diffStencilLaplacian" || type == "RhieChow")
    {
        scalar split = 0;
        for (direction d = 0; d < 3; ++d)
        {
            split += sqr(q[d])/sqr(h[d]);
        }
        return -4*s*split;
    }

    label m = 0;
    if (type == "JamesonSchmidtTurkel")
    {
        m = 1;
    }
    else if (type == "generalisedEvenOrderLaplacian")
    {
        m = readLabel(modelDict.lookup("laplacianPower"));
        if (m < 0)
        {
            FatalErrorInFunction
                << "Negative laplacianPower"
                << exit(FatalError);
        }
    }
    else if (type != "laplacian")
    {
        FatalErrorInFunction
            << "Unsupported symbol: " << type
            << exit(FatalError);
    }

    // m = 0 carries the face |d|^2 = h^2 factor, which cancels the 1/h^2 of
    // the Laplacian symbol
    if (m == 0)
    {
        return -4*s*(q.x() + q.y() + q.z());
    }

    // A is the symbol magnitude of the Laplacian; B that of the outer
    // Laplacian with its face scaling h_d^(2m)
    scalar A = 0;
    scalar B = 0;
    for (direction d = 0; d < 3; ++d)
    {
        A += 4*q[d]/sqr(h[d]);
        B += 4*q[d]*Foam::pow(h[d], scalar(2*m - 2));
    }
    return -s*Foam::pow(A, scalar(m))*B;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

#endif

// ************************************************************************* //
