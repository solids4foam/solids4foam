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

#include "taylorGreenVortexSource.H"

#ifdef OPENFOAM_COM

#include "fvMatrices.H"
#include "fvMeshQuadrature.H"
#include "compatibilityFunctions.H"
#include "mathematicalConstants.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //

namespace Foam
{
namespace fv
{
    defineTypeNameAndDebug(taylorGreenVortexSource, 0);

    addToRunTimeSelectionTable
    (
        option,
        taylorGreenVortexSource,
        dictionary
    );
}
}


namespace
{

using namespace Foam;

const scalar pi = constant::mathematical::pi;


// Initial Taylor-Green velocity
vector exactU(const point& c)
{
    return vector
    (
        Foam::sin(pi*c.x())*Foam::cos(pi*c.y()),
      - Foam::cos(pi*c.x())*Foam::sin(pi*c.y()),
        0
    );
}


// Gradient of exactU, with (gradU)_ij = d u_j / d x_i
tensor exactGradU(const point& c)
{
    const scalar sx = Foam::sin(pi*c.x());
    const scalar cx = Foam::cos(pi*c.x());
    const scalar sy = Foam::sin(pi*c.y());
    const scalar cy = Foam::cos(pi*c.y());

    return pi*tensor
    (
        cx*cy, sx*sy, 0,
       -sx*sy, -cx*cy, 0,
        0, 0, 0
    );
}


// Gradient of the initial Taylor-Green pressure
vector exactGradP(const point& c)
{
    return -0.5*pi*vector
    (
        Foam::sin(2*pi*c.x()),
        Foam::sin(2*pi*c.y()),
        0
    );
}

} // End anonymous namespace


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::fv::taylorGreenVortexSource::updateSource()
{
    // The source depends only on the time. A retried time step keeps its
    // time index but not its time, so the time is the key
    const scalar t = mesh_.time().value();

    if (t == sourceTime_)
    {
        return;
    }

    sourceTime_ = t;

    const scalar A = Foam::exp(-2.0*sqr(pi)*nu_*t);

    // The cell quadrature is exact for polynomials of degree 6, so its error
    // is far below the discretisation errors of interest
    const fvMeshQuadrature quad(mesh_, 6, 6);
    auto& cellQuadPoints = compactListListCRef(quad.cellQuadPoints());
    auto& cellQuadWeights = compactListListCRef(quad.cellQuadWeights());
    const scalarField& V = mesh_.V();

    forAll(source_, cellI)
    {
        vector integral = Zero;

        forAll(cellQuadPoints[cellI], qI)
        {
            const point& x = cellQuadPoints[cellI][qI];

            // Viscous term and pressure gradient
            vector f = 2*sqr(pi)*nu_*A*exactU(x) + exactGradP(x);

            // Convection of the velocity A*u0
            if (convection_)
            {
                f += sqr(A)*(exactU(x) & exactGradU(x));
            }

            integral += cellQuadWeights[cellI][qI]*f;
        }

        source_[cellI] = integral/V[cellI];
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::fv::taylorGreenVortexSource::taylorGreenVortexSource
(
    const word& sourceName,
    const word& modelType,
    const dictionary& dict,
    const fvMesh& mesh
)
:
    fv::option(sourceName, modelType, dict, mesh),
    convection_(coeffs_.getOrDefault<bool>("convection", false)),
    nu_(0),
    source_
    (
        IOobject
        (
            sourceName + ":source",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        mesh,
        dimensionedVector(dimVelocity/dimTime, Zero)
    ),
    sourceTime_(-GREAT)
{
    coeffs_.readEntry("fields", fieldNames_);

    if (fieldNames_.size() != 1)
    {
        FatalErrorInFunction
            << "settings are:" << fieldNames_ << exit(FatalError);
    }

    fv::option::resetApplied();

    // The viscosity of the exact solution, read without registering the
    // dictionary, which the fluid model may have registered already
    const IOdictionary transportProperties
    (
        IOobject
        (
            "transportProperties",
            mesh.time().constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );

    nu_ = dimensionedScalar("nu", dimViscosity, transportProperties).value();

    Info<< "    taylorGreenVortexSource: nu = " << nu_
        << ", convection " << (convection_ ? "on" : "off") << endl;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::fv::taylorGreenVortexSource::addSup
(
    fvMatrix<vector>& eqn,
    const label fieldi
)
{
    updateSource();

    eqn += source_;
}


bool Foam::fv::taylorGreenVortexSource::read(const dictionary& dict)
{
    if (fv::option::read(dict))
    {
        convection_ = coeffs_.getOrDefault<bool>("convection", false);
        sourceTime_ = -GREAT;

        return true;
    }

    return false;
}

#endif

// ************************************************************************* //
