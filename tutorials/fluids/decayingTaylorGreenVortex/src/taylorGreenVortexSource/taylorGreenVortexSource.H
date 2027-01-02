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

Class
    Foam::fv::taylorGreenVortexSource

Description
    Body force per unit mass of the steady forced Taylor-Green problems,
    applied to the momentum equation of newtonIcoFluid,

        f = 2 pi^2 nu A u0 + grad p0,

    where u0 = [sin(pi x) cos(pi y), -cos(pi x) sin(pi y)] and
    p0 = (1/4) [cos(2pi x) + cos(2pi y)] are the initial Taylor-Green velocity
    and pressure, A = e^{-2pi^2 nu t} and t is the current time. With
    convection off and a steady time scheme, the exact solution of the forced
    Stokes problem solved at time t is the Taylor-Green velocity at that time,
    A u0, which the walls impose, and the pressure p0.

    With convection on, the source also balances the convection of that
    velocity, A^2 (u0 & grad) u0, so that the exact solution of the
    Navier-Stokes problem is the same. For the Taylor-Green velocity the
    convection is a gradient, (u0 & grad) u0 = -grad p0, so a convection error
    that is a gradient, such as a wrongly scaled term, changes only the
    pressure.

    The cell values of the source are its exact cell averages, as a high-order
    (k-exact) residual needs, computed whenever the time changes with a cell
    quadrature exact for polynomials of degree 6. The source is explicit, so
    the residual takes it at any order. OpenFOAM.com only.

Usage
    Example in constant/fvOptions:
    \verbatim
    taylorGreenVortexSource
    {
        type            taylorGreenVortexSource;
        libs            ("libtaylorGreenVortexSource.so");
        fields          (U);

        // Also balance the convection (default no)
        convection      no;
    }
    \endverbatim

    The kinematic viscosity nu is read from constant/transportProperties.

Author
    Amirhossein Taran, UCD.

SourceFiles
    taylorGreenVortexSource.C

\*---------------------------------------------------------------------------*/

#ifndef taylorGreenVortexSource_H
#define taylorGreenVortexSource_H

#ifdef OPENFOAM_COM

#include "fvOption.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace fv
{

/*---------------------------------------------------------------------------*\
                   Class taylorGreenVortexSource Declaration
\*---------------------------------------------------------------------------*/

class taylorGreenVortexSource
:
    public fv::option
{
    // Private Data

        //- Also balance the convection of the exact velocity
        bool convection_;

        //- Kinematic viscosity
        scalar nu_;

        //- Cell averages of the body force per unit mass
        volVectorField::Internal source_;

        //- Time at which the source was last computed
        scalar sourceTime_;


    // Private Member Functions

        //- Compute the cell averages of the source at the current time,
        //  if the time has changed
        void updateSource();


public:

    //- Runtime type information
    TypeName("taylorGreenVortexSource");


    // Constructors

        //- Construct from explicit source name and mesh
        taylorGreenVortexSource
        (
            const word& sourceName,
            const word& modelType,
            const dictionary& dict,
            const fvMesh& mesh
        );

        //- No copy construct
        taylorGreenVortexSource(const taylorGreenVortexSource&) = delete;

        //- No copy assignment
        void operator=(const taylorGreenVortexSource&) = delete;


    //- Destructor
    virtual ~taylorGreenVortexSource() = default;


    // Member Functions

        //- Add the explicit source to the momentum equation
        virtual void addSup(fvMatrix<vector>& eqn, const label fieldi);

        //- Read source dictionary
        virtual bool read(const dictionary& dict);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

#endif

// ************************************************************************* //
