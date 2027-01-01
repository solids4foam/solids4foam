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
    DugdaleSimpleCohesiveZoneLaw

Description
    Dugdale simple cohesive law.

SourceFiles
    DugdaleSimpleCohesiveZoneLaw.C

Based on
    applications/solvers/solidMechanics/deprecatedSolvers/materialModels/
        cohesiveLaws/Dugdale/DugdaleCohesiveLaw.H
    of foam-extend-3.1, whose header says:
        For copyright notice see file Copyright
    It is distributed under the GNU General Public License, version 3 or
    (at your option) any later version.
    It was modified for solids4foam.

\*---------------------------------------------------------------------------*/

#ifndef DugdaleSimpleCohesiveZoneLaw_H
#define DugdaleSimpleCohesiveZoneLaw_H

#include "simpleCohesiveZoneLaw.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                   Class DugdaleSimpleCohesiveZoneLaw Declaration
\*---------------------------------------------------------------------------*/

class DugdaleSimpleCohesiveZoneLaw
:
    public simpleCohesiveZoneLaw
{
private:

    // Private data

        //- Critical separation distance
        dimensionedScalar deltaC_;


public:

    //- Runtime type information
    TypeName("Dugdale");


    // Constructors

        //- Construct from components
        DugdaleSimpleCohesiveZoneLaw
        (
            const word& cohesiveLawName,
            const dictionary& dict
        );

        //- Construct as copy
        DugdaleSimpleCohesiveZoneLaw(const DugdaleSimpleCohesiveZoneLaw&);

        //- Construct and return a clone
        virtual autoPtr<simpleCohesiveZoneLaw> clone() const
        {
            return autoPtr<simpleCohesiveZoneLaw>
            (
                new DugdaleSimpleCohesiveZoneLaw(*this)
            );
        }


    // Destructor

        virtual ~DugdaleSimpleCohesiveZoneLaw();


    // Member Functions

        //- Return reference to critical separation distance
        const dimensionedScalar& deltaC() const
        {
            return deltaC_;
        }

        //- Return current holding traction
        scalar traction(scalar delta) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
