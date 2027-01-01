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
    simpleCohesiveZoneLaw

Description
    Virtual base class for cohesive zone model.

SourceFiles
    simpleCohesiveZoneLaw.C

Based on
    applications/solvers/solidMechanics/deprecatedSolvers/materialModels/
        cohesiveLaws/cohesiveLaw/cohesiveLaw.H
    of foam-extend-3.1, whose header says:
        For copyright notice see file Copyright
    It is distributed under the GNU General Public License, version 3 or
    (at your option) any later version.
    It was modified for solids4foam.

\*---------------------------------------------------------------------------*/

#ifndef simpleCohesiveZoneLaw_H
#define simpleCohesiveZoneLaw_H

#include "IOdictionary.H"
#include "autoPtr.H"
#include "runTimeSelectionTables.H"
#include "dimensionedTypes.H"
#include "tmp.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class simpleCohesiveZoneLaw Declaration
\*---------------------------------------------------------------------------*/

class simpleCohesiveZoneLaw
:
    public refCount
{

private:

    // Private data

        //- Cohesive law coefficients
        dictionary simpleCohesiveZoneLawCoeffs_;

        //- Fracture energy
        dimensionedScalar GIc_;

        //- Maximum cohesive strength
        dimensionedScalar sigmaMax_;


public:

    //- Runtime type information
    TypeName("simpleCohesiveZoneLaw");


    // Declare run-time constructor selection tables

        declareRunTimeSelectionTable
        (
            autoPtr,
            simpleCohesiveZoneLaw,
            dictionary,
            (
                const word& simpleCohesiveZoneLawName,
                const dictionary& dict
            ),
            (simpleCohesiveZoneLawName, dict)
        );


    // Selectors

        //- Select null constructed
        static autoPtr<simpleCohesiveZoneLaw> New
        (
            const word& simpleCohesiveZoneLawName,
            const dictionary& dict
        );


    // Constructors

        //- Construct from components
        simpleCohesiveZoneLaw
        (
            const word& simpleCohesiveZoneLawName,
            const dictionary& dict
        );

        //- Construct as copy
        simpleCohesiveZoneLaw(const simpleCohesiveZoneLaw&);


        //- Construct and return a clone
        virtual autoPtr<simpleCohesiveZoneLaw> clone() const = 0;


    // Destructor

        virtual ~simpleCohesiveZoneLaw();


    // Member Functions

        //- Return cohesive law coefficients
        const dictionary& simpleCohesiveZoneLawCoeffs() const
        {
            return simpleCohesiveZoneLawCoeffs_;
        }

        //- Return reference to fracture energy
        const dimensionedScalar& GIc() const
        {
            return GIc_;
        }

        //- Return reference to maximum cohesive strength
        const dimensionedScalar& sigmaMax() const
        {
            return sigmaMax_;
        }

        //- Return reference to critical separation distance
        virtual const dimensionedScalar& deltaC() const = 0;

        //- Return current holding traction
        virtual scalar traction(scalar delta) const = 0;

        //- Write dictionary
        void writeDict(Ostream& os) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
