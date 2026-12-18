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
    Foam::kovasznayFlowFvPatchVectorField

Description
    Fixed value velocity condition with an exact steady solution of the
    incompressible Navier-Stokes equations, selected with the solution entry:

    - kovasznay (default): the Kovasznay flow, with Re = 1/nu and nu from
      constant/transportProperties,
          u = 1 - exp(lambda x) cos(2 pi y)
          v = lambda/(2 pi) exp(lambda x) sin(2 pi y)
          lambda = Re/2 - sqrt(Re^2/4 + 4 pi^2)
    - stagnationPoint: the plane stagnation-point flow u = x, v = -y.

    The condition also gives the exact velocity at the face quadrature points
    of the high-order least-squares schemes (quadratureValuePatchField), so
    that a k-exact reconstruction of U gets exact boundary data.

    Example:
    \verbatim
    inlet
    {
        type            kovasznayFlowVelocity;
        solution        kovasznay;
        value           uniform (1 0 0);
    }
    \endverbatim

SourceFiles
    kovasznayFlowFvPatchVectorField.C

Author
    Amirhossein Taran, UCD.

\*---------------------------------------------------------------------------*/

#ifndef kovasznayFlowFvPatchVectorField_H
#define kovasznayFlowFvPatchVectorField_H

#include "fvPatchFields.H"
#include "fixedValueFvPatchFields.H"
#include "quadratureValuePatchField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                Class kovasznayFlowFvPatchVectorField Declaration
\*---------------------------------------------------------------------------*/

class kovasznayFlowFvPatchVectorField
:
    public fixedValueFvPatchVectorField,
    public quadratureValuePatchField<vector>
{
    // Private Data

        //- Exact solution: kovasznay or stagnationPoint
        const word solution_;


    // Private Member Functions

        //- Check that the solution name is known
        void checkSolution() const;

        //- Return the Reynolds number 1/nu, with nu from transportProperties
        //  and unit velocity and length scales
        scalar reynoldsNumber() const;

        //- Return the exact velocity at the given points
        tmp<vectorField> exactVelocity(const vectorField& points) const;


public:

    //- Runtime type information
    TypeName("kovasznayFlowVelocity");


    // Constructors

        //- Construct from patch and internal field
        kovasznayFlowFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        kovasznayFlowFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given kovasznayFlowFvPatchVectorField
        //  onto a new patch
        kovasznayFlowFvPatchVectorField
        (
            const kovasznayFlowFvPatchVectorField&,
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy
        kovasznayFlowFvPatchVectorField
        (
            const kovasznayFlowFvPatchVectorField&
#ifdef OPENFOAM_ORG
        ) = delete;
#else
        );

        //- Construct and return a clone
        virtual tmp<fvPatchVectorField> clone() const
        {
            return tmp<fvPatchVectorField>
            (
                new kovasznayFlowFvPatchVectorField(*this)
            );
        }
#endif

        //- Construct as copy setting internal field reference
        kovasznayFlowFvPatchVectorField
        (
            const kovasznayFlowFvPatchVectorField&,
            const DimensionedField<vector, volMesh>&
        );

        //- Construct and return a clone setting internal field reference
        virtual tmp<fvPatchVectorField> clone
        (
            const DimensionedField<vector, volMesh>& iF
        ) const
        {
            return tmp<fvPatchVectorField>
            (
                new kovasznayFlowFvPatchVectorField(*this, iF)
            );
        }


    //- Destructor
    virtual ~kovasznayFlowFvPatchVectorField();


    // Member Functions

        //- Update the coefficients associated with the patch field
        virtual void updateCoeffs();

        //- Return the exact velocity at the face quadrature points of quad
        virtual autoPtr<CompactListList<vector>> quadratureValues
        (
            const fvMeshQuadrature& quad
        ) const override;

        //- Write
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
