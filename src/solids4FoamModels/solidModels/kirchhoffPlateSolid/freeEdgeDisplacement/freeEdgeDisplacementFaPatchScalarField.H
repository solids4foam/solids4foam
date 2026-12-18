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
    Foam::simplySupportedMomentFaPatchField

Description
    Free plate edge boundary condition for transverse displacement

    The condition uses the neighbouring edges along the plate edge at the
    corners of the plate, so it does not run in parallel, as a processor
    boundary would be treated as a corner of the plate. For the same reason
    a smooth plate edge has to be one patch: the condition stops with an
    error where two patches with it join without a corner of the plate.

    The normal slope at the edge is extrapolated from the adjacent cell,
    which is first-order accurate where the cell centre lies on the normal
    through the edge centre. Where the cell centre is offset along the
    edge, as on skewed and triangular meshes, the condition is not
    consistent: its error does not decrease with the mesh spacing. The
    kirchhoffPlate solid model warns about such patches, and its coupled
    solver replaces this condition by default with one that converges on
    such meshes (strongFreeEdgeMoment).

Author
    Philip Cardiff, UCD.
    Ivan Batistic, FSB.

\*---------------------------------------------------------------------------*/

#ifndef freeEdgeDisplacementFaPatchField_H
#define freeEdgeDisplacementFaPatchField_H

#include "fixedGradientFaPatchField.H"
#include "areaFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
           Class freeEdgeDisplacementFaPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class freeEdgeDisplacementFaPatchScalarField
:
    public fixedGradientFaPatchField<scalar>
{
    // Private data

        //- Shear force
        //const scalarField shearForce_;

        //- Relaxation factor
        const scalar relaxFac_;


public:

    //- Runtime type information
    TypeName("freeEdgeDisplacement");


    // Constructors

        //- Construct from patch and internal field
        freeEdgeDisplacementFaPatchScalarField
        (
            const faPatch&,
            const DimensionedField<scalar, areaMesh>&
        );

        //- Construct from patch, internal field and dictionary
        freeEdgeDisplacementFaPatchScalarField
        (
            const faPatch&,
            const DimensionedField<scalar, areaMesh>&,
            const dictionary&
        );

        //- Construct by mapping given patch field onto a new patch
        freeEdgeDisplacementFaPatchScalarField
        (
            const freeEdgeDisplacementFaPatchScalarField&,
            const faPatch&,
            const DimensionedField<scalar, areaMesh>&,
            const faPatchFieldMapper&
        );

#if (OPENFOAM >= 2606)
        //- No copy construct without an internal field
        freeEdgeDisplacementFaPatchScalarField
        (
            const freeEdgeDisplacementFaPatchScalarField&
        ) = delete;
#else
        //- Construct as copy
        freeEdgeDisplacementFaPatchScalarField
        (
            const freeEdgeDisplacementFaPatchScalarField&
        );

        //- Construct and return a clone
        virtual tmp<faPatchField<scalar> > clone() const
        {
            return tmp<faPatchField<scalar> >
            (
                new freeEdgeDisplacementFaPatchScalarField(*this)
            );
        }
#endif

        //- Construct as copy setting internal field reference
        freeEdgeDisplacementFaPatchScalarField
        (
            const freeEdgeDisplacementFaPatchScalarField&,
            const DimensionedField<scalar, areaMesh>&
        );

        //- Construct and return a clone setting internal field reference
        virtual tmp<faPatchField<scalar> > clone
        (
            const DimensionedField<scalar, areaMesh>& iF
        ) const
        {
            return tmp<faPatchField<scalar> >
            (
                new freeEdgeDisplacementFaPatchScalarField(*this, iF)
            );
        }


    // Member functions

        // Evaluation functions

            //- Update the coefficients associated with the patch field
            virtual void updateCoeffs();


        //- Write
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
