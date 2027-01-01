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
    Foam::newMovingWallVelocityFvPatchVectorField

Description
    Foam::newMovingWallVelocityFvPatchVectorField

SourceFiles
    newMovingWallVelocityFvPatchVectorField.C

Based on
    FluidSolidInteraction/src/fluidSolidInteraction/fluidSolvers/
        fvPatchFields/movingWallVelocity/movingWallVelocityFvPatchVectorField.H
    of the FluidSolidInteraction toolbox, whose header says:
        For copyright notice see file Copyright
    It is distributed under the GNU General Public License, version 3 or
    (at your option) any later version.
    It was modified for solids4foam.

\*---------------------------------------------------------------------------*/

#ifndef newMovingWallVelocityFvPatchVectorField_H
#define newMovingWallVelocityFvPatchVectorField_H

#include "fvPatchFields.H"
#include "fixedValueFvPatchFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                 Class newMovingWallVelocityFvPatch Declaration
\*---------------------------------------------------------------------------*/

class newMovingWallVelocityFvPatchVectorField
:
    public fixedValueFvPatchVectorField
{

    // To keep track when to copy patch face centres
    label myTimeIndex_;

    // Old face centres of patch. Needed for (second order) time integration
    vectorField Fc_;
    vectorField oldFc_;
    vectorField oldoldFc_;

    //- Face centres of the old levels beyond oldoldFc_, kept for a BDF ddt
    //  scheme of order 3 and above: element i is level i + 3. They are not
    //  written: after a restart on a moving mesh the BDF order ramps up
    //  again, and they are filled before it uses them; on a static mesh,
    //  where the order does not ramp, all levels are equal
    List<vectorField> olderFc_;

    // Acceleration
    vectorField acceleration_;

    //- Face centres of old level k: oldFc_ for k = 1, oldoldFc_ for 2, then
    //  olderFc_
    const vectorField& oldFaceCentres(const label k) const;

    //- Normal derivative of the normal velocity at the wall from continuity,
    //  -div_s(U_wall), instead of zero. Zero is exact only for a wall whose
    //  velocity has no surface divergence (a rigid or sliding wall); on a
    //  deforming wall it removes most of the viscous normal stress.
    //  Default yes; 'continuityNormalGradient no' restores the zero normal
    //  gradient used before (#670)
    Switch continuityNormalGradient_;

    //- Normal derivative of the normal velocity at the wall from continuity:
    //  minus the tangential divergence of the velocity, from the gradient in
    //  the wall cells
    tmp<scalarField> continuityNormalGradient
    (
        const fvPatchField<tensor>& gradU
    ) const;

public:

    //- Runtime type information
    TypeName("newMovingWallVelocity");


    // Constructors

        //- Construct from patch and internal field
        newMovingWallVelocityFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        newMovingWallVelocityFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given newMovingWallVelocityFvPatchVectorField
        //  onto a new patch
        newMovingWallVelocityFvPatchVectorField
        (
            const newMovingWallVelocityFvPatchVectorField&,
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy
        newMovingWallVelocityFvPatchVectorField
        (
            const newMovingWallVelocityFvPatchVectorField&
#ifdef OPENFOAM_ORG
        ) = delete;
#else
        );

        //- Construct and return a clone
        virtual tmp<fvPatchVectorField> clone() const
        {
            return tmp<fvPatchVectorField>
            (
                new newMovingWallVelocityFvPatchVectorField(*this)
            );
        }
#endif

        //- Construct as copy setting internal field reference
        newMovingWallVelocityFvPatchVectorField
        (
            const newMovingWallVelocityFvPatchVectorField&,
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
                new newMovingWallVelocityFvPatchVectorField(*this, iF)
            );
        }



    // Member functions

        // Access functions

            //- Get patch (moving wall) acceleration
            const vectorField& acceleration() const
            {
                return acceleration_;
            }

    // Evaluation functions

        //- Update the coefficients associated with the patch field
        virtual void updateCoeffs();

        //- Return patch-normal gradient
        virtual tmp<Field<vector> > snGrad() const;

        //- Return the matrix source coefficients corresponding to the
        //  evaluation of the gradient of this patchField
        virtual tmp<Field<vector> > gradientBoundaryCoeffs() const;

        //- Write
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
