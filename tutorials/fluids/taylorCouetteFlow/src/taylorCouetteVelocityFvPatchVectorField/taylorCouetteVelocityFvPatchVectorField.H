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
    Foam::taylorCouetteVelocityFvPatchVectorField

Description
    Fixed value velocity condition for the flow between two concentric
    cylinders about the z axis, of radii R1 < R2, which rotate at the angular
    velocities omega1 and omega2. The exact steady solution of the
    incompressible Navier-Stokes equations is the circumferential velocity

        u_theta = A r + B/r
        A = (omega2 R2^2 - omega1 R1^2)/(R2^2 - R1^2)
        B = (omega1 - omega2) R1^2 R2^2/(R2^2 - R1^2)

    The radii and angular velocities are read from
    constant/taylorCouetteProperties. The boundaryData entry selects the
    values given at the patch points:

    - exact (default): the exact solution. The mesh walls are made of flat
      faces, whose points lie inside the cylinders, and these values are the
      exact solution there, so the mesh walls carry no geometric error.
    - wall: the velocity of the rotating cylinder wall, omega r, with the
      omega of the cylinder nearer the point. This is what a wall condition
      gives on the flat faces, and it differs from the exact solution by
      O(h^2), the distance between the faces and the cylinders.

    In both, the velocity normal to a flat face is odd about the face centre,
    so each face has zero net mass flux but is not impermeable point by point.

    The condition gives these values at the face centres and at the face
    quadrature points of the high-order least-squares schemes
    (quadratureValuePatchField).

    Example:
    \verbatim
    inner
    {
        type            taylorCouetteVelocity;
        boundaryData    exact;
        value           uniform (0 0 0);
    }
    \endverbatim

SourceFiles
    taylorCouetteVelocityFvPatchVectorField.C

Author
    Amirhossein Taran, UCD.

\*---------------------------------------------------------------------------*/

#ifndef taylorCouetteVelocityFvPatchVectorField_H
#define taylorCouetteVelocityFvPatchVectorField_H

#include "fvPatchFields.H"
#include "fixedValueFvPatchFields.H"
#include "quadratureValuePatchField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
          Class taylorCouetteVelocityFvPatchVectorField Declaration
\*---------------------------------------------------------------------------*/

class taylorCouetteVelocityFvPatchVectorField
:
    public fixedValueFvPatchVectorField,
    public quadratureValuePatchField<vector>
{
    // Private Data

        //- Values given at the patch points: exact or wall
        const word boundaryData_;

        //- Inner cylinder radius
        scalar innerRadius_;

        //- Outer cylinder radius
        scalar outerRadius_;

        //- Inner cylinder angular velocity
        scalar innerOmega_;

        //- Outer cylinder angular velocity
        scalar outerOmega_;


    // Private Member Functions

        //- Check that the boundaryData name is known
        void checkBoundaryData() const;

        //- Read the radii and angular velocities from
        //  constant/taylorCouetteProperties
        void readProperties();

        //- Return the velocity at the given points
        tmp<vectorField> velocity(const vectorField& points) const;


public:

    //- Runtime type information
    TypeName("taylorCouetteVelocity");


    // Constructors

        //- Construct from patch and internal field
        taylorCouetteVelocityFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        taylorCouetteVelocityFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given
        //  taylorCouetteVelocityFvPatchVectorField onto a new patch
        taylorCouetteVelocityFvPatchVectorField
        (
            const taylorCouetteVelocityFvPatchVectorField&,
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy
        taylorCouetteVelocityFvPatchVectorField
        (
            const taylorCouetteVelocityFvPatchVectorField&
#ifdef OPENFOAM_ORG
        ) = delete;
#else
        );

        //- Construct and return a clone
        virtual tmp<fvPatchVectorField> clone() const
        {
            return tmp<fvPatchVectorField>
            (
                new taylorCouetteVelocityFvPatchVectorField(*this)
            );
        }
#endif

        //- Construct as copy setting internal field reference
        taylorCouetteVelocityFvPatchVectorField
        (
            const taylorCouetteVelocityFvPatchVectorField&,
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
                new taylorCouetteVelocityFvPatchVectorField(*this, iF)
            );
        }


    //- Destructor
    virtual ~taylorCouetteVelocityFvPatchVectorField();


    // Member Functions

        //- Update the coefficients associated with the patch field
        virtual void updateCoeffs();

        //- Return the velocity at the face quadrature points of quad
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
