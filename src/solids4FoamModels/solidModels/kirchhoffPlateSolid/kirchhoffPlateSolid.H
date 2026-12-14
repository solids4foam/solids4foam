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
    kirchhoffPlateSolid

Description
    Kirchhoff plate solver.

    Based on "rotation-free formulation" of Torlak (2006).

    The moment sum and transverse displacement equations are solved either
    in a segregated manner, with under-relaxation and outer corrector
    iterations, or, with "coupled yes;" in the solver dictionary, as one
    block-coupled sparse linear system: both Laplace equations are
    assembled, together with their edge conditions, into one matrix that is
    solved with PETSc (OpenFOAM.com builds with PETSc only, serial runs).

    The unknowns are M and D*w in every area face (cell) followed by M and
    D*w on every boundary edge, where D is the bending stiffness; scaling w
    by D gives both blocks coefficients of the same magnitude. The edge
    conditions are written as rows of the system, so that the clamped and
    free edge conditions, which the segregated algorithm couples explicitly
    with under-relaxation, become implicit. Apart from the free edge
    condition described below, the discrete relations are the same as those
    of the segregated algorithm, with the following restrictions of the
    coupled solver: it always uses the least-squares gradient and the
    non-orthogonal correction of the Laplacians, whatever gradSchemes and
    laplacianSchemes select, and warns when they select other schemes; and
    it supports the "Euler" and "steadyState" schemes for ddt(w) only. The
    non-orthogonal correction of the clampedMoment and freeEdgeDisplacement
    conditions, for boundary cell centres that are offset along the plate
    edge, is a second gradient of w and is added as a deferred correction,
    so the coupled solver needs a few outer iterations on such meshes and
    one otherwise. The matrix and its factorisation are kept between outer
    iterations and time steps and reused as long as the coefficients do not
    change.

    The coupled solver imposes the vanishing bending moment on a free edge
    through the edge value of M,
    M_b = -D*(1 - nu)*(d2w_b/ds2 + kappa*dw/dn), instead of through the
    extrapolated edge displacement of the segregated algorithm, which raises
    the order of accuracy on uniform meshes from one to two and lets skewed
    and triangular meshes converge. It also corrects the fluxes through free
    edges for the offset between the edge centre and the foot of the normal
    from the cell centre on non-orthogonal meshes. It takes w to vanish
    where a free edge meets a fixed-value edge and stops with an error if w
    is prescribed a non-zero value there. "strongFreeEdgeMoment no;" selects
    the extrapolated edge displacement in the coupled solver as well; both
    approaches then converge to the same solution for the "leastSquares"
    gradient and "corrected" Laplacian schemes.

    The extrapolated edge displacement is not consistent where the centres
    of the cells at a free edge are offset along the edge, as on skewed and
    triangular meshes: its error does not decrease with the mesh spacing
    there, and the model warns about such patches.

Author
    Philip Cardiff, UCD.
    Seevani Bali, UCD.
    Ivan Batistic, FSB.

SourceFiles
    kirchhoffPlateSolid.C

\*---------------------------------------------------------------------------*/

#ifndef kirchhoffPlateSolid_H
#define kirchhoffPlateSolid_H

#include "solidModel.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "pointFields.H"
#include "uniformDimensionedFields.H"
#include "areaFields.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace solidModels
{

/*---------------------------------------------------------------------------*\
                        Class kirchhoffPlateSolid Declaration
\*---------------------------------------------------------------------------*/

class kirchhoffPlateSolid
:
    public solidModel
{
    // Private data

        //- Finite Area mesh
        faMesh aMesh_;

        //- Transverse displacement
        //  displacement prependicular to the plane of the plate
        areaScalarField w_;

        //- Transverse displacement volume field for visualisation
        volScalarField wVf_;

        //- Moment sum
        areaScalarField M_;

        //- Moment sum volume field for visualisation
        volScalarField MVf_;

        //- Net pressure field on the plate (perpendicular to the plate normal)
        areaScalarField p_;

        //- Net pressure field on the plate volume field
        volScalarField pVf_;

        //- Angle of rotation
        areaVectorField theta_;

        //- Angle of rotation volume field for visualisation
        volVectorField thetaVf_;

        //- Gradient of angle of rotation
        areaTensorField gradTheta_;

        //- Plate density
        dimensionedScalar rho_;

        //- Plate Young's modulus
        dimensionedScalar E_;

        //- Plate Poisson's ratio
        dimensionedScalar nu_;

        //- Plate thickness
        const dimensionedScalar h_;

        //- Plate bending stiffness
        dimensionedScalar bendingStiffness_;

        //- areaPatch index
        //  This is the patch on the fvMesh mesh that corresponds to the
        //  areaMesh
        //  Note: it is assumed that this is one patch
        mutable label areaPatchID_;

        //- areaShadowPatch index
        //  This is the patch on the fvMesh mesh that is directly opposite from
        //  the areaPatch
        //  Note: it is assumed that the fvMesh is one cell thick from the
        //  areaPatch to the areaShadowPatch
        mutable label areaShadowPatchID_;

        //- Solve the M and w equations as one block-coupled linear system
        //  instead of the segregated corrector loop
        const Switch coupled_;

        //- Impose the vanishing bending moment on free edges through the
        //  edge value of M instead of through the extrapolated edge
        //  displacement: coupled solver only, where it is the default
        const Switch strongFreeEdgeMoment_;

        //- Matrix and solver of the block-coupled linear system, kept
        //  between time steps
        struct coupledSystem;
        autoPtr<coupledSystem> coupledSystemPtr_;

        //- Last time step of the run this run continues, read from its time
        //  dictionary; the current time step if there is none
        scalar restartDeltaT0_;


    // Private Member Functions

        //- Solve the M and w equations, with their edge conditions, as one
        //  block-coupled linear system using PETSc
        void solveCoupled();

        //- Previous time step, over which the old velocity is taken. In the
        //  first time step of a run it is the last time step of the run
        //  this run continues, as Time::deltaT0 is then the current one
        scalar deltaT0() const;

        //- Return a reference to the areaPatch
        const fvPatch& areaPatch() const;

        //- Return a reference to the areaShadowPatch
        const fvPatch& areaShadowPatch() const;

        //- Calculate and set areaPatchID and shadowPatchID
        void calcAreaPatches() const;

        //- Map an area geometric field to a volume geometric field, where we
        //  assume the volume mesh to be one layer thick i.e. there is a
        //  one-to-one relationship between the number of area faces to the
        //  number of volume cells
        template<class Type>
        void mapAreaFieldToSingleLayerVolumeField
        (
            const GeometricField<Type, faPatchField, areaMesh>& af,
            GeometricField<Type, fvPatchField, volMesh>& vf
        ) const;

        //- Disallow default bitwise copy construct
        kirchhoffPlateSolid(const kirchhoffPlateSolid&);

        //- Disallow default bitwise assignment
        void operator=(const kirchhoffPlateSolid&);


protected:

    // Protected member functions

        //- Return nonlinear geometry enumerator
        virtual nonLinearGeometry::nonLinearType nonLinGeom() const
        {
            return nonLinearGeometry::LINEAR_GEOMETRY;
        }


public:

    //- Runtime type information
    TypeName("kirchhoffPlate");

    // Constructors

        //- Construct from components
        kirchhoffPlateSolid
        (
            Time& runTime,
            const word& region = dynamicFvMesh::defaultRegion
        );

    // Destructor

        virtual ~kirchhoffPlateSolid();


    // Member Functions

        // Access

            //- Each solidModel must indicate whether D or DD is the primary
            //  solution variable
            virtual volVectorField& solutionD()
            {
                notImplemented(type());

                // Keep compiler happy
                return D();
            }

            //- Plate bending stiffness
            const dimensionedScalar& bendingStiffness() const
            {
                return bendingStiffness_;
            }

            //- Plate Poisson's ration
            const dimensionedScalar& nu() const
            {
                return nu_;
            }


        // Edit

            //- Evolve the solid solver and solve the mathematical model
            virtual bool evolve();

            //- Traction boundary surface normal gradient
            virtual tmp<vectorField> tractionBoundarySnGrad
            (
                const vectorField& traction,
                const scalarField& pressure,
                const fvPatch& patch
            ) const;

            //- Set traction at specified patch
            virtual void setTraction
            (
                const label interfaceI,
                const label patchID,
                const vectorField& faceZoneTraction
            );

            //- Write fields
            virtual void writeFields(const Time& runTime);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solidModel

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

#ifdef NoRepository
#   include "kirchhoffPlateSolidTemplates.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
