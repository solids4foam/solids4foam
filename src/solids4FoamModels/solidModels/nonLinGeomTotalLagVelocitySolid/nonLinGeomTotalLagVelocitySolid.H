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
    nonLinGeomTotalLagVelocitySolid

Description
    Mathematical model for finite strains and rotations, where a velocity-based
    total Lagrangian is employed.

    The stress is calculated by the run-time selectable mechanical law.

    The momentum equation is discretised in time with the second-order
    backward (BDF2) scheme, and the displacement at the new time is given by
    the same scheme applied to the velocity, so that the stress and the
    acceleration are both evaluated at the new time. The model forms both
    with the same coefficients, with the Euler scheme on the first time-step
    of a run started from time index 0, so that the start-up is the same on
    every fork.

Author
    Philip Cardiff, UCD.  All rights reserved.

SourceFiles
    nonLinGeomTotalLagVelocitySolid.C

\*---------------------------------------------------------------------------*/

#ifndef nonLinGeomTotalLagVelocitySolid_H
#define nonLinGeomTotalLagVelocitySolid_H

#include "solidModel.H"
#include "foamPetscSnesHelper.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace solidModels
{

/*---------------------------------------------------------------------------*\
                        Class nonLinGeomTotalLagVelocitySolid Declaration
\*---------------------------------------------------------------------------*/

class nonLinGeomTotalLagVelocitySolid
:
    public solidModel,
    public foamPetscSnesHelper
{
    // Private data

        //- Use the linear-geometry traction formulation
        //  Declared first as it is used when constructing impK_
        const Switch linearGeometryFormulation_;

        //- Total deformation gradient
        volTensorField F_;

        //- Inverse of the total deformation gradient
        volTensorField Finv_;

        //- Jacobian of total deformation gradient
        volScalarField J_;

        //- Implicit stiffness; coefficient of the Laplacian term
        //  The value of this term only affects convergence and not the answer
        //  In the case of Hookean elasticity, (2*mu + lambda) is the optimum
        const volScalarField impK_;

        //- Implicit stiffness surface field
        const surfaceScalarField impKf_;

        //- Reciprocal of impK
        //  We divide by impK every time tractionBoundarySnGrad is called so we
        //  will store the reciprocal for effficiency
        const volScalarField rImpK_;

        //- The predictor option, which has no effect for this model: a
        //  warning is given if it is set
        const Switch predictor_;

        //- Use velocity-based momentum stabilisation instead of displacement
        //  based stabilisation
        const Switch velocityBasedMomentumStabilisation_;

        //- Take the tangential rows of the displacement gradient on traction
        //  patches from the surface gradient over the face, so that the
        //  deformed area and normal with which the traction is applied are
        //  second-order accurate (see
        //  solidModel::correctTractionPatchGradient). Not used by the
        //  linear-geometry formulation, which applies the traction on the
        //  undeformed faces
        const Switch tractionPatchSurfaceGradient_;

        //- Number of unknowns per cell, used by PETSc SNES solver
        const label blockSize_;

        //- Coefficient for velocity-based momentum stabilisation
        autoPtr<surfaceScalarField> velocityMomentumStabilisationCoeffPtr_;

        //- Displacement at the new time from the backward integration of the
        //  velocity. During a coupled solve, D holds the predicted
        //  displacement that moved the fluid mesh, so the stress is
        //  calculated from this field
        volVectorField DImplicit_;

        //- Boundary flag field used by the leastSquaresS4f gradient scheme
        //  for the DImplicit field
        boolIOList useBoundaryFaceValuesDImplicit_;

        //- Boundary flag field used by the leastSquaresS4f gradient scheme
        //  for the U field
        boolIOList useBoundaryFaceValuesU_;

        //- Finite-strain kinematics at the face quadrature points, used by
        //  the high-order residual
        mutable autoPtr<CompactListList<tensor>> FQuadPtr_;
        mutable autoPtr<CompactListList<tensor>> FQuad0Ptr_;
        mutable autoPtr<CompactListList<tensor>> FinvQuadPtr_;
        mutable autoPtr<CompactListList<tensor>> FinvQuad0Ptr_;
        mutable autoPtr<CompactListList<scalar>> JQuadPtr_;
        mutable autoPtr<CompactListList<scalar>> JQuad0Ptr_;


    // Private Member Functions

        //- Update the cell-centred stress from the current kinematics
        //  using the mechanicalConstitutiveLaw framework
        void correctStress();

        //- Update the stress at the face quadrature points from gradDQuad(),
        //  for the high-order residual
        void correctStressQuad();

        //- Return DImplicit_ with the boundary conditions of D, whose
        //  fixed-displacement patches the high-order (k-exact)
        //  reconstruction evaluates at the face quadrature points
        tmp<volVectorField> DImplicitWithDBoundaries() const;

        //- Return the deformed face area vectors at the new time: from the
        //  interpolated cell kinematics, or, with the high-order residual,
        //  on the boundary from Nanson's relation integrated over the face
        //  quadrature points, as in nonLinGeomTotalLagTotalDispSolid
        tmp<surfaceVectorField> currentSf() const;

        //- Read a field of the start time on a restart with 'restart yes',
        //  or return an empty tmp if it was not written or this is not a
        //  restart
        template<class GeoField>
        tmp<GeoField> readRestartField(const word& name) const;

        //- Construct impK from the mechanicalConstitutiveLaw framework, or,
        //  on a restart, read that of the original run
        tmp<volScalarField> makeImpK() const;

        //- Interpolate impK to the faces, or, on a restart, read that of the
        //  original run
        tmp<surfaceScalarField> makeImpKf() const;

        //- Make coefficient for velocity-based momentum stabilisation
        void makeVelocityMomentumStabilisationCoeff();

        //- Return coefficient for velocity-based momentum stabilisation
        const surfaceScalarField& velocityMomentumStabilisationCoeff();

        //- Enforce traction boundary conditions on the provided force field
        void enforceTractionBoundaries
        (
            surfaceVectorField& force,          // force at the faces
            const volVectorField& D,            // displacement field
            const surfaceVectorField& nCurrent, // deformed unit normals
            const surfaceScalarField& magSfCurrent // deformed face areas
        ) const;

        //- Return the coefficients of the new, old and old-old times of the
        //  backward (BDF2) scheme, which are those of the Euler scheme on the
        //  first time-step of a run started from time index 0
        void backwardCoeffs
        (
            scalar& coefft,
            scalar& coefft0,
            scalar& coefft00
        ) const;

        //- Return the derivative of DImplicit_ with respect to the velocity,
        //  i.e. the time-step divided by the backward scheme coefficient of
        //  the new time
        dimensionedScalar DImplicitVelocityCoeff() const;

        //- Return the time derivative of the velocity from the backward
        //  scheme, with the coefficients of backwardCoeffs
        tmp<volVectorField> ddtU(const volVectorField& U) const;

        //- Calculate DImplicit_ from the velocity with the backward scheme
        void updateDImplicit(const volVectorField& U);

        //- Evolve the solid solver using the PETSc nonlinear solver (SNES)
        //  A compact approximate Jacobian (same one as used by the segregated
        //  approach) is provided to PETSc. A Jacobian-free Krylov-Newton method
        //  works well with this approach
        bool evolveSnes();

        //- Disallow default bitwise copy construct
        nonLinGeomTotalLagVelocitySolid
        (
            const nonLinGeomTotalLagVelocitySolid&
        );

        //- Disallow default bitwise assignment
        void operator=(const nonLinGeomTotalLagVelocitySolid&);


protected:

    // Protected member functions

        //- Return the solidModel type to initialise the base class with
        static word modelTypeName();

        //- Construct from components with an explicit model type
        nonLinGeomTotalLagVelocitySolid
        (
            const word& modelType,
            Time& runTime,
            const word& region = dynamicFvMesh::defaultRegion,
            const bool linearGeometryFormulation = false
        );

        //- Return nonlinear geometry enumerator
        virtual nonLinearGeometry::nonLinearType nonLinGeom() const
        {
            if (linearGeometryFormulation_)
            {
                return nonLinearGeometry::LINEAR_GEOMETRY;
            }

            return nonLinearGeometry::TOTAL_LAGRANGIAN;
        }


public:

    //- Runtime type information
    TypeName("nonLinearGeometryTotalLagrangianVelocity");

    // Constructors

        //- Construct from components
        nonLinGeomTotalLagVelocitySolid
        (
            Time& runTime,
            const word& region = dynamicFvMesh::defaultRegion
        );


    // Destructor

        virtual ~nonLinGeomTotalLagVelocitySolid()
        {}


    // Member Functions

        // Access

            //- Each solidModel must indicate whether D or DD is the primary
            //  solution variable
            virtual volVectorField& solutionD()
            {
                // This model solves for the velocity U; the total
                // displacement D follows from it (see updateDisplacement)
                return D();
            }

        // Edit

            //- Evolve the solid solver and solve the mathematical model
            virtual bool evolve();

            //- Set the displacement, its gradient, the stress and the point
            //  displacement from the converged velocity. A coupling interface
            //  that moved the fluid mesh with a predicted displacement calls
            //  this after its solve
            void updateDisplacement();

#ifdef USE_PETSC
            //- Initialise the Jacobian matrix
            //  This procedure should set the size and non-zero structure of
            //  the matrix
            virtual label initialiseJacobian(Mat& jac) override;

            //- Initialise the solution vector
            //  This procedure should set the size of the solution vector
            virtual label initialiseSolution(Vec& x) override;

            //- Calculate the residual (PETSc array) given the solution (PETSc
            //  array) vector
            virtual label formResidual
            (
                Vec f,         // Residual
                const Vec x    // Solution
            ) override;

            //- Form the Jacobian of the governing equation
            virtual label formJacobian
            (
                Mat jac,       // Jacobian
                const Vec x    // Solution
            ) override;
#endif // USE_PETSC

            //- Traction boundary surface normal gradient
            virtual tmp<vectorField> tractionBoundarySnGrad
            (
                const vectorField& traction,
                const scalarField& pressure,
                const fvPatch& patch
            ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solidModels

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
