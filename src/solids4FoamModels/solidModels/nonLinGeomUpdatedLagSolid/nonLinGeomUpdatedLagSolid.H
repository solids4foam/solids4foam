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
    nonLinGeomUpdatedLagSolid

Description
    Mathematical model for finite strains and rotations, where an updated
    Lagrangian and incremental displacement approach is employed.

    The stress is calculated by the run-time selectable mechanical law.

    More details in:
    P. Cardiff, Z. Tukovic, P. De Jaeger, M. Clancy and A. Ivankovic. A
    Lagrangian cell-centred finite volume method for metal forming simulation,
    doi=10.1002/nme.5345.

Author
    Philip Cardiff, UCD.

SourceFiles
    nonLinGeomUpdatedLagSolid.C

\*---------------------------------------------------------------------------*/

#ifndef nonLinGeomUpdatedLagSolid_H
#define nonLinGeomUpdatedLagSolid_H

#include "solidModel.H"
#include "mechanicalConstitutiveLawManager.H"
#include "foamPetscSnesHelper.H"
#include "accumulatedStabilisation.H"
#include "hofvc.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace solidModels
{

/*---------------------------------------------------------------------------*\
                        Class nonLinGeomUpdatedLagSolid Declaration
\*---------------------------------------------------------------------------*/

class nonLinGeomUpdatedLagSolid
:
    public solidModel,
    public foamPetscSnesHelper
{
    // Private data

        //- Total deformation gradient
        volTensorField F_;

        //- Jacobian of total deformation gradient
        volScalarField J_;

        //- Relative deformation gradient
        volTensorField relF_;

        //- Relative Jacobian: Jacobian of the relative deformation gradient
        volTensorField relFinv_;

        //- Relative Jacobian: Jacobian of the relative deformation gradient
        volScalarField relJ_;

        //- Density (updated configuration)
        volScalarField rho_;

        //- Acceleration
        volVectorField A_;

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

        //- Reciprocal of the bulk modulus
        //  Used in the pressure equation when solvePressure is enabled
        mutable autoPtr<volScalarField> rKappaPtr_;

        //- Predict new time-step fields using the velocity field
        const Switch predictor_;

        //- Keeps the momentum stabilisation of the earlier time steps, if
        //  accumulateStabilisation is on
        autoPtr<accumulatedStabilisation> accumulatedStabPtr_;

        //- Number of unknowns per cell, used by PETSc SNES solver
        const label blockSize_;

        //- Total deformation gradient at the face quadrature points at the
        //  start of the time step
        //  Only used by the high-order approach: the updated Lagrangian
        //  displacement gradient is relative to the start of the time step, so
        //  the total deformation gradient must be accumulated
        mutable autoPtr<CompactListList<tensor>> FQuadOldPtr_;

        //- Total displacement gradient at the face quadrature points
        //  Only used by the high-order approach: this is what the mechanical
        //  law expects, as opposed to the relative gradient held in gradDQuad()
        mutable autoPtr<CompactListList<tensor>> gradDTotalQuadPtr_;


    // Private Member Functions

        //- Predict the fields for the next time-step based on the
        //  previous time-steps
        void predict();

        //- Displacement increment for updating the total displacement and
        //  the points, with the patch values that DD sets from a traction
        //  extrapolated from the cells instead.
        //  tractionBoundarySnGrad adds the difference between the applied
        //  traction and the traction of the total patch stress to the normal
        //  gradient of DD. This difference does not decrease with the size
        //  of the increment, so it would accumulate over the increments
        tmp<volVectorField> displacementIncrementFromCells() const;

        //- Allocate the quadrature point deformation gradient fields
        void makeQuadratureKinematics() const;

        //- Update the total displacement gradient at the face quadrature points
        //  from the relative gradient in gradDQuad(), i.e.
        //  F = relF & F.oldTime() and gradDTotal = (F - I).T()
        void updateQuadratureKinematics() const;

        //- Store the current total deformation gradient at the face quadrature
        //  points as the reference for the next time step
        void storeQuadratureKinematicsOldTime() const;

        //- Allocate the reciprocal of the bulk modulus
        void makeRKappa() const;

        //- Inverse of the total deformation gradient, needed by the
        //  framework and not otherwise kept by this solver. Built on first use
        mutable autoPtr<volTensorField> FinvPtr_;

        //- Update the cell-centred stress
        void correctStress();

        //- This model smooths the hydrostatic stress on request, in
        //  correctStress(), in its implicit segregated algorithm
        virtual bool supportsHydrostaticSmoothing() const
        {
            return true;
        }

        //- This model solves the implicit-gradient fields the laws read, in
        //  correctStress()
        virtual bool supportsImplicitGradientFields() const
        {
            return true;
        }

        //- Update the stress at the face quadrature points.
        //  The high-order face quadrature does not exist on foam-extend
        void correctStressQuad();

        //- Finite-strain kinematics at the face quadrature points. The old
        //  time needs no store of its own: FQuadOldPtr_ already holds the
        //  converged total deformation gradient of the previous step
        mutable autoPtr<CompactListList<tensor>> FQuadPtr_;
        mutable autoPtr<CompactListList<tensor>> FinvQuadPtr_;
        mutable autoPtr<CompactListList<tensor>> FinvQuad0Ptr_;
        mutable autoPtr<CompactListList<scalar>> JQuadPtr_;
        mutable autoPtr<CompactListList<scalar>> JQuad0Ptr_;

        //- Construct impK from the framework
        tmp<volScalarField> makeImpK() const;

        //- Construct impKf to match impK
        tmp<surfaceScalarField> makeImpKf() const;

        //- Return const access to the reciprocal of the bulk modulus
        const volScalarField& rKappa() const;

        //- Enforce traction boundary conditions on the provided traction field
        void enforceTractionBoundaries
        (
            surfaceVectorField& force,             // force at the faces
            const volVectorField& D,               // displacement field
            const surfaceVectorField& nCurrent,    // deformed unit normals
            const surfaceScalarField& magSfCurrent // deformed area magnitudes
        ) const;

        //- Add the momentum stabilisation of DD to the traction at the faces
        void addMomentumStabilisation(surfaceVectorField& traction) const;

        //- Evolve the solid solver using the segregated implicit approach
        bool evolveImplicitSegregated();

        //- Evolve the solid solver using the PETSc nonlinear solver (SNES)
        //  A compact approximate Jacobian (same one as used by the segregated
        //  approach) is provided to PETSc. A Jacobian-free Krylov-Newton method
        //  works well with this approach
        bool evolveSnes();
        //- Disallow default bitwise copy construct
        nonLinGeomUpdatedLagSolid(const nonLinGeomUpdatedLagSolid&);

        //- Disallow default bitwise assignment
        void operator=(const nonLinGeomUpdatedLagSolid&);


protected:

    // Protected member functions

        //- Return nonlinear geometry enumerator
        virtual nonLinearGeometry::nonLinearType nonLinGeom() const
        {
            return nonLinearGeometry::UPDATED_LAGRANGIAN;
        }


public:

    //- Runtime type information
    TypeName("nonLinearGeometryUpdatedLagrangian");

    // Constructors

        //- Construct from components
        nonLinGeomUpdatedLagSolid
        (
            Time& runTime,
            const word& region = dynamicFvMesh::defaultRegion
        );


    // Destructor

        virtual ~nonLinGeomUpdatedLagSolid()
        {}


    // Member Functions

        // Access

            //- Each solidModel must indicate whether D or DD is the primary
            //  solution variable
            virtual volVectorField& solutionD()
            {
                // This model solves for DD
                return DD();
            }

            //- This solid model solves for DD instead of D
            virtual bool incremental() const
            {
                return true;
            }

            //- Does this model move the mesh?
            virtual bool movingMesh() const
            {
                return true;
            }

        // Edit

            //- Evolve the solid solver and solve the mathematical model
            virtual bool evolve();

#ifdef USE_PETSC
            //- Initialise the Jacobian matrix
            //  This procedure should set the size and non-zero structure of
            //  the matrix
            virtual label initialiseJacobian(Mat& jac);

            //- Initialise the solution vector
            //  This procedure should set the size of the solution vector
            virtual label initialiseSolution(Vec& x);

            //- Calculate the residual (PETSc array) given the solution (PETSc
            //  array) vector
            virtual label formResidual
            (
                Vec f,        // Residual
                const Vec x   // Solution
            );

            //- Form the Jacobian of the governing equation
            virtual label formJacobian
            (
                Mat jac,              // Jacobian
                const Vec x  // Solution
            );
#endif // USE_PETSC

            //- Traction boundary surface normal gradient
            virtual tmp<vectorField> tractionBoundarySnGrad
            (
                const vectorField& traction,
                const scalarField& pressure,
                const fvPatch& patch
            ) const;

            //- Update total accumulated fields
            virtual void updateTotalFields();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solidModel

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
