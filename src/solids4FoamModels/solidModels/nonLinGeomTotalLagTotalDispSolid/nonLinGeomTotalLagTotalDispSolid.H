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
    nonLinGeomTotalLagTotalDispSolid

Description
    Mathematical model for finite strains and rotations, where a total
    Lagrangian and total displacement approach is employed.

    The stress is calculated by the run-time selectable mechanical law.

    More details in:
    P. Cardiff, Z. Tukovic, P. De Jaeger, M. Clancy and A. Ivankovic. A
    Lagrangian cell-centred finite volume method for metal forming simulation,
    doi=10.1002/nme.5345.

Author
    Philip Cardiff, UCD.

SourceFiles
    nonLinGeomTotalLagTotalDispSolid.C

\*---------------------------------------------------------------------------*/

#ifndef nonLinGeomTotalLagTotalDispSolid_H
#define nonLinGeomTotalLagTotalDispSolid_H

#include "solidModel.H"
#include "mechanicalConstitutiveLawManager.H"
#include "foamPetscSnesHelper.H"
#include "hofvc.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace solidModels
{

/*---------------------------------------------------------------------------*\
                        Class nonLinGeomTotalLagTotalDispSolid Declaration
\*---------------------------------------------------------------------------*/

class nonLinGeomTotalLagTotalDispSolid
:
    public solidModel,
    public foamPetscSnesHelper
{
    // Private data

        //- Total deformation gradient
        volTensorField F_;

        //- Inverse of the total deformation gradient
        volTensorField Finv_;

        //- Jacobian of total deformation gradient
        volScalarField J_;

        //- Acceleration
        volVectorField A_;

        //- Implicit stiffness; coefficient of the Laplacian term
        //  The value of this term only affects convergence and not the answer
        //  In the case of Hookean elasticity, (2*mu + lambda) is the optimum
        const volScalarField impK_;

        //- Implicit stiffness surface field. Not const: on the faces between
        //  two materials it is the series stiffness of the two, with the
        //  high-order face quadrature
        surfaceScalarField impKf_;

        //- Reciprocal of impK
        //  We divide by impK every time tractionBoundarySnGrad is called so we
        //  will store the reciprocal for effficiency
        const volScalarField rImpK_;

        //- Reciprocal of the bulk modulus
        //  Used in the pressure equation when solvePressure is enabled
        mutable autoPtr<volScalarField> rKappaPtr_;

        //- Time rate of pressure
        //  This is used by the optional linear predictor
        mutable autoPtr<volScalarField> dpdtPtr_;

        //- The law's own volumetric response, dU/dJ
        //  Only built when solvePressure is enabled on the constitutive-law
        //  framework. Asking for it is what leaves the stress without its
        //  volumetric part, which is the part the solved pressure supplies;
        //  the pressure equation's residual is written on the value itself
        mutable autoPtr<volScalarField> volumetricResponsePtr_;

        //- Predict new time-step fields using the velocity field
        const Switch predictor_;

        //- Take the tangential rows of the displacement gradient on traction
        //  patches from the surface gradient over the face, so that the
        //  deformed area and normal with which the traction is applied are
        //  second-order accurate (see
        //  solidModel::correctTractionPatchGradient)
        const Switch tractionPatchSurfaceGradient_;

        //- Number of unknowns per cell, used by PETSc SNES solver
        const label blockSize_;

        //- Field to provide fvOptions with the correct dimensions
        volScalarField ds_;


    // Private Member Functions

        //- Update the cell-centred stress
        void correctStress();

        //- This model evaluates both sides of the material interfaces with
        //  the high-order face quadrature
        virtual bool supportsMaterialInterfaceQuad() const
        {
            return true;
        }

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

        //- The inertia can be left out of the coefficient of the pressure
        //  stabilisation
        virtual bool supportsTimeStepIndependentPressureStabilisation() const
        {
            return true;
        }

        //- Update the stress at the face quadrature points.
        //  The high-order face quadrature does not exist on foam-extend
        void correctStressQuad();

        //- Finite-strain kinematics at the face quadrature points, held here
        //  rather than rebuilt per call because they are as large as the
        //  quadrature stress itself
        mutable autoPtr<CompactListList<tensor>> FQuadPtr_;
        mutable autoPtr<CompactListList<tensor>> FQuad0Ptr_;
        mutable autoPtr<CompactListList<tensor>> FinvQuadPtr_;
        mutable autoPtr<CompactListList<tensor>> FinvQuad0Ptr_;
        mutable autoPtr<CompactListList<scalar>> JQuadPtr_;
        mutable autoPtr<CompactListList<scalar>> JQuad0Ptr_;

        //- The same kinematics on the neighbour side of the material
        //  interfaces, with more than one material (see solidModel)
        mutable autoPtr<CompactListList<tensor>> FQuadNeiPtr_;
        mutable autoPtr<CompactListList<tensor>> FQuadNei0Ptr_;
        mutable autoPtr<CompactListList<tensor>> FinvQuadNeiPtr_;
        mutable autoPtr<CompactListList<tensor>> FinvQuadNei0Ptr_;
        mutable autoPtr<CompactListList<scalar>> JQuadNeiPtr_;
        mutable autoPtr<CompactListList<scalar>> JQuadNei0Ptr_;

        //- Construct impK from the framework
        tmp<volScalarField> makeImpK() const;

        //- Construct the implicit stiffness surface field
        tmp<surfaceScalarField> makeImpKf() const;

        //- Whether a field of the time a restart starts from can be read:
        //  this model writes what a restart needs and the field was written
        template<class GeoField>
        bool restartFieldFound(const word& name) const;

        //- Read a field of the time a restart starts from, if this model
        //  writes what a restart needs and the field was written
        template<class GeoField>
        tmp<GeoField> readRestartField(const word& name) const;

        //- Calculate the current face-area vectors
        tmp<surfaceVectorField> currentSf() const;

        //- Predict the fields for the next time-step based on the
        //  previous time-steps
        void predict();

        //- Allocate the reciprocal of the bulk modulus
        void makeRKappa() const;

        //- Return const access to the reciprocal of the bulk modulus
        const volScalarField& rKappa() const;

        //- Replace the volumetric part of the stress with the solved
        //  pressure. Both the residual and the linear predictor do this and
        //  they have to agree, so it lives here rather than at each of them
        void replaceVolumetricStress(const volScalarField& p);

        //- Somewhere for the law to put its volumetric response
        volScalarField& volumetricResponse() const;

        //- Enforce traction boundary conditions on the provided traction field
        void enforceTractionBoundaries
        (
            surfaceVectorField& force,             // force at the faces
            const volVectorField& D,               // displacement field
            const surfaceVectorField& nCurrent,    // deformed unit normals
            const surfaceScalarField& magSfCurrent // deformed area magnitudes
        ) const;

        //- Evolve the solid solver using the segregated implicit approach
        bool evolveImplicitSegregated();

        //- Evolve the solid solver using the PETSc nonlinear solver (SNES)
        //  A compact approximate Jacobian (same one as used by the segregated
        //  approach) is provided to PETSc. A Jacobian-free Krylov-Newton method
        //  works well with this approach
        bool evolveSnes();
        //- Disallow default bitwise copy construct
        nonLinGeomTotalLagTotalDispSolid
        (
            const nonLinGeomTotalLagTotalDispSolid&
        );

        //- Disallow default bitwise assignment
        void operator=(const nonLinGeomTotalLagTotalDispSolid&);


protected:

    // Protected member functions

#ifndef OPENFOAM_COM
        //- Return optional source per unit reference volume; empty (no
        //  source) by default
        virtual tmp<volVectorField> fvOptionsSource() const;
#endif

        //- Return nonlinear geometry enumerator
        virtual nonLinearGeometry::nonLinearType nonLinGeom() const
        {
            return nonLinearGeometry::TOTAL_LAGRANGIAN;
        }


public:

    //- Runtime type information
    TypeName("nonLinearGeometryTotalLagrangianTotalDisplacement");

    // Constructors

        //- Construct from components
        nonLinGeomTotalLagTotalDispSolid
        (
            Time& runTime,
            const word& region = dynamicFvMesh::defaultRegion
        );


    // Destructor

        virtual ~nonLinGeomTotalLagTotalDispSolid()
        {}


    // Member Functions

        // Access

            //- Each solidModel must indicate whether D or DD is the primary
            //  solution variable
            virtual volVectorField& solutionD()
            {
                // This model solves for D
                return D();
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
                Vec f,         // Residual
                const Vec x    // Solution
            );

            //- Form the Jacobian of the governing equation
            virtual label formJacobian
            (
                Mat jac,       // Jacobian
                const Vec x    // Solution
            );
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

} // End namespace solidModel

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
