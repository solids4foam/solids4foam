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
    foamPetscSnesHelper

Description
    Helper class for models that are solved with the PETSc nonlinear solver
    (SNES).

    A model uses this SNES interface by deriving from this class and defining
    the functions of the petscSnesSystem interface, principally:
    1. formResidual
       This should return the residual (imbalance) of the governing equations
       for the given solution vector
    2. formJacobian
       This should return the Jacobian (or an approximation of it) of the
       residual with respect to the solution vector.
       A Newton-Krylov method can work well with a compact stencil
       approximation of the Jacobian, e.g. fvm::laplacian.

    The helper combines two components, which can also be used on their own:
    - a foamPetscMeshAssembly, which numbers the unknowns of the model mesh
      and assembles fvMatrix and other operator coefficients into PETSc
      matrices and vectors;
    - a foamPetscSnesSolver, which holds the PETSc SNES objects and solves the
      system. It is created on first use, so a model whose residual and
      Jacobian are only used as blocks of a larger system, e.g. by the
      monolithic fluid-solid interaction coupling, holds no SNES objects.

Author
    Philip Cardiff, UCD.

SourceFiles
    foamPetscSnesHelper.C
    foamPetscSnesHelperEnums.C

\*---------------------------------------------------------------------------*/

#ifndef foamPetscSnesHelper_H
#define foamPetscSnesHelper_H

#ifdef USE_PETSC

#include "petscSnesSystem.H"
#include "foamPetscMeshAssembly.H"
#include "foamPetscSnesSolver.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class colouredFiniteDifferenceJacobian;

/*---------------------------------------------------------------------------*\
                     Class foamPetscSnesHelper Declaration
\*---------------------------------------------------------------------------*/

class foamPetscSnesHelper
:
    public petscSnesSystem
{
public:

        //- Location of the solution unknowns
        typedef foamPetscMeshAssembly::solutionLocation solutionLocation;

        //- The solution locations, as foamPetscSnesHelper::CELLS etc.
        static constexpr solutionLocation CELLS =
            foamPetscMeshAssembly::CELLS;
        static constexpr solutionLocation POINTS =
            foamPetscMeshAssembly::POINTS;
        static constexpr solutionLocation NONE =
            foamPetscMeshAssembly::NONE;

        //- Solution location names
#ifdef OPENFOAM_COM
        static const Enum<solutionLocation>& solutionLocationNames_;
#else
        static const NamedEnum<solutionLocation, 3>& solutionLocationNames_;
#endif


private:

    // Private data

        //- Was PETSc initialised, i.e. can this system be solved?
        const Switch initialised_;

        //- Name of the solution field used to look up PETSc options
        const word fieldName_;

        //- Default PETSc options file used when fvSolution does not define
        //  this solver
        const fileName optionsFile_;

        //- Flag to set whether the solver stops when PETSc SNES returns an
        //  error
        const Switch stopOnPetscError_;

        //- Assembly of the mesh discretisation into PETSc objects
        foamPetscMeshAssembly assembly_;

        //- Solver, created at construction if the helper is initialised
        autoPtr<foamPetscSnesSolver> solverPtr_;

        //- Diverged flag of a helper without a solver (initialise = false),
        //  which, as before the split into components, can be read and
        //  written
        bool divergedNoSolver_;

        //- Null SNES handle returned by snes() for a helper without a solver
        SNES snesNoSolver_;

        //- Replace the compact approximate Jacobian by a coloured
        //  finite-difference Jacobian of the residual
        //  ("jacobian colouredFiniteDifference")
        Switch fdJacobian_;

        //- Check every finite-difference Jacobian build against a
        //  directional derivative of the residual, not only the first
        Switch fdJacobianCheck_;

        //- Largest relative difference accepted by the directional check
        scalar fdJacobianCheckTolerance_;

        //- Coloured finite-difference Jacobian, created on the first
        //  Jacobian evaluation and cleared when the SNES object is rebuilt
        autoPtr<colouredFiniteDifferenceJacobian> fdJacobianPtr_;

        //- The solver's Jacobian callback and its context, which
        //  customiseSolver wraps when the finite-difference Jacobian is
        //  selected
        PetscErrorCode (*solverJacobianFn_)(SNES, Vec, Mat, Mat, void*);
        void* solverJacobianCtx_;


    // Private Member Functions

        //- Jacobian callback set by customiseSolver when the
        //  finite-difference Jacobian is selected: calls the solver's
        //  callback, which assembles the compact Jacobian into B, and then
        //  replaces B by the finite-difference Jacobian at x
        static PetscErrorCode formJacobianFiniteDifference
        (
            SNES snes,
            Vec x,
            Mat jac,
            Mat B,
            void* ctx
        );

        //- Replace the assembled compact Jacobian B by the coloured
        //  finite-difference Jacobian at x, and check it against a
        //  directional derivative of the residual: always on the first
        //  build, and on every build with jacobianCheck
        void applyFiniteDifferenceJacobian(Mat B, const Vec x);

        //- Disallow default bitwise copy construct
        foamPetscSnesHelper(const foamPetscSnesHelper&);

        //- Disallow default bitwise assignment
        void operator=(const foamPetscSnesHelper&);


public:

    //- Runtime type information
    TypeName("foamPetscSnesHelper");


    // Constructors

        //- Construct from components
        //
        //  Parameters:
        //    solution field name - Name of the solution field used to look up
        //                          PETSc options from fvSolution
        //    optionsFile         - PETSc options file address
        //    mesh                - Used to access the number of cells or points
        //                          and global syncing activities for points,
        //                          and fvSolution solvers dictionary
        //    location            - Optional: Location of the solution unknowns
        //                          This is used to determine the
        //                          local-to-global mapping
        //    stopOnPetscError    - Optional: Give a FatalError when PETSc
        //                          returns an error
        //    initialise          - Optional: Initialise PETSc so that the
        //                          system can be solved with solve()
        //    dict                - Optional: Jacobian settings ("jacobian",
        //                          "jacobianCheck",
        //                          "jacobianCheckTolerance")
        foamPetscSnesHelper
        (
            const word& fieldName,
            fileName optionsFile,
            const fvMesh& mesh,
            const solutionLocation& location = solutionLocation::CELLS,
            const Switch stopOnPetscError = true,
            const Switch initialise = true,
            const dictionary& dict = dictionary::null
        );


    //- Destructor
    virtual ~foamPetscSnesHelper();


    // Member Functions

        // Access

            //- Return the assembly component
            const foamPetscMeshAssembly& assembly() const
            {
                return assembly_;
            }

            //- Return the solver component, creating it on first use
            foamPetscSnesSolver& solver();

            //- Non-const access to the PETSc solution vector
            Vec solution()
            {
                return solver().solution();
            }

            //- Non-const access to the PETSc solution backup vector
            Vec solutionBackup()
            {
                return solver().solutionBackup();
            }

            //- Return a reference to the snes object, creating the solver
            //  if the helper is initialised; a null handle otherwise
            SNES& snes()
            {
                return initialised_ ? solver().snes() : snesNoSolver_;
            }

            //- Return the stopOnPetscError flag
            Switch stopOnPetscError() const
            {
                return stopOnPetscError_;
            }

            //- Return true if the last SNES solve diverged
            //  Does not create the solver, as a model that is only a block of
            //  a larger system has none
            bool diverged() const
            {
                return
                    solverPtr_.valid()
                  ? solverPtr_->diverged()
                  : divergedNoSolver_;
            }

            //- Non-const access to the diverged flag of the solver, creating
            //  the solver if the helper is initialised
            bool& diverged()
            {
                return initialised_ ? solver().diverged() : divergedNoSolver_;
            }

            //- Const access to the global index object
            const globalIndex& globalCells() const
            {
                return assembly_.globalCells();
            }

            //- Const access to the global point object
            const globalPointIndices& globalPoints() const
            {
                return assembly_.globalPoints();
            }

            //- Return true if the solve function has been called
            bool snesHasRun() const
            {
                return solverPtr_.valid() && solverPtr_->snesHasRun();
            }


        // Edit

            //- Store the solution to the solution backup
            void storeSolutionBackup()
            {
                solver().storeSolutionBackup();
            }

            //- Reset the solution and snes object
            void resetSnes()
            {
                solver().resetSnes();
            }

            //- Reset retry-sensitive SNES/KSP state while preserving the
            //  solution vector
            void resetSnesSolverState()
            {
                if (solverPtr_.valid())
                {
                    solverPtr_->resetSnesSolverState();
                }
            }

            //- Call the PETSc SNES solve function and check its convergence
            //  See foamPetscSnesSolver::solve
            int solve(const bool returnOnSnesError = false)
            {
                return solver().solve(returnOnSnesError);
            }

            //- With the finite-difference Jacobian, wrap the solver's
            //  Jacobian callback so that it replaces the assembled compact
            //  Jacobian by the finite-difference one (see
            //  petscSnesSystem::customiseSolver). How often the Jacobian is
            //  evaluated, and so rebuilt, follows the PETSc options
            //  snes_lag_jacobian and snes_lag_jacobian_persists. A derived
            //  class that overrides this function must call it
            virtual void customiseSolver(SNES snes);

            //- Clear the finite-difference Jacobian, whose pattern and
            //  colouring belong to the previous SNES Jacobian (see
            //  petscSnesSystem::resetCustomSolverState). A derived class that
            //  overrides this function must call it
            virtual void resetCustomSolverState();

            // The petscSnesSystem functions initialiseJacobian(Mat&),
            // initialiseSolution(Vec&), formResidual and formJacobian are
            // defined by the derived class
            using petscSnesSystem::initialiseJacobian;
            using petscSnesSystem::initialiseSolution;

            //- Initialise a Jacobian based on the compact stencil of the mesh
            //  with the given blockSize (number of scalar equations per cell)
            //  The mesh must be the mesh of this helper
            //  wideStencil: see foamPetscMeshAssembly::initialiseJacobian
            label initialiseJacobian
            (
                Mat& jac,
                const fvMesh& mesh,
                const label blockSize,
                // MatCreate or similar should be called
                const bool createMat = true,
                const bool wideStencil = false
            ) const;

            //- Initialise the solution vector based on the mesh and blockSize
            //  The mesh must be the mesh of this helper
            label initialiseSolution
            (
                Vec& x,
                const fvMesh& mesh,
                const label blockSize,
                const bool createVec = true  // VecCreate or similar should be
                                             // called
            ) const;


        // Assembly
        // These forward to foamPetscMeshAssembly, where the arguments are
        // described in full

            //- Inserts the OpenFOAM fvMatrix 'fvM' into the PETSc matrix 'jac'.
            //  Converts the finite volume matrix into block coefficients using
            //  the specified row and column offsets (rowOffset, colOffset)
            //  within each block.
            //  nScalarEqns indicates the number of scalar equations to add,
            //  e.g. 3 for a 3-D vector equation, 2 for 2-D vector equation, 1
            //  for a scalar equation
            //  A non-zero return value indicates an error.
            template<class Type>
            label InsertFvMatrixIntoPETScMatrix
            (
                fvMatrix<Type>& fvM,
                Mat jac,
                const label rowOffset,
                const label colOffset,
                const label nScalarEqns
            ) const
            {
                return assembly_.InsertFvMatrixIntoPETScMatrix
                (
                    fvM, jac, rowOffset, colOffset, nScalarEqns
                );
            }

            //- Inserts least squares gradient into a PETSc matrix at location
            //  (rowOffset, colOffset) within the block
            //  Only implemented for the gradient of a scalar, e.g. grad(p)
            //  The coefficients are scaled by scale; the default -1 inserts
            //  -grad(p), as the former default flipSign = true did
            label InsertFvmGradIntoPETScMatrix
            (
                const volScalarField& p,
                Mat jac,
                const label rowOffset,
                const label colOffset,
                const label nScalarEqns,
                const scalar scale = -1.0
            ) const
            {
                return assembly_.InsertFvmGradIntoPETScMatrix
                (
                    p, jac, rowOffset, colOffset, nScalarEqns, scale
                );
            }

            //- The flipSign argument is now a scale factor: a bool would be
            //  converted silently (true to +1, false to 0), so it is refused
            label InsertFvmGradIntoPETScMatrix
            (
                const volScalarField&,
                Mat,
                const label,
                const label,
                const label,
                const bool flipSign
            ) const = delete;

            //- Insert V*div(gamma*Sf & interpolate(grad(p))) into a PETSc
            //  matrix: the gradient-interpolation part of the pressure
            //  stabilisation
            label InsertFvcDivGradInterpolateIntoPETScMatrix
            (
                const volScalarField& p,
                const surfaceScalarField& gamma,
                Mat jac,
                const label rowOffset,
                const label colOffset,
                const scalar scale = 1.0
            ) const
            {
                return assembly_.InsertFvcDivGradInterpolateIntoPETScMatrix
                (
                    p, gamma, jac, rowOffset, colOffset, scale
                );
            }

            //- Insert the missing tensor part of the linearisation of
            //  div(phi,U) into a PETSc matrix, where phi = Sf & Uf.
            //  The caller inserts the segregated fvm::div(phi,U) itself.
            //  An upwind discretisation is assumed
            label InsertFvmDivPhiUIntoPETScMatrix
            (
                const volVectorField& U,
                const surfaceScalarField& phi,
                Mat jac,
                const label rowOffset,
                const label colOffset,
                const label nScalarEqns,
                const scalar scale = -1.0
            ) const
            {
                return assembly_.InsertFvmDivPhiUIntoPETScMatrix
                (
                    U, phi, jac, rowOffset, colOffset, nScalarEqns, scale
                );
            }

            //- The flipSign argument is now a scale factor: a bool would be
            //  converted silently (true to +1, false to 0), so it is refused
            label InsertFvmDivPhiUIntoPETScMatrix
            (
                const volVectorField&,
                const surfaceScalarField&,
                Mat,
                const label,
                const label,
                const label,
                const bool flipSign
            ) const = delete;

            //- Insert div(U) into the scalar p equation of a PETSc matrix.
            //  The coefficients are scale times those of -V*div(U); the
            //  default scale = 1 gives those of the former default
            //  flipSign = false
            label InsertFvmDivUIntoPETScMatrix
            (
                const volScalarField& p,
                const volVectorField& U,
                Mat jac,
                const label rowOffset,
                const label colOffset,
                const label nScalarEqns,
                const scalar scale = 1.0
            ) const
            {
                return assembly_.InsertFvmDivUIntoPETScMatrix
                (
                    p, U, jac, rowOffset, colOffset, nScalarEqns, scale
                );
            }

            //- The flipSign argument is now a scale factor: a bool would be
            //  converted silently (true to +1, false to 0), so it is refused
            label InsertFvmDivUIntoPETScMatrix
            (
                const volScalarField&,
                const volVectorField&,
                Mat,
                const label,
                const label,
                const label,
                const bool flipSign
            ) const = delete;

            //- Extract a subset of components a raw scalar array 'x' into the
            //  OpenFOAM field 'vf'. The array 'x' is organized in blocks of
            //  'xBlockSize' scalars per block, and extraction begins at the
            //  specified 'offset'. If 'compIndices' is empty, all components
            //  are copied.
            template<class Type>
            void ExtractFieldComponents
            (
                const PetscScalar *x,
                Field<Type>& vf,
                const label offset,
                const label xBlockSize,
                const labelList& compIndices = labelList()
            ) const
            {
                assembly_.ExtractFieldComponents
                (
                    x, vf, offset, xBlockSize, compIndices
                );
            }

            //- Same as above, but takes a PETSc "Vec x" instead of a raw
            //  PetscScalar array pointer. The xBlockSize is looked up
            //  from "Vec x"
            //  Do NOT use this function if x has a non-constant block size
            template<class Type>
            void ExtractFieldComponents
            (
                const Vec x,
                Field<Type>& vf,
                const label offset,
                const labelList& compIndices = labelList()
            ) const
            {
                assembly_.ExtractFieldComponents(x, vf, offset, compIndices);
            }

            //- Inserts a subset of components from the OpenFOAM field 'vf' into
            //  a raw scalar array 'x'. The array 'x' is organized in blocks of
            //  'xBlockSize' scalars per block, and insertion begins at the
            //  specified 'offset'. If 'compIndices' is empty, all components
            //  are copied.
            template<class Type>
            void InsertFieldComponents
            (
                const Field<Type>& vf,
                PetscScalar *x,
                const label offset,
                const label xBlockSize,
                const labelList& compIndices = labelList()
            ) const
            {
                assembly_.InsertFieldComponents
                (
                    vf, x, offset, xBlockSize, compIndices
                );
            }

            //- Same as above, but takes a PETSc "Vec x" instead of a raw
            //  PetscScalar array pointer. The xBlockSize is looked up
            //  from "Vec x"
            //  Do NOT use this function if x has a non-constant block size
            template<class Type>
            void InsertFieldComponents
            (
                const Field<Type>& vf,
                Vec x,
                const label offset,
                const labelList& compIndices = labelList()
            ) const
            {
                assembly_.InsertFieldComponents(vf, x, offset, compIndices);
            }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#else  // !USE_PETSC

// Minimal opaque PETSc types so signatures compile without PETSc headers
typedef struct _p_Mat*  Mat;
typedef struct _p_Vec*  Vec;
typedef struct _p_SNES* SNES;

#include "Switch.H"
#include "word.H"
#include "fileName.H"
#include "fvMesh.H"
#include "List.H"
#include "label.H"

// Keep it in the Foam namespace like the real one
namespace Foam
{

class foamPetscSnesHelper
{
public:
    // Same enum so downstream code compiles
    enum solutionLocation { CELLS, POINTS, NONE };

#ifdef OPENFOAM_COM
    //- Names of the solution locations
    static const Enum<solutionLocation> solutionLocationNames_;
#else
    static const NamedEnum<solutionLocation, 3> solutionLocationNames_;
#endif

    //- Construct with the same signature as the PETSc version; does nothing
    foamPetscSnesHelper
    (
        const word& /*fieldName*/,
        fileName /*optionsFile*/,
        const fvMesh& /*mesh*/,
        const solutionLocation& /*location*/ = solutionLocation::CELLS,
        const Switch /*stopOnPetscError*/ = true,
        const Switch /*initialise*/ = true,
        const dictionary& /*dict*/ = dictionary::null
    )
    {}

    //- Destructor
    virtual ~foamPetscSnesHelper() {}

    //- Stop with an error: solids4foam was built without PETSc
    int solve(const bool /*returnOnSnesError*/ = false)
    {
        FatalErrorInFunction
            << "PETSc support disabled at compile time (USE_PETSC not defined)"
            << abort(FatalError);
        return -1;
    }

    //- Stop with an error: solids4foam was built without PETSc
    SNES& snes()
    {
        FatalErrorInFunction
            << "PETSc support disabled at compile time"
            << abort(FatalError);
        static SNES dummy = nullptr; // never reached
        return dummy;
    }

    // The system functions, so that the derived models compile without
    // PETSc; they are not called
    virtual label initialiseJacobian(Mat& /*jac*/) { return 0; }
    virtual label initialiseSolution(Vec& /*x*/) { return 0; }
    virtual label formResidual(Vec /*f*/, const Vec /*x*/) { return 0; }
    virtual label formJacobian(Mat /*jac*/, const Vec /*x*/) { return 0; }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


} // namespace Foam

#endif // #ifndef USE_PETSC

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
