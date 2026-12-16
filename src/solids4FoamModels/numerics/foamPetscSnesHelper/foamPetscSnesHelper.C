/*---------------------------------------------------------------------------* \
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

\*---------------------------------------------------------------------------*/

#ifdef USE_PETSC

#include "foamPetscSnesHelper.H"
#include "colouredFiniteDifferenceJacobian.H"
#include "petscErrorHandling.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(foamPetscSnesHelper, 0);


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

foamPetscSnesHelper::foamPetscSnesHelper
(
    const word& fieldName,
    fileName optionsFile,
    const fvMesh& mesh,
    const solutionLocation& location,
    const Switch stopOnPetscError,
    const Switch initialise,
    const dictionary& dict
)
:
    initialised_(initialise),
    fieldName_(fieldName),
    optionsFile_(optionsFile),
    stopOnPetscError_(stopOnPetscError),
    assembly_(mesh, location),
    solverPtr_(),
    divergedNoSolver_(false),
    snesNoSolver_(nullptr),
    fdJacobian_(false),
    fdJacobianCheck_(dict.lookupOrDefault<Switch>("jacobianCheck", false)),
    fdJacobianCheckTolerance_
    (
        dict.lookupOrDefault<scalar>("jacobianCheckTolerance", 1e-4)
    ),
    fdJacobianPtr_(),
    solverJacobianFn_(nullptr),
    solverJacobianCtx_(nullptr)
{
    const word jacobian(dict.lookupOrDefault<word>("jacobian", "compact"));

    if (jacobian == "colouredFiniteDifference")
    {
        fdJacobian_ = true;

        if (location != CELLS)
        {
            FatalIOErrorInFunction(dict)
                << "jacobian colouredFiniteDifference is implemented for "
                << "cell-centred unknowns only" << exit(FatalIOError);
        }

        Info<< "Jacobian: coloured finite differences of the residual"
            << endl;
    }
    else if (jacobian != "compact")
    {
        FatalIOErrorInFunction(dict)
            << "Unknown jacobian " << jacobian << ": valid options are "
            << "compact and colouredFiniteDifference" << exit(FatalIOError);
    }

    if (initialise)
    {
        foamPetscSnesSolver::initialisePetsc();
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

foamPetscSnesHelper::~foamPetscSnesHelper()
{}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

PetscErrorCode foamPetscSnesHelper::formJacobianFiniteDifference
(
    SNES snes,
    Vec x,
    Mat jac,
    Mat B,
    void* ctx
)
{
    foamPetscSnesHelper& helper = *static_cast<foamPetscSnesHelper*>(ctx);

    // The solver's callback assembles the compact Jacobian into B
    CHKERRQ
    (
        helper.solverJacobianFn_(snes, x, jac, B, helper.solverJacobianCtx_)
    );

    helper.applyFiniteDifferenceJacobian(B, x);

    return 0;
}


void foamPetscSnesHelper::applyFiniteDifferenceJacobian(Mat B, const Vec x)
{
    if (fdJacobianPtr_.empty())
    {
        fdJacobianPtr_.reset
        (
            new colouredFiniteDifferenceJacobian("jacobian", *this)
        );
    }

    // Rebuild at every Jacobian evaluation: how often the Jacobian is
    // evaluated is controlled by the SNES options (-snes_lag_jacobian and
    // -snes_lag_jacobian_persists)
    colouredFiniteDifferenceJacobian& fdJacobian = fdJacobianPtr_();
    fdJacobian.apply(B, x, true);

    // The first build is always checked: a residual that depends on cells
    // beyond two layers, or is not differentiable, gives a wrong Jacobian
    const bool firstBuild = (fdJacobian.nBuilds() == 1);

    if (!firstBuild && !fdJacobianCheck_)
    {
        return;
    }

    const scalar relErr = fdJacobian.check(x);

    if
    (
        colouredFiniteDifferenceJacobian::directionalCheckPasses
        (
            relErr, fdJacobianCheckTolerance_
        )
    )
    {
        return;
    }

    // directionalCheckError returns GREAT when the check cannot be
    // evaluated (the cause is in its warning)
    if (relErr == GREAT)
    {
        FatalErrorInFunction
            << "The directional check of the finite-difference Jacobian "
            << "could not be evaluated (see the warning above): a norm is not "
            << "finite, or the residual does not change along the check "
            << "direction. Use jacobian compact" << exit(FatalError);
    }

    if (firstBuild)
    {
        FatalErrorInFunction
            << "The finite-difference Jacobian differs from a directional "
            << "derivative of the residual by " << relErr
            << " (jacobianCheckTolerance " << fdJacobianCheckTolerance_
            << "). The residual depends on cells beyond the two-layer "
            << "stencil or is not differentiable: use jacobian compact"
            << exit(FatalError);
    }

    // A later build (jacobianCheck yes) can fail where the residual has a
    // kink, e.g. where a plastic law crosses the yield surface between x and
    // x + h v, although the finite-difference Jacobian is still a good
    // approximation: warn instead of stopping
    WarningInFunction
        << "The finite-difference Jacobian (build " << fdJacobian.nBuilds()
        << ") differs from a directional derivative of the residual by "
        << relErr << " (jacobianCheckTolerance " << fdJacobianCheckTolerance_
        << "). This is expected where the residual is not differentiable, "
        << "e.g. at the yield surface of a plastic law" << endl;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void foamPetscSnesHelper::customiseSolver(SNES snes)
{
    if (!fdJacobian_)
    {
        return;
    }

    PetscErrorCode (*fn)(SNES, Vec, Mat, Mat, void*) = nullptr;
    void* ctx = nullptr;
    AssertPETSc(SNESGetJacobian(snes, nullptr, nullptr, &fn, &ctx));

    // This is called before every solve: wrap the callback only once per
    // SNES object
    if (fn == formJacobianFiniteDifference)
    {
        return;
    }

    if (!fn)
    {
        FatalErrorInFunction
            << "The SNES object has no Jacobian callback to wrap"
            << abort(FatalError);
    }

    solverJacobianFn_ = fn;
    solverJacobianCtx_ = ctx;

    // Null matrices keep the current ones
    AssertPETSc
    (
        SNESSetJacobian
        (
            snes, nullptr, nullptr, formJacobianFiniteDifference, this
        )
    );
}


void foamPetscSnesHelper::resetCustomSolverState()
{
    fdJacobianPtr_.clear();
    solverJacobianFn_ = nullptr;
    solverJacobianCtx_ = nullptr;
}



foamPetscSnesSolver& foamPetscSnesHelper::solver()
{
    if (solverPtr_.empty())
    {
        if (!initialised_)
        {
            FatalErrorInFunction
                << "The " << fieldName_ << " system cannot be solved because "
                << "the foamPetscSnesHelper object was not initialised during "
                << "construction" << abort(FatalError);
        }

        solverPtr_.set
        (
            new foamPetscSnesSolver
            (
                *this,
                fieldName_,
                optionsFile_,
                assembly_.mesh(),
                stopOnPetscError_
            )
        );
    }

    return solverPtr_();
}


label foamPetscSnesHelper::initialiseJacobian
(
    Mat& jac,
    const fvMesh& mesh,
    const label blockSize,
    const bool createMat,
    const bool wideStencil
) const
{
    if (&mesh != &assembly_.mesh())
    {
        FatalErrorInFunction
            << "The mesh " << mesh.name() << " is not the mesh of this "
            << "helper: use the helper of the mesh" << abort(FatalError);
    }

    return assembly_.initialiseJacobian
    (
        jac, blockSize, createMat, wideStencil
    );
}


label foamPetscSnesHelper::initialiseSolution
(
    Vec& x,
    const fvMesh& mesh,
    const label blockSize,
    const bool createVec
) const
{
    if (&mesh != &assembly_.mesh())
    {
        FatalErrorInFunction
            << "The mesh " << mesh.name() << " is not the mesh of this "
            << "helper: use the helper of the mesh" << abort(FatalError);
    }

    return assembly_.initialiseSolution(x, blockSize, createVec);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //

#endif // #ifdef USE_PETSC
