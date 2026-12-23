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

Description
    Function for checking convergence.

Author
    Philip Cardiff, UCD.

\*---------------------------------------------------------------------------*/

#ifndef checkConvergence_H
#define checkConvergence_H

#include "solidModel.H"
#include "fvMatrices.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    //- Simple container for convergence parameters
    struct convergenceParameters
    {
        scalar rTol_;
        scalar aTol_;
        scalar sTol_;
        scalar divTol_;
        label maxIterations_;
        label writeResidualFrequency_;
        Switch writeConvergedReason_;
        Switch stopOnError_;
    };


    //- Construct and return a convergenceParameters struct given a dict
    convergenceParameters readConvergenceParameters(const dictionary& dict);

    //- Is the norm finite, i.e. neither NaN nor infinite?
    //  The bits are examined, rather than calling std::isfinite, which GCC
    //  replaces with "true" under -ffast-math. Clang-based compilers may
    //  remove this test too with that flag, which solids4foam does not set
    bool isFiniteNorm(const scalar norm);

    //- Stop with a FatalError if the norm is NaN or infinite
    //  For the convergence checks: a comparison with NaN is always false, so
    //  NaN can pass as converged, or be dropped by max and min
    void checkFiniteNorm(const word& name, const scalar norm);

    //- Solve the equation and return the initial residual norm
    //  In foam-extend, solve() returns the largest residual of the components,
    //  and a NaN component can be lost in this maximum: each component of the
    //  residual is therefore checked before the solve, with a FatalError if it
    //  is not finite.
    //  In the other variants, NaN in any component gives a NaN norm, which
    //  checkConvergence detects
    scalar solveResidualNorm(fvVectorMatrix& eqn);

    //- Convergence check gievn a convergenceParameters struct
    bool checkConvergence
    (
        const scalar currentResidualNorm,
        const scalar initialResidualNorm,
        const scalar deltaXNorm,
        const scalar xNorm,
        const label iteration,
        const convergenceParameters& param
    );

    //- Convergence check given all settings
    //  Determines whether the nonlinear solver has converged based on
    //  various criteria, including residual norms, step norms, and
    //  iteration limits.
    //  Similar approach to PETSc SNES solver.
    //  A NaN or infinite norm is always a FatalError, whatever stopOnError is.
    //  Arguments:
    //  - currentResidualNorm: The 2-norm of the current residual,
    //    indicating the deviation of the current solution from equilibrium.
    //  - initialResidualNorm: The 2-norm of the initial residual, used to
    //    evaluate relative convergence.
    //  - deltaXNorm: The 2-norm of the last step (increment in the
    //    solution vector) taken by the solver.
    //  - xNorm: The 2-norm of the current solution vector, used to scale
    //    the step tolerance for relative checks.
    //  - iteration: The current iteration count of the nonlinear solver.
    //  - maxIterations: The maximum number of allowed iterations before
    //    the solver terminates.
    //  - rtol: The relative residual norm tolerance. Convergence is
    //    achieved if the current residual is less than
    //    rtol*initialResidualNorm.
    //  - atol: The absolute residual norm tolerance. Convergence is
    //    achieved if the current residual is less than atol.
    //  - stol: The relative step norm tolerance. Convergence is achieved
    //    if deltaXNorm is less than stol*xNorm.
    //  - divtol: The divergence tolerance. If the current residual norm
    //    grows beyond divtol*initialResidualNorm, the solver is
    //    considered diverged.
    //  - writeResidualFrequency: Frequency at which the residuals are
    //    printed to the console. Set to 0 or a negative number to disable
    //    output.
    bool checkConvergence
    (
        const scalar currentResidualNorm,
        const scalar initialResidualNorm,
        const scalar deltaXNorm,
        const scalar xNorm,
        const label iteration,
        const label maxIterations,
        const scalar rtol,
        const scalar atol,
        const scalar stol,
        const scalar divtol,
        const label writeResidualFrequency,
        const bool writeConvergedReason,
        const bool stopOnError = true
    );


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
