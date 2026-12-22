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
    along with solids4foam. If not, see <http://www.gnu.org/licenses/>.

Description
    Implicit functions for cell-centre high order finite volume calculations:
    High Order Finite Volume Matrix (hofvm).

SourceFiles
    hofvm.C

Author
    Ivan Batistic, UCD.
    Philip Cardiff, UCD.

\*---------------------------------------------------------------------------*/

#ifndef hofvm_H
#define hofvm_H

#ifdef USE_PETSC

#include <petscsnes.h>
#include "tensor.H"
#include "fvMatrices.H"
#include "volFields.H"
#include "leastSquaresScheme.H"
#include "mat66.H"
#include "foamPetscSnesHelper.H"

namespace Foam
{

namespace hofvm
{

    //- Laplacian coefficient
    tensor laplacianCoeff
    (
        const scalar& gamma,
        const scalar& quadWeight,
        const vector& gradInterpCoeff,
        const vector& faceNormal
    );

    //- Laplacian transpose coefficient
    tensor laplacianTransposeCoeff
    (
        const scalar& gamma,
        const scalar& quadWeight,
        const vector& gradInterpCoeff,
        const vector& faceNormal
    );

    //- Laplacian trace coefficient
    tensor laplacianTraceCoeff
    (
        const scalar& gamma,
        const scalar& quadWeight,
        const vector& gradInterpCoeff,
        const vector& faceNormal
    );

    //- Inertia term of the approximate Jacobian: fvm::d2dt2, without the
    //  stencil coupling of the cell averaging in hofvc::d2dt2. The coupling
    //  is added by cellAverageIntoPETScMatrix
    tmp<fvVectorMatrix> d2dt2(const volVectorField& D);

    //- Add the cell averaging of the inertia and damping terms to the PETSc
    //  matrix. The residual holds the cell averages of these terms
    //  (hofvc::d2dt2 and hofvc::ddt), which couple each cell to the cells in
    //  its stencil. diagCoeffs are the diagonal coefficients of the terms
    //  as inserted for the cell values, for example the diagonal of
    //  -rho*hofvm::d2dt2(D). This function adds the difference between the
    //  averaged and the diagonal form: diagCoeffs[i]*(w_ij - delta_ij), where
    //  w_ij are the cell-average coefficients of cell i. The matrix must have
    //  the stencil sparsity set by hofvm::initialiseJacobian. Nothing is
    //  added for cell-average unknowns or when the coefficients are zero
    void cellAverageIntoPETScMatrix
    (
        Mat jac,
        const foamPetscSnesHelper& petscSnesHelper,
        const leastSquaresScheme& reconstruction,
        const scalarField& diagCoeffs,
        const label rowOffset = 0,
        const label colOffset = 0
    );

    //- Initialise the Jacobian matrix
    //  This procedure should set the size and non-zero structure of
    //  the matrix
    label initialiseJacobian
    (
        Mat& jac,
        const foamPetscSnesHelper& petscSnesHelper,
        const leastSquaresScheme& reconstruction,
        const volVectorField& D,
        const label blockSize,
        const bool createMat = true
    );

    // Add coefficients to the PETSc matrix for the Laplacian.
    //  interfaceOwnerWeight, required with more than one material, is the
    //  owner side's weight of each face between two materials (on a
    //  processor face, this processor's side), as the residual combines the
    //  two sides' tractions; the same applies to the transpose and trace
    //  below
    void laplacianIntoPETScMatrix
    (
        Mat jac,
        const foamPetscSnesHelper& petscSnesHelper,
        const leastSquaresScheme& reconstruction,
        const volVectorField& D,
        const volScalarField& diffusivity,
        const surfaceScalarField* interfaceOwnerWeight = nullptr,
        const label rowOffset = 0,
        const label colOffset = 0
     );

    // Add coefficients to the PETSc matrix for the Laplacian transpose
    void laplacianTransposeIntoPETScMatrix
    (
        Mat jac,
        const foamPetscSnesHelper& petscSnesHelper,
        const leastSquaresScheme& reconstruction,
        const volVectorField& D,
        const volScalarField& diffusivity,
        const surfaceScalarField* interfaceOwnerWeight = nullptr,
        const label rowOffset = 0,
        const label colOffset = 0
    );

    // Add coefficients to the matrix for the Laplacian trace
    //- Add the linearisation of div(sigma) to the PETSc matrix using a full
    //  fourth-order material tangent, rather than the three isotropic kernels
    //  driven by a back-derived mu and lambda.
    //  materialTangent must be indexed by mesh face index and sized
    //  mesh.nFaces(): internal faces first, then boundary faces in patch
    //  order, which is the standard OpenFOAM face numbering.
    //  For an isotropic tangent this is identical to summing
    //  laplacianIntoPETScMatrix, laplacianTransposeIntoPETScMatrix and
    //  laplacianTraceIntoPETScMatrix with the corresponding mu and lambda
    void divSigmaIntoPETScMatrix
    (
        Mat jac,
        const foamPetscSnesHelper& petscSnesHelper,
        const leastSquaresScheme& reconstruction,
        const volVectorField& D,
        const List<mat66>& materialTangent,
        const label rowOffset = 0,
        const label colOffset = 0
    );

    void laplacianTraceIntoPETScMatrix
    (
        Mat jac,
        const foamPetscSnesHelper& petscSnesHelper,
        const leastSquaresScheme& reconstruction,
        const volVectorField& D,
        const volScalarField& diffusivity,
        const surfaceScalarField* interfaceOwnerWeight = nullptr,
        const label rowOffset = 0,
        const label colOffset = 0
    );

    //- Add the high-order alpha-stabilisation derivative to the PETSc matrix
    //  Serial implementation; for now no contribution is inserted in parallel.
    //  interfaceStabMultiplier, required with more than one material, is the
    //  factor by which the residual scales the stabilisation of each face
    //  between two materials, internal and processor
    void insertAlphaStabIntoPETScMatrix
    (
        Mat jac,
        const foamPetscSnesHelper& petscSnesHelper,
        const leastSquaresScheme& reconstruction,
        const volVectorField& D,
        const surfaceScalarField& diffusivity,
        const scalar scaleFactor,
        const surfaceScalarField* interfaceStabMultiplier = nullptr,
        const label rowOffset = 0,
        const label colOffset = 0
    );

} // End namespace hofvm

} // End namespace Foam

#endif

#endif

// ************************************************************************* //
