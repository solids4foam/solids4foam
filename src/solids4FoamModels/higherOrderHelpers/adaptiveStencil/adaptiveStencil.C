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

\*---------------------------------------------------------------------------*/

#include "adaptiveStencil.H"
#include "fvMesh.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "compatibilityFunctions.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::adaptiveStencil::adaptiveStencil
(
    const dictionary& schemeDict,
    const label nTerms
)
:
    active_(schemeDict.found("adaptiveStencilCoeffs")),
    maxConditionNumber_(GREAT),
    extraCellsPerPass_(max(label(1), nTerms/2)),
    maxExtraCells_(3*nTerms)
{
    if (active_)
    {
        const dictionary& dict = schemeDict.subDict("adaptiveStencilCoeffs");

        maxConditionNumber_ = readScalar(dict.lookup("maxConditionNumber"));
        maxExtraCells_ =
            dict.lookupOrDefault<label>("maxExtraCells", maxExtraCells_);

        // The comparison is written so that not-a-number is refused too
        if (!(maxConditionNumber_ > 1.0 && maxConditionNumber_ < GREAT))
        {
            FatalErrorInFunction
                << "maxConditionNumber should be finite and larger than 1, "
                << "but it is set to " << maxConditionNumber_
                << abort(FatalError);
        }

        if (maxExtraCells_ < 1)
        {
            FatalErrorInFunction
                << "maxExtraCells should be positive, but it is set to "
                << maxExtraCells_ << abort(FatalError);
        }

        // A stencil cannot hold more cells than the mesh, so a very large
        // value means no limit. It is limited here, as the largest stencil
        // size, which is calculated from it, would overflow otherwise
        maxExtraCells_ = min(maxExtraCells_, labelMax/4);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar Foam::adaptiveStencil::conditionEstimate
(
    const Eigen::MatrixXd& Q,
    const Eigen::DiagonalMatrix<double, Eigen::Dynamic>& W,
    const UList<FixedList<label, 3>>& exponents,
    const bool twoD
) const
{
    // The least-squares system is underdetermined
    if (Q.cols() < Q.rows())
    {
        return GREAT;
    }

    // Weighted least-squares matrix
    Eigen::MatrixXd Qhat = Q*W.diagonal().cwiseSqrt().asDiagonal();

    const Eigen::VectorXd termNorm = Qhat.rowwise().norm();

    // Norm of the constant term, and the norms of the linear terms relative
    // to it, which are the extents of the stencil in the coordinate
    // directions. The third exponent is not used in two dimensions
    const label nDirections = twoD ? 2 : 3;
    const scalar constantNorm = Foam::sqrt(W.diagonal().sum()) + VSMALL;
    vector extent(vector::zero);

    forAll(exponents, termI)
    {
        label order = 0;
        label direction = 0;

        for (label dirI = 0; dirI < nDirections; ++dirI)
        {
            order += exponents[termI][dirI];

            if (exponents[termI][dirI] > 0)
            {
                direction = dirI;
            }
        }

        if (order == 1)
        {
            extent[direction] = termNorm[termI]/constantNorm;
        }
    }

    // A term is not seen by the stencil if its norm is negligible next to
    // the norm that the extents of the stencil give it: next to the largest
    // linear term for a linear term, e.g. for cells that lie on one line, and
    // next to the product of the extents for a higher term, e.g. the mixed
    // term for cells that lie on the coordinate axes. Such a term holds
    // round-off of the cell centres only, which the scaling to unit norm
    // below would turn into a direction that seems to be resolved.
    // Negligible is the square root of the round-off level of 1e-15. SMALL
    // is not used, as it is not the same in all OpenFOAM flavours
    const scalar negligible = 3e-8;

    // Scale each polynomial term to unit norm. The norms are then graded by
    // a negligible amount, so that of two terms with the same norm the first
    // one is always the pivot. Without it the pivot would be decided by
    // round-off, and the estimate would depend on the order of the stencil
    // cells
    const scalar pivotGrading = 1e-8;

    forAll(exponents, termI)
    {
        label order = 0;
        scalar expectedNorm = constantNorm;

        for (label dirI = 0; dirI < nDirections; ++dirI)
        {
            order += exponents[termI][dirI];

            for (label n = 0; n < exponents[termI][dirI]; ++n)
            {
                expectedNorm *= extent[dirI];
            }
        }

        if (order == 1)
        {
            expectedNorm = constantNorm*cmptMax(extent);
        }

        // The comparison is written so that not-a-number is refused too
        if
        (
           !(
                termNorm[termI] > negligible*expectedNorm
             && termNorm[termI] > VSMALL
             && termNorm[termI] < GREAT
            )
        )
        {
            return GREAT;
        }

        Qhat.row(termI) *=
            (1.0 - scalar(termI)*pivotGrading)/termNorm[termI];
    }

    // Diagonal of R from the column-pivoted QR decomposition has
    // non-increasing magnitudes, and the ratio of the largest and the smallest
    // is a lower bound of the condition number
    const Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr(Qhat.transpose());

    const Eigen::VectorXd diagR = qr.matrixQR().diagonal().cwiseAbs();

    const scalar estimate = diagR.maxCoeff()/(diagR.minCoeff() + VSMALL);

    // A direction that is negligible next to the largest one is not
    // resolved by the stencil either, e.g. for cells on one line that is
    // not along a coordinate axis, or if the cells that give it have
    // negligible weights. The comparison is written so that not-a-number
    // is refused too
    if (!(estimate*negligible < 1.0))
    {
        return GREAT;
    }

    return estimate;
}


bool Foam::adaptiveStencil::rankDeficient(const Eigen::MatrixXd& R)
{
    // Scale each polynomial term to unit norm
    Eigen::MatrixXd Rhat = R;

    for (label termI = 0; termI < Rhat.cols(); ++termI)
    {
        const scalar termNorm = Rhat.col(termI).norm();

        // The comparison is written so that not-a-number is refused too
        if (!(termNorm > VSMALL && termNorm < GREAT))
        {
            return true;
        }

        Rhat.col(termI) /= termNorm;
    }

    // A term that is a combination of the others leaves a pivot that is
    // negligible next to the largest one. Because of the round-off of the
    // cell centres such pivots are about 1e-13 or smaller for the stencils
    // that miss a direction, and they are above 3e-8 for the stencils that
    // the estimate accepts
    Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr(Rhat);
    qr.setThreshold(1e-11);

    return qr.rank() < Rhat.cols();
}


void Foam::adaptiveStencil::singularSystemsError
(
    const word& stencilType,
    const label nSingular,
    const point& location,
    const label polynomialOrder
) const
{
    FatalErrorInFunction
        << nSingular << " least-squares systems of the " << stencilType
        << " stencils" << (Pstream::parRun() ? " on this processor" : "")
        << " are singular or close to singular, the first one at "
        << location << "." << nl
        << "    The stencils, which are enlarged by at most maxExtraCells ("
        << maxExtraCells_ << ") cells, cannot determine a polynomial of order "
        << polynomialOrder << " accurately there." << nl
        << "    A typical cause is a part of the mesh with fewer than "
        << polynomialOrder + 1 << " cells across its thickness: refine the "
        << "mesh there or reduce polynomialOrder." << nl
        << "    Another one is cells so elongated that the nearest cells lie "
        << "on one line or in one plane: increase maxExtraCells."
        << abort(FatalError);
}


void Foam::adaptiveStencil::checkEstimates
(
    const word& stencilType,
    const scalarField& estimate,
    const vectorField& locations,
    const label polynomialOrder
) const
{
    label nSingular = 0;
    label firstSingular = -1;

    forAll(estimate, i)
    {
        // The comparison is written so that not-a-number is counted too
        if (!(estimate[i] < GREAT))
        {
            if (nSingular == 0)
            {
                firstSingular = i;
            }

            ++nSingular;
        }
    }

    if (nSingular > 0)
    {
        singularSystemsError
        (
            stencilType,
            nSingular,
            locations[firstSingular],
            polynomialOrder
        );
    }
}


void Foam::adaptiveStencil::writeCellField
(
    const fvMesh& mesh,
    const word& name,
    const scalarField& values
)
{
    volScalarField field
    (
        IOobject
        (
            name,
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("0", dimless, 0.0),
        "zeroGradient"
    );

    primitiveFieldRef(field) = values;
    field.correctBoundaryConditions();

    Info<< "Writing " << field.name() << " to time = "
        << mesh.time().value() << endl;
    field.write();
}


void Foam::adaptiveStencil::writeFaceField
(
    const fvMesh& mesh,
    const word& name,
    const scalarField& values
)
{
    surfaceScalarField field
    (
        IOobject
        (
            name,
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("0", dimless, 0.0)
    );

    scalarField& fieldI = primitiveFieldRef(field);

    forAll(fieldI, faceI)
    {
        fieldI[faceI] = values[faceI];
    }

    forAll(mesh.boundaryMesh(), patchI)
    {
        const polyPatch& pp = mesh.boundaryMesh()[patchI];
        scalarField& patchField = boundaryFieldRef(field)[patchI];

        forAll(patchField, i)
        {
            patchField[i] = values[pp.start() + i];
        }
    }

    Info<< "Writing " << field.name() << " to time = "
        << mesh.time().value() << endl;
    field.write();
}


// ************************************************************************* //
