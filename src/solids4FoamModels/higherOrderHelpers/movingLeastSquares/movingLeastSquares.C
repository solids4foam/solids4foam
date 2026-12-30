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

#include "movingLeastSquares.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "compatibilityFunctions.H"
#include "emptyPolyPatch.H"
#include "processorPolyPatch.H"
#include "symmetryPolyPatch.H"
#ifndef FOAMEXTEND
    #include "symmetryPlanePolyPatch.H"
#endif

#include "solidTractionFvPatchVectorField.H"
#include "patchQuadratureValues.H"
#include "fixedGradientFvPatchFields.H"


namespace Foam
{
// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(movingLeastSquares, 0);
addToRunTimeSelectionTable
(
    leastSquaresScheme,
    movingLeastSquares,
    dictionary
);

// * * * * * * * * * * *  Private Member Functions * * * * * * * * * * * * * //

const leastSquaresStencil& movingLeastSquares::stencil() const
{
    if (stencilPtr_.empty())
    {
        makeStencils();
    }

    return autoPtrRef(stencilPtr_);
}

const CompactListList<scalar>& movingLeastSquares::cellInterpCoeffs() const
{
    if (cellInterpCoeffsPtr_.empty())
    {
        calcCellCoeffs();
    }

    return autoPtrRef(cellInterpCoeffsPtr_);
}


const CompactListList<vector>& movingLeastSquares::cellGradCoeffs() const
{
    if (cellGradCoeffsPtr_.empty())
    {
        calcCellCoeffs();
    }

    return autoPtrRef(cellGradCoeffsPtr_);
}


const CompactListList<symmTensor>&
movingLeastSquares::cellSecondGradCoeffs() const
{
    if (cellSecondGradCoeffsPtr_.empty())
    {
        calcCellCoeffs();
    }

    return autoPtrRef(cellSecondGradCoeffsPtr_);
}


const CompactListList<symmTensor3rdOrder>&
movingLeastSquares::cellThirdGradCoeffs() const
{
    if (cellThirdGradCoeffsPtr_.empty())
    {
        calcCellCoeffs();
    }

    return autoPtrRef(cellThirdGradCoeffsPtr_);
}


const CompactListList<label>*
movingLeastSquares::interfaceNeighbourFaceGradStencilPtr() const
{
    // Collective: the neighbour-side stencil and coefficients exchange halo
    // data, so a rank with no faces, whose interface face list is empty, takes
    // part as long as any rank has an interface
    if (!returnReduce(!stencil().materialInterfaceFace().empty(), orOp<bool>()))
    {
        return nullptr;
    }

    return &stencil().interfaceNeighbourFacesStencil();
}


const List<CompactListList<vector>>*
movingLeastSquares::interfaceNeighbourFaceGradCoeffsPtr() const
{
    // Collective: the neighbour-side stencil and coefficients exchange halo
    // data, so a rank with no faces, whose interface face list is empty, takes
    // part as long as any rank has an interface
    if (!returnReduce(!stencil().materialInterfaceFace().empty(), orOp<bool>()))
    {
        return nullptr;
    }

    if (interfaceNeighbourFaceGradCoeffsPtr_.empty())
    {
        calcInterfaceNeighbourFaceCoeffs();
    }

    return &interfaceNeighbourFaceGradCoeffsPtr_();
}


const CompactListList<label>& movingLeastSquares::faceGradStencil() const
{
    return stencil().facesStencil();
}


const List<CompactListList<vector>>&
movingLeastSquares::faceGradCoeffs() const
{
    if (faceGradCoeffsPtr_.empty())
    {
        calcFaceCoeffs();
    }

    return autoPtrRef(faceGradCoeffsPtr_);
}


void movingLeastSquares::cellValueCoeffsAtPoint
(
    const label cellI,
    const point& x,
    UList<scalar>& coeffs
) const
{
    auto& cellsStencil =
        compactListListCRef(stencil().cellsStencil());
    auto& gradCoeffsTable =
        compactListListCRef(cellGradCoeffs());
    const UList<label>& cellStencil = cellsStencil[cellI];

    if (coeffs.size() != cellStencil.size() + 1)
    {
        FatalErrorInFunction
            << "Coefficient list size " << coeffs.size()
            << " does not match stencil plus owner size "
            << cellStencil.size() + 1 << " for cell " << cellI
            << abort(FatalError);
    }

    const vector r = x - mesh_.C()[cellI];
    const UList<vector>& gradCoeffs = gradCoeffsTable[cellI];
    auto* secondDerivativeCoeffsPtr =
        polynomialOrder() >= 2
      ? &compactListListCRef(cellSecondGradCoeffs())
      : nullptr;
    auto* thirdDerivativeCoeffsPtr =
        polynomialOrder() >= 3
      ? &compactListListCRef(cellThirdGradCoeffs())
      : nullptr;

    forAll(coeffs, coeffI)
    {
        coeffs[coeffI] = r & gradCoeffs[coeffI];

        if (secondDerivativeCoeffsPtr)
        {
            const symmTensor& secondDerivativeCoeff =
                (*secondDerivativeCoeffsPtr)[cellI][coeffI];

            coeffs[coeffI] +=
                0.5*(r & (secondDerivativeCoeff & r));
        }
        if (thirdDerivativeCoeffsPtr)
        {
            const symmTensor3rdOrder& thirdDerivativeCoeff =
                (*thirdDerivativeCoeffsPtr)[cellI][coeffI];

            coeffs[coeffI] +=
                (1.0/6.0)*cubicForm(thirdDerivativeCoeff, r);
        }
    }

    // The final coefficient belongs to the central cell. Add the original
    // cell-centre value from the Taylor expansion.
    coeffs[cellStencil.size()] += 1.0;
}


volScalarField& movingLeastSquares::cellConditionNumber() const
{
    if (cellConditionNumberPtr_.empty())
    {
        makeCellConditionNumber();
    }

    return autoPtrRef(cellConditionNumberPtr_);
}


void movingLeastSquares::makeCellConditionNumber() const
{
    if (cellConditionNumberPtr_.valid())
    {
        FatalErrorInFunction
            << "Pointer already set" << abort(FatalError);
    }

    cellConditionNumberPtr_.set
    (
        new volScalarField
        (
           IOobject
           (
               "cellConditionNumber",
               mesh_.time().timeName(),
               mesh_,
               IOobject::NO_READ,
               IOobject::AUTO_WRITE
           ),
           mesh_,
           dimensionedScalar("0", dimless, Zero),
           "zeroGradient"
        )
    );
}


surfaceScalarField& movingLeastSquares::faceConditionNumber() const
{
    if (faceConditionNumberPtr_.empty())
    {
        makeFaceConditionNumber();
    }

    return autoPtrRef(faceConditionNumberPtr_);
}


void movingLeastSquares::makeFaceConditionNumber() const
{
    if (faceConditionNumberPtr_.valid())
    {
        FatalErrorInFunction
            << "Pointer already set" << abort(FatalError);
    }

    faceConditionNumberPtr_.set
    (
        new surfaceScalarField
        (
           IOobject
           (
               "faceConditionNumber",
               mesh_.time().timeName(),
               mesh_,
               IOobject::NO_READ,
               IOobject::AUTO_WRITE
           ),
           mesh_,
           dimensionedScalar("0", dimless, Zero)
        )
    );
}


void movingLeastSquares::makeStencils() const
{
    if (stencilPtr_.valid())
    {
        FatalErrorInFunction
            << "Pointer already set" << abort(FatalError);
    }

    const label minStencilSize = minNn();
    const label faceNn = minStencilSize + faceStencilExtraCells_;
    const label cellNn = minStencilSize + cellStencilExtraCells_;

    stencilPtr_.set
    (
        new leastSquaresStencil
        (
            mesh_,
            dict_,
            haloDepthScale_,
            faceNn,
            cellNn
        )
    );

    // Stencils are final before they are used by anyone else, as the matrix
    // sparsity and coefficient storage depend on their size
    if (adaptiveStencil_.active())
    {
        adaptStencils();
    }
}


void movingLeastSquares::adaptStencils() const
{
    leastSquaresStencil& stencilRef = autoPtrRef(stencilPtr_);

    // The data of the stencil search is kept until the stencils are final
    stencilRef.retainSearchData();

    // All stencils are built before any is enlarged, so that the cell
    // stencils are assembled from the face stencils as first built
    stencilRef.cellsStencil();

    // The neighbour-side face stencils of the material interfaces are
    // adapted as long as any processor has an interface
    const bool interfaces =
        returnReduce
        (
            !stencilRef.materialInterfaceFace().empty(),
            orOp<bool>()
        );

    // When the stencils are built again, e.g. after mesh motion, the
    // enlargement decided on the first build is applied as it is
    const bool decided = adaptedFaceExtraCellsPtr_.valid();

    if (!decided)
    {
        adaptedFaceExtraCellsPtr_.set(new labelList());
        adaptedInterfaceNeighbourExtraCellsPtr_.set(new labelList());
        adaptedCellExtraCellsPtr_.set(new labelList());
    }

    scalarField faceEstimate;
    scalarField interfaceNeighbourEstimate;
    scalarField cellEstimate;

    adaptStencilFamily
    (
        leastSquaresStencil::FACES,
        "face",
        decided,
        autoPtrRef(adaptedFaceExtraCellsPtr_),
        faceEstimate
    );

    if (interfaces)
    {
        adaptStencilFamily
        (
            leastSquaresStencil::INTERFACE_NEIGHBOUR_FACES,
            "interface neighbour face",
            decided,
            autoPtrRef(adaptedInterfaceNeighbourExtraCellsPtr_),
            interfaceNeighbourEstimate
        );
    }

    adaptStencilFamily
    (
        leastSquaresStencil::CELLS,
        "cell",
        decided,
        autoPtrRef(adaptedCellExtraCellsPtr_),
        cellEstimate
    );

    stencilRef.releaseSearchData();

    if (debug && !decided)
    {
        auto& faceStencils = compactListListCRef(stencilRef.facesStencil());
        scalarField faceSize(mesh_.nFaces());
        forAll(faceSize, faceI)
        {
            faceSize[faceI] = faceStencils[faceI].size();
        }

        adaptiveStencil::writeFaceField(mesh_, "faceStencilSize", faceSize);
        adaptiveStencil::writeFaceField
        (
            mesh_,
            "faceConditionEstimate",
            faceEstimate
        );

        auto& cellStencils = compactListListCRef(stencilRef.cellsStencil());
        scalarField cellSize(mesh_.nCells());
        forAll(cellSize, cellI)
        {
            cellSize[cellI] = cellStencils[cellI].size();
        }

        adaptiveStencil::writeCellField(mesh_, "cellStencilSize", cellSize);
        adaptiveStencil::writeCellField
        (
            mesh_,
            "cellConditionEstimate",
            cellEstimate
        );
    }
}


void movingLeastSquares::adaptStencilFamily
(
    const leastSquaresStencil::stencilFamily family,
    const word& stencilType,
    const bool decided,
    labelList& extraCells,
    scalarField& estimate
) const
{
    leastSquaresStencil& stencilRef = autoPtrRef(stencilPtr_);

    // The list is looked up at every use, as it is replaced when stencils
    // are enlarged
    const auto stencils =
    [&]() -> const CompactListList<label>&
    {
        return
            family == leastSquaresStencil::FACES
          ? stencilRef.facesStencil()
          : family == leastSquaresStencil::INTERFACE_NEIGHBOUR_FACES
          ? stencilRef.interfaceNeighbourFacesStencil()
          : stencilRef.cellsStencil();
    };

    const auto stencilSize =
    [&](const label i) -> label
    {
        return compactListListCRef(stencils())[i].size();
    };

    const auto setSizes =
    [&](const labelUList& rows, const labelUList& sizes)
    {
        stencilRef.setStencilSizes(family, rows, sizes);
    };

    if (decided)
    {
        adaptiveStencil_.reapply(extraCells, stencilSize, setSizes);

        return;
    }

    adaptiveStencil_.adapt
    (
        stencilType,
        family == leastSquaresStencil::CELLS ? mesh_.nCells() : mesh_.nFaces(),
        [&](adaptiveStencil::conditioning& request)
        {
            if (family == leastSquaresStencil::CELLS)
            {
                calcCellCoeffs(&request);
            }
            else
            {
                // No coefficients are stored
                List<CompactListList<vector>> noCoeffs;

                calcFaceGradCoeffs(stencils(), noCoeffs, false, &request);
            }
        },
        stencilSize,
        setSizes,
        [&](labelList& faceValues)
        {
            // Only the face stencils are shared by two processors
            if (family == leastSquaresStencil::FACES)
            {
                stencilRef.syncSharedFaceValues(faceValues);
            }
        },
        extraCells,
        estimate
    );

    adaptiveStencil_.checkEstimates
    (
        stencilType,
        estimate,
        family == leastSquaresStencil::CELLS
      ? mesh_.cellCentres()
      : mesh_.faceCentres(),
        polynomialOrder_
    );
}


void movingLeastSquares::makeQuadrature() const
{
    if (quadraturePtr_.valid())
    {
        FatalErrorInFunction
            << "Pointer already set" << abort(FatalError);
    }

    quadraturePtr_.set
    (
        new fvMeshQuadrature
        (
            mesh_,
            polynomialOrder_,
            polynomialOrder_ - 1,
            true
        )
    );
}


void movingLeastSquares::makeWeightFunction() const
{
    if (weightFuncPtr_.valid())
    {
        FatalErrorInFunction
            << "Pointer already set" << abort(FatalError);
    }

    weightFuncPtr_.set
    (
        new weightFunction(weightFunctionCoeffs_)
    );
}


label movingLeastSquares::minNn() const
{
    // Taylor polynomial order in 2D case does not have terms related to z
    // coordinate
    if (mesh_.nGeometricD() == 2)
    {
        return ((polynomialOrder_ + 1)*(polynomialOrder_ + 2)/2);
    }
    else
    {
        return
        (
            (polynomialOrder_ + 1)
          * (polynomialOrder_ + 2)
          * (polynomialOrder_ + 3)
          / 6
        );
    }
}


void movingLeastSquares::generateExponents
(
    const label N,
    DynamicList<FixedList<label, 3>>& exponents
) const
{
    if (N < 1)
    {
        FatalErrorInFunction
            << "N must be at least 1!" << abort(FatalError);
    }

    // Get the number of Taylor terms to set the capacity
    const label estimatedSize = minNn();
    exponents.setCapacity(estimatedSize);

    // Add the constant term first
    exponents.append(FixedList<label, 3>(0));

    // 2D and 3D cases have different number of exponents in Taylor series
    if (mesh_.nGeometricD() == 2)
    {
        for (label n = 1; n <= N; ++n)
        {
            for (label i = n; i >= 0; --i)
            {
                const label j = n - i;
                FixedList<label, 3> exponent(0);
                exponent[0] = i;
                exponent[1] = j;
                exponent[2] = 1;
                exponents.append(exponent);
            }
        }
    }
    else
    {
        for (label n = 1; n <= N; ++n)
        {
            for (label i = n; i >= 0; --i)
            {
                for (label j = n - i; j >= 0; --j)
                {
                    label k = n - i - j;
                    if (i == 0 && j == 0 && k == 0)
                    {
                        // Skip the constant term as it's already added
                        continue;
                    }
                    FixedList<label, 3> exponent(0);
                    exponent[0] = i;
                    exponent[1] = j;
                    exponent[2] = k;
                    exponents.append(exponent);
                }
            }
        }
    }

    // Adjust capacity to actual size
    exponents.shrink();
}


label movingLeastSquares::rowOf
(
    const List<FixedList<label, 3>>& exponents,
    label i,
    label j,
    label k
) const
{
    const bool twoD = mesh_.nGeometricD() == 2;

    for (label r = 0; r < exponents.size(); ++r)
    {
        const FixedList<label, 3>& e = exponents[r];
        if (e[0] == i && e[1] == j && (twoD || e[2] == k))
        {
            return r;
        }
    }

    FatalErrorInFunction
        << "Missing exponent (" << i << "," << j << "," << k << ") in basis!"
        << abort(FatalError);

    //  Keeps compiler happy
    return -1;
}


movingLeastSquares::derivativeRows
movingLeastSquares::calcDerivativeRows
(
    const DynamicList<FixedList<label, 3>>& exponents,
    const bool twoD
) const
{
    derivativeRows rows;

    if (polynomialOrder() >= 2)
    {
        rows.ixx = rowOf(exponents, 2, 0, 0);
        rows.iyy = rowOf(exponents, 0, 2, 0);
        rows.ixy = rowOf(exponents, 1, 1, 0);

        if (!twoD)
        {
            rows.izz = rowOf(exponents, 0, 0, 2);
            rows.ixz = rowOf(exponents, 1, 0, 1);
            rows.iyz = rowOf(exponents, 0, 1, 1);
        }
    }

    if (polynomialOrder() >= 3)
    {
        rows.ixxx = rowOf(exponents, 3, 0, 0);
        rows.ixxy = rowOf(exponents, 2, 1, 0);
        rows.ixxz = twoD ? -1 : rowOf(exponents, 2, 0, 1);
        rows.ixyy = rowOf(exponents, 1, 2, 0);
        rows.ixyz = twoD ? -1 : rowOf(exponents, 1, 1, 1);
        rows.ixzz = twoD ? -1 : rowOf(exponents, 1, 0, 2);

        rows.iyyy = rowOf(exponents, 0, 3, 0);
        rows.iyyz = twoD ? -1 : rowOf(exponents, 0, 2, 1);
        rows.iyzz = twoD ? -1 : rowOf(exponents, 0, 1, 2);
        rows.izzz = twoD ? -1 : rowOf(exponents, 0, 0, 3);
    }

    return rows;
}


movingLeastSquares::QRSolution movingLeastSquares::QRSolve
(
    const Eigen::MatrixXd& Q,
    const Eigen::DiagonalMatrix<double, Eigen::Dynamic>& W
) const
{
     QRSolution result;

     const label Np = Q.rows();

     const Eigen::DiagonalMatrix<double, Eigen::Dynamic> sqrtW =
         W.diagonal().cwiseSqrt().asDiagonal();

     const Eigen::MatrixXd Qhat =
         Q.array().rowwise()*sqrtW.diagonal().transpose().array();

     const Eigen::DiagonalMatrix<double, Eigen::Dynamic>& Bhat =
         sqrtW.diagonal().asDiagonal();

     // QR decomposition
     Eigen::HouseholderQR<Eigen::MatrixXd> qr(Qhat.transpose());

     // Q and R matrices
     const Eigen::MatrixXd O = qr.householderQ();
     const Eigen::MatrixXd& R = qr.matrixQR().triangularView<Eigen::Upper>();

     // Slice Rbar and Qbar, as we do not need full matrix
     // Note: auto is a reference type here (Rbar, Qbar are not copied)
     const auto Rbar = R.topLeftCorner(Np, Np);
     const auto Qbar = O.leftCols(Np);

     // Perform element-wise multiplication and convert to MatrixXd
     const Eigen::MatrixXd QbarBhat =
         (
             Qbar.transpose().array().rowwise()
           * Bhat.diagonal().transpose().array()
         ).matrix();

     const Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qrRbar(Rbar);

     // Adapted stencils must determine the polynomial. A singular system is
     // not solved, as the run stops when all systems have been checked. The
     // rank is that of the system with the polynomial terms scaled to unit
     // norm, so that the scaling of the terms is not taken for a loss of rank
     if (adaptiveStencil_.active() && adaptiveStencil::rankDeficient(Rbar))
     {
         result.rankDeficient = true;
         result.A = Eigen::MatrixXd::Zero(Np, Q.cols());

         return result;
     }

     result.A = qrRbar.solve(QbarBhat);

     if (calcConditionNumber_)
     {
         Eigen::JacobiSVD<Eigen::MatrixXd> svd
         (
             Rbar,
             Eigen::ComputeFullU | Eigen::ComputeFullV
         );

         const Eigen::VectorXd singularValues = svd.singularValues();

         result.cond =
             singularValues(0)
             /(singularValues(singularValues.size() - 1) + VSMALL);
     }

     return result;
}


void movingLeastSquares::calcCellCoeffs
(
    adaptiveStencil::conditioning* conditioningPtr
) const
{
    if (debug)
    {
        InfoInFunction<< "start" << endl;
    }

    if
    (
        !conditioningPtr
     && (
            cellInterpCoeffsPtr_.valid()
         || cellGradCoeffsPtr_.valid()
         || cellSecondGradCoeffsPtr_.valid()
         || cellThirdGradCoeffsPtr_.valid()
        )
    )
    {
        FatalErrorInFunction
            << "Pointers already set!" << abort(FatalError);
    }

    // References for brevity
    const fvMesh& mesh = mesh_;
    const bool twoD = mesh.nGeometricD() == 2;
    const globalIndex& globalCells = stencil().globalCells();
    const vectorField& CI = mesh.C().internalField();
    auto& stencils =
        compactListListCRef(stencil().cellsStencil());

    // Allocate CompactListList, size is stencil plus cell centre
    labelList rowSizes(mesh.nCells());
    forAll(stencils, cI)
    {
        rowSizes[cI] = stencils[cI].size() + 1;
    }

    // Coefficients are not stored if only the condition number estimates
    // are requested
    if (!conditioningPtr)
    {
        // Allocate CompactListList for interpolation coefficients
        cellInterpCoeffsPtr_.set(new CompactListList<scalar>(rowSizes));

        // Allocate CompactListList for gradient interpolation coefficients
        cellGradCoeffsPtr_.set(new CompactListList<vector>(rowSizes));

        if (polynomialOrder() >= 2)
        {
            cellSecondGradCoeffsPtr_.set
            (
                new CompactListList<symmTensor>(rowSizes)
            );
        }
        if (polynomialOrder() >= 3)
        {
            cellThirdGradCoeffsPtr_.set
            (
                new CompactListList<symmTensor3rdOrder>(rowSizes)
            );
        }
    }

    // Calculate Taylor series exponents, exponents differs for 2D and 3D case
    DynamicList<FixedList<label, 3>> exponents;
    generateExponents(polynomialOrder_, exponents);
    const label Np = exponents.size();

    // Compute and store derivatives rows position in matrix A
    const derivativeRows dRows = calcDerivativeRows(exponents, twoD);

    // Precompute factorials up to N
    List<scalar> factorials(polynomialOrder_ + 1, 1.0);
    for (label n = 1; n <= polynomialOrder_; ++n)
    {
        factorials[n] = factorials[n - 1]*n;
    }

    // Integer powers of the normalised offset, up to the polynomial order
    FixedList<scalarList, 3> dxPow(scalarList(polynomialOrder_ + 1));

    // Reference to remote centres
    const Map<vector>& remoteCI = stencil().remoteCentresMap();

    // Definition of Lambda function which will be used to get cell centres
    const auto cellCentre =
    [&](const label globalCellID) -> vector
    {
        if (globalCells.isLocal(globalCellID))
        {
            return CI[globalCells.toLocal(globalCellID)];
        }

        return remoteCI[globalCellID];
    };

    // Least-squares systems that have lost rank
    label nSingular = 0;
    point singularLocation(point::zero);

    forAll(stencils, cellI)
    {
        // Condition number estimate is requested for active stencils only
        if (conditioningPtr && !conditioningPtr->active[cellI])
        {
            continue;
        }

        const labelUList stencil = stencils[cellI];
        const vector& cellC = CI[cellI];

        // Find max distance in this stencil
        scalar maxDist = 0.0;
        forAll(stencil, cI)
        {
            const label neiGlobalCellID = stencil[cI];
            scalar d = mag(cellCentre(neiGlobalCellID) - cellC);

            maxDist = max(maxDist, d);
        }

        // Scaling factor for Taylor series
        const scalar h = 2.0 * maxDist;

        // In number of neigbours we will add cell centre itself
        const label Nn = stencil.size() + 1;

        // Initialise Q size, every entry in Q is set below
        Eigen::MatrixXd Q(Np, Nn);

        // Check to avoid Eigen error
        if (Nn < Np)
        {
            FatalErrorInFunction
                << "Interpolation stencil needs to be bigger than the "
                << "number of elements in aylor order!" << nl
                << "Stencil size = " << Nn << ", Taylor elements = " << Np
                << abort(FatalError);
        }

        // Loop over stencil points
        for (label cI = 0; cI < stencil.size(); ++cI)
        {
            const label neiGlobalCellID = stencil[cI];
            vector dx = cellCentre(neiGlobalCellID) - cellC;

            // Normalise dx to improve conditioning
            dx /= h;
            componentPowers(dx, dxPow);

            // Compute monomial values for each exponent
            for (label p = 0; p < Np; ++p)
            {
                const FixedList<label, 3>& exponent = exponents[p];
                const label i = exponent[0];
                const label j = exponent[1];
                const label k = exponent[2];

                // Compute factorial denominator
                const scalar factorialDenominator =
                    factorials[i]*factorials[j]*factorials[k];

                // Compute monomial values for each exponent
                if (twoD)
                {
                    Q(p, cI) = dxPow[0][i]*dxPow[1][j]/factorialDenominator;
                }
                else
                {
                    Q(p, cI) =
                        dxPow[0][i]*dxPow[1][j]*dxPow[2][k]
                       /factorialDenominator;
                }
            }
        }

        // Add the final column for the cell-center point explicitly
        // monomials at dx=0 → [1, 0, 0, 0, ...]
        Q.col(Nn-1).setZero();
        Q(0, Nn-1) = 1.0;

        // Build W matrix
        Eigen::DiagonalMatrix<double, Eigen::Dynamic> W(Nn);

        for (label cI = 0; cI < stencil.size(); cI++)
        {
            const label neiGlobalCellID = stencil[cI];
            scalar d = mag(cellCentre(neiGlobalCellID) - cellC);

            W.diagonal()[cI] = weightFunc().weight(d, maxDist);
        }

        // Cell-centre point weight
        W.diagonal()(Nn-1) = 1.0;

        if (conditioningPtr)
        {
            conditioningPtr->estimate[cellI] =
                adaptiveStencil_.conditionEstimate
                (
                    Q,
                    W,
                    exponents,
                    twoD
                );

            continue;
        }

        QRSolution qrs = QRSolve(Q, W);

        const Eigen::MatrixXd& A = qrs.A;

        if (qrs.rankDeficient)
        {
            if (nSingular == 0)
            {
                singularLocation = cellC;
            }

            ++nSingular;
        }

        CompactListList<scalar>& cellInterpCoeffs =
            autoPtrRef(cellInterpCoeffsPtr_);
        CompactListList<vector>& cellGradCoeffs =
            autoPtrRef(cellGradCoeffsPtr_);

        if (calcConditionNumber_)
        {
            cellConditionNumber()[cellI] = qrs.cond;
        }

        Eigen::RowVectorXd cRow = A.row(0);
        Eigen::RowVectorXd cxRow = A.row(1)/h;
        Eigen::RowVectorXd cyRow = A.row(2)/h;
        Eigen::RowVectorXd czRow =
            twoD ? Eigen::RowVectorXd::Zero(A.cols()) : (A.row(3)/h).eval();

        for (label i = 0; i < A.cols(); ++i)
        {
            cellInterpCoeffs[cellI][i] = scalar(cRow(i));
            cellGradCoeffs[cellI][i] = vector(cxRow(i), cyRow(i), czRow(i));
        }

        if (polynomialOrder() >= 2)
        {
            const scalar invh2 = 1.0/(h*h);

            Eigen::RowVectorXd cxxRow = A.row(dRows.ixx) * invh2;
            Eigen::RowVectorXd cyyRow = A.row(dRows.iyy) * invh2;
            Eigen::RowVectorXd cxyRow = A.row(dRows.ixy) * invh2;

            Eigen::RowVectorXd czzRow =
                twoD ?
                Eigen::RowVectorXd::Zero(A.cols()) :
                (A.row(dRows.izz) * invh2).eval();

            Eigen::RowVectorXd cxzRow =
                twoD ?
                Eigen::RowVectorXd::Zero(A.cols()) :
                (A.row(dRows.ixz) * invh2).eval();

            Eigen::RowVectorXd cyzRow =
                twoD ?
                Eigen::RowVectorXd::Zero(A.cols())
                : (A.row(dRows.iyz) * invh2).eval();

            // Store second-derivative tensor
            for (label i = 0; i < A.cols(); ++i)
            {
                autoPtrRef(cellSecondGradCoeffsPtr_)[cellI][i] =
                    symmTensor
                    (
                        cxxRow(i),
                        cxyRow(i),
                        cxzRow(i),
                        cyyRow(i),
                        cyzRow(i),
                        czzRow(i)
                    );
            }
        }
        if (polynomialOrder() >= 3)
        {
            const scalar invh3 = 1.0/(h*h*h);

            Eigen::RowVectorXd cxxxRow = A.row(dRows.ixxx) * invh3;
            Eigen::RowVectorXd cxxyRow = A.row(dRows.ixxy) * invh3;
            Eigen::RowVectorXd cyyyRow = A.row(dRows.iyyy) * invh3;
            Eigen::RowVectorXd cxyyRow = A.row(dRows.ixyy) * invh3;

            Eigen::RowVectorXd cxyzRow =
                twoD ?
                Eigen::RowVectorXd::Zero(A.cols()) :
                (A.row(dRows.ixyz) * invh3).eval();
            Eigen::RowVectorXd cxzzRow =
                twoD ?
                Eigen::RowVectorXd::Zero(A.cols()) :
                (A.row(dRows.ixzz) * invh3).eval();
            Eigen::RowVectorXd cxxzRow =
                twoD ?
                Eigen::RowVectorXd::Zero(A.cols()) :
                (A.row(dRows.ixxz) * invh3).eval();
            Eigen::RowVectorXd cyyzRow =
                twoD ?
                Eigen::RowVectorXd::Zero(A.cols()) :
                (A.row(dRows.iyyz) * invh3).eval();
            Eigen::RowVectorXd cyzzRow =
                twoD ?
                Eigen::RowVectorXd::Zero(A.cols()) :
                (A.row(dRows.iyzz) * invh3).eval();
            Eigen::RowVectorXd czzzRow =
                twoD ?
                Eigen::RowVectorXd::Zero(A.cols()) :
                (A.row(dRows.izzz) * invh3).eval();

            for (label i = 0; i < A.cols(); ++i)
            {
                symmTensor3rdOrder t
                (
                    cxxxRow(i),
                    cxxyRow(i),
                    cxxzRow(i),
                    cxyyRow(i),
                    cxyzRow(i),
                    cxzzRow(i),
                    cyyyRow(i),
                    cyyzRow(i),
                    cyzzRow(i),
                    czzzRow(i)
                );
                autoPtrRef(cellThirdGradCoeffsPtr_)[cellI][i] = t;
            }
        }
    }

    if (nSingular > 0)
    {
        adaptiveStencil_.singularSystemsError
        (
            "cell",
            nSingular,
            singularLocation,
            polynomialOrder_
        );
    }

    if (calcConditionNumber_ && !conditioningPtr)
    {
        Info<< "Writing " << cellConditionNumber().name() << " to time = "
            << mesh.time().value() << endl;
        cellConditionNumber().write();
    }
    if (debug)
    {
        InfoInFunction<< "end" << endl;
    }
}


void movingLeastSquares::calcFaceCoeffs() const
{
    if (debug)
    {
        InfoInFunction<< "start" << endl;
    }

    if (faceGradCoeffsPtr_.valid())
    {
        FatalErrorInFunction
            << "Pointer already set!" << abort(FatalError);
    }

    faceGradCoeffsPtr_.set
    (
        new List<CompactListList<vector>>(mesh_.nFaces())
    );

    calcFaceGradCoeffs
    (
        faceGradStencil(),
        autoPtrRef(faceGradCoeffsPtr_),
        calcConditionNumber_
    );

    if (debug)
    {
        InfoInFunction<< "end" << endl;
    }
}


void movingLeastSquares::calcInterfaceNeighbourFaceCoeffs() const
{
    if (interfaceNeighbourFaceGradCoeffsPtr_.valid())
    {
        FatalErrorInFunction
            << "Pointer already set!" << abort(FatalError);
    }

    interfaceNeighbourFaceGradCoeffsPtr_.set
    (
        new List<CompactListList<vector>>(mesh_.nFaces())
    );

    calcFaceGradCoeffs
    (
        stencil().interfaceNeighbourFacesStencil(),
        autoPtrRef(interfaceNeighbourFaceGradCoeffsPtr_),
        false
    );
}


void movingLeastSquares::calcFaceGradCoeffs
(
    const CompactListList<label>& faceStencils,
    List<CompactListList<vector>>& faceGradCoeffs,
    const bool conditionNumber,
    adaptiveStencil::conditioning* conditioningPtr
) const
{
    // References for brevity
    const fvMesh& mesh = mesh_;
    const bool twoD = mesh.nGeometricD() == 2;
    const vectorField& CI = mesh.C().internalField();
    const vectorField& Cf = mesh.faceCentres();
    const surfaceVectorField& Sf = mesh.Sf();
    const globalIndex& globalCells = stencil().globalCells();

    // Calculate Taylor series exponents, exponents differs for 2D and 3D case
    DynamicList<FixedList<label, 3>> exponents;
    generateExponents(polynomialOrder_, exponents);
    const label Np = exponents.size();

    // Precompute factorials up to N
    List<scalar> factorials(polynomialOrder_ + 1, 1.0);
    for (label n = 1; n <= polynomialOrder_; ++n)
    {
        factorials[n] = factorials[n - 1]*n;
    }

    // Integer powers of the normalised offset, up to the polynomial order
    FixedList<scalarList, 3> dxPow(scalarList(polynomialOrder_ + 1));

    // Reference to face stencils, quadrature points and remote centres
    auto& stencils = compactListListCRef(faceStencils);
    auto& faceQuadPts =
        compactListListCRef(quadrature().faceQuadPoints());

    const Map<vector>& remoteCI = stencil().remoteCentresMap();

    // Definition of Lambda function which will be used to get cell centres
    const auto cellCentre =
    [&](const label globalCellID) -> vector
    {
        if (globalCells.isLocal(globalCellID))
        {
            return CI[globalCells.toLocal(globalCellID)];
        }

        return remoteCI[globalCellID];
    };

    // Least-squares systems that have lost rank
    label nSingular = 0;
    point singularLocation(point::zero);

    // Loop over all faces. A face without a stencil - one of an empty
    // patch, or not on a material interface for the neighbour-side
    // stencils - has no coefficients
    forAll(stencils, faceI)
    {
        // Condition number estimate is requested for active stencils only
        if (conditioningPtr)
        {
            if (!conditioningPtr->active[faceI])
            {
                continue;
            }

            // Largest estimate of the face quadrature points is stored
            conditioningPtr->estimate[faceI] = 0.0;
        }

        const UList<label>& stencil = stencils[faceI];

        if (stencil.empty())
        {
            continue;
        }

        // Centre of current face
        const vector& faceCentre = Cf[faceI];

        // Find max distance in this stencil
        scalar maxDist = 0.0;
        forAll(stencil, cI)
        {
            const label neiGlobalCellID = stencil[cI];

            scalar d = mag(cellCentre(neiGlobalCellID) - faceCentre);

            maxDist = max(maxDist, d);
        }
        // Scaling factor for Taylor series
        const scalar h = 2.0 * maxDist;

        // We need to extend stencil for ghost point at boundary. In the case
        // of the symmetru plane we need to reflect complete stencil
        bool ghostPoint = false;
        bool symmetryFace = false;

        // Face normal initialised and calculated below, used only for symmetry
        // planes
        vector faceNormal = vector::zero;

        if (!mesh.isInternalFace(faceI))
        {
            const label patchID = mesh.boundaryMesh().whichPatch(faceI);
            const polyPatch& pp = mesh.boundaryMesh()[patchID];

            ghostPoint = includePatchInStencils_[patchID];

            if
            (
                isA<emptyPolyPatch>(mesh.boundaryMesh()[patchID])
            )
            {
                continue;
            }

            if
            (
                isA<symmetryPolyPatch>(mesh.boundaryMesh()[patchID])
#ifndef FOAMEXTEND
             || isA<symmetryPlanePolyPatch>(mesh.boundaryMesh()[patchID])
#endif
            )
            {
                symmetryFace = true;
                if (ghostPoint)
                {
                    FatalErrorInFunction
                        << "Face " << faceI << " is on symmetry plane but it is"
                        << " set to fix value" << abort(FatalError);
                }

                const label localFaceI = faceI - pp.start();
                faceNormal = Sf.boundaryField()[patchID][localFaceI];
                faceNormal /= (mag(faceNormal) + VSMALL);
            }
        }
        const label stencilSize = stencil.size();

        // Number of neighbours in stencil
        const label Nn =
            stencilSize
         + (ghostPoint ? 1 : 0)
         + (symmetryFace ? stencilSize : 0);

        // Check to avoid Eigen error
        if (Nn < Np)
        {
            FatalErrorInFunction
                << "Interpolation stencil needs to be bigger than the "
                << "number of elements in Taylor order!" << nl
                << "Stencil size = " << Nn << ", Taylor elements = " << Np << nl
                << "Face centre = " << faceCentre << ", face = " << faceI
                << abort(FatalError);
        }

        // Face quadrature points
        const UList<point>& curFaceQuadPts = faceQuadPts[faceI];
        const label nbOfQuadPts = curFaceQuadPts.size();

        // Allocate CompactListList for this face
        if (!conditioningPtr)
        {
            labelList rowSizes(nbOfQuadPts, Nn);
            faceGradCoeffs[faceI] = CompactListList<vector>(rowSizes);
        }

        // Average face condition number
        scalar avgCond = 0.0;

        // Loop over face quadrature points
        forAll(curFaceQuadPts, qpI)
        {
            const point& quadPoint = curFaceQuadPts[qpI];

            // Initialise Q size, every entry in Q is set below
            Eigen::MatrixXd Q(Np, Nn);

            // Loop over stencil points and compute Q
            for (label cI = 0; cI < Nn; ++cI)
            {
                label id = cI;

                // Stencil mirroring for symmetry plane face
                if (symmetryFace && cI >= stencilSize)
                {
                    id = cI - stencilSize;
                }

                // Ghost point is appended as last entry
                if (ghostPoint && cI == Nn - 1)
                {
                    Q(0, cI) = 1.0;
                    for (label p = 1; p < Np; ++p)
                    {
                        Q(p, cI) = 0.0;
                    }
                    continue;
                }

                const label neiGlobalCellID = stencil[id];

                vector dx = cellCentre(neiGlobalCellID) - quadPoint;

                // Mirror dx for symmetry plane ghost stencil part
                if (symmetryFace && cI >= stencilSize)
                {
                    dx = transform(I - 2.0*sqr(faceNormal), dx);
                }

                // Normalise dx to improve conditioning
                dx /= h;
                componentPowers(dx, dxPow);

                // Compute monomial values for each exponent
                for (label p = 0; p < Np; ++p)
                {
                    const FixedList<label, 3>& exponent = exponents[p];
                    const label i = exponent[0];
                    const label j = exponent[1];
                    const label k = exponent[2];

                    const scalar factorialDenominator =
                        factorials[i]*factorials[j]*factorials[k];

                    if (twoD)
                    {
                        Q(p, cI) =
                            dxPow[0][i]*dxPow[1][j]/factorialDenominator;
                    }
                    else
                    {
                        Q(p, cI) =
                            dxPow[0][i]*dxPow[1][j]*dxPow[2][k]
                           /factorialDenominator;
                    }
                }
            }
            // Build W matrix
            Eigen::DiagonalMatrix<double, Eigen::Dynamic> W(Nn);

            for (label cI = 0; cI < Nn; ++cI)
            {
                // Mirrored half reuses weights
                if (symmetryFace && cI == stencilSize)
                {
                    W.diagonal().bottomRows(stencilSize)
                      = W.diagonal().topRows(stencilSize);
                    break;
                }

                // Ghost point gets unit weight
                if (ghostPoint && cI == Nn - 1)
                {
                    W.diagonal()[cI] = 1.0;
                    continue;
                }

                const label neiGlobalCellID = stencil[cI];
                scalar d = mag(cellCentre(neiGlobalCellID) - quadPoint);

                W.diagonal()[cI] = weightFunc().weight(d, maxDist);
            }

            if (conditioningPtr)
            {
                conditioningPtr->estimate[faceI] =
                    max
                    (
                        conditioningPtr->estimate[faceI],
                        adaptiveStencil_.conditionEstimate
                        (
                            Q,
                            W,
                            exponents,
                            twoD
                        )
                    );

                continue;
            }

            QRSolution qrs = QRSolve(Q, W);

            const Eigen::MatrixXd& A = qrs.A;

            if (qrs.rankDeficient)
            {
                if (nSingular == 0)
                {
                    singularLocation = quadPoint;
                }

                ++nSingular;
            }

            if (conditionNumber)
            {
                avgCond += qrs.cond*(1/scalar(nbOfQuadPts));
            }

            // Extract gradient rows and store them
            Eigen::RowVectorXd cxRow = A.row(1)/h;
            Eigen::RowVectorXd cyRow = A.row(2)/h;
            Eigen::RowVectorXd czRow =
                twoD ? Eigen::RowVectorXd::Zero(A.cols()) : (A.row(3)/h).eval();

            for (label i = 0; i < A.cols(); ++i)
            {
                 faceGradCoeffs[faceI][qpI][i] =
                     vector(cxRow(i), cyRow(i), czRow(i));
            }

        }

        if (conditionNumber)
        {
            // Store face average condition number
            if (faceI < mesh_.nInternalFaces())
            {
                primitiveFieldRef(faceConditionNumber())[faceI] = avgCond;
            }
            else
            {
                const label patchID = mesh_.boundaryMesh().whichPatch(faceI);
                const polyPatch& pp = mesh_.boundaryMesh()[patchID];
                const label localFaceI = faceI - pp.start();

                boundaryFieldRef(faceConditionNumber())[patchID][localFaceI]
                    = avgCond;
            }
        }
    }

    if (nSingular > 0)
    {
        adaptiveStencil_.singularSystemsError
        (
            "face",
            nSingular,
            singularLocation,
            polynomialOrder_
        );
    }

    if (conditionNumber)
    {
        Info<< "Writing " << faceConditionNumber().name() << " to time = "
            << mesh.time().value() << endl;
        faceConditionNumber().write();
    }

    if (debug)
    {
        InfoInFunction<< "end" << endl;
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

movingLeastSquares::movingLeastSquares
(
    const fvMesh& mesh,
    const boolList& includePatchInStencils,
    const dictionary& dict
)
:
    leastSquaresScheme(mesh),
    stencilPtr_(),
    quadraturePtr_(),
    weightFuncPtr_(),
    polynomialOrder_(readInt(dict.lookup("polynomialOrder"))),
    faceStencilExtraCells_(readInt(dict.lookup("faceStencilExtraCells"))),
    cellStencilExtraCells_
    (
        dict.found("cellStencilExtraCells")
      ? readInt(dict.lookup("cellStencilExtraCells"))
      : faceStencilExtraCells_
    ),
    haloDepthScale_
    (
        dict.lookupOrDefault<scalar>("haloDepthScale", polynomialOrder_*2.5)
    ),
    dict_(dict),
    weightFunctionCoeffs_(dict.subDict("weightFunctionCoeffs")),
    includePatchInStencils_(includePatchInStencils),
    calcConditionNumber_
    (
        dict.lookupOrDefault<Switch>("calcConditionNumber", false)
    ),
    adaptiveStencil_(dict, minNn()),
    adaptedFaceExtraCellsPtr_(),
    adaptedInterfaceNeighbourExtraCellsPtr_(),
    adaptedCellExtraCellsPtr_(),
    cellInterpCoeffsPtr_(),
    cellGradCoeffsPtr_(),
    cellSecondGradCoeffsPtr_(),
    cellThirdGradCoeffsPtr_(),
    faceGradCoeffsPtr_(),
    interfaceNeighbourFaceGradCoeffsPtr_(),
    cellConditionNumberPtr_(),
    faceConditionNumberPtr_()
{
    if (polynomialOrder_ > 3 || polynomialOrder_ < 1)
    {
        FatalErrorInFunction
            << "Choosen polynomial order " << polynomialOrder_
            << " is not supported. Supported orders are: 1, 2 and 3."
            << abort(FatalError);
    }

    const label minStencilSize = minNn();

    // Number of cells in face stencil
    const label faceNn = minStencilSize + faceStencilExtraCells_;

    // Number of cells in cell stencil
    const label cellNn = minStencilSize + cellStencilExtraCells_;

    const scalar faceNnRatio = scalar(faceNn)/scalar(minStencilSize);
    const scalar cellNnRatio = scalar(cellNn)/scalar(minStencilSize);

    if (cellNnRatio < 1.2 || cellNnRatio > 15.0)
    {
        WarningInFunction
            << "Cell stencil size is outside valid range." << nl
            << "cellNn/minNn = " << cellNnRatio << nl
            << "Check 'cellStencilExtraCells' entry in the dictionary."
            << endl;
    }

    if (faceNnRatio < 1.2 || faceNnRatio > 15.0)
    {
        WarningInFunction
            << "Face stencil size is outside recommended range." << nl
            << "faceNn/minNn = " << faceNnRatio << nl
            << "Check 'faceStencilExtraCells' entry in the dictionary."
            << endl;
    }
}


// * * * * * * * * * * * * * * * * Destructors * * * * * * * * * * * * * * * //

movingLeastSquares::~movingLeastSquares()
{
    clear();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::movingLeastSquares::clear() const
{
    clearValueCoeffs();
    stencilPtr_.clear();

    // Keep the quadrature object, which holds the face triangulation, so that
    // the face quadrature points keep their positions relative to the face
    // vertices when the mesh moves. A topology change deletes this scheme
    if (quadraturePtr_.valid())
    {
        quadraturePtr_->clear();
    }

    weightFuncPtr_.clear();
    cellInterpCoeffsPtr_.clear();
    cellGradCoeffsPtr_.clear();
    cellSecondGradCoeffsPtr_.clear();
    cellThirdGradCoeffsPtr_.clear();
    faceGradCoeffsPtr_.clear();
    interfaceNeighbourFaceGradCoeffsPtr_.clear();
    cellConditionNumberPtr_.clear();
    faceConditionNumberPtr_.clear();
}


void movingLeastSquares::fGrad
(
    const volScalarField& vf,
    CompactListList<vector>& result
) const
{
    this->fGrad<scalar>(vf, result);
}


void movingLeastSquares::fGrad
(
    const volVectorField& vf,
    CompactListList<tensor>& result
) const
{
    this->fGrad<vector>(vf, result);
}


void movingLeastSquares::fGradInterfaceNeighbour
(
    const volVectorField& vf,
    CompactListList<tensor>& result
) const
{
    this->fGradInterfaceNeighbour<vector>(vf, result);
}


tmp<volVectorField> movingLeastSquares::grad
(
    const volScalarField& vf
) const
{
    return this->grad<scalar>(vf);
}


tmp<volTensorField> movingLeastSquares::grad
(
    const volVectorField& vf
) const
{
    return this->grad<vector>(vf);
}


autoPtr<CompactListList<scalar>>
movingLeastSquares::patchFaceQuadValues
(
    const volScalarField& vf,
    const label patchI
) const
{
    return patchQuadratureValues(vf.boundaryField()[patchI], quadrature());
}


autoPtr<CompactListList<vector>>
movingLeastSquares::patchFaceQuadValues
(
    const GeometricField<vector, fvPatchField, volMesh>& vf,
    const label patchI
) const
{
    return patchQuadratureValues(vf.boundaryField()[patchI], quadrature());
}


scalar movingLeastSquares::valueAtPoint
(
    const volScalarField& vf,
    const label cellID,
    const point& x
) const
{
    return this->evaluateAtPoint<scalar>(vf, cellID, x);
}


vector movingLeastSquares::valueAtPoint
(
    const volVectorField& vf,
    const label cellID,
    const point& x
) const
{
    return this->evaluateAtPoint<vector>(vf, cellID, x);
}


tmp<volSymmTensorField> movingLeastSquares::secondGrad
(
    const volScalarField& s
) const
{
    const fvMesh& mesh = mesh_;
    const globalIndex& globalCells = stencil().globalCells();
    const Map<FixedList<label, 2>>& remoteLoc = stencil().remoteCellLocation();

    auto& stencils =
        compactListListCRef(stencil().cellsStencil());
    auto& secondGradCoeffs =
        compactListListCRef(this->cellSecondGradCoeffs());

    const scalarField& sI = s.internalField();
    const List<Field<scalar>> remoteField = stencil().remoteFieldPerProc(sI);

    tmp<volSymmTensorField> tSecondGrad
    (
        new volSymmTensorField
        (
            IOobject
            (
                "secondGrad(" + s.name() + ")",
                mesh.time().timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            mesh,
            dimensionedSymmTensor
            (
                "zero",
                s.dimensions()/sqr(dimLength),
                symmTensor::zero
            ),
            "zeroGradient"
        )
    );

    volSymmTensorField& secondGrad = tmpRef(tSecondGrad);

    forAll(stencils, cellI)
    {
        const UList<label>& stencil = stencils[cellI];
        const UList<symmTensor>& coeffs = secondGradCoeffs[cellI];

        // Neighbour contribution
        forAll(stencil, cI)
        {
            secondGrad[cellI] +=
                coeffs[cI]
              * fieldValue
                (
                    stencil[cI],
                    globalCells,
                    remoteLoc,
                    sI,
                    remoteField
                );
        }

        // Cell-centre contribution
        secondGrad[cellI] += coeffs[stencil.size()] * sI[cellI];
    }

    secondGrad.correctBoundaryConditions();

    return tSecondGrad;
}


autoPtr<List<symmTensor3rdOrder>> movingLeastSquares::thirdGrad
(
    const volScalarField& s
) const
{
    const fvMesh& mesh = mesh_;
    const globalIndex& globalCells = stencil().globalCells();
    const Map<FixedList<label, 2>>& remoteLoc = stencil().remoteCellLocation();

    auto& stencils =
        compactListListCRef(stencil().cellsStencil());
    auto& thirdGradCoeffs =
        compactListListCRef(cellThirdGradCoeffs());

    const scalarField& sI = s.internalField();
    const List<Field<scalar>> remoteField = stencil().remoteFieldPerProc(sI);

    autoPtr<List<symmTensor3rdOrder>> tThirdGrad
    (
        new List<symmTensor3rdOrder>(mesh.nCells(), symmTensor3rdOrder::zero)
    );
    List<symmTensor3rdOrder>& thirdGrad = autoPtrRef(tThirdGrad);

    forAll(stencils, cellI)
    {
        const UList<label>& stencil = stencils[cellI];
        const UList<symmTensor3rdOrder>& coeffs = thirdGradCoeffs[cellI];

        // Neighbour contribution
        forAll(stencil, cI)
        {
            thirdGrad[cellI] +=
                coeffs[cI]
              * fieldValue
                (
                    stencil[cI],
                    globalCells,
                    remoteLoc,
                    sI,
                    remoteField
                );
        }

        // Cell-centre contribution
        thirdGrad[cellI] += coeffs[stencil.size()] * sI[cellI];
    }

    return tThirdGrad;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
