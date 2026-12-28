/*---------------------------------------------------------------------------*\
License
    This file is part of solids4foam.

    solids4foam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation, either version 3 of the License, or (at your
    option) any later version.

    solids4foam is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with solids4foam. If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#ifdef USE_PETSC

#include <algorithm>

#include "hofvm.H"
#include "multiplyCoeff.H"
#include "fvc.H"
#include "fvmD2dt2.H"
#include "compatibilityFunctions.H"
#include "deltaVectors.H"
#include "surfaceFields.H"
#include "petscErrorHandling.H"
#include "emptyPolyPatch.H"
#include "processorPolyPatch.H"
#include "processorFvPatch.H"
#ifndef FOAMEXTEND
    #include "PstreamBuffers.H"
#endif
#include "symmetryPolyPatch.H"
#include "fixedGradientFvPatchFields.H"
#include "symmetryFvPatchFields.H"

#ifdef OPENFOAM_COM
    #include "symmetryPlanePolyPatch.H"
#endif

namespace Foam
{

namespace
{

// Send one labelList per face of every processor patch to the neighbouring
// processor and return the lists received for the same faces (processor
// patch faces are ordered identically on both sides). Used to assemble the
// high-order stabilisation across processor faces
List<List<labelList>> swapProcessorFaceLists
(
    const fvMesh& mesh,
    const List<List<labelList>>& sendLists
)
{
    const polyBoundaryMesh& bm = mesh.boundaryMesh();
    List<List<labelList>> recvLists(bm.size());

    if (!Pstream::parRun())
    {
        return recvLists;
    }

#ifdef FOAMEXTEND
    // foam-extend has no PstreamBuffers. Its blocking OPstream is buffered
    // (MPI_Bsend), and the buffer would not hold a large mesh's stencils, so
    // the lists are flattened per neighbouring processor - for each face, its
    // size then its entries, the patches in order - and swapped with
    // Pstream::exchange, as leastSquaresStencil does
    List<labelList> sendBufs(Pstream::nProcs());
    {
        List<DynamicList<label>> bufs(Pstream::nProcs());

        forAll(bm, patchI)
        {
            if (isA<processorPolyPatch>(bm[patchI]))
            {
                const label nbrProcNo =
                    refCast<const processorPolyPatch>(bm[patchI])
                   .neighbProcNo();
                const List<labelList>& faceLists = sendLists[patchI];

                forAll(faceLists, faceI)
                {
                    bufs[nbrProcNo].append(faceLists[faceI].size());
                    bufs[nbrProcNo].append(faceLists[faceI]);
                }
            }
        }

        forAll(bufs, procI)
        {
            sendBufs[procI].transfer(bufs[procI]);
        }
    }

    List<labelList> recvBufs;
    labelListList sizes;
    Pstream::exchange<labelList, label>(sendBufs, recvBufs, sizes);

    // Read position in each processor's buffer
    labelList pos(Pstream::nProcs(), 0);

    forAll(bm, patchI)
    {
        if (isA<processorPolyPatch>(bm[patchI]))
        {
            const label nbrProcNo =
                refCast<const processorPolyPatch>(bm[patchI]).neighbProcNo();
            const labelList& buf = recvBufs[nbrProcNo];
            label& i = pos[nbrProcNo];
            List<labelList>& faceLists = recvLists[patchI];
            faceLists.setSize(bm[patchI].size());

            forAll(faceLists, faceI)
            {
                labelList& lst = faceLists[faceI];
                lst.setSize(buf[i++]);

                forAll(lst, j)
                {
                    lst[j] = buf[i++];
                }
            }
        }
    }
#else
    PstreamBuffers pBufs(Pstream::commsTypes::nonBlocking);

    forAll(bm, patchI)
    {
        if (isA<processorPolyPatch>(bm[patchI]))
        {
            const processorPolyPatch& procPatch =
                refCast<const processorPolyPatch>(bm[patchI]);
            UOPstream os(procPatch.neighbProcNo(), pBufs);
            os << sendLists[patchI];
        }
    }

    pBufs.finishedSends();

    forAll(bm, patchI)
    {
        if (isA<processorPolyPatch>(bm[patchI]))
        {
            const processorPolyPatch& procPatch =
                refCast<const processorPolyPatch>(bm[patchI]);
            UIPstream is(procPatch.neighbProcNo(), pBufs);
            is >> recvLists[patchI];
        }
    }
#endif

    return recvLists;
}


inline label nDisplacementEqns(const fvMesh& mesh)
{
    const label nD = mesh.nGeometricD();

    if (nD < 2)
    {
        FatalErrorInFunction
            << "Not implemented for nGeometricD = " << nD
            << exit(FatalError);
    }

    return nD;
}


inline void setTensorBlockValues
(
    List<PetscScalar>& values,
    const tensor& coeff,
    const label blockSize,
    const label nScalarEqns,
    const label rowOffset,
    const label colOffset
)
{
    std::fill(values.begin(), values.end(), 0.0);

    for (label i = 0; i < nScalarEqns; ++i)
    {
        for (label j = 0; j < nScalarEqns; ++j)
        {
            values[(i + rowOffset)*blockSize + j + colOffset] = coeff[i*3 + j];
        }
    }
}


inline void addTensorCoeff
(
    Mat matrix,
    List<PetscScalar>& values,
    const tensor& coeff,
    const PetscInt globalBlockRowI,
    const PetscInt globalBlockColI,
    const label blockSize,
    const label nScalarEqns,
    const label rowOffset,
    const label colOffset
)
{
    setTensorBlockValues
    (
        values,
        coeff,
        blockSize,
        nScalarEqns,
        rowOffset,
        colOffset
    );

    AssertPETSc
    (
        MatSetValuesBlocked
        (
            matrix,
            1,
            &globalBlockRowI,
            1,
            &globalBlockColI,
            values.cdata(),
            ADD_VALUES
        )
    );
}

} // End anonymous namespace


Foam::tensor Foam::hofvm::laplacianCoeff
(
    const scalar& gamma,
    const scalar& quadWeight,
    const vector& gradInterpCoeff,
    const vector& faceNormal
)
{
    return I*gamma*quadWeight*(gradInterpCoeff & faceNormal);
}


Foam::tensor Foam::hofvm::laplacianTransposeCoeff
(
    const scalar& gamma,
    const scalar& quadWeight,
    const vector& gradInterpCoeff,
    const vector& faceNormal
)
{
    const vector& c = gradInterpCoeff;
    const vector& n = faceNormal;

    return gamma*quadWeight
       *tensor
        (
            c.x()*n.x(), c.x()*n.y(), c.x()*n.z(),
            c.y()*n.x(), c.y()*n.y(), c.y()*n.z(),
            c.z()*n.x(), c.z()*n.y(), c.z()*n.z()
        );
}


Foam::tensor Foam::hofvm::laplacianTraceCoeff
(
    const scalar& gamma,
    const scalar& quadWeight,
    const vector& gradInterpCoeff,
    const vector& faceNormal
)
{
    const vector& c = gradInterpCoeff;
    const vector& n = faceNormal;

    return gamma*quadWeight
       *tensor
        (
            c.x()*n.x(), c.y()*n.x(), c.z()*n.x(),
            c.x()*n.y(), c.y()*n.y(), c.z()*n.y(),
            c.x()*n.z(), c.y()*n.z(), c.z()*n.z()
        );
}


Foam::tmp<Foam::fvVectorMatrix> Foam::hofvm::d2dt2(const volVectorField& D)
{
    // The inertia block of the approximate Jacobian: the acceleration of the
    // cell values. The coupling to the stencil cells that the cell averaging
    // in the residual (hofvc::d2dt2) adds is not included here. Where the
    // matrix has the stencil sparsity, cellAverageIntoPETScMatrix adds it;
    // otherwise it is neglected, which affects only the convergence rate
    // when this matrix preconditions a Jacobian-free Newton-Krylov solution
    return fvm::d2dt2(D);
}


void Foam::hofvm::cellAverageIntoPETScMatrix
(
    Mat jac,
    const foamPetscSnesHelper& petscSnesHelper,
    const leastSquaresScheme& reconstruction,
    const scalarField& diagCoeffs,
    const label rowOffset,
    const label colOffset
)
{
    // The residual does not average cell-average unknowns, and a zero term
    // (steady state) has no coefficients to spread
    if
    (
        reconstruction.cellAverageUnknowns()
     || gMax(mag(diagCoeffs)) < VSMALL
    )
    {
        return;
    }

    const fvMesh& mesh = reconstruction.mesh();
    const label nScalarEqns = nDisplacementEqns(mesh);

    auto& cellStencils = compactListListCRef
    (
        reconstruction.stencil().cellsStencil()
    );
    auto& averageCoeffs = compactListListCRef
    (
        reconstruction.cellAverageValueCoeffs()
    );

    label blockSize = -1;
    AssertPETSc(MatGetBlockSize(jac, &blockSize));
    List<PetscScalar> values(blockSize*blockSize, 0.0);

    forAll(diagCoeffs, cellI)
    {
        const labelUList cellStencil = cellStencils[cellI];
        const UList<scalar> coeffs = averageCoeffs[cellI];
        const PetscInt globalRow =
            petscSnesHelper.globalCells().toGlobal(cellI);

        // Coefficients are ordered as the cell stencil followed by the cell
        // itself. The diagonal already holds diagCoeffs, so one is
        // subtracted from the coefficient of the cell itself
        forAll(coeffs, coeffI)
        {
            const bool ownCell = coeffI >= cellStencil.size();
            const PetscInt globalCol =
                ownCell ? globalRow : PetscInt(cellStencil[coeffI]);
            const scalar weight =
                ownCell ? coeffs[coeffI] - 1.0 : coeffs[coeffI];

            addTensorCoeff
            (
                jac,
                values,
                diagCoeffs[cellI]*weight*I,
                globalRow,
                globalCol,
                blockSize,
                nScalarEqns,
                rowOffset,
                colOffset
            );
        }
    }
}


namespace hofvm
{

static label hofvmLaplacianPETSc
(
    Mat matrix,
    const foamPetscSnesHelper& petscSnesHelper,
    const leastSquaresScheme& reconstruction,
    const volVectorField& D,
    const volScalarField* diffusivityPtr,
    tensor (*calcCoeff)
    (
        const scalar& gamma,
        const scalar& quadWeight,
        const vector& gradInterpCoeff,
        const vector& faceNormal
    ),
    const List<mat66>* materialTangentPtr,
    const surfaceScalarField* ownWeightPtr,
    const label rowOffset,
    const label colOffset
)
{
    const fvMesh& mesh = D.mesh();

    if (bool(diffusivityPtr) == bool(materialTangentPtr))
    {
        FatalErrorInFunction
            << "Supply exactly one of a scalar diffusivity and a material "
            << "tangent."
            << abort(FatalError);
    }

    const labelUList& owner = mesh.owner();
    const labelUList& neighbour = mesh.neighbour();
    const surfaceVectorField n(mesh.Sf()/mesh.magSf());
    const label nScalarEqns = nDisplacementEqns(mesh);

    // Diffusion coefficient linearly interpolated to face centres.
    // If Gamma is not constant, next step is to interpolate diffusivity to
    // quad points using  hofvc::interpolate
    // Interpolated only on the scalar-coefficient path. With a full material
    // tangent there is no scalar diffusivity to interpolate
    autoPtr<surfaceScalarField> gammaPtr;
    if (diffusivityPtr)
    {
        gammaPtr.set(new surfaceScalarField(fvc::interpolate(*diffusivityPtr)));
    }

    const scalarField* gammaIPtr =
        diffusivityPtr ? &Foam::primitiveField(gammaPtr()) : nullptr;

    // Coefficient at one quadrature point.
    // Either one of the three isotropic kernels scaled by a scalar
    // diffusivity, or the full material tangent contracted with the face area
    // vector and the gradient interpolation coefficient. The two agree
    // identically for an isotropic tangent: summing the laplacian, transpose
    // and trace kernels gives w*(mu*(n.g)*I + mu*g_i*n_j + lambda*n_i*g_j),
    // which is Sf_m C_mikl g_k delta_lj with Sf = w*n
    auto coeffAt =
        [&]
        (
            const label faceID,
            const scalar gammaFace,
            const scalar quadPointW,
            const vector& gradInterpCoeff,
            const vector& faceNormal
        ) -> tensor
        {
            if (materialTangentPtr)
            {
                tensor c(tensor::zero);
                multiplyCoeff
                (
                    c,
                    quadPointW*faceNormal,
                    (*materialTangentPtr)[faceID],
                    gradInterpCoeff
                );
                return c;
            }

            return calcCoeff
            (
                gammaFace, quadPointW, gradInterpCoeff, faceNormal
            );
        };

    // Face quadrature points weights, stencils and gradient interpolation
    // coefficients
    auto& faceQuadWeights = compactListListCRef
    (
        reconstruction.quadrature().faceQuadWeights()
    );
    auto& stencils = compactListListCRef
    (
        reconstruction.faceGradStencil()
    );
#ifdef FOAMEXTEND
    List<CompactListList<vector>>& gradCoeffs =
        const_cast<List<CompactListList<vector>>&>
        (
            reconstruction.faceGradCoeffs()
        );
#else
    const List<CompactListList<vector>>& gradCoeffs =
        reconstruction.faceGradCoeffs();
#endif

    // Get the blockSize
    label blockSize = -1;
    AssertPETSc(MatGetBlockSize(matrix, &blockSize));

    // Initialise the block coefficient
    const label nCoeffCmpts = blockSize*blockSize;
    List<PetscScalar> values(nCoeffCmpts, 0.0);

    // Faces between two materials. The residual
    // takes the face traction as ownWeight*(owner side) + (1 - ownWeight)*
    // (neighbour side), each side reconstructed from its own stencil and
    // evaluated by its own material (solidModel::combineInterfaceTraction).
    // Assemble the same combination here: the owner-side coefficients with
    // the owner cell's coefficient, the neighbour-side coefficients
    // (interfaceNeighbourFacesStencil) with the neighbour cell's, weighted by
    // the owner weight that the residual supplies. Scalar-coefficient path
    // only. A processor interface face assembles this side only, with this
    // side's cell coefficient and weight, as the other side's stencil is on
    // the other processor.
    // The neighbour-side accessors may be collective, so every rank calls
    // them, including a rank with no faces, whose interface face list is
    // empty
    const boolList& interfaceFaceFlags =
        reconstruction.stencil().materialInterfaceFace();
    const CompactListList<label>* neiStencilsPtr =
        diffusivityPtr
      ? reconstruction.interfaceNeighbourFaceGradStencilPtr()
      : nullptr;
#ifdef FOAMEXTEND
    List<CompactListList<vector>>* neiGradCoeffsPtr =
        neiStencilsPtr
      ? const_cast<List<CompactListList<vector>>*>
        (
            reconstruction.interfaceNeighbourFaceGradCoeffsPtr()
        )
      : nullptr;
#else
    const List<CompactListList<vector>>* neiGradCoeffsPtr =
        neiStencilsPtr
      ? reconstruction.interfaceNeighbourFaceGradCoeffsPtr()
      : nullptr;
#endif

    // With more than one material the weights are required: they come from
    // the residual, which is evaluated before the Jacobian
    if (neiGradCoeffsPtr && !ownWeightPtr)
    {
        FatalErrorInFunction
            << "With more than one material the high-order Jacobian needs "
            << "the interface owner weights of the residual, which were not "
            << "supplied or not yet computed"
            << abort(FatalError);
    }

    // Loop over internal faces
    forAll(owner, faceI)
    {
        const vector& faceNormal = n[faceI];
        const scalar gammaFace =
            gammaIPtr
          ? (*gammaIPtr)[faceI]
          : 0.0;
        const label ownCellID = owner[faceI];
        const label neiCellID = neighbour[faceI];
        const PetscInt globalOwnRow =
            petscSnesHelper.globalCells().toGlobal(ownCellID);
        const PetscInt globalNeiRow =
            petscSnesHelper.globalCells().toGlobal(neiCellID);
        const labelUList stencil = stencils[faceI];

        if (neiGradCoeffsPtr && interfaceFaceFlags[faceI])
        {
            const scalar wOwn = Foam::primitiveField(*ownWeightPtr)[faceI];
            const scalarField& gammaCells = *diffusivityPtr;
            auto& neiStencils = compactListListCRef(*neiStencilsPtr);
            const labelUList neiStencil = neiStencils[faceI];

            for (label sideI = 0; sideI < 2; ++sideI)
            {
                const scalar w = (sideI == 0 ? wOwn : 1.0 - wOwn);
                if (w == 0)
                {
                    continue;
                }
                const scalar gSide =
                    gammaCells[sideI == 0 ? ownCellID : neiCellID];
                const labelUList sideStencil =
                    (sideI == 0 ? stencil : neiStencil);
#ifdef FOAMEXTEND
                CompactListList<vector>& sideCoeffs =
#else
                const CompactListList<vector>& sideCoeffs =
#endif
                (
                    sideI == 0 ? gradCoeffs[faceI] : (*neiGradCoeffsPtr)[faceI]
                );

                // The weighted gradient interpolation coefficients are summed
                // over the quadrature points, as on the other faces below
                forAll(sideStencil, cI)
                {
                    vector weightedGradCoeff = vector::zero;

                    forAll(faceQuadWeights[faceI], qpI)
                    {
                        weightedGradCoeff +=
                            faceQuadWeights[faceI][qpI]*sideCoeffs[qpI][cI];
                    }

                    const tensor coeff =
                        w*calcCoeff
                        (
                            gSide,
                            1.0,
                            weightedGradCoeff,
                            faceNormal
                        );

                    addTensorCoeff
                    (
                        matrix,
                        values,
                        coeff,
                        globalOwnRow,
                        sideStencil[cI],
                        blockSize,
                        nScalarEqns,
                        rowOffset,
                        colOffset
                    );
                    addTensorCoeff
                    (
                        matrix,
                        values,
                        -coeff,
                        globalNeiRow,
                        sideStencil[cI],
                        blockSize,
                        nScalarEqns,
                        rowOffset,
                        colOffset
                    );
                }
            }

            continue;
        }

        // All quadrature points of the face contribute to the same matrix
        // blocks: the owner and neighbour rows and the stencil cells. The
        // coefficient is linear in the product of the quadrature weight and
        // the gradient interpolation coefficient, and the normal and the
        // stiffness are those of the face. The weighted gradient
        // interpolation coefficients are therefore summed over the
        // quadrature points first, so that every block is calculated and
        // inserted once per face
        forAll(stencil, cI)
        {
            vector weightedGradCoeff = vector::zero;

            forAll(faceQuadWeights[faceI], qpI)
            {
                weightedGradCoeff +=
                    faceQuadWeights[faceI][qpI]*gradCoeffs[faceI][qpI][cI];
            }

            const PetscInt globalCellID = stencil[cI];
            const tensor coeff =
                coeffAt
                (
                    faceI,
                    gammaFace,
                    1.0,
                    weightedGradCoeff,
                    faceNormal
                );

            addTensorCoeff
            (
                matrix,
                values,
                coeff,
                globalOwnRow,
                globalCellID,
                blockSize,
                nScalarEqns,
                rowOffset,
                colOffset
            );

            addTensorCoeff
            (
                matrix,
                values,
                -coeff,
                globalNeiRow,
                globalCellID,
                blockSize,
                nScalarEqns,
                rowOffset,
                colOffset
            );
        }
    }

    // Loop over boundary faces
    forAll(mesh.boundaryMesh(), patchI)
    {
        const polyPatch& pp = mesh.boundaryMesh()[patchI];
        const fvPatchVectorField& patchField = D.boundaryField()[patchI];

        if (isA<emptyPolyPatch>(pp))
        {
            continue;
        }

        if (isA<processorPolyPatch>(pp))
        {
            const scalarField* pGammaPtr =
                diffusivityPtr
              ? &gammaPtr().boundaryField()[patchI]
              : nullptr;
            const vectorField patchNormal(mesh.boundary()[patchI].nf());
            const label start = pp.start();

            forAll(pp, faceI)
            {
                const label faceID = faceI + start;
                const label ownCellID = mesh.faceOwner()[faceID];
                const PetscInt globalOwnRow =
                    petscSnesHelper.globalCells().toGlobal(ownCellID);
                const vector& faceNormal = patchNormal[faceI];
                // The scalar coefficient is unused on the material-tangent path
                scalar gammaFace =
                    pGammaPtr ? (*pGammaPtr)[faceI] : 0.0;
                if (neiGradCoeffsPtr && interfaceFaceFlags[faceID])
                {
                    const scalar wOwn =
                        ownWeightPtr->boundaryField()[patchI][faceI];
                    gammaFace = wOwn*(*diffusivityPtr)[ownCellID];
                }
                const labelUList stencil = stencils[faceID];

                forAll(faceQuadWeights[faceID], qpI)
                {
                    const scalar quadPointW = faceQuadWeights[faceID][qpI];

                    forAll(stencil, cI)
                    {
                        const PetscInt globalCellID = stencil[cI];
                        const tensor coeff =
                            coeffAt
                            (
                                faceID,
                                gammaFace,
                                quadPointW,
                                gradCoeffs[faceID][qpI][cI],
                                faceNormal
                            );

                        addTensorCoeff
                        (
                            matrix,
                            values,
                            coeff,
                            globalOwnRow,
                            globalCellID,
                            blockSize,
                            nScalarEqns,
                            rowOffset,
                            colOffset
                        );
                    }
                }
            }

            continue;
        }

        if (pp.coupled())
        {
            // Cyclic not supprted but can be added if needed
            FatalErrorInFunction
                << "Coupled boundary patches are not implemented for the "
                << "high-order Jacobian."
                << abort(FatalError);
        }

        const scalarField* pGammaPtr =
            diffusivityPtr
          ? &gammaPtr().boundaryField()[patchI]
          : nullptr;
        const vectorField patchNormal(mesh.boundary()[patchI].nf());
        const label start = pp.start();

        if
        (
            isA<symmetryPolyPatch>(pp)
#ifdef OPENFOAM_COM
         || isA<symmetryPlanePolyPatch>(pp)
#endif
        )
        {
            auto& cellStencils =
                compactListListCRef(reconstruction.stencil().cellsStencil());

            // On a symmetry or solidSymmetry patch, the residual of every
            // solid model keeps only the normal component of the traction
            // (enforceTractionBoundaries), so the coefficients of the faces
            // are projected onto the normal too. On a symmetryPlane patch the
            // residuals differ: the total and updated Lagrangian ones keep
            // the shear traction. There the coefficients are kept in full
            const bool normalTractionOnly =
                isA<symmetryFvPatchVectorField>(patchField);

            forAll(pp, faceI)
            {
                const label faceID = faceI + start;
                const label ownCellID = mesh.faceOwner()[faceID];
                const PetscInt globalOwnRow =
                    petscSnesHelper.globalCells().toGlobal(ownCellID);

                // Householder reflection matrix
                const vector& faceNormal = patchNormal[faceI];
                const tensor R = I - 2.0*sqr(faceNormal);

                // Projection of the face coefficients onto the normal
                const tensor projection =
                    normalTractionOnly ? tensor(sqr(faceNormal)) : tensor::I;

                // The scalar coefficient is unused on the material-tangent path
                const scalar gammaFace =
                    pGammaPtr ? (*pGammaPtr)[faceI] : 0.0;
                const labelUList stencil = stencils[faceID];
                const label stencilSize = stencil.size();
                const labelUList cellStencil = cellStencils[ownCellID];
                const label Nn = cellStencil.size();

                forAll(faceQuadWeights[faceID], qpI)
                {
                    const scalar quadPointW = faceQuadWeights[faceID][qpI];
                    const UList<vector>& qpCoeffs = gradCoeffs[faceID][qpI];

                    if (qpCoeffs.size() == 2*stencilSize)
                    {
                        // movingLeastSquares layout: physical stencil followed
                        // by mirrored stencil
                        for (label cI = 0; cI < stencilSize; ++cI)
                        {
                            const PetscInt globalCellID = stencil[cI];

                            const tensor coeff =
                                coeffAt
                                (
                                    faceID,
                                    gammaFace,
                                    quadPointW,
                                    qpCoeffs[cI],
                                    faceNormal
                                );

                            const tensor mirrorCoeff =
                                coeffAt
                                (
                                    faceID,
                                    gammaFace,
                                    quadPointW,
                                    qpCoeffs[cI + stencilSize],
                                    faceNormal
                                ) & R;

                            addTensorCoeff
                            (
                                matrix,
                                values,
                                projection & coeff,
                                globalOwnRow,
                                globalCellID,
                                blockSize,
                                nScalarEqns,
                                rowOffset,
                                colOffset
                            );

                            addTensorCoeff
                            (
                                matrix,
                                values,
                                projection & mirrorCoeff,
                                globalOwnRow,
                                globalCellID,
                                blockSize,
                                nScalarEqns,
                                rowOffset,
                                colOffset
                            );
                        }
                    }
                    else if (qpCoeffs.size() == 2*Nn + 1)
                    {
                        // cellLeastSquares (kExact / pointLeastSquares) layout:
                        // physical cellStencil [0..Nn-1], mirrored owner [Nn],
                        // mirrored cellStencil [Nn+1..2*Nn], all acting on
                        // differences from ownerValue
                        vector sumAll = qpCoeffs[Nn];

                        for (label sI = 0; sI < Nn; ++sI)
                        {
                            const PetscInt globalCellID = cellStencil[sI];
                            sumAll += qpCoeffs[sI] + qpCoeffs[Nn + 1 + sI];

                            const tensor coeff =
                                coeffAt
                                (
                                    faceID,
                                    gammaFace,
                                    quadPointW,
                                    qpCoeffs[sI],
                                    faceNormal
                                );

                            const tensor mirrorCoeff =
                                coeffAt
                                (
                                    faceID,
                                    gammaFace,
                                    quadPointW,
                                    qpCoeffs[Nn + 1 + sI],
                                    faceNormal
                                ) & R;

                            addTensorCoeff
                            (
                                matrix,
                                values,
                                projection & coeff,
                                globalOwnRow,
                                globalCellID,
                                blockSize,
                                nScalarEqns,
                                rowOffset,
                                colOffset
                            );

                            addTensorCoeff
                            (
                                matrix,
                                values,
                                projection & mirrorCoeff,
                                globalOwnRow,
                                globalCellID,
                                blockSize,
                                nScalarEqns,
                                rowOffset,
                                colOffset
                            );
                        }

                        const tensor ownCoeff =
                            coeffAt
                            (
                                faceID,
                                gammaFace,
                                quadPointW,
                                -sumAll,
                                faceNormal
                            );

                        const tensor mirrorOwnCoeff =
                            coeffAt
                            (
                                faceID,
                                gammaFace,
                                quadPointW,
                                qpCoeffs[Nn],
                                faceNormal
                            ) & R;

                        addTensorCoeff
                        (
                            matrix,
                            values,
                            projection & ownCoeff,
                            globalOwnRow,
                            globalOwnRow,
                            blockSize,
                            nScalarEqns,
                            rowOffset,
                            colOffset
                        );

                        addTensorCoeff
                        (
                            matrix,
                            values,
                            projection & mirrorOwnCoeff,
                            globalOwnRow,
                            globalOwnRow,
                            blockSize,
                            nScalarEqns,
                            rowOffset,
                            colOffset
                        );
                    }
                    else
                    {
                        FatalErrorInFunction
                            << "Unexpected symmetry face coefficient count "
                            << qpCoeffs.size() << " on face " << faceID
                            << " (expected " << 2*stencilSize << " or "
                            << 2*Nn + 1 << ")" << abort(FatalError);
                    }
                }
            }

            continue;
        }

        if (patchField.fixesValue())
        {
            forAll(pp, faceI)
            {
                const label faceID = faceI + start;
                const label ownCellID = mesh.faceOwner()[faceID];
                const PetscInt globalOwnRow =
                    petscSnesHelper.globalCells().toGlobal(ownCellID);
                const vector& faceNormal = patchNormal[faceI];
                // The scalar coefficient is unused on the material-tangent path
                const scalar gammaFace =
                    pGammaPtr ? (*pGammaPtr)[faceI] : 0.0;
                const labelUList stencil = stencils[faceID];

                forAll(faceQuadWeights[faceID], qpI)
                {
                    const scalar quadPointW = faceQuadWeights[faceID][qpI];

                    forAll(stencil, cI)
                    {
                        const PetscInt globalCellID = stencil[cI];
                        const tensor coeff =
                            coeffAt
                            (
                                faceID,
                                gammaFace,
                                quadPointW,
                                gradCoeffs[faceID][qpI][cI],
                                faceNormal
                            );

                        addTensorCoeff
                        (
                            matrix,
                            values,
                            coeff,
                            globalOwnRow,
                            globalCellID,
                            blockSize,
                            nScalarEqns,
                            rowOffset,
                            colOffset
                        );
                    }
                }
            }

            continue;
        }

        if (isA<fixedGradientFvPatchVectorField>(patchField))
        {
            continue;
        }

        FatalErrorInFunction
            << "Unsupported patch type '" << pp.type()
            << "' for high-order Jacobian assembly on patch '"
            << pp.name() << "'."
            << abort(FatalError);
    }

    return 0;
}

} // End namespace hofvm


label Foam::hofvm::initialiseJacobian
(
    Mat& jac,
    const foamPetscSnesHelper& petscSnesHelper,
    const leastSquaresScheme& reconstruction,
    const volVectorField& D,
    const label blockSize,
    const bool createMat
)
{
    const fvMesh& mesh = D.mesh();

    if (jac)
    {
        FatalErrorInFunction
            << "Jacobian matrix already initialised"
            << abort(FatalError);
    }

    const label blockn = mesh.nCells();
    const PetscInt bs = static_cast<PetscInt>(blockSize);
    const PetscInt n = static_cast<PetscInt>(blockn)*bs;
    const PetscInt N =
        static_cast<PetscInt>(returnReduce(label(n), sumOp<label>()));

    if (createMat)
    {
        AssertPETSc(MatCreate(PETSC_COMM_WORLD, &jac));
        AssertPETSc(MatSetSizes(jac, n, n, N, N));
        AssertPETSc(MatSetType(jac, MATMPIBAIJ));
        AssertPETSc(MatSetBlockSize(jac, blockSize));
        AssertPETSc(MatSetFromOptions(jac));
    }

    auto& stencils = compactListListCRef
    (
        reconstruction.faceGradStencil()
    );
    auto& cellStencils = compactListListCRef
    (
        reconstruction.stencil().cellsStencil()
    );
    const globalIndex& reconstructionGlobalCells =
        reconstruction.stencil().globalCells();

    const labelUList& owner = mesh.owner();
    const labelUList& neighbour = mesh.neighbour();
    List<labelHashSet> rowCols(blockn);

    forAll(rowCols, cellI)
    {
        rowCols[cellI] = labelHashSet(64);
        rowCols[cellI].insert
        (
            petscSnesHelper.globalCells().toGlobal(cellI)
        );
    }

    // Collective: called on every rank, including one with no faces
    const CompactListList<label>* initNeiStencilsPtr =
        reconstruction.interfaceNeighbourFaceGradStencilPtr();

    forAll(owner, faceI)
    {
        const label ownCellID = owner[faceI];
        const label neiCellID = neighbour[faceI];
        const labelUList faceStencil = stencils[faceI];

        forAll(faceStencil, cI)
        {
            const label globalCellID = faceStencil[cI];
            rowCols[ownCellID].insert(globalCellID);
            rowCols[neiCellID].insert(globalCellID);
        }

        // The neighbour-side stencil of a face between two materials enters
        // the high-order Jacobian too
        if
        (
            initNeiStencilsPtr
         && reconstruction.stencil().materialInterfaceFace()[faceI]
        )
        {
            auto& neiStencils = compactListListCRef(*initNeiStencilsPtr);
            const labelUList neiStencil = neiStencils[faceI];
            forAll(neiStencil, cI)
            {
                rowCols[ownCellID].insert(neiStencil[cI]);
                rowCols[neiCellID].insert(neiStencil[cI]);
            }
        }

        // Here we will insert cells that are being used by stabilisation
        // Stabilisation is using cell centred stencils
        const label globalOwnCellID =
            reconstructionGlobalCells.toGlobal(ownCellID);
        const label globalNeiCellID =
            reconstructionGlobalCells.toGlobal(neiCellID);

        rowCols[ownCellID].insert(globalOwnCellID);
        rowCols[ownCellID].insert(globalNeiCellID);
        rowCols[neiCellID].insert(globalOwnCellID);
        rowCols[neiCellID].insert(globalNeiCellID);

        forAll(cellStencils[ownCellID], cI)
        {
            const label globalCellID = cellStencils[ownCellID][cI];
            rowCols[ownCellID].insert(globalCellID);
            rowCols[neiCellID].insert(globalCellID);
        }

        forAll(cellStencils[neiCellID], cI)
        {
            const label globalCellID = cellStencils[neiCellID][cI];
            rowCols[ownCellID].insert(globalCellID);
            rowCols[neiCellID].insert(globalCellID);
        }
    }

    forAll(mesh.boundaryMesh(), patchI)
    {
        const polyPatch& pp = mesh.boundaryMesh()[patchI];
        const fvPatchVectorField& patchField = D.boundaryField()[patchI];

        if (isA<emptyPolyPatch>(pp))
        {
            continue;
        }

        if (isA<processorPolyPatch>(pp))
        {
            const label start = pp.start();

            forAll(pp, faceI)
            {
                const label faceID = faceI + start;
                const label ownCellID = mesh.faceOwner()[faceID];
                const labelUList faceStencil = stencils[faceID];

                forAll(faceStencil, cI)
                {
                    rowCols[ownCellID].insert(faceStencil[cI]);
                }
            }

            continue;
        }

        // Cyclic not supported
        if (pp.coupled())
        {
            FatalErrorInFunction
                << "Coupled boundary patches are not implemented for the "
                << "high-order Jacobian."
                << abort(FatalError);
        }

        if
        (
            patchField.fixesValue()
         || isA<symmetryPolyPatch>(pp)
#ifdef OPENFOAM_COM
         || isA<symmetryPlanePolyPatch>(pp)
#endif
        )
        {
            const label start = pp.start();

            forAll(pp, faceI)
            {
                const label faceID = faceI + start;
                const label ownCellID = mesh.faceOwner()[faceID];
                const labelUList faceStencil = stencils[faceID];

                forAll(faceStencil, cI)
                {
                    rowCols[ownCellID].insert(faceStencil[cI]);
                }

                if (patchField.fixesValue())
                {
                    const labelUList cellStencil =
                        cellStencils[ownCellID];

                    forAll(cellStencil, cI)
                    {
                        rowCols[ownCellID].insert(cellStencil[cI]);
                    }
                }
            }
        }
    }

    // Processor faces: the high-order alpha stabilisation couples the owner
    // cell to the cell-centred stencil of the cell on the other side, and
    // each processor inserts its own side into both rows (see
    // insertAlphaStabIntoPETScMatrix). Reserve the columns of the
    // neighbour's stencil in the local row. Only processor faces are
    // affected, so serial runs allocate exactly as before.
    if (Pstream::parRun())
    {
        const polyBoundaryMesh& bm = mesh.boundaryMesh();
        List<List<labelList>> sendLists(bm.size());

        forAll(bm, patchI)
        {
            if (!isA<processorPolyPatch>(bm[patchI]))
            {
                continue;
            }

            const polyPatch& pp = bm[patchI];
            List<labelList>& faceLists = sendLists[patchI];
            faceLists.setSize(pp.size());

            forAll(pp, faceI)
            {
                const label ownCellID = mesh.faceOwner()[pp.start() + faceI];
                const labelUList cellStencil = cellStencils[ownCellID];
                labelList& cols = faceLists[faceI];
                cols.setSize(cellStencil.size() + 1);
                forAll(cellStencil, cI)
                {
                    cols[cI] = cellStencil[cI];
                }
                cols[cellStencil.size()] =
                    reconstructionGlobalCells.toGlobal(ownCellID);

                // Own side, inserted into the local row
                forAll(cols, cI)
                {
                    rowCols[ownCellID].insert(cols[cI]);
                }
            }
        }

        const List<List<labelList>> recvLists =
            swapProcessorFaceLists(mesh, sendLists);

        forAll(bm, patchI)
        {
            if (!isA<processorPolyPatch>(bm[patchI]))
            {
                continue;
            }

            const polyPatch& pp = bm[patchI];

            forAll(pp, faceI)
            {
                const label ownCellID = mesh.faceOwner()[pp.start() + faceI];
                const labelList& cols = recvLists[patchI][faceI];

                forAll(cols, cI)
                {
                    rowCols[ownCellID].insert(cols[cI]);
                }
            }
        }
    }

#ifndef OPENFOAM_COM
    const label myProcNo = Pstream::myProcNo();
    const label gStart = petscSnesHelper.globalCells().offset(myProcNo);
    const label gEnd =
        gStart + petscSnesHelper.globalCells().localSize(myProcNo);
#else
    const label gStart = petscSnesHelper.globalCells().localStart();
    const label gEnd = petscSnesHelper.globalCells().localEnd();
#endif
    List<PetscInt> d_nnz(blockn, 0);
    List<PetscInt> o_nnz(blockn, 0);

    forAll(rowCols, cellI)
    {
        forAllConstIter(labelHashSet, rowCols[cellI], iter)
        {
            const label gCol = iter.key();

            if (gCol >= gStart && gCol < gEnd)
            {
                ++d_nnz[cellI];
            }
            else
            {
                ++o_nnz[cellI];
            }
        }
    }

    AssertPETSc
    (
        MatMPIBAIJSetPreallocation
        (
            jac,
            blockSize,
            0,
            d_nnz.data(),
            0,
            o_nnz.data()
        )
    );

    AssertPETSc(MatSetOption(jac, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_TRUE));
    AssertPETSc(MatSetOption(jac, MAT_KEEP_NONZERO_PATTERN, PETSC_TRUE));

    PetscBool matIsAIJ = PETSC_FALSE;
    AssertPETSc
    (
        PetscObjectTypeCompareAny
        (
            reinterpret_cast<PetscObject>(jac),
            &matIsAIJ,
            MATSEQAIJ,
            MATMPIAIJ,
            ""
        )
    );

    if (matIsAIJ)
    {
        AssertPETSc(MatSetOption(jac, MAT_IGNORE_ZERO_ENTRIES, PETSC_TRUE));
    }

    return 0;
}


void Foam::hofvm::laplacianIntoPETScMatrix
(
    Mat jac,
    const foamPetscSnesHelper& petscSnesHelper,
    const leastSquaresScheme& reconstruction,
    const volVectorField& D,
    const volScalarField& diffusivity,
    const surfaceScalarField* interfaceOwnerWeight,
    const label rowOffset,
    const label colOffset
)
{
    hofvm::hofvmLaplacianPETSc
    (
        jac,
        petscSnesHelper,
        reconstruction,
        D,
        &diffusivity,
        hofvm::laplacianCoeff,
        nullptr,          // no material tangent on this path
        interfaceOwnerWeight,
        rowOffset,
        colOffset
    );
}


void Foam::hofvm::laplacianTransposeIntoPETScMatrix
(
    Mat jac,
    const foamPetscSnesHelper& petscSnesHelper,
    const leastSquaresScheme& reconstruction,
    const volVectorField& D,
    const volScalarField& diffusivity,
    const surfaceScalarField* interfaceOwnerWeight,
    const label rowOffset,
    const label colOffset
)
{
    hofvm::hofvmLaplacianPETSc
    (
        jac,
        petscSnesHelper,
        reconstruction,
        D,
        &diffusivity,
        hofvm::laplacianTransposeCoeff,
        nullptr,          // no material tangent on this path
        interfaceOwnerWeight,
        rowOffset,
        colOffset
    );
}


void Foam::hofvm::laplacianTraceIntoPETScMatrix
(
    Mat jac,
    const foamPetscSnesHelper& petscSnesHelper,
    const leastSquaresScheme& reconstruction,
    const volVectorField& D,
    const volScalarField& diffusivity,
    const surfaceScalarField* interfaceOwnerWeight,
    const label rowOffset,
    const label colOffset
)
{
    hofvm::hofvmLaplacianPETSc
    (
        jac,
        petscSnesHelper,
        reconstruction,
        D,
        &diffusivity,
        hofvm::laplacianTraceCoeff,
        nullptr,          // no material tangent on this path
        interfaceOwnerWeight,
        rowOffset,
        colOffset
    );
}


void Foam::hofvm::divSigmaIntoPETScMatrix
(
    Mat jac,
    const foamPetscSnesHelper& petscSnesHelper,
    const leastSquaresScheme& reconstruction,
    const volVectorField& D,
    const List<mat66>& materialTangent,
    const label rowOffset,
    const label colOffset
)
{
    if (materialTangent.size() != D.mesh().nFaces())
    {
        FatalErrorInFunction
            << "The material tangent must be indexed by mesh face and sized "
            << D.mesh().nFaces() << ", but it has "
            << materialTangent.size() << " entries."
            << exit(FatalError);
    }

    hofvm::hofvmLaplacianPETSc
    (
        jac,
        petscSnesHelper,
        reconstruction,
        D,
        nullptr,          // no scalar diffusivity on this path
        nullptr,          // and so no scalar coefficient kernel
        &materialTangent,
        nullptr,          // more than one material is refused on this path
        rowOffset,
        colOffset
    );
}


void Foam::hofvm::insertAlphaStabIntoPETScMatrix
(
    Mat jac,
    const foamPetscSnesHelper& petscSnesHelper,
    const leastSquaresScheme& reconstruction,
    const volVectorField& D,
    const surfaceScalarField& diffusivity,
    const scalar scaleFactor,
    const surfaceScalarField* interfaceMultPtr,
    const label rowOffset,
    const label colOffset
)
{
     // Skip in the case of very small stabilisation factor
    if ( mag(scaleFactor) < SMALL)
    {
        return;
    }

    // Preliminaries
    const fvMesh& mesh = D.mesh();
    const label nScalarEqns = nDisplacementEqns(mesh);
    const labelUList& owner = mesh.owner();
    const labelUList& neighbour = mesh.neighbour();
    const vectorField& C = mesh.C();
    const surfaceVectorField n(mesh.Sf()/mesh.magSf());
    const vectorField& nI = n.internalField();
    const vectorField deltaI(deltaVectors(mesh));
    const scalarField& magSfI = mesh.magSf().internalField();
    const scalarField& diffusivityI = diffusivity.internalField();

    auto& cellStencils = compactListListCRef
    (
        reconstruction.stencil().cellsStencil()
    );
    const globalIndex& globalCells = reconstruction.stencil().globalCells();

    // Get owner and neighbour side value reconstruction coefficients
    auto& ownerCoeffs = compactListListCRef
    (
        reconstruction.ownerFaceCentreValueCoeffs()
    );
    auto& neighbourCoeffs = compactListListCRef
    (
        reconstruction.neighbourFaceCentreValueCoeffs()
    );

    label blockSize = -1;
    AssertPETSc(MatGetBlockSize(jac, &blockSize));
    List<PetscScalar> values(blockSize*blockSize, 0.0);

    // Insert one reconstructed face value. Coefficients are ordered as the
    // cell stencil followed by the reconstruction owner.
    const auto insertReconstruction =
    [&]
    (
        const label cellID,
        const UList<scalar>& coeffs,
        const scalar coeffScale,
        const PetscInt globalRow,
        const PetscInt* oppositeRow
    )
    {
        const labelUList cellStencil = cellStencils[cellID];

        forAll(coeffs, coeffI)
        {
            const PetscInt globalCellID =
                coeffI < cellStencil.size()
              ? cellStencil[coeffI]
              : globalCells.toGlobal(cellID);
            const tensor coeff = coeffScale*coeffs[coeffI]*I;

            addTensorCoeff
            (
                jac,
                values,
                coeff,
                globalRow,
                globalCellID,
                blockSize,
                nScalarEqns,
                rowOffset,
                colOffset
            );

            if (oppositeRow != nullptr)
            {
                addTensorCoeff
                (
                    jac,
                    values,
                    -coeff,
                    *oppositeRow,
                    globalCellID,
                    blockSize,
                    nScalarEqns,
                    rowOffset,
                    colOffset
                );
            }
        }
    };

    // On faces between two materials, internal and processor faces, the
    // residual scales the stabilisation by
    // interfaceStabilisationScaleFactor/scaleFactor
    // (solidModel::addInterfaceStabilisation); apply the same factor here,
    // which the residual supplies. It is required with more than one
    // material, whose interface face list is non-empty on some rank
    if
    (
        !interfaceMultPtr
     && returnReduce
        (
            !reconstruction.stencil().materialInterfaceFace().empty(),
            orOp<bool>()
        )
    )
    {
        FatalErrorInFunction
            << "With more than one material the high-order Jacobian needs "
            << "the interface stabilisation multiplier of the residual, which "
            << "was not supplied or not yet computed"
            << abort(FatalError);
    }

    // Internal-face stabilisation is added to the owner cell and subtracted
    // from the neighbour cell.
    forAll(owner, faceI)
    {
        const scalar interfaceMult =
            interfaceMultPtr
          ? Foam::primitiveField(*interfaceMultPtr)[faceI]
          : 1.0;
        const label ownCellID = owner[faceI];
        const label neiCellID = neighbour[faceI];
        const PetscInt globalOwnRow =
            petscSnesHelper.globalCells().toGlobal(ownCellID);
        const PetscInt globalNeiRow =
            petscSnesHelper.globalCells().toGlobal(neiCellID);
        const scalar faceScale =
            interfaceMult*scaleFactor*diffusivityI[faceI]*magSfI[faceI]
           /max(mag(nI[faceI] & deltaI[faceI]), VSMALL);

        // Insert owner side
        insertReconstruction
        (
            ownCellID,
            ownerCoeffs[faceI],
            -faceScale,
            globalOwnRow,
            &globalNeiRow
        );
        // Insert neighbour side
        insertReconstruction
        (
            neiCellID,
            neighbourCoeffs[faceI],
            faceScale,
            globalOwnRow,
            &globalNeiRow
        );
    }

    // On fixed-value boundaries, the prescribed face value is independent of
    // the cell unknowns, so only the owner reconstruction is added.
    forAll(mesh.boundary(), patchI)
    {
        const fvPatchVectorField& patchField = D.boundaryField()[patchI];

        // Only patch that have prescribed value has stabilisation included
        if (!patchField.fixesValue())
        {
            continue;
        }

        const fvPatch& patch = mesh.boundary()[patchI];
        const labelUList& faceCells = patch.faceCells();
        const vectorField patchN(patch.nf());
        const vectorField& patchCf = patch.Cf();
        const scalarField& patchMagSf = mesh.magSf().boundaryField()[patchI];
        const scalarField& patchDiffusivity =
            diffusivity.boundaryField()[patchI];

        forAll(patch, patchFaceI)
        {
            const label faceI = patch.patch().start() + patchFaceI;
            const label ownCellID = faceCells[patchFaceI];
            const PetscInt globalOwnRow =
                petscSnesHelper.globalCells().toGlobal(ownCellID);
            const vector d = patchCf[patchFaceI] - C[ownCellID];

            const scalar faceScale =
                scaleFactor*patchDiffusivity[patchFaceI]
               *patchMagSf[patchFaceI]
               /max(mag(patchN[patchFaceI] & d), VSMALL);

            // Insert owner side
            insertReconstruction
            (
                ownCellID,
                ownerCoeffs[faceI],
                -faceScale,
                globalOwnRow,
                nullptr
            );
        }
    }

    // Processor faces. The residual uses the owner-side face value from
    // this processor and the neighbour-side value from the other one. Each
    // processor inserts the derivative of its own side's reconstruction into
    // its own row and, with the opposite sign, into the row of the cell on
    // the other side (an off-processor row, communicated by PETSc during
    // assembly), so the face is assembled exactly as an internal face.
    if (Pstream::parRun())
    {
        const polyBoundaryMesh& bm = mesh.boundaryMesh();
        List<List<labelList>> sendRows(bm.size());

        forAll(bm, patchI)
        {
            if (!isA<processorPolyPatch>(bm[patchI]))
            {
                continue;
            }

            const labelUList& faceCells = mesh.boundary()[patchI].faceCells();
            List<labelList>& rows = sendRows[patchI];
            rows.setSize(faceCells.size());

            forAll(faceCells, faceI)
            {
                rows[faceI] = labelList
                (
                    1, petscSnesHelper.globalCells().toGlobal(faceCells[faceI])
                );
            }
        }

        const List<List<labelList>> neighbourRows =
            swapProcessorFaceLists(mesh, sendRows);

        forAll(mesh.boundary(), patchI)
        {
            const fvPatch& patch = mesh.boundary()[patchI];

            if (!isA<processorFvPatch>(patch))
            {
                continue;
            }

#ifdef FOAMEXTEND
            const vectorField& neighbourCellCentres =
                refCast<const processorPolyPatch>(patch.patch())
               .neighbFaceCellCentres();
#else
            const vectorField& neighbourCellCentres =
                refCast<const processorFvPatch>(patch)
               .procPolyPatch().neighbFaceCellCentres();
#endif
            const labelUList& faceCells = patch.faceCells();
            const vectorField patchN(patch.nf());
            const scalarField& patchMagSf =
                mesh.magSf().boundaryField()[patchI];
            const scalarField& patchDiffusivity =
                diffusivity.boundaryField()[patchI];

            forAll(patch, patchFaceI)
            {
                const label faceI = patch.patch().start() + patchFaceI;
                const label ownCellID = faceCells[patchFaceI];
                const PetscInt globalOwnRow =
                    petscSnesHelper.globalCells().toGlobal(ownCellID);
                const PetscInt globalNeiRow =
                    neighbourRows[patchI][patchFaceI][0];
                const vector d =
                    neighbourCellCentres[patchFaceI] - C[ownCellID];

                const scalar interfaceMult =
                    interfaceMultPtr
                  ? interfaceMultPtr->boundaryField()[patchI][patchFaceI]
                  : 1.0;
                const scalar faceScale =
                    interfaceMult*scaleFactor*patchDiffusivity[patchFaceI]
                   *patchMagSf[patchFaceI]
                   /max(mag(patchN[patchFaceI] & d), VSMALL);

                insertReconstruction
                (
                    ownCellID,
                    ownerCoeffs[faceI],
                    -faceScale,
                    globalOwnRow,
                    &globalNeiRow
                );
            }
        }
    }
}

} // End namespace Foam

#endif

// ************************************************************************* //
