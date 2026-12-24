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

#ifndef OPENFOAM_ORG

#include "kirchhoffPlateSolid.H"

// PETSc must be included before faCFD.H, which brings the Foam namespace
// into scope
#if defined(USE_PETSC) && defined(OPENFOAM_COM)
#include <petscksp.h>
#include <vector>
#include "petscErrorHandling.H"
#endif

#include "fvm.H"
#include "fvc.H"
#include "fvMatrices.H"
#include "addToRunTimeSelectionTable.H"
#include "faCFD.H"
#include "linearElasticMechanicalConstitutiveLaw.H"
#include "mechanicalConstitutiveLawManager.H"
#include "sigFpe.H"
#include "leastSquaresFaVectors.H"
#include "fixedGradientFaPatchFields.H"
#include "freeEdgeStencil.H"
#include "labelPair.H"
#include "checkConvergence.H"
#include "IOmanip.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace solidModels
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(kirchhoffPlateSolid, 0);
addToRunTimeSelectionTable(solidModel, kirchhoffPlateSolid, dictionary);


// * * * * * * * * * * * * * * Private Classes * * * * * * * * * * * * * * * //

//- Matrix, vectors and solver of the block-coupled system, kept between
//  time steps so that the factorisation is reused while the coefficients do
//  not change
struct kirchhoffPlateSolid::coupledSystem
{
#if defined(USE_PETSC) && defined(OPENFOAM_COM)
    //- Coefficients the matrix was assembled from, in coordinate format
    labelList rows;
    labelList cols;
    scalarList vals;

    Mat A;
    Vec b;
    Vec x;
    Vec r;
    KSP ksp;

    ~coupledSystem()
    {
        PetscBool finalized;
        PetscFinalized(&finalized);

        if (!finalized)
        {
            KSPDestroy(&ksp);
            VecDestroy(&r);
            VecDestroy(&x);
            VecDestroy(&b);
            MatDestroy(&A);
        }
    }
#endif
};


// * * * * * * * * * * *  Private Member Functions * * * * * * * * * * * * * //

const fvPatch& kirchhoffPlateSolid::areaPatch() const
{
    if (areaPatchID_ == -1)
    {
        calcAreaPatches();
    }

    return mesh().boundary()[areaPatchID_];
}


const fvPatch& kirchhoffPlateSolid::areaShadowPatch() const
{
    if (areaShadowPatchID_ == -1)
    {
        calcAreaPatches();
    }

    return mesh().boundary()[areaShadowPatchID_];
}


void kirchhoffPlateSolid::calcAreaPatches() const
{
    // Note: face0PatchID may be -1 if this processor has no faces on the
    // finiteArea patch

    // Check that all areaMesh faces map to the same patch

    const polyMesh& pMesh = mesh();
    const polyBoundaryMesh& bm = pMesh.boundaryMesh();
    const labelList& faceLabels = aMesh_.faceLabels();
    const label pMeshNFaces = pMesh.nFaces();

    if (faceLabels.size() > 0)
    {
        const label face0ID = faceLabels[0];

        if (face0ID < pMeshNFaces)
        {
            areaPatchID_ = bm.whichPatch(face0ID);

            // Check all faces map to the same fvMesh patch

            forAll(faceLabels, aFaceI)
            {
                const label faceID = faceLabels[aFaceI];

                // Escape if face is beyond active faces, eg belongs to a face
                // zone
                if (faceID < pMeshNFaces)
                {
                    const label curPatchID = bm.whichPatch(faceID);

                    if (curPatchID != areaPatchID_)
                    {
                        FatalErrorIn
                        (
                            "void kirchhoffPlateSolid::calcAreaPatches() const"
                        )   << "The finiteArea patch should correspond to a "
                            << "patch on the boundary of the polyMesh!"
                            << abort(FatalError);
                    }
                }
            }
        }
    }


    // We will now check if the polyMesh has the same number of cells as the
    // number of faces on the areaPatch, as we are assuming the polyMesh to be
    // one cell thick
    if (pMesh.nCells() != pMesh.boundaryMesh()[areaPatchID_].size())
    {
        FatalErrorIn
        (
            "void kirchhoffPlateSolid::calcAreaPatches() const"
        )   << "The solid polyMesh should be one cell thick, where there is "
            << "the same number of cells as the number of faces on the "
            << "areaPatch" << endl
            << "areaPatchID: " << areaPatchID_
            << abort(FatalError);
    }


    // To find the areaShadowPatch, we will ...
    const labelUList& faceCells =
        pMesh.boundaryMesh()[areaPatchID_].faceCells();

    if (faceCells.size())
    {
        const cellList& cells = pMesh.cells();

        const label face0ID = bm[areaPatchID_].start();
        const label cell0ID = faceCells[0];
        const vector& face0N = bm[areaPatchID_].faceNormals()[0];
        const labelList& curCellFaces = cells[cell0ID];

        scalar mostNegativeDotProduct = GREAT;

        forAll(curCellFaces, fI)
        {
            const label curFaceID = curCellFaces[fI];

            if (curFaceID != face0ID)
            {
                if (!pMesh.isInternalFace(curFaceID))
                {
                    const label otherPatchID = bm.whichPatch(curFaceID);
                    const label curLocalFaceID =
                        curFaceID - bm[otherPatchID].start();

                    const vector& curFaceN =
                        bm[otherPatchID].faceNormals()[curLocalFaceID];

                    const scalar dotProduct = face0N & curFaceN;

                    if (dotProduct < mostNegativeDotProduct)
                    {
                        mostNegativeDotProduct = dotProduct;
                        areaShadowPatchID_ = otherPatchID;
                    }
                }
            }
        }
    }


    // Check if the areaPatch and areaShadowPatch have the same number of faces
    if
    (
        pMesh.boundaryMesh()[areaShadowPatchID_].size()
     != pMesh.boundaryMesh()[areaPatchID_].size()
    )
    {
        FatalErrorIn
        (
            "void kirchhoffPlateSolid::calcAreaPatches() const"
        )   << "The polyMesh should be one cell thick, where there should be "
            << "two patches opposite each other that have the same number of "
            << "faces" << abort(FatalError);
    }
}


void kirchhoffPlateSolid::solveCoupled()
{
#if defined(USE_PETSC) && defined(OPENFOAM_COM)

    if (Pstream::parRun())
    {
        FatalErrorInFunction
            << "The coupled Kirchhoff plate solver does not run in parallel"
            << abort(FatalError);
    }

    const faMesh& mesh = aMesh_;
    const label nCells = w_.size();
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const scalarField& S = mesh.S();
    const faBoundaryMesh& bm = mesh.boundary();
    const scalar D = bendingStiffness_.value();
    const scalar nu = nu_.value();

    // Unknown numbering: M and W = D*w of cell i at 2i and 2i + 1, followed
    // by M and W of each boundary edge
    labelList bStart(bm.size(), -1);
    label nBoundaryEdges = 0;
    forAll(bm, patchI)
    {
        if (w_.boundaryField()[patchI].size())
        {
            bStart[patchI] = 2*nCells + 2*nBoundaryEdges;
            nBoundaryEdges += bm[patchI].size();
        }
    }
    const label nUnknowns = 2*nCells + 2*nBoundaryEdges;

    auto mCell = [](const label i)
    {
        return 2*i;
    };
    auto wCell = [](const label i)
    {
        return 2*i + 1;
    };
    auto mEdge = [&bStart](const label patchI, const label e)
    {
        return bStart[patchI] + 2*e;
    };
    auto wEdge = [&bStart](const label patchI, const label e)
    {
        return bStart[patchI] + 2*e + 1;
    };

    // Sparse matrix in triplet form
    DynamicList<label> rows(20*nUnknowns);
    DynamicList<label> cols(20*nUnknowns);
    DynamicList<scalar> vals(20*nUnknowns);
    auto add = [&](const label r, const label c, const scalar v)
    {
        rows.append(r);
        cols.append(c);
        vals.append(v);
    };

    // Right-hand side of the boundary rows, which does not change between
    // outer iterations
    scalarField rhsBoundary(nUnknowns, 0.0);

    // Deferred non-orthogonal correction of the clamped and free edge rows,
    // as in the clampedMoment and freeEdgeDisplacement conditions: where a
    // boundary cell centre is offset along the edge from the edge centre,
    // the normal slope of the cell is corrected with k & grad(theta). This
    // is a second gradient of w, so it is taken from the previous outer
    // iteration: corrN & (corrK & grad(theta)) of cell corrCell is added to
    // the right-hand side of row corrRow
    DynamicList<label> corrRow;
    DynamicList<label> corrCell;
    DynamicList<vector> corrN;
    DynamicList<vector> corrK;

    // Least-squares gradient stencil of w in each cell, as the segregated
    // algorithm uses the leastSquares gradient for theta = -grad(w)
    const leastSquaresFaVectors& lsv = leastSquaresFaVectors::New(mesh);
    const edgeVectorField& pV = lsv.pVectors();
    const edgeVectorField& nV = lsv.nVectors();

    List<DynamicList<label>> gradIdx(nCells);
    List<DynamicList<vector>> gradVec(nCells);

    forAll(own, e)
    {
        const label o = own[e];
        const label n = nei[e];

        gradIdx[o].append(wCell(n));
        gradVec[o].append(pV[e]);
        gradIdx[o].append(wCell(o));
        gradVec[o].append(-pV[e]);

        gradIdx[n].append(wCell(n));
        gradVec[n].append(-nV[e]);
        gradIdx[n].append(wCell(o));
        gradVec[n].append(nV[e]);
    }

    forAll(bm, patchI)
    {
        if (bStart[patchI] < 0)
        {
            continue;
        }

        const labelUList& ef = bm[patchI].edgeFaces();
        const vectorField& pVb = pV.boundaryField()[patchI];

        forAll(ef, e)
        {
            gradIdx[ef[e]].append(wEdge(patchI, e));
            gradVec[ef[e]].append(pVb[e]);
            gradIdx[ef[e]].append(wCell(ef[e]));
            gradVec[ef[e]].append(-pVb[e]);
        }
    }

    // Add coeff*(n & grad(W))_cellI to the given row
    auto addNormalGrad = [&]
    (
        const label row,
        const label cellI,
        const vector& n,
        const scalar coeff
    )
    {
        forAll(gradIdx[cellI], k)
        {
            add(row, gradIdx[cellI][k], coeff*(n & gradVec[cellI][k]));
        }
    };

    // Add coeff*(n & grad(M))_cellI to the given row: the M unknowns use the
    // same stencil as W, with the index of M one before that of W
    auto addNormalGradM = [&]
    (
        const label row,
        const label cellI,
        const vector& n,
        const scalar coeff
    )
    {
        forAll(gradIdx[cellI], k)
        {
            add(row, gradIdx[cellI][k] - 1, coeff*(n & gradVec[cellI][k]));
        }
    };

    // Interior Laplacian coefficients, taken from the finite-area
    // discretisation so that the schemes of faSchemes are used
    const faScalarMatrix lapM(fam::laplacian(M_));
    const faScalarMatrix lapW(fam::laplacian(bendingStiffness_, w_));
    const scalarField& upperM = lapM.upper();
    const scalarField& upperW = lapW.upper();

    // Non-orthogonal correction of the Laplacians: the corrected scheme adds
    // magLe*(k & grad(phi))_e to the edge flux, with the gradient linearly
    // interpolated from the least-squares cell gradients. It is assembled
    // implicitly through the gradient stencils, so that one solve gives the
    // corrected discretisation on any mesh. The correction vectors vanish
    // on an orthogonal mesh and on the boundary edges
    const edgeVectorField& corrVecs = mesh.correctionVectors();
    const edgeScalarField& weights = mesh.weights();
    const scalarField& magLe = mesh.magLe().primitiveField();

    // M equation: -laplacian(M) + rho*h*d2dt2(w) = p
    // w equation: laplacian(D, w) + M = 0, written for W = D*w
    forAll(own, e)
    {
        const label o = own[e];
        const label n = nei[e];

        add(mCell(o), mCell(o), upperM[e]);
        add(mCell(o), mCell(n), -upperM[e]);
        add(mCell(n), mCell(n), upperM[e]);
        add(mCell(n), mCell(o), -upperM[e]);

        add(wCell(o), wCell(o), -upperW[e]/D);
        add(wCell(o), wCell(n), upperW[e]/D);
        add(wCell(n), wCell(n), -upperW[e]/D);
        add(wCell(n), wCell(o), upperW[e]/D);

        if (magSqr(corrVecs[e]) > SMALL)
        {
            const vector k = corrVecs[e];
            const scalar lo = magLe[e]*weights[e];
            const scalar ln = magLe[e]*(1.0 - weights[e]);

            addNormalGrad(wCell(o), o, k, lo);
            addNormalGrad(wCell(o), n, k, ln);
            addNormalGrad(wCell(n), o, k, -lo);
            addNormalGrad(wCell(n), n, k, -ln);

            addNormalGradM(mCell(o), o, k, -lo);
            addNormalGradM(mCell(o), n, k, -ln);
            addNormalGradM(mCell(n), o, k, lo);
            addNormalGradM(mCell(n), n, k, ln);
        }
    }

    // Inertia, consistent with the segregated algorithm, which takes the
    // time derivatives from ddtSchemes:
    // rho*h*((w - w0)/deltaT - (w0 - w00)/deltaT0)/deltaT with the Euler
    // scheme, where deltaT0 is the previous time step, and no inertia with
    // the steadyState scheme
    const word ddtSchemeName(mesh.ddtScheme("ddt(" + w_.name() + ')'));
    const bool inertia =
        rho_.value() > SMALL && ddtSchemeName != "steadyState";

    if (inertia && ddtSchemeName != "Euler")
    {
        FatalErrorInFunction
            << "The coupled Kirchhoff plate solver supports the Euler and "
            << "steadyState schemes for ddt(" << w_.name() << "), not "
            << ddtSchemeName << abort(FatalError);
    }

    const scalar inertiaCoeff =
        rho_.value()*h_.value()/sqr(runTime().deltaTValue());
    const scalar deltaTRatio = runTime().deltaTValue()/deltaT0();

    forAll(S, i)
    {
        add(wCell(i), mCell(i), S[i]);

        if (inertia)
        {
            add(mCell(i), wCell(i), S[i]*inertiaCoeff/D);
        }
    }

    // Boundary edge fluxes and boundary rows
    forAll(bm, patchI)
    {
        if (bStart[patchI] < 0)
        {
            continue;
        }

        const faPatch& fap = bm[patchI];
        const labelUList& ef = fap.edgeFaces();
        const scalarField& dc = fap.deltaCoeffs();
        const scalarField& Lb = mesh.magLe().boundaryField()[patchI];
        const vectorField n(fap.edgeNormals());
        const vectorField& Ce = fap.edgeCentres();
        const pointField& points = mesh.points();

        const faPatchField<scalar>& Mp = M_.boundaryField()[patchI];
        const faPatchField<scalar>& wp = w_.boundaryField()[patchI];

        // Fluxes through the boundary edges in the cell rows
        forAll(ef, e)
        {
            const label c = ef[e];

            add(mCell(c), mCell(c), Lb[e]*dc[e]);
            add(mCell(c), mEdge(patchI, e), -Lb[e]*dc[e]);

            add(wCell(c), wCell(c), -Lb[e]*dc[e]);
            add(wCell(c), wEdge(patchI, e), Lb[e]*dc[e]);
        }

        // Edge connectivity for the free edge conditions
        if (wp.type() == "freeEdgeDisplacement")
        {
            freeEdgeStencil::checkPatchEnds(w_, fap);
        }
        const labelListList nbrs(freeEdgeStencil::edgeNeighbours(fap));
        const labelListList ends(freeEdgeStencil::edgeEndPoints(fap));
        if (wp.type() == "freeEdgeDisplacement")
        {
            freeEdgeStencil::checkEdgeStencils(fap, nbrs, ends);
        }
        const vectorField t(freeEdgeStencil::edgeTangents(fap, nbrs));

        // Strong form of the free edge conditions: the vanishing bending
        // moment is imposed through the edge value of M,
        // M_b = -(1 - nu)*(d2W_b/ds2 + kappa*g), instead of through the
        // extrapolated edge displacement. The edge values sit at the feet
        // of the normals from the cell centres, so these are the abscissae
        // of the differences along the edge
        const bool strongMn = strongFreeEdgeMoment_;
        vectorField X(Ce);
        if (strongMn)
        {
            const vectorField Cf(fap.edgeFaceCentres());
            X = Cf + n*(n & (Ce - Cf));
        }

        // True if the point is a corner between two free edges: a corner of
        // the plate inside this patch, or a point on another patch with a
        // free edge
        auto freeAtPoint = [&](const label pointI)
        {
            const label localI = fap.pointLabels().find(pointI);

            if (localI != -1 && fap.pointEdges()[localI].size() == 2)
            {
                return true;
            }

            forAll(bm, pI)
            {
                if
                (
                    pI != patchI
                 && w_.boundaryField()[pI].type() == "freeEdgeDisplacement"
                 && bm[pI].pointLabels().found(pointI)
                )
                {
                    return true;
                }
            }
            return false;
        };

        // Part along the edge of the vector from the cell centre to the edge
        // centre. The operands are named: the product of two unnamed fields
        // may reuse the storage of the vector operand for its result while
        // it is still read (see applications/test/tmpAliasProducts)
        const vectorField cellToEdge(Ce - fap.edgeFaceCentres());
        const symmTensorField tangential(I - sqr(n));
        const vectorField kb(tangential & cellToEdge);

        // Add coeff*(n_j & (k_j & grad(theta))) of the cell of edge j to the
        // deferred correction of the row
        auto addSlopeCorrection = [&]
        (
            const label row,
            const label j,
            const scalar coeff
        )
        {
            if (magSqr(kb[j])*sqr(dc[j]) > SMALL)
            {
                corrRow.append(row);
                corrCell.append(ef[j]);
                corrN.append(coeff*n[j]);
                corrK.append(kb[j]);
            }
        };

        // Add coeff*g_j to the row, where g_j = (W_b - W_P)*deltaCoeffs is
        // D times the normal slope on edge j
        auto addSlope = [&](const label row, const label j, const scalar coeff)
        {
            add(row, wEdge(patchI, j), coeff*dc[j]);
            add(row, wCell(ef[j]), -coeff*dc[j]);
        };

        // Boundary non-orthogonal correction: the one-sided
        // normal slope holds at the foot of the normal, which is offset
        // along the edge from the edge centre by ks, so the flux through the
        // edge is corrected with the change of the slope along the edge,
        // Lb*ks*d(slope)/ds
        if (strongMn && wp.type() == "freeEdgeDisplacement")
        {
            forAll(ef, e)
            {
                const labelList& nbr = nbrs[e];

                if (nbr.size() == 0)
                {
                    continue;
                }

                label m = e;
                label p = e;
                forAll(nbr, i)
                {
                    if (((Ce[nbr[i]] - Ce[e]) & t[e]) > 0)
                    {
                        p = nbr[i];
                    }
                    else
                    {
                        m = nbr[i];
                    }
                }

                const scalar ks = (Ce[e] - X[e]) & t[e];
                const scalar f = Lb[e]*ks/((X[p] - X[m]) & t[e]);
                const label c = ef[e];

                // W rows hold +laplacian
                addSlope(wCell(c), p, f);
                addSlope(wCell(c), m, -f);

                // M rows hold -laplacian
                add(mCell(c), mEdge(patchI, p), -f*dc[p]);
                add(mCell(c), mCell(ef[p]), f*dc[p]);
                add(mCell(c), mEdge(patchI, m), f*dc[m]);
                add(mCell(c), mCell(ef[m]), -f*dc[m]);
            }
        }

        // Add coeff*q_j to the row, where q_j = D*kappa*dw/ds on edge j from
        // the rotation of the neighbouring edge normals and the neighbouring
        // edge values of W
        auto addCurvatureSlope = [&]
        (
            const label row,
            const label j,
            const scalar coeff
        )
        {
            const labelList& nbr = nbrs[j];

            if (nbr.size() == 0)
            {
                return;
            }

            label m = j;
            label p = j;

            forAll(nbr, i)
            {
                if (((Ce[nbr[i]] - Ce[j]) & t[j]) > 0)
                {
                    p = nbr[i];
                }
                else
                {
                    m = nbr[i];
                }
            }

            const scalar h = mag(Ce[p] - Ce[m]);
            const scalar f = coeff*(t[j] & (n[p] - n[m]))/sqr(h);

            add(row, wEdge(patchI, p), f);
            add(row, wEdge(patchI, m), -f);
        };

        // M rows
        forAll(ef, e)
        {
            const label c = ef[e];
            const label row = mEdge(patchI, e);

            if (Mp.type() == "clampedMoment")
            {
                // M_b = -D*d2w/dn2 = -(0 - n & grad(W)_P)*dc, as the slope
                // vanishes at the edge
                add(row, row, 1.0);
                addNormalGrad(row, c, n[e], -dc[e]);
                addSlopeCorrection(row, e, -D*dc[e]);
            }
            else if (Mp.type() == "freeEdgeMoment")
            {
                // (M_b - M_P)*dc = (1 - nu)*(d2g/ds2 - dq/ds)
                add(row, row, dc[e]);
                add(row, mCell(c), -dc[e]);

                const labelList& nbr = nbrs[e];

                // Distances behind (m) and ahead (p) of the edge centre and
                // the edges, or virtual corner node, that hold the values
                scalar hm = 0.0;
                scalar hp = 0.0;
                label jm = -1;
                label jp = -1;
                scalar qm = 0.0;
                scalar qp = 0.0;

                if (nbr.size() == 2)
                {
                    jm = nbr[0];
                    jp = nbr[1];

                    if (((Ce[jp] - Ce[jm]) & t[e]) < 0)
                    {
                        Swap(jm, jp);
                    }

                    hm = mag(X[jm] - X[e]);
                    hp = mag(X[jp] - X[e]);
                }
                else if (nbr.size() == 1 && ends[e].size() == 1)
                {
                    const label nbrI = nbr[0];
                    const label pointI = ends[e][0];
                    const scalar h0 = mag(points[pointI] - X[e]);

                    // Virtual node at the corner: zero at a clamped or
                    // supported corner (jc = -1). At a free corner the
                    // twisting moment vanishes, dg/ds = q, so the node is
                    // the mirror of this edge (jc = e) with the slope
                    // g_e -/+ 2*h0*q_e behind/ahead of the edge; q vanishes
                    // on a straight edge
                    scalar hc = h0;
                    label jc = -1;
                    scalar qc = 0.0;

                    if (!freeEdgeStencil::fixesValueAtPoint(w_, fap, pointI))
                    {
                        hc = 2.0*h0;
                        jc = e;
                        qc = 2.0*h0;
                    }

                    if (((Ce[nbrI] - Ce[e]) & t[e]) > 0)
                    {
                        hm = hc;
                        jm = jc;
                        qm = -qc;
                        hp = mag(X[nbrI] - X[e]);
                        jp = nbrI;
                    }
                    else
                    {
                        hm = mag(X[nbrI] - X[e]);
                        jm = nbrI;
                        hp = hc;
                        jp = jc;
                        qp = qc;
                    }
                }
                else
                {
                    continue;
                }

                const scalar denom = hm*hp*(hm + hp);
                const scalar K = 1.0 - nu;

                // d2g/ds2 = 2*(hm*g_p - (hm + hp)*g_e + hp*g_m)/denom, where
                // the slope of a virtual node at a free corner is that of
                // this edge plus qp*q_e or qm*q_e
                addSlope(row, e, 2.0*K*(hm + hp)/denom);
                if (jp != -1)
                {
                    addSlope(row, jp, -2.0*K*hm/denom);
                    addCurvatureSlope(row, e, -2.0*K*hm/denom*qp);
                }
                if (jm != -1)
                {
                    addSlope(row, jm, -2.0*K*hp/denom);
                    addCurvatureSlope(row, e, -2.0*K*hp/denom*qm);
                }

                // dq/ds = (hm^2*q_p - hp^2*q_m + (hp^2 - hm^2)*q_e)/denom
                addCurvatureSlope(row, e, K*(sqr(hp) - sqr(hm))/denom);
                if (jp != -1)
                {
                    addCurvatureSlope(row, jp, K*sqr(hm)/denom);
                }
                if (jm != -1)
                {
                    addCurvatureSlope(row, jm, -K*sqr(hp)/denom);
                }
            }
            else if (Mp.fixesValue())
            {
                add(row, row, 1.0);
                rhsBoundary[row] = Mp[e];
            }
            else if (isA<fixedGradientFaPatchField<scalar>>(Mp))
            {
                add(row, row, dc[e]);
                add(row, mCell(c), -dc[e]);
                rhsBoundary[row] =
                    refCast<const fixedGradientFaPatchField<scalar>>(Mp)
                   .gradient()[e];
            }
            else if (Mp.type() == "zeroGradient")
            {
                add(row, row, 1.0);
                add(row, mCell(c), -1.0);
            }
            else
            {
                FatalErrorInFunction
                    << "The coupled solver does not support the " << Mp.type()
                    << " condition for M on patch " << fap.name()
                    << abort(FatalError);
            }
        }

        // w rows
        forAll(ef, e)
        {
            const label c = ef[e];
            const label row = wEdge(patchI, e);

            if (wp.type() == "freeEdgeDisplacement" && strongMn)
            {
                // M_b + (1 - nu)*(d2W_b/ds2 + kappa*g_e) = 0
                const scalar K = 1.0 - nu;
                add(row, mEdge(patchI, e), 1.0);

                // Add coeff*d2W_b/ds2 at an edge with two neighbours
                auto addCentral = [&](const label j, const scalar coeff)
                {
                    label jm = nbrs[j][0];
                    label jp = nbrs[j][1];
                    const scalar hm = mag(X[jm] - X[j]);
                    const scalar hp = mag(X[jp] - X[j]);
                    const scalar denom = hm*hp*(hm + hp);
                    add(row, wEdge(patchI, jp), 2.0*coeff*hm/denom);
                    add(row, wEdge(patchI, j), -2.0*coeff*(hm + hp)/denom);
                    add(row, wEdge(patchI, jm), 2.0*coeff*hp/denom);
                };

                // Curvature of the plate edge at edge j, kappa = t & dn/ds
                auto edgeCurvature = [&](const label j)
                {
                    label m = j;
                    label p = j;
                    forAll(nbrs[j], i)
                    {
                        if (((Ce[nbrs[j][i]] - Ce[j]) & t[j]) > 0)
                        {
                            p = nbrs[j][i];
                        }
                        else
                        {
                            m = nbrs[j][i];
                        }
                    }

                    return (t[j] & (n[p] - n[m]))/(mag(Ce[p] - Ce[m]) + VSMALL);
                };

                const labelList& nbr = nbrs[e];
                scalar curvatureWeight = K;

                if (nbr.size() == 2)
                {
                    addCentral(e, K);
                }
                else if (nbr.size() == 1 && ends[e].size() == 1)
                {
                    const label j1 = nbr[0];
                    const label pointI = ends[e][0];
                    const scalar h0 = mag(points[pointI] - X[e]);
                    const scalar h1 = mag(X[j1] - X[e]);

                    if (freeEdgeStencil::fixesValueAtPoint(w_, fap, pointI))
                    {
                        if
                        (
                            freeEdgeStencil::maxMagFixedValueAtPoint
                            (
                                w_, fap, pointI
                            ) > SMALL
                        )
                        {
                            FatalErrorInFunction
                                << "strongFreeEdgeMoment takes " << w_.name()
                                << " to vanish where a free edge meets a "
                                << "fixed-value edge, but it is prescribed "
                                << "a non-zero value at the corner "
                                << points[pointI] << " of the patch "
                                << fap.name() << "." << nl
                                << "Use the extrapolated edge displacement "
                                << "(strongFreeEdgeMoment no) for such a "
                                << "case" << abort(FatalError);
                        }

                        // W vanishes at the corner
                        const scalar denom = h0*h1*(h0 + h1);
                        add(row, wEdge(patchI, j1), 2.0*K*h0/denom);
                        add(row, row, -2.0*K*(h0 + h1)/denom);
                    }
                    else if (freeAtPoint(pointI))
                    {
                        // Both bending moments, and so the moment sum,
                        // vanish at a free-free corner: interpolate
                        // d2W_b/ds2 + kappa*g between the corner and the
                        // neighbour
                        curvatureWeight = 0.0;
                        if (nbrs[j1].size() == 2)
                        {
                            const scalar f = K*h0/(h0 + h1);
                            addCentral(j1, f);
                            addSlope(row, j1, f*edgeCurvature(j1));
                        }
                    }
                    else
                    {
                        // Symmetry: mirror of this edge about the corner
                        const scalar hc = 2.0*h0;
                        const scalar denom = hc*h1*(hc + h1);
                        add(row, wEdge(patchI, j1), 2.0*K*hc/denom);
                        add(row, row, -2.0*K*(hc + h1)/denom);
                        add(row, row, 2.0*K*h1/denom);
                    }
                }

                if (nbr.size() > 0)
                {
                    addSlope(row, e, curvatureWeight*edgeCurvature(e));
                }
            }
            else if (wp.type() == "freeEdgeDisplacement")
            {
                // (W_b - W_P)*dc = n & grad(W)_P + nu/(1 - nu)*M_P/dc
                // where at a free-free corner the right-hand side is that of
                // the neighbouring edge
                add(row, row, dc[e]);
                add(row, wCell(c), -dc[e]);

                label j = e;

                if
                (
                    nbrs[e].size() == 1
                 && ends[e].size() == 1
                 && !freeEdgeStencil::fixesValueAtPoint(w_, fap, ends[e][0])
                )
                {
                    j = nbrs[e][0];
                }

                addNormalGrad(row, ef[j], n[j], -1.0);
                add(row, mCell(ef[j]), -nu/((1.0 - nu)*dc[j]));
                addSlopeCorrection(row, j, -D);
            }
            else if (wp.fixesValue())
            {
                add(row, row, 1.0);
                rhsBoundary[row] = D*wp[e];
            }
            else if (isA<fixedGradientFaPatchField<scalar>>(wp))
            {
                add(row, row, dc[e]);
                add(row, wCell(c), -dc[e]);
                rhsBoundary[row] =
                    D*refCast<const fixedGradientFaPatchField<scalar>>(wp)
                   .gradient()[e];
            }
            else if (wp.type() == "zeroGradient")
            {
                add(row, row, 1.0);
                add(row, wCell(c), -1.0);
            }
            else
            {
                FatalErrorInFunction
                    << "The coupled solver does not support the " << wp.type()
                    << " condition for w on patch " << fap.name()
                    << abort(FatalError);
            }
        }
    }

    // PETSc matrix
    PetscBool petscInitialised;
    AssertPETSc(PetscInitialized(&petscInitialised));
    if (!petscInitialised)
    {
        AssertPETSc(PetscInitialize(NULL, NULL, NULL, NULL));
    }

    // Optional options file in the case directory
    {
        fileName optionsFile
        (
            solidModelDict().lookupOrDefault<fileName>
            (
                "optionsFile", "petscOptions"
            )
        );
        optionsFile.expand();

        if (isFile(optionsFile))
        {
            Info<< "    Reading PETSc options from " << optionsFile << endl;
            AssertPETSc
            (
                PetscOptionsInsertFile
                (
                    PETSC_COMM_SELF, NULL, optionsFile.c_str(), PETSC_TRUE
                )
            );
        }
    }

    // The matrix and its factorisation are kept between time steps and
    // reused as long as the assembled coefficients do not change
    const bool reuse =
        coupledSystemPtr_.valid()
     && coupledSystemPtr_->rows == rows
     && coupledSystemPtr_->cols == cols
     && coupledSystemPtr_->vals == vals;

    if (!reuse)
    {
        coupledSystemPtr_.reset(new coupledSystem);
        coupledSystem& sys = coupledSystemPtr_();
        sys.rows = rows;
        sys.cols = cols;
        sys.vals = vals;

        // Number of distinct columns in each row: several terms of a row
        // add to the same coefficient, and a count of the terms can exceed
        // the number of columns on a small mesh
        std::vector<PetscInt> nnz(nUnknowns, 0);
        {
            List<labelPair> entries(rows.size());
            forAll(rows, k)
            {
                entries[k] = labelPair(rows[k], cols[k]);
            }
            Foam::sort(entries);

            forAll(entries, k)
            {
                if (k == 0 || entries[k] != entries[k - 1])
                {
                    ++nnz[entries[k].first()];
                }
            }
        }

        AssertPETSc(MatCreate(PETSC_COMM_SELF, &sys.A));
        AssertPETSc
        (
            MatSetSizes(sys.A, nUnknowns, nUnknowns, nUnknowns, nUnknowns)
        );
        AssertPETSc(MatSetType(sys.A, MATSEQAIJ));
        AssertPETSc(MatSeqAIJSetPreallocation(sys.A, 0, nnz.data()));

        forAll(rows, k)
        {
            AssertPETSc
            (
                MatSetValue(sys.A, rows[k], cols[k], vals[k], ADD_VALUES)
            );
        }

        AssertPETSc(MatAssemblyBegin(sys.A, MAT_FINAL_ASSEMBLY));
        AssertPETSc(MatAssemblyEnd(sys.A, MAT_FINAL_ASSEMBLY));

        AssertPETSc(VecCreateSeq(PETSC_COMM_SELF, nUnknowns, &sys.b));
        AssertPETSc(VecDuplicate(sys.b, &sys.x));
        AssertPETSc(VecDuplicate(sys.b, &sys.r));

        // Direct solver by default, with MUMPS when PETSc has it: the PETSc
        // LU factorisation does not pivot and can be inaccurate for this
        // system. The options file can select another solver or package
        AssertPETSc(KSPCreate(PETSC_COMM_SELF, &sys.ksp));
        AssertPETSc(KSPSetOperators(sys.ksp, sys.A, sys.A));
        AssertPETSc(KSPSetType(sys.ksp, KSPPREONLY));
        {
            PC pc;
            AssertPETSc(KSPGetPC(sys.ksp, &pc));
            AssertPETSc(PCSetType(pc, PCLU));

            PetscBool hasMumps;
            AssertPETSc(PetscHasExternalPackage("mumps", &hasMumps));
            if (hasMumps)
            {
                AssertPETSc(PCFactorSetMatSolverType(pc, MATSOLVERMUMPS));
            }
            else
            {
                WarningInFunction
                    << "PETSc was built without MUMPS: the PETSc LU "
                    << "factorisation does not pivot and may be inaccurate; "
                    << "check the reported true residual" << endl;
            }
        }
        AssertPETSc(KSPSetFromOptions(sys.ksp));
    }

    const Mat A = coupledSystemPtr_->A;
    const Vec b = coupledSystemPtr_->b;
    const Vec x = coupledSystemPtr_->x;
    const Vec r = coupledSystemPtr_->r;
    const KSP ksp = coupledSystemPtr_->ksp;

    Info<< "    Coupled system: " << nUnknowns << " unknowns, "
        << rows.size() << " coefficients"
        << (reuse ? ", factorisation reused" : "") << endl;

    // The system is linear and implicit apart from the deferred correction
    // of the edge rows: where that vanishes the first solve is the solution
    const areaScalarField& w0 = w_.oldTime();
    const areaScalarField& w00 = w0.oldTime();

    // Store the old-time fields now: the cell values below are set directly,
    // which does not trigger the storage, and the first access to the
    // boundary field after the solve would otherwise copy the new solution
    // into the old-time field
    w_.storeOldTimes();
    M_.storeOldTimes();

    // The solution vector starts from the current fields, so that the
    // residual of the first iteration is that of the fields the time step
    // starts from
    {
        PetscScalar* xArray;
        AssertPETSc(VecGetArray(x, &xArray));

        forAll(S, i)
        {
            xArray[mCell(i)] = M_[i];
            xArray[wCell(i)] = D*w_[i];
        }

        forAll(bm, patchI)
        {
            if (bStart[patchI] < 0)
            {
                continue;
            }

            const faPatchField<scalar>& Mp = M_.boundaryField()[patchI];
            const faPatchField<scalar>& wp = w_.boundaryField()[patchI];

            forAll(Mp, e)
            {
                xArray[mEdge(patchI, e)] = Mp[e];
                xArray[wEdge(patchI, e)] = D*wp[e];
            }
        }

        AssertPETSc(VecRestoreArray(x, &xArray));
    }

    // M and w are checked separately and silently, with the residual of the
    // system for both; one line is written for each iteration below
    const convergenceParameters convParam =
        readConvergenceParameters(solidModelDict());
    convergenceParameters fieldConvParam = convParam;
    fieldConvParam.writeResidualFrequency_ = 0;
    fieldConvParam.writeConvergedReason_ = false;

    label iter = 0;
    scalar maxResidualNorm = 0;
    scalar deltaXNormM = 0;
    scalar xNormM = 0;
    scalar deltaXNormW = 0;
    scalar xNormW = 0;

    while (true)
    {
        scalarField rhs(rhsBoundary);
        forAll(S, i)
        {
            rhs[mCell(i)] = S[i]*p_[i];
            rhs[wCell(i)] = 0.0;

            if (inertia)
            {
                rhs[mCell(i)] +=
                    S[i]*inertiaCoeff
                   *(w0[i] + deltaTRatio*(w0[i] - w00[i]));
            }
        }

        // Deferred non-orthogonal correction of the edge rows
        const tensorField& gradThetaI = gradTheta_.primitiveField();
        forAll(corrRow, i)
        {
            rhs[corrRow[i]] +=
                corrN[i] & (corrK[i] & gradThetaI[corrCell[i]]);
        }

        {
            PetscScalar* bArray;
            AssertPETSc(VecGetArray(b, &bArray));
            forAll(rhs, k)
            {
                bArray[k] = rhs[k];
            }
            AssertPETSc(VecRestoreArray(b, &bArray));
        }

        // Residual of the system at the current solution, relative to the
        // right-hand side. After the first solve it is the change of the
        // deferred correction
        PetscReal normR;
        PetscReal normB;
        AssertPETSc(MatMult(A, x, r));
        AssertPETSc(VecAXPY(r, -1.0, b));
        AssertPETSc(VecNorm(r, NORM_2, &normR));
        AssertPETSc(VecNorm(b, NORM_2, &normB));
        const scalar residualNorm = normR/(normB + VSMALL);

        // The residual is measured against the largest of the earlier
        // iterations, or against itself in the first
        const scalar refResidualNorm =
            (maxResidualNorm > 0) ? maxResidualNorm : residualNorm;
        maxResidualNorm = max(maxResidualNorm, residualNorm);

        if (iter == 0)
        {
            Info<< "    Initial Residual Norm = " << residualNorm << endl;
        }
        else
        {
            // Both checks are evaluated, so that either can stop the run on
            // divergence or at nCorrectors
            const bool stopM =
                checkConvergence
                (
                    residualNorm,
                    refResidualNorm,
                    deltaXNormM,
                    xNormM,
                    iter,
                    fieldConvParam
                );
            const bool stopW =
                checkConvergence
                (
                    residualNorm,
                    refResidualNorm,
                    deltaXNormW,
                    xNormW,
                    iter,
                    fieldConvParam
                );

            if (stopM && stopW)
            {
                if
                (
                    convParam.writeConvergedReason_
                 && iter < convParam.maxIterations_
                )
                {
                    Info<< "    " << iter
                        << ": Converged - M and w tolerances met, "
                        << "residual norm: " << residualNorm << endl;
                }

                break;
            }
        }

        // The factorisation packages can raise harmless floating point
        // exceptions, so the OpenFOAM trap is suspended during the solve
        {
            sigFpe::ignore ignoreFpe;
            AssertPETSc(KSPSolve(ksp, b, x));
        }

        KSPConvergedReason reason;
        AssertPETSc(KSPGetConvergedReason(ksp, &reason));
        PetscInt nIters;
        AssertPETSc(KSPGetIterationNumber(ksp, &nIters));

        if (reason < 0)
        {
            FatalErrorInFunction
                << "PETSc KSP diverged, reason " << label(reason)
                << abort(FatalError);
        }

        // True residual of the linear solve
        AssertPETSc(MatMult(A, x, r));
        AssertPETSc(VecAXPY(r, -1.0, b));
        AssertPETSc(VecNorm(r, NORM_2, &normR));
        const scalar relResidual = normR/(normB + VSMALL);

        if (relResidual > 1e-4)
        {
            FatalErrorInFunction
                << "The linear solve is inaccurate: true relative residual "
                << relResidual << ". Select another factorisation package or "
                << "solver in the PETSc options file" << abort(FatalError);
        }

        // Retrieve the solution and measure the L2 norms of the fields and
        // of their changes
        const PetscScalar* xArray;
        AssertPETSc(VecGetArrayRead(x, &xArray));

        deltaXNormM = 0;
        xNormM = 0;
        deltaXNormW = 0;
        xNormW = 0;

        forAll(S, i)
        {
            const scalar Mi = xArray[mCell(i)];
            const scalar wi = xArray[wCell(i)]/D;
            deltaXNormM += sqr(Mi - M_[i]);
            xNormM += sqr(Mi);
            deltaXNormW += sqr(wi - w_[i]);
            xNormW += sqr(wi);
            M_[i] = Mi;
            w_[i] = wi;
        }

        deltaXNormM = sqrt(deltaXNormM);
        xNormM = sqrt(xNormM);
        deltaXNormW = sqrt(deltaXNormW);
        xNormW = sqrt(xNormW);

        forAll(bm, patchI)
        {
            if (bStart[patchI] < 0)
            {
                continue;
            }

            const faPatch& fap = bm[patchI];
            const labelUList& ef = fap.edgeFaces();
            const scalarField& dc = fap.deltaCoeffs();

            scalarField Mb(fap.size());
            scalarField wb(fap.size());
            forAll(ef, e)
            {
                Mb[e] = xArray[mEdge(patchI, e)];
                wb[e] = xArray[wEdge(patchI, e)]/D;
            }

            faPatchField<scalar>& Mp = M_.boundaryFieldRef()[patchI];
            faPatchField<scalar>& wp = w_.boundaryFieldRef()[patchI];

            Mp == Mb;
            wp == wb;

            // Store the slopes so that fixedGradient patches evaluate to
            // the coupled solution
            if (isA<fixedGradientFaPatchField<scalar>>(Mp))
            {
                refCast<fixedGradientFaPatchField<scalar>>(Mp).gradient() =
                    (Mb - Mp.patchInternalField())*dc;
            }
            if (isA<fixedGradientFaPatchField<scalar>>(wp))
            {
                refCast<fixedGradientFaPatchField<scalar>>(wp).gradient() =
                    (wb - wp.patchInternalField())*dc;
            }
        }

        AssertPETSc(VecRestoreArrayRead(x, &xArray));

        // Update the angle of rotation and its gradient
        theta_ = -fac::grad(w_);
        gradTheta_ = fac::grad(theta_);

        ++iter;

        if
        (
            convParam.writeResidualFrequency_ > 0
         && (iter == 1 || iter % convParam.writeResidualFrequency_ == 0)
        )
        {
            Info<< "    Coupled iteration " << iter
                << ", KSP iterations: " << label(nIters)
                << ", linear residual: " << relResidual
                << ", residual norm: " << residualNorm
                << ", step norm M: " << deltaXNormM
                << ", w: " << deltaXNormW << endl;
        }
    }

    // Evaluate the edge conditions once, which also clears their updated
    // flags, set when the Laplacians were built: conditions that vary in
    // time would otherwise keep their values of the first time step. The
    // flags are still set here, so the plate conditions are not recalculated
    // and return the coupled solution
    M_.correctBoundaryConditions();
    w_.correctBoundaryConditions();

#else

    FatalErrorInFunction
        << "The coupled Kirchhoff plate solver requires OpenFOAM.com and "
        << "solids4foam compiled with PETSc (PETSC_DIR set)"
        << abort(FatalError);

#endif
}


scalar kirchhoffPlateSolid::deltaT0() const
{
    if (runTime().timeIndex() == runTime().startTimeIndex() + 1)
    {
        return restartDeltaT0_;
    }

    return runTime().deltaT0().value();
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

kirchhoffPlateSolid::kirchhoffPlateSolid
(
    Time& runTime,
    const word& region
)
:
    solidModel(typeName, runTime, region),
    aMesh_(mesh()),
    w_
    (
        IOobject
        (
            "w",
            runTime.timeName(),
#if (OPENFOAM > 2312)
            aMesh_,
#else
            mesh(),
#endif
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        aMesh_
    ),
    wVf_
    (
        IOobject
        (
            "wVf",
            runTime.timeName(),
            mesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh(),
        dimensionedScalar("zero", dimLength, 0.0)
    ),
    M_
    (
        IOobject
        (
            "M",
            runTime.timeName(),
#if (OPENFOAM > 2312)
            aMesh_,
#else
            mesh(),
#endif
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        aMesh_
    ),
    MVf_
    (
        IOobject
        (
            "MVf",
            runTime.timeName(),
            mesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh(),
        dimensionedScalar("zero", dimPressure*dimArea, 0.0)
    ),
    p_
    (
        IOobject
        (
            "p",
            runTime.timeName(),
#if (OPENFOAM > 2312)
            aMesh_,
#else
            mesh(),
#endif
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        aMesh_
    ),
    pVf_
    (
        IOobject
        (
            "pVf",
            runTime.timeName(),
            mesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh(),
        dimensionedScalar("zero", p_.dimensions(), 0.0)
    ),
    theta_
    (
        IOobject
        (
            "theta",
            runTime.timeName(),
#if (OPENFOAM > 2312)
            aMesh_,
#else
            mesh(),
#endif
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        aMesh_,
        dimensionedVector("zero", dimless, vector::zero)
    ),
    thetaVf_
    (
        IOobject
        (
            "thetaVf",
            runTime.timeName(),
            mesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh(),
        dimensionedVector("zero", dimless, vector::zero)
    ),
    gradTheta_(fac::grad(theta_)),
    rho_("zero", dimDensity, 0.0),
    E_("zero", dimPressure, 0.0),
    nu_("zero", dimless, 0.0),
    h_(solidModelDict().lookup("plateThickness")),
    bendingStiffness_("zero", dimPressure*dimVolume, 0.0),
    areaPatchID_(-1),
    areaShadowPatchID_(-1),
    coupled_(solidModelDict().lookupOrDefault<Switch>("coupled", false)),
    strongFreeEdgeMoment_
    (
        solidModelDict().lookupOrDefault<Switch>
        (
            "strongFreeEdgeMoment", coupled_
        )
    ),
    coupledSystemPtr_(),
    restartDeltaT0_
    (
        IOdictionary
        (
            IOobject
            (
                "time",
                runTime.timeName(),
                "uniform",
                runTime,
                IOobject::READ_IF_PRESENT,
                IOobject::NO_WRITE,
                false
            )
        ).lookupOrDefault<scalar>("deltaT", runTime.deltaT().value())
    )
{
    refuseTimeStepIndependentPressureStabilisation();

    // A Kirchhoff plate has one thickness and one bending stiffness, so one
    // isotropic linear elastic material is what its formulation is written
    // for
    const mechanicalConstitutiveLaw& law = mechanicalManager().singleLaw();

    if (!isA<linearElasticMechanicalConstitutiveLaw>(law))
    {
        FatalErrorInFunction
            << type() << " can only be used with the linearElastic "
            << "mechanical constitutive law" << abort(FatalError);
    }

    const linearElasticMechanicalConstitutiveLaw& mech =
        refCast<const linearElasticMechanicalConstitutiveLaw>(law);

    rho_ = mech.rho();
    E_ = mech.E();
    nu_ = mech.nu();
    bendingStiffness_ = E_*pow(h_, 3)/(12*(1 - pow(nu_, 2)));

    // Stop rather than silently run with the default tolerances
    if
    (
        solidModelDict().found("solutionTolerance")
     || solidModelDict().found("alternativeTolerance")
    )
    {
        FatalIOErrorInFunction(solidModelDict())
            << "solutionTolerance and alternativeTolerance are no longer "
            << "used by " << typeName << "." << nl
            << "Set the convergence tolerances with rTol, aTol and sTol "
            << "instead, for example:" << nl << nl
            << "    rTol    1e-06;" << nl
            << "    aTol    1e-50;" << nl
            << "    sTol    1e-10;" << nl
            << exit(FatalIOError);
    }

    if (!coupled_ && strongFreeEdgeMoment_)
    {
        FatalIOErrorInFunction(solidModelDict())
            << "strongFreeEdgeMoment is available in the coupled solver "
            << "only: set coupled to yes, or strongFreeEdgeMoment to no"
            << exit(FatalIOError);
    }

    // A free edge needs both of its conditions
    forAll(w_.boundaryField(), patchI)
    {
        const bool freeW =
            w_.boundaryField()[patchI].type() == "freeEdgeDisplacement";
        const bool freeM =
            M_.boundaryField()[patchI].type() == "freeEdgeMoment";

        if (freeW != freeM)
        {
            FatalErrorInFunction
                << "Patch " << aMesh_.boundary()[patchI].name() << " has "
                << (freeW ? "freeEdgeDisplacement" : "freeEdgeMoment")
                << " for " << (freeW ? w_.name() : M_.name()) << " but "
                << (freeW ? M_ : w_).boundaryField()[patchI].type()
                << " for " << (freeW ? M_.name() : w_.name()) << "." << nl
                << "A free edge takes freeEdgeDisplacement for " << w_.name()
                << " together with freeEdgeMoment for " << M_.name()
                << abort(FatalError);
        }
    }

    // The extrapolated edge displacement takes the normal slope of the cell
    // at a free edge as that on the normal through the edge centre, which
    // is not consistent where the cell centre is offset along the edge
    if (!strongFreeEdgeMoment_)
    {
        // Largest offset along the edge, relative to the distance of the
        // cell centre to the edge, that is accepted without a warning
        const scalar maxRelOffset = 0.05;

        forAll(w_.boundaryField(), patchI)
        {
            if (w_.boundaryField()[patchI].type() != "freeEdgeDisplacement")
            {
                continue;
            }

            const faPatch& fap = aMesh_.boundary()[patchI];
            const vectorField n(fap.edgeNormals());
            const vectorField delta
            (
                fap.edgeCentres() - fap.edgeFaceCentres()
            );
            const vectorField k((I - sqr(n)) & delta);
            const scalarField offset(mag(k)*fap.deltaCoeffs());

            if (offset.size() && max(offset) > maxRelOffset)
            {
                WarningInFunction
                    << "The centres of the cells at the free edge "
                    << fap.name() << " are offset along the edge by up to "
                    << max(offset) << nl
                    << "    times their distance to the edge. The "
                    << "freeEdgeDisplacement condition is not" << nl
                    << "    consistent on such cells: its error does not "
                    << "decrease with the mesh spacing." << nl
                    << "    The coupled solver (coupled yes) with its "
                    << "default free edge condition" << nl
                    << "    converges on such meshes" << endl;
            }
        }
    }

#ifdef OPENFOAM_COM
    // The segregated loop differentiates w and its old-time field in the
    // inertia term, each with the scheme of its own name
    if (!coupled_)
    {
        const word wName("ddt(" + w_.name() + ')');
        const word w0Name("ddt(" + w_.name() + "_0)");
        const word wScheme(aMesh_.ddtScheme(wName));
        const word w0Scheme(aMesh_.ddtScheme(w0Name));

        if (wScheme != w0Scheme)
        {
            FatalErrorInFunction
                << "The ddtSchemes " << wName << " (" << wScheme << ") and "
                << w0Name << " (" << w0Scheme << ") differ." << nl
                << "The inertia term of the segregated solver needs the "
                << "same scheme for both" << abort(FatalError);
        }
    }

    // The coupled solver assembles its matrix from its own least-squares
    // gradient stencils and always corrects the Laplacians for
    // non-orthogonality
    if (coupled_)
    {
        const word gradName("grad(" + w_.name() + ')');
        const word gradScheme(aMesh_.gradScheme(gradName));

        if (gradScheme != "leastSquares")
        {
            WarningInFunction
                << "The coupled solver assembles its matrix with the "
                << "leastSquares gradient:" << nl
                << "    the scheme " << gradScheme << " of " << gradName
                << " in faSchemes is not used for it" << endl;
        }

        const wordList lapNames
        ({
            "laplacian(gamma," + M_.name() + ')',
            "laplacian(" + bendingStiffness_.name() + ',' + w_.name() + ')'
        });

        forAll(lapNames, i)
        {
            const tokenList& lapScheme = aMesh_.laplacianScheme(lapNames[i]);

            if
            (
                lapScheme.empty()
             || !lapScheme.last().isWord()
             || lapScheme.last().wordToken() != "corrected"
            )
            {
                WarningInFunction
                    << "The coupled solver always applies the "
                    << "non-orthogonal correction of the Laplacians:" << nl
                    << "    the scheme of " << lapNames[i]
                    << " in faSchemes is not corrected, but the "
                    << "correction is applied" << endl;
            }
        }
    }
#endif
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

kirchhoffPlateSolid::~kirchhoffPlateSolid()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //


bool kirchhoffPlateSolid::evolve()
{
    Info<< "Evolving solid solver" << endl;

    // Create volume-to surface mapping object
    volSurfaceMapping vsm(aMesh_);

    // Mesh update loop
    do
    {
        int iCorr = 0;
        bool stop = false;
        scalar residualNormM = 0;
        scalar maxResidualNormM = 0;
        scalar deltaXNormM = 0;
        scalar xNormM = 0;
        scalar residualNormw = 0;
        scalar maxResidualNormw = 0;
        scalar deltaXNormw = 0;
        scalar xNormw = 0;
        const convergenceParameters convParam =
            readConvergenceParameters(solidModelDict());

        // M and w are checked separately and silently; the residuals of
        // both are written together below
        convergenceParameters fieldConvParam = convParam;
        fieldConvParam.writeResidualFrequency_ = 0;
        fieldConvParam.writeConvergedReason_ = false;
#ifdef OPENFOAM_NOT_EXTEND
        SolverPerformance<scalar>::debug = 0;
#else
        blockLduMatrix::debug = 0;
#endif

        Info<< "Solving the Kirchhoff plate equation for w and M" << endl;

        if (coupled_)
        {
            // Solve the M and w equations as one linear system
            solveCoupled();
        }
        else
        {
            // Segregated w and M equation loop
            do
            {
                // Algorithm
                // Solve M equation
                // Solve w equation
                // where
                // M is the moment sum
                // w is the transvere (out of plane) displacement
                // The M equation is:
                //     rho*h*fac::d2dt2(w) = fam::laplacian(M) + p
                // and the w equation is:
                //     fam::laplacian(D, w) + M
                // where
                // rho is the density
                // h is the plate thickness
                // p is the net transverse pressure
                // D is the bending stiffness

                // Store fields for under-relaxation and residual calculation
                M_.storePrevIter();

                // Solve M equation
                // d2dt2 not implemented so calculate it manually using ddt.
                // The old velocity is scaled to the previous time step,
                // which may differ from the current one that ddt divides by
                // Also, "==" complains so we will move all terms to left
                faScalarMatrix MEqn
                (
                    rho_*h_
                   *(
                       fac::ddt(w_)
                     - fac::ddt(w_.oldTime())
                      *(runTime().deltaTValue()/deltaT0())
                    )/runTime().deltaT()
                  - fam::laplacian(M_) - p_
                );

                // Relax the linear system
                MEqn.relax();

                // Solve the linear system and store the residual
                residualNormM = mag(MEqn.solve().initialResidual());

                // Norms of the M correction and of M
                deltaXNormM =
                    sqrt
                    (
                        gSum
                        (
                            magSqr
                            (
#ifdef OPENFOAM_NOT_EXTEND
                                M_.primitiveField()
                              - M_.prevIter().primitiveField()
#else
                                M_.internalField()
                              - M_.prevIter().internalField()
#endif
                            )
                        )
                    );
#ifdef OPENFOAM_NOT_EXTEND
                xNormM = sqrt(gSum(magSqr(M_.primitiveField())));
#else
                xNormM = sqrt(gSum(magSqr(M_.internalField())));
#endif

                // Relax the field
                M_.relax();

                // Store fields for under-relaxation and residual calculation
                w_.storePrevIter();

                // Solve w equation
                faScalarMatrix wEqn
                (
                    fam::laplacian(bendingStiffness_, w_) + M_
                );

                // Relax the linear system
                wEqn.relax();

                // Solve the linear system and store the residual
                residualNormw = mag(wEqn.solve().initialResidual());

                // Norms of the w correction and of w
                deltaXNormw =
                    sqrt
                    (
                        gSum
                        (
                            magSqr
                            (
#ifdef OPENFOAM_NOT_EXTEND
                                w_.primitiveField()
                              - w_.prevIter().primitiveField()
#else
                                w_.internalField()
                              - w_.prevIter().internalField()
#endif
                            )
                        )
                    );
#ifdef OPENFOAM_NOT_EXTEND
                xNormw = sqrt(gSum(magSqr(w_.primitiveField())));
#else
                xNormw = sqrt(gSum(magSqr(w_.internalField())));
#endif

                // The residuals are measured against the largest of the
                // earlier iterations in this time step, not only the first.
                // The M equation sees the update of w one iteration late,
                // through the edge conditions and the inertia, so M can have
                // no residual in the first iteration: a plate loaded only
                // through its edge conditions is an example. Until a field
                // has a residual, the current one is its reference. The
                // current residual is not part of the maximum, so that
                // divTol can detect a residual that grows
                const scalar refResidualNormM =
                    (maxResidualNormM > 0) ? maxResidualNormM : residualNormM;
                const scalar refResidualNormw =
                    (maxResidualNormw > 0) ? maxResidualNormw : residualNormw;
                maxResidualNormM = max(maxResidualNormM, residualNormM);
                maxResidualNormw = max(maxResidualNormw, residualNormw);

                if (iCorr == 0)
                {
                    Info<< "Initial Residual Norm (M, w) = " << residualNormM
                        << ", " << residualNormw << nl
                        << "Initial Solution Norm (M, w) = " << xNormM
                        << ", " << xNormw << endl;
                }

                // Relax the field
                w_.relax();

                // Update the angle of rotation
                theta_ = -fac::grad(w_);

                // Update the gradient of rotation field, used for the
                // non-orthogonal correction in clamped boundary conditions
                gradTheta_ = fac::grad(theta_);

                ++iCorr;

                if (convParam.writeResidualFrequency_ > 0)
                {
                    if (iCorr == 1)
                    {
                        Info<< setw(10) << "Iteration"
                            << setw(20) << "Residual Norm (M)"
                            << setw(20) << "Step Norm (M)"
                            << setw(20) << "Residual Norm (w)"
                            << setw(20) << "Step Norm (w)" << endl;
                    }

                    if (iCorr % convParam.writeResidualFrequency_ == 0)
                    {
                        Info<< setw(10) << iCorr
                            << setw(20) << residualNormM
                            << setw(20) << deltaXNormM
                            << setw(20) << residualNormw
                            << setw(20) << deltaXNormw << endl;
                    }
                }

                // Evaluate both checks, so that either field can stop the
                // run on divergence or at nCorrectors
                const bool stopM =
                    checkConvergence
                    (
                        residualNormM,
                        refResidualNormM,
                        deltaXNormM,
                        xNormM,
                        iCorr,
                        fieldConvParam
                    );
                const bool stopw =
                    checkConvergence
                    (
                        residualNormw,
                        refResidualNormw,
                        deltaXNormw,
                        xNormw,
                        iCorr,
                        fieldConvParam
                    );
                stop = stopM && stopw;

                if
                (
                    stop
                 && convParam.writeConvergedReason_
                 && iCorr < convParam.maxIterations_
                )
                {
                    Info<< setw(10) << iCorr
                        << ": Converged - M and w tolerances met." << endl;
                }
            }
            while (!stop);
        }

        // Map area fields to vol fields
        mapAreaFieldToSingleLayerVolumeField(M_, MVf_);
        mapAreaFieldToSingleLayerVolumeField(w_, wVf_);
        mapAreaFieldToSingleLayerVolumeField(theta_, thetaVf_);
        mapAreaFieldToSingleLayerVolumeField(p_, pVf_);
        {
            const areaVectorField Ds(w_*aMesh_.faceAreaNormals());
            mapAreaFieldToSingleLayerVolumeField(Ds, D());
        }

        // Interpolate cell displacements to vertices
        volToPoint().interpolate(D(), pointD());
        correctPointDisplacement(pointD());

        // Increment of displacement
        DD() = D() - D().oldTime();

        // Increment of point displacement
        pointDD() = pointD() - pointD().oldTime();

        // Velocity
        U() = fvc::ddt(D());

        // A mesh owned by another model is not updated here: its update
        // could solve this model again
    }
    while (!sharedMesh() && mesh().update());

    // Disable writing of the stress fields, as it is not calculated
    sigma().writeOpt() = IOobject::NO_WRITE;

    return true;
}


tmp<vectorField> kirchhoffPlateSolid::tractionBoundarySnGrad
(
    const vectorField& traction,
    const scalarField& pressure,
    const fvPatch& patch
) const
{
    notImplemented(type() + "::tractionBoundarySnGrad(...)");

    // Keep compiler happy
    return tmp<vectorField>();
}


void kirchhoffPlateSolid::setTraction
(
    const label interfaceI,
    const label patchID,
    const vectorField& faceZoneTraction
)
{
    // Map global field to patch field
    const vectorField patchTraction
    (
        globalPatches()[interfaceI].globalFaceToPatch(faceZoneTraction)
    );

    // Take normal component of the traction field
    // Note: p is the net pressure on the plate (from both sides)
#ifdef OPENFOAM_NOT_EXTEND
    p_.primitiveFieldRef() =
        aMesh_.faceAreaNormals().primitiveField() & patchTraction;
#else
    p_.internalField() =
        aMesh_.faceAreaNormals().internalField() & patchTraction;
#endif
}


void kirchhoffPlateSolid::writeFields(const Time& runTime)
{
    // Do not call solidModel::writeFields() as we do not want to write the
    // stress and strain fields

    physicsModel::writeFields(runTime);
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solidModels

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

#endif // OPENFOAM_ORG

// ************************************************************************* //
