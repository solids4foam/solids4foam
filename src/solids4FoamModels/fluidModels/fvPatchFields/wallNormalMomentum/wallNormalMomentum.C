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

#include "wallNormalMomentum.H"
#include "surfaceFields.H"
#include "fvc.H"
#include "compatibilityFunctions.H"
#include "linear.H"
#include "syncTools.H"
#include "emptyPolyPatch.H"
#include "wedgePolyPatch.H"
#include "scalarMatrices.H"
#include "HashSet.H"
#ifdef OPENFOAM_COM
    #include "fvOptions.H"
    #include "fvMatrices.H"
#endif
#ifdef OPENFOAM_ORG
    #include "momentumTransportModel.H"
#else
    #include "turbulenceModel.H"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace wallNormalMomentum
{

// * * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * //

// Synchronise the values of the patch points across processor and cyclic
// boundaries
template<class Type, class CombineOp>
void syncPatchPoints
(
    const polyPatch& pp,
    List<Type>& values,
    const CombineOp& cop,
    const Type& nullValue
)
{
#ifdef OPENFOAM_NOT_EXTEND
    syncTools::syncPointList
    (
        pp.boundaryMesh().mesh(), pp.meshPoints(), values, cop, nullValue
    );
#else
    syncTools::syncPointList
    (
        pp.boundaryMesh().mesh(),
        pp.meshPoints(),
        values,
        cop,
        nullValue,
        false
    );
#endif
}


// Solve the small dense system A x = b by Gaussian elimination with partial
// pivoting; A is overwritten, and pivots returns the pivot of each column
List<vector> solveSmallSystem
(
    scalarSquareMatrix& A,
    const List<vector>& b,
    List<scalar>& pivots
)
{
    const label n = b.size();
    List<vector> x(b);
    pivots.setSize(n);

    for (label k = 0; k < n; ++k)
    {
        label pivot = k;
        for (label i = k + 1; i < n; ++i)
        {
            if (mag(A[i][k]) > mag(A[pivot][k]))
            {
                pivot = i;
            }
        }

        if (pivot != k)
        {
            for (label j = 0; j < n; ++j)
            {
                Swap(A[k][j], A[pivot][j]);
            }
            Swap(x[k], x[pivot]);
        }

        pivots[k] = mag(A[k][k]);

        for (label i = k + 1; i < n; ++i)
        {
            const scalar factor = A[i][k]/A[k][k];

            for (label j = k; j < n; ++j)
            {
                A[i][j] -= factor*A[k][j];
            }
            x[i] -= factor*x[k];
        }
    }

    for (label k = n - 1; k >= 0; --k)
    {
        for (label j = k + 1; j < n; ++j)
        {
            x[k] -= A[k][j]*x[j];
        }
        x[k] /= A[k][k];
    }

    return x;
}


// Solve M & G = R for G in the plane normal to n, where M is a symmetric
// tensor in that plane: G = sum over the eigenvectors e_i of M in the plane
// of e_i*(e_i & R)/lambda_i, leaving out the eigenvalues below 1e-8 of the
// largest (directions without data)
tensor tangentialSolve
(
    const symmTensor& M,
    const tensor& R,
    const vector& n
)
{
    // Orthonormal basis of the plane, from the axis least aligned with n
    vector axis(vector::zero);
    if (mag(n.x()) <= mag(n.y()) && mag(n.x()) <= mag(n.z()))
    {
        axis.x() = 1;
    }
    else if (mag(n.y()) <= mag(n.z()))
    {
        axis.y() = 1;
    }
    else
    {
        axis.z() = 1;
    }
    const vector t1((axis - n*(n & axis))/mag(axis - n*(n & axis)));
    const vector t2(n ^ t1);

    // Eigenvalues and eigenvectors of the 2x2 matrix in this basis
    const scalar a = t1 & M & t1;
    const scalar b = t1 & M & t2;
    const scalar c = t2 & M & t2;
    const scalar mean = 0.5*(a + c);
    const scalar radius = Foam::sqrt(sqr(0.5*(a - c)) + sqr(b));
    const scalar lambda[2] = {mean + radius, mean - radius};

    tensor G(tensor::zero);

    for (label i = 0; i < 2; ++i)
    {
        if (lambda[i] <= 1e-8*lambda[0] || lambda[i] <= VSMALL)
        {
            continue;
        }

        // Eigenvector (b, lambda - a) or (lambda - c, b), whichever is the
        // better conditioned
        vector e(b*t1 + (lambda[i] - a)*t2);
        const vector e2((lambda[i] - c)*t1 + b*t2);
        if (mag(e2) > mag(e))
        {
            e = e2;
        }

        if (mag(e) < VSMALL)
        {
            // M is isotropic in the plane: any basis is an eigenbasis
            e = (i == 0 ? t1 : t2);
        }

        e /= mag(e);

        G += e*(e & R)/lambda[i];
    }

    return G;
}


// Return the values at the points of the patch from its face values: the
// least-squares linear fit to the faces that share the point, or, at the
// points on the edge of the patch (shared with another non-coupled patch,
// except empty and wedge), an average with the values of mirrored faces
// from quadratic fits
tmp<vectorField> patchPointValues
(
    const polyPatch& pp,
    const vectorField& faceValues
)
{
    const pointField& points = pp.localPoints();
    const faceList& faces = pp.localFaces();
    const labelListList& pointFaces = pp.pointFaces();
    const vectorField Cf(pp.faceCentres());
    const vectorField Sf(pp.faceAreas());

    // Mark the points on the edge of the patch
    List<scalar> edgePoint(pp.nPoints(), 0.0);
    {
        const Map<label>& meshPointMap = pp.meshPointMap();
        const polyBoundaryMesh& bm = pp.boundaryMesh();

        forAll(bm, patchI)
        {
            const polyPatch& otherPatch = bm[patchI];

            if
            (
                patchI != pp.index()
             && !otherPatch.coupled()
             && !isA<emptyPolyPatch>(otherPatch)
             && !isA<wedgePolyPatch>(otherPatch)
            )
            {
                const labelList& otherMeshPoints = otherPatch.meshPoints();

                forAll(otherMeshPoints, i)
                {
                    if (meshPointMap.found(otherMeshPoints[i]))
                    {
                        edgePoint[meshPointMap[otherMeshPoints[i]]] = 1;
                    }
                }
            }
        }

        syncPatchPoints(pp, edgePoint, maxEqOp<scalar>(), scalar(0));
    }

    // Other points: the value at the point of the least-squares linear fit,
    // in the tangent plane of the point, to the values of the faces that
    // share the point; the sums are synchronised before the fit, so that
    // the fit is the same on every processor
    List<scalar> sumW(pp.nPoints(), 0.0);
    List<vector> sumR(pp.nPoints(), vector::zero);
    List<symmTensor> sumRR(pp.nPoints(), symmTensor::zero);
    List<vector> sumPhi(pp.nPoints(), vector::zero);
    List<tensor> sumRPhi(pp.nPoints(), tensor::zero);
    List<vector> sumSf(pp.nPoints(), vector::zero);

    forAll(pointFaces, pointI)
    {
        if (edgePoint[pointI] < 0.5)
        {
            const labelList& pFaces = pointFaces[pointI];

            forAll(pFaces, i)
            {
                const label faceI = pFaces[i];
                const vector r(Cf[faceI] - points[pointI]);

                sumW[pointI] += 1;
                sumR[pointI] += r;
                sumRR[pointI] += sqr(r);
                sumPhi[pointI] += faceValues[faceI];
                sumRPhi[pointI] += r*faceValues[faceI];
                sumSf[pointI] += Sf[faceI];
            }
        }
    }

    syncPatchPoints(pp, sumW, plusEqOp<scalar>(), scalar(0));
    syncPatchPoints(pp, sumR, plusEqOp<vector>(), vector::zero);
    syncPatchPoints(pp, sumRR, plusEqOp<symmTensor>(), symmTensor::zero);
    syncPatchPoints(pp, sumPhi, plusEqOp<vector>(), vector::zero);
    syncPatchPoints(pp, sumRPhi, plusEqOp<tensor>(), tensor::zero);
    syncPatchPoints(pp, sumSf, plusEqOp<vector>(), vector::zero);

    tmp<vectorField> tpointValues(new vectorField(pp.nPoints(), vector::zero));
    vectorField& pointValues = tmpRef(tpointValues);

    forAll(pointValues, pointI)
    {
        if (edgePoint[pointI] < 0.5)
        {
            // phi = phi_p + (r & G), G tangential: eliminating phi_p gives
            // M & G = R, solved in the tangent plane with the directions
            // without data (e.g. the empty direction of a 2-D mesh) left out
            const scalar W = sumW[pointI];
            const vector& R1 = sumR[pointI];
            const vector n(sumSf[pointI]/mag(sumSf[pointI]));
            const symmTensor P(I - sqr(n));
            const symmTensor M(symm(P & (sumRR[pointI] - sqr(R1)/W) & P));
            const tensor R(P & (sumRPhi[pointI] - R1*sumPhi[pointI]/W));
            const tensor G(tangentialSolve(M, R, n));

            pointValues[pointI] = (sumPhi[pointI] - (R1 & G))/W;
        }
    }

    List<vector> sumValues(pp.nPoints(), vector::zero);
    List<scalar> sumWeights(pp.nPoints(), 0.0);

    // Edge points: the average over the adjacent faces of (phi_f + phi_g)/2,
    // where g is the face f mirrored through the point and phi_g its value
    // from a quadratic fit about f. This has the leading error of the
    // linear fit at the other points, so that the errors of the point values
    // stay smooth up to the edge of the patch

    forAll(faces, faceI)
    {
        const face& f = faces[faceI];

        bool hasEdgePoint = false;
        forAll(f, fp)
        {
            if (edgePoint[f[fp]] > 0.5)
            {
                hasEdgePoint = true;
            }
        }

        if (!hasEdgePoint)
        {
            continue;
        }

        // Tangential basis of the face
        const vector n(Sf[faceI]/mag(Sf[faceI]));
        const vector t1
        (
            (points[f[1]] - points[f[0]])
          - n*(n & (points[f[1]] - points[f[0]]))
        );
        const vector e1(t1/mag(t1));
        const vector e2(n ^ e1);

        // Stencil: the faces that share a point with the face, and the faces
        // that share a point with those (on this processor)
        labelHashSet stencil;
        forAll(f, fp)
        {
            const labelList& pFaces = pointFaces[f[fp]];

            forAll(pFaces, i)
            {
                const face& g = faces[pFaces[i]];

                forAll(g, gp)
                {
                    const labelList& gFaces = pointFaces[g[gp]];

                    forAll(gFaces, j)
                    {
                        if (gFaces[j] != faceI)
                        {
                            stencil.insert(gFaces[j]);
                        }
                    }
                }
            }
        }

        // Quadratic fit phi = phi_f + c & (x, y, x^2/2, x*y, y^2/2), with
        // x and y the tangential coordinates scaled by the stencil size,
        // weighted by the inverse squared distance. The terms without data
        // (e.g. in the empty direction of a 2-D mesh) are left out
        scalar hf = SMALL;
        forAllConstIter(labelHashSet, stencil, iter)
        {
            const vector r(Cf[iter.key()] - Cf[faceI]);
            hf = max(hf, mag(r - n*(n & r)));
        }

        scalarSquareMatrix A(5, 0.0);
        List<vector> b(5, vector::zero);

        forAllConstIter(labelHashSet, stencil, iter)
        {
            const label faceJ = iter.key();
            const vector r(Cf[faceJ] - Cf[faceI]);
            const vector dPhi(faceValues[faceJ] - faceValues[faceI]);
            const scalar x = (r & e1)/hf;
            const scalar y = (r & e2)/hf;
            const scalar w = 1.0/max(sqr(x) + sqr(y), VSMALL);
            const scalar basis[5] = {x, y, 0.5*sqr(x), x*y, 0.5*sqr(y)};

            for (label i = 0; i < 5; ++i)
            {
                for (label j = 0; j < 5; ++j)
                {
                    A[i][j] += w*basis[i]*basis[j];
                }
                b[i] += w*basis[i]*dPhi;
            }
        }

        scalar maxDiag = VSMALL;
        for (label i = 0; i < 5; ++i)
        {
            maxDiag = max(maxDiag, A[i][i]);
        }
        label nKept = 0;
        bool kept[5] = {true, true, true, true, true};
        scalar diag[5];
        for (label i = 0; i < 5; ++i)
        {
            diag[i] = A[i][i];

            if (A[i][i] < 1e-10*maxDiag)
            {
                kept[i] = false;
                for (label j = 0; j < 5; ++j)
                {
                    A[i][j] = 0;
                    A[j][i] = 0;
                }
                A[i][i] = 1;
                b[i] = vector::zero;
            }
            else
            {
                A[i][i] += 1e-12*maxDiag;
                ++nKept;
            }
        }

        List<scalar> pivots;
        List<vector> c(solveSmallSystem(A, b, pivots));

        // The faces do not determine the fit (e.g. where a processor
        // boundary cuts the stencil): linear extrapolation from the face
        // value and the values at the other points of the face instead
        bool deficient = (stencil.size() < nKept || !(kept[0] || kept[1]));
        for (label i = 0; i < 5; ++i)
        {
            if (kept[i] && pivots[i] < 1e-8*diag[i])
            {
                deficient = true;
            }
        }

        if (deficient)
        {
            symmTensor M(symmTensor::zero);
            tensor R(tensor::zero);
            forAll(f, fp)
            {
                if (edgePoint[f[fp]] < 0.5)
                {
                    const vector r(points[f[fp]] - Cf[faceI]);
                    M += sqr(r);
                    R += r*(pointValues[f[fp]] - faceValues[faceI]);
                }
            }
            const tensor G(tangentialSolve(M, R, n));

            c = vector::zero;
            c[0] = hf*(e1 & G);
            c[1] = hf*(e2 & G);
        }

        forAll(f, fp)
        {
            const label pointI = f[fp];

            if (edgePoint[pointI] > 0.5)
            {
                const vector r(points[pointI] - Cf[faceI]);
                const scalar x = (r & e1)/hf;
                const scalar y = (r & e2)/hf;
                const scalar w = 1.0/mag(r);

                // The face edges at the point: the quadratic term of the
                // linear fit at the other points has no cross term along
                // them (e.g. at a corner of the patch), so it is removed
                const vector ea(points[f[f.rcIndex(fp)]] - points[pointI]);
                const vector eb(points[f[f.fcIndex(fp)]] - points[pointI]);
                const scalar xa = (ea & e1)/hf;
                const scalar ya = (ea & e2)/hf;
                const scalar xb = (eb & e1)/hf;
                const scalar yb = (eb & e2)/hf;

                // (phi_f + phi_fit(2 r))/2, without the cross term
                sumValues[pointI] +=
                    w
                   *(
                        faceValues[faceI]
                      + c[0]*x + c[1]*y
                      + c[2]*sqr(x) + c[3]*2*x*y + c[4]*sqr(y)
                      - 0.25
                       *(
                            c[2]*xa*xb + c[3]*(xa*yb + ya*xb)
                          + c[4]*ya*yb
                        )
                    );
                sumWeights[pointI] += w;
            }
        }
    }

    syncPatchPoints(pp, sumValues, plusEqOp<vector>(), vector::zero);
    syncPatchPoints(pp, sumWeights, plusEqOp<scalar>(), scalar(0));

    forAll(pointValues, pointI)
    {
        if (edgePoint[pointI] > 0.5)
        {
            pointValues[pointI] = sumValues[pointI]/sumWeights[pointI];
        }
    }

    // Axisymmetric (wedge) meshes: the face values are those of the centre
    // plane, so a vector at a point on a wedge plane is rotated to that
    // plane; at the axis, which lies on both wedge planes, only the axial
    // component is kept, as for a regular axisymmetric field
    {
        const Map<label>& meshPointMap = pp.meshPointMap();
        const polyBoundaryMesh& bm = pp.boundaryMesh();
        labelList nWedges(pp.nPoints(), 0);
        List<tensor> wedgeT(pp.nPoints(), tensor::I);
        List<vector> wedgeAxis(pp.nPoints(), vector::zero);

        forAll(bm, patchI)
        {
            if (isA<wedgePolyPatch>(bm[patchI]))
            {
                const wedgePolyPatch& wpp =
                    refCast<const wedgePolyPatch>(bm[patchI]);
                const labelList& wedgeMeshPoints = wpp.meshPoints();

                forAll(wedgeMeshPoints, i)
                {
                    if (meshPointMap.found(wedgeMeshPoints[i]))
                    {
                        const label pointI = meshPointMap[wedgeMeshPoints[i]];
                        ++nWedges[pointI];
                        wedgeT[pointI] = wpp.faceT();
                        wedgeAxis[pointI] = wpp.axis();
                    }
                }
            }
        }

        forAll(pointValues, pointI)
        {
            if (nWedges[pointI] == 1)
            {
                pointValues[pointI] =
                    transform(wedgeT[pointI], pointValues[pointI]);
            }
            else if (nWedges[pointI] > 1)
            {
                const vector& a = wedgeAxis[pointI];
                pointValues[pointI] = a*(a & pointValues[pointI]);
            }
        }
    }

    return tpointValues;
}


// Return the surface gradient of a field on the faces of the patch, from its
// values at the patch points: the Gauss theorem on each face, with the edge
// values the averages of their end points
tmp<tensorField> patchSurfaceGradient
(
    const polyPatch& pp,
    const vectorField& pointValues
)
{
    const pointField& points = pp.localPoints();
    const faceList& faces = pp.localFaces();
    const vectorField Sf(pp.faceAreas());

    tmp<tensorField> tgrad(new tensorField(pp.size(), tensor::zero));
    tensorField& grad = tmpRef(tgrad);

    forAll(faces, faceI)
    {
        const face& f = faces[faceI];
        const scalar magSf = mag(Sf[faceI]);
        const vector n(Sf[faceI]/magSf);

        // Edge normal times length, in the face plane and pointing out of
        // the face (the points are ordered anticlockwise about n)
        forAll(f, fp)
        {
            const label a = f[fp];
            const label b = f[f.fcIndex(fp)];

            grad[faceI] +=
                ((points[b] - points[a]) ^ n)
               *(0.5*(pointValues[a] + pointValues[b]));
        }

        grad[faceI] /= magSf;
    }

    return tgrad;
}


// * * * * * * * * * * * * * * * * Functions * * * * * * * * * * * * * * * * //

tmp<scalarField> faceViscousNormal
(
    const fvPatch& patch,
    const volVectorField& U,
    const volScalarField& mu
)
{
    const label patchI = patch.index();
    const polyPatch& pp = patch.patch();

    // Velocity gradient at the faces: the surface gradient of the wall
    // velocity, and the normal derivative from the wall velocity and the
    // cell value, corrected for the tangential offset k of the cell centre.
    // Only boundary data and the wall-cell values are used: a cell gradient
    // reads the wall value at the projected point C + (n & d) n on
    // OpenFOAM.com (fvPatch::delta()), which gives an O(1) error in the
    // tangential derivatives on non-orthogonal walls. d is the vector from
    // the cell centre to the face centre
    const vectorField n(patch.nf());
    const vectorField d(patch.Cf() - patch.Cn());
    const scalarField nd(n & d);
    const vectorField k(d - nd*n);
    const vectorField& Uw = U.boundaryField()[patchI];
    const vectorField UP(U.boundaryField()[patchI].patchInternalField());
    const vectorField UwPoints(patchPointValues(pp, Uw));
    const tensorField surfaceGradUw(patchSurfaceGradient(pp, UwPoints));
    const vectorField kGradUw(k & surfaceGradUw);
    const vectorField dUdn((Uw - UP - kGradUw)/nd);
    const tensorField gradUf(n*dUdn + surfaceGradUw);

    // Face vorticity, curl(U) = 2*(*skew(grad(U))) as in fvc::curl
    const vectorField omegaf(2.0*(*skew(gradUf)));

    // n & curl(omega) at the faces from the circulation of omega round the
    // face, with the vorticity at the points interpolated from the faces.
    // Boundary faces are ordered anticlockwise about their outward normal
    const vectorField omegaPoints(patchPointValues(pp, omegaf));
    const pointField& points = pp.localPoints();
    const faceList& faces = pp.localFaces();

    scalarField curlOmegaN(patch.size(), 0.0);
    forAll(faces, faceI)
    {
        const face& f = faces[faceI];

        scalar circulation = 0;
        forAll(f, fp)
        {
            const label a = f[fp];
            const label b = f[f.fcIndex(fp)];

            circulation +=
                0.5*(omegaPoints[a] + omegaPoints[b])
              & (points[b] - points[a]);
        }

        curlOmegaN[faceI] = circulation/patch.magSf()[faceI];
    }

    tmp<scalarField> tresult
    (
        new scalarField(-mu.boundaryField()[patchI]*curlOmegaN)
    );

    // Variable viscosity: 2*n & (symm(grad(U)) & grad(mu)), with the Gauss
    // linear gradient of mu. The maximum and minimum (of the cell and wall
    // values) are global, so that all processors take the same branch
    const scalar muMax =
        max
        (
            gMax(Foam::primitiveField(mu)),
            gMax(mu.boundaryField()[patchI])
        );
    const scalar muMin =
        min
        (
            gMin(Foam::primitiveField(mu)),
            gMin(mu.boundaryField()[patchI])
        );

    if (muMax - muMin > SMALL*mag(muMax))
    {
        const volVectorField gradMu
        (
            fvc::surfaceIntegrate(U.mesh().Sf()*linearInterpolate(mu))
        );
        const vectorField gradMuP
        (
            gradMu.boundaryField()[patchI].patchInternalField()
        );
        const symmTensorField Df(symm(gradUf));
        const vectorField DfGradMu(Df & gradMuP);

        tmpRef(tresult) += 2.0*(n & DfGradMu);
    }

    return tresult;
}


tmp<scalarField> patchNormal
(
    const fvPatch& patch,
    const word& UName
)
{
    const objectRegistry& db = patch.boundaryMesh().mesh();

#ifdef OPENFOAM_ORG
    typedef momentumTransportModel viscosityModelType;
#elif defined(OPENFOAM_COM)
    typedef turbulenceModel viscosityModelType;
#else
    typedef incompressible::turbulenceModel viscosityModelType;
#endif

    const wordList modelNames(db.lookupClass<viscosityModelType>().toc());

    if (modelNames.size() != 1)
    {
        FatalErrorInFunction
            << "Patch " << patch.name() << ": the viscous term needs one "
            << "turbulence (momentum transport) model in the fluid region, "
            << "found " << modelNames.size() << nl
            << "Set viscousTerm no to omit the viscous term"
            << abort(FatalError);
    }

    const viscosityModelType& model =
        db.lookupObject<viscosityModelType>(modelNames[0]);

    const volVectorField& U = db.lookupObject<volVectorField>(UName);

    // Variable density (a registered rho field, e.g. interFluid): the
    // momentum equation has the stress divergence of rho*nuEff, which is
    // divided by rho to give an acceleration. Such solvers do not apply the
    // fvOptions to the momentum equation, so the sources are not included
    const bool variableDensity = db.foundObject<volScalarField>("rho");

#ifndef OPENFOAM_COM
    // Only the OpenFOAM.com interFluid adds the corresponding interface flux
    // and uses this form of the viscous term: elsewhere the term is omitted
    // for variable density
    if (variableDensity)
    {
        return tmp<scalarField>(new scalarField(patch.size(), 0.0));
    }
#endif

    const volScalarField nuEff(model.nuEff());

    scalarField term(patch.size(), 0.0);

    if (variableDensity)
    {
        const volScalarField& rho = db.lookupObject<volScalarField>("rho");
        const volScalarField muEff(rho*nuEff);

        term =
            faceViscousNormal(patch, U, muEff)
           /rho.boundaryField()[patch.index()];
    }
    else
    {
        term = faceViscousNormal(patch, U, nuEff);
    }

#ifdef OPENFOAM_COM
    // Momentum sources (fvOptions), e.g. a body force, in the cells next to
    // the wall: "M & U" evaluates the source matrix (Su + Sp*U) per unit
    // volume
    fv::options& fvOptions = fv::options::New(U.mesh());

    if (!variableDensity && fvOptions.optionList::size())
    {
        volVectorField& Uref = const_cast<volVectorField&>(U);
        const tmp<fvVectorMatrix> tM(fvOptions(Uref));
        const volVectorField source(tM() & Uref);
        const vectorField sourceP
        (
            source.boundaryField()[patch.index()].patchInternalField()
        );
        const vectorField n(patch.nf());

        term += n & sourceP;
    }
#endif

    return tmp<scalarField>(new scalarField(term));
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace wallNormalMomentum

} // End namespace Foam

// ************************************************************************* //
