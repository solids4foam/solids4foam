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
#include "processorPolyPatch.H"
#include "cyclicPolyPatch.H"
#include "scalarMatrices.H"
#include "HashSet.H"
#include "globalPolyPatch.H"
#include <cstring>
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

namespace
{

// Cosine of the largest angle between the normals of wall faces that are
// fitted together (45 degrees, the criterion of the newtonIcoFluid wall fits)
const scalar sharpEdgeCos = 0.7;

// A term of the quadratic wall-face fits is determined by the faces of the
// stencil if at least this fraction of its (weighted) sum of squares is
// independent of the terms before it. The fraction is 0.1 for the quadratic
// term along two faces of the same size on one side of the fitted face, and
// 0.01 if the second is only 0.22 of that distance beyond the first, for which
// the coefficients of the term are about five times larger
const scalar minIndependentFraction = 0.01;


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


// Factorise the small dense matrix A by Gaussian elimination with partial
// pivoting: A is overwritten by the eliminated (upper triangular) matrix,
// pivotRow[k] is the row swapped with row k, and factors[i*n + k] the
// multiple of row k subtracted from row i
void factoriseSmallSystem
(
    scalarSquareMatrix& A,
    labelList& pivotRow,
    scalarList& factors
)
{
    const label n = A.n();
    pivotRow.setSize(n);
    factors.setSize(n*n);
    factors = 0;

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

        pivotRow[k] = pivot;

        if (pivot != k)
        {
            for (label j = 0; j < n; ++j)
            {
                Swap(A[k][j], A[pivot][j]);
            }
        }

        for (label i = k + 1; i < n; ++i)
        {
            const scalar factor = A[i][k]/A[k][k];
            factors[i*n + k] = factor;

            for (label j = k; j < n; ++j)
            {
                A[i][j] -= factor*A[k][j];
            }
        }
    }
}


// Solve A x = b with the factorisation of factoriseSmallSystem
List<vector> solveFactorisedSystem
(
    const scalarSquareMatrix& A,
    const labelList& pivotRow,
    const scalarList& factors,
    const List<vector>& b
)
{
    const label n = b.size();
    List<vector> x(b);

    for (label k = 0; k < n; ++k)
    {
        if (pivotRow[k] != k)
        {
            Swap(x[k], x[pivotRow[k]]);
        }

        for (label i = k + 1; i < n; ++i)
        {
            x[i] -= factors[i*n + k]*x[k];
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


// Whether each term of a least-squares fit with the normal matrix A has data
// (hasData, false e.g. for the terms of the empty direction of a 2-D mesh)
// and is determined by it (kept). Each term with data in turn is eliminated
// from those after it, which leaves on the diagonal the part of the sum of
// squares of each term that is independent of the terms before it: a term is
// determined if this part is at least minIndependentFraction of the whole.
// The quadratic term across a stencil that is two faces wide, for example, is
// proportional to the linear one, and is not determined. The terms that are
// not kept are left out of the elimination
void findDeterminedTerms
(
    const scalarSquareMatrix& A,
    FixedList<bool, 5>& hasData,
    FixedList<bool, 5>& kept
)
{
    scalar maxDiag = VSMALL;
    for (label i = 0; i < 5; ++i)
    {
        maxDiag = max(maxDiag, A[i][i]);
    }

    scalarSquareMatrix R(A);

    for (label k = 0; k < 5; ++k)
    {
        hasData[k] = A[k][k] >= 1e-10*maxDiag;
        kept[k] = hasData[k] && R[k][k] >= minIndependentFraction*A[k][k];

        if (!kept[k])
        {
            continue;
        }

        for (label i = k + 1; i < 5; ++i)
        {
            const scalar factor = R[i][k]/R[k][k];

            for (label j = k; j < 5; ++j)
            {
                R[i][j] -= factor*R[k][j];
            }
        }
    }
}


// The eigenvectors e and eigenvalues lambda of a symmetric tensor M in the
// plane normal to n, with lambda zero for the eigenvalues below 1e-8 of the
// largest (directions without data)
void tangentialEigen
(
    const symmTensor& M,
    const vector& n,
    FixedList<vector, 2>& e,
    FixedList<scalar, 2>& lambda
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
    const scalar lambdas[2] = {mean + radius, mean - radius};

    for (label i = 0; i < 2; ++i)
    {
        e[i] = vector::zero;
        lambda[i] = 0;

        if (lambdas[i] <= 1e-8*lambdas[0] || lambdas[i] <= VSMALL)
        {
            continue;
        }

        // Eigenvector (b, lambda - a) or (lambda - c, b), whichever is the
        // better conditioned
        vector ei(b*t1 + (lambdas[i] - a)*t2);
        const vector e2((lambdas[i] - c)*t1 + b*t2);
        if (mag(e2) > mag(ei))
        {
            ei = e2;
        }

        if (radius <= 1e-8*mag(mean) || mag(ei) < VSMALL)
        {
            // M is isotropic in the plane (to round-off): any basis is an
            // eigenbasis, and the formulae above would give the same
            // vector twice
            ei = (i == 0 ? t1 : t2);
        }

        e[i] = ei/mag(ei);
        lambda[i] = lambdas[i];
    }
}


// Solve M & G = R for G in the plane normal to n, given the eigenvectors e
// and eigenvalues lambda of M in that plane (tangentialEigen): G = sum over
// the nonzero eigenvalues of e_i*(e_i & R)/lambda_i
tensor tangentialSolve
(
    const FixedList<vector, 2>& e,
    const FixedList<scalar, 2>& lambda,
    const tensor& R
)
{
    tensor G(tensor::zero);

    for (label i = 0; i < 2; ++i)
    {
        if (lambda[i] > 0)
        {
            G += e[i]*(e[i] & R)/lambda[i];
        }
    }

    return G;
}


// Mark the points of the patch on its edge (shared with another patch,
// except processor, cyclic, empty and wedge), and those on a sharp edge of
// the patch: the normal of one of their faces is more than 22.5 degrees from
// the mean normal of the faces of the point, i.e. two faces more than 45
// degrees apart where two faces meet. Both are synchronised, so that all
// processors agree
void markEdgePoints
(
    const polyPatch& pp,
    scalarField& edgePoint,
    scalarField& sharpPoint
)
{
    const labelListList& pointFaces = pp.pointFaces();

    sharpPoint.setSize(pp.nPoints());
    sharpPoint = 0;
    {
        const vectorField Sf(pp.faceAreas());
        const vectorField nf(Sf/mag(Sf));
        List<vector> sumN(pp.nPoints(), vector::zero);

        forAll(pointFaces, pointI)
        {
            const labelList& pFaces = pointFaces[pointI];

            forAll(pFaces, i)
            {
                sumN[pointI] += nf[pFaces[i]];
            }
        }

        syncPatchPoints(pp, sumN, plusEqOp<vector>(), vector::zero);

        const scalar cosHalfAngle = Foam::cos(0.5*Foam::acos(sharpEdgeCos));

        forAll(pointFaces, pointI)
        {
            const vector nMean(sumN[pointI]/max(mag(sumN[pointI]), VSMALL));
            const labelList& pFaces = pointFaces[pointI];

            forAll(pFaces, i)
            {
                if ((nf[pFaces[i]] & nMean) < cosHalfAngle)
                {
                    sharpPoint[pointI] = 1;
                }
            }
        }

        syncPatchPoints(pp, sharpPoint, maxEqOp<scalar>(), scalar(0));
    }

    // The points of the other patches are marked on the mesh points and
    // synchronised across processor and cyclic boundaries before they are
    // taken to the patch, so that a point is found also where the faces of
    // the two patches at it are on different processors (e.g. on
    // tetrahedral meshes). Patches coupled other than through processor or
    // cyclic boundaries (e.g. cyclicAMI, GGI), across which the point values
    // are not synchronised, are edges of the patch
    edgePoint.setSize(pp.nPoints());
    edgePoint = 0;
    {
        const polyMesh& mesh = pp.boundaryMesh().mesh();
        const polyBoundaryMesh& bm = pp.boundaryMesh();
        List<scalar> meshEdgePoint(mesh.nPoints(), 0.0);

        forAll(bm, patchI)
        {
            const polyPatch& otherPatch = bm[patchI];

            if
            (
                patchI != pp.index()
             && !isA<processorPolyPatch>(otherPatch)
             && !isA<cyclicPolyPatch>(otherPatch)
             && !isA<emptyPolyPatch>(otherPatch)
             && !isA<wedgePolyPatch>(otherPatch)
            )
            {
                const labelList& otherMeshPoints = otherPatch.meshPoints();

                forAll(otherMeshPoints, i)
                {
                    meshEdgePoint[otherMeshPoints[i]] = 1;
                }
            }
        }

#ifdef OPENFOAM_NOT_EXTEND
        syncTools::syncPointList
        (
            mesh, meshEdgePoint, maxEqOp<scalar>(), scalar(0)
        );
#else
        syncTools::syncPointList
        (
            mesh, meshEdgePoint, maxEqOp<scalar>(), scalar(0), false
        );
#endif

        const labelList& meshPoints = pp.meshPoints();

        forAll(meshPoints, pointI)
        {
            edgePoint[pointI] = meshEdgePoint[meshPoints[pointI]];
        }
    }
}


// The quadratic fit of a face of a whole patch at its points on the edge of
// the patch or on a sharp edge, as far as it depends on the geometry only
// (makeFaceFit); faceFitEstimates gives its estimates for given values
struct faceFit
{
    //- The face in the whole patch
    label faceI;

    //- Stencil faces, and the weighted basis functions of each
    labelList stencil;
    List<FixedList<scalar, 5>> wBasis;

    //- Basis functions with data that the stencil faces determine
    FixedList<bool, 5> kept;

    //- Factorised fit matrix
    scalarSquareMatrix A;
    labelList pivotRow;
    scalarList factors;

    //- The faces do not determine the linear terms of the fit: linear
    //  extrapolation instead, from the face and its points that are not on
    //  an edge
    bool deficient;
    FixedList<vector, 2> e;
    FixedList<scalar, 2> lambda;
    scalar hf;
    vector e1;
    vector e2;

    //- At each point of the face: whether it is on an edge or a sharp
    //  edge, whether it is on neither (the points of the linear
    //  extrapolation), its offset from the face centre, its scaled
    //  tangential coordinates and those of the face edges at the point (x,
    //  y, xa, ya, xb, yb), and the weight of its estimate
    boolList edge;
    boolList other;
    List<vector> r;
    List<FixedList<scalar, 6>> coords;
    scalarList weights;
};


// Whether a face of a whole patch has a point on the edge of the patch or on
// a sharp edge
bool hasEdgePoint
(
    const face& f,
    const scalarField& edgePoint,
    const scalarField& sharpPoint
)
{
    forAll(f, fp)
    {
        if (edgePoint[f[fp]] > 0.5 || sharpPoint[f[fp]] > 0.5)
        {
            return true;
        }
    }

    return false;
}


// The geometric part of the quadratic fit of the face faceI of a whole
// patch, given by its faces, points, point faces, face centres and area
// vectors, at its edge and sharp-edge points
void makeFaceFit
(
    const faceList& faces,
    const pointField& points,
    const labelListList& pointFaces,
    const vectorField& Cf,
    const vectorField& Sf,
    const scalarField& edgePoint,
    const scalarField& sharpPoint,
    const label faceI,
    faceFit& fit
)
{
    // The estimate of face f at its edge point is (phi_f + phi_g)/2, where g
    // is the face f mirrored through the point and phi_g its value from a
    // quadratic fit about f. This has the leading error of the linear fit at
    // the other points, so that the errors of the point values stay smooth
    // up to the edge of the patch

    const face& f = faces[faceI];
    fit.faceI = faceI;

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
    // that share a point with those, except those whose normals are more
    // than 45 degrees from that of the face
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
                    if
                    (
                        gFaces[j] != faceI
                     && (n & Sf[gFaces[j]])
                      > sharpEdgeCos*mag(Sf[gFaces[j]])
                    )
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
    // (e.g. in the empty direction of a 2-D mesh), and the quadratic terms
    // that the faces do not determine (e.g. across a stencil that is two
    // faces wide, on the side of a sharp edge), are left out: they would have
    // arbitrarily large coefficients that depend on the distortion of the
    // faces only
    scalar hf = SMALL;
    forAllConstIter(labelHashSet, stencil, iter)
    {
        const vector r(Cf[iter.key()] - Cf[faceI]);
        hf = max(hf, mag(r - n*(n & r)));
    }

    scalarSquareMatrix A(5, 0.0);
    fit.stencil.setSize(stencil.size());
    fit.wBasis.setSize(stencil.size());
    label s = 0;

    forAllConstIter(labelHashSet, stencil, iter)
    {
        const label faceJ = iter.key();
        const vector r(Cf[faceJ] - Cf[faceI]);
        const scalar x = (r & e1)/hf;
        const scalar y = (r & e2)/hf;
        const scalar w = 1.0/max(sqr(x) + sqr(y), VSMALL);
        const scalar basis[5] = {x, y, 0.5*sqr(x), x*y, 0.5*sqr(y)};

        fit.stencil[s] = faceJ;

        for (label i = 0; i < 5; ++i)
        {
            for (label j = 0; j < 5; ++j)
            {
                A[i][j] += w*basis[i]*basis[j];
            }
            fit.wBasis[s][i] = w*basis[i];
        }

        ++s;
    }

    scalar maxDiag = VSMALL;
    for (label i = 0; i < 5; ++i)
    {
        maxDiag = max(maxDiag, A[i][i]);
    }

    FixedList<bool, 5> hasData;
    findDeterminedTerms(A, hasData, fit.kept);

    // The faces do not determine the linear terms (e.g. a single row of
    // faces on the side of a sharp edge): linear extrapolation from the face
    // value and the values at the other points of the face instead
    fit.deficient =
        (hasData[0] && !fit.kept[0])
     || (hasData[1] && !fit.kept[1])
     || !(fit.kept[0] || fit.kept[1]);

    for (label i = 0; i < 5; ++i)
    {
        if (!fit.kept[i])
        {
            for (label j = 0; j < 5; ++j)
            {
                A[i][j] = 0;
                A[j][i] = 0;
            }
            A[i][i] = 1;
        }
        else
        {
            A[i][i] += 1e-12*maxDiag;
        }
    }

    factoriseSmallSystem(A, fit.pivotRow, fit.factors);
    fit.A = A;

    symmTensor M(symmTensor::zero);
    fit.hf = hf;
    fit.e1 = e1;
    fit.e2 = e2;
    fit.edge.setSize(f.size());
    fit.other.setSize(f.size());
    fit.r.setSize(f.size());
    fit.coords.setSize(f.size());
    fit.weights.setSize(f.size());

    forAll(f, fp)
    {
        const label pointI = f[fp];
        const vector r(points[pointI] - Cf[faceI]);

        fit.edge[fp] = (edgePoint[pointI] > 0.5 || sharpPoint[pointI] > 0.5);
        fit.other[fp] = (edgePoint[pointI] < 0.5 && sharpPoint[pointI] < 0.5);
        fit.r[fp] = r;
        fit.weights[fp] = 0;
        fit.coords[fp] = scalar(0);

        if (fit.other[fp])
        {
            M += sqr(r);
        }

        if (!fit.edge[fp])
        {
            continue;
        }

        // The face edges at the point: the quadratic term of the linear fit
        // at the other points has no cross term along them (e.g. at a
        // corner of the patch), so it is removed (faceFitEstimates)
        const vector ea(points[f[f.rcIndex(fp)]] - points[pointI]);
        const vector eb(points[f[f.fcIndex(fp)]] - points[pointI]);

        fit.coords[fp][0] = (r & e1)/hf;
        fit.coords[fp][1] = (r & e2)/hf;
        fit.coords[fp][2] = (ea & e1)/hf;
        fit.coords[fp][3] = (ea & e2)/hf;
        fit.coords[fp][4] = (eb & e1)/hf;
        fit.coords[fp][5] = (eb & e2)/hf;
        fit.weights[fp] = 1.0/mag(r);
    }

    tangentialEigen(M, n, fit.e, fit.lambda);
}


// The estimates of the quadratic fit of a face at its edge and sharp-edge
// points (zero at the other points), for the values faceValues at the faces
// of the whole patch and pointValues, of the linear fit, at its points
void faceFitEstimates
(
    const faceFit& fit,
    const face& f,
    const vectorField& faceValues,
    const vectorField& pointValues,
    List<vector>& estimates
)
{
    const vector& phiF = faceValues[fit.faceI];
    List<vector> c(5, vector::zero);

    if (fit.deficient)
    {
        tensor R(tensor::zero);
        forAll(f, fp)
        {
            if (fit.other[fp])
            {
                R += fit.r[fp]*(pointValues[f[fp]] - phiF);
            }
        }
        const tensor G(tangentialSolve(fit.e, fit.lambda, R));

        c[0] = fit.hf*(fit.e1 & G);
        c[1] = fit.hf*(fit.e2 & G);
    }
    else
    {
        List<vector> b(5, vector::zero);

        forAll(fit.stencil, s)
        {
            const vector dPhi(faceValues[fit.stencil[s]] - phiF);

            for (label i = 0; i < 5; ++i)
            {
                b[i] += fit.wBasis[s][i]*dPhi;
            }
        }

        for (label i = 0; i < 5; ++i)
        {
            if (!fit.kept[i])
            {
                b[i] = vector::zero;
            }
        }

        c = solveFactorisedSystem(fit.A, fit.pivotRow, fit.factors, b);
    }

    estimates.setSize(f.size());

    forAll(f, fp)
    {
        if (!fit.edge[fp])
        {
            estimates[fp] = vector::zero;
            continue;
        }

        const scalar x = fit.coords[fp][0];
        const scalar y = fit.coords[fp][1];
        const scalar xa = fit.coords[fp][2];
        const scalar ya = fit.coords[fp][3];
        const scalar xb = fit.coords[fp][4];
        const scalar yb = fit.coords[fp][5];

        // (phi_f + phi_fit(2 r))/2, without the cross term
        estimates[fp] =
            phiF
          + c[0]*x + c[1]*y
          + c[2]*sqr(x) + c[3]*2*x*y + c[4]*sqr(y)
          - 0.25
           *(
                c[2]*xa*xb + c[3]*(xa*yb + ya*xb)
              + c[4]*ya*yb
            );
    }
}


// Return the values of a field on the points of the patch on the points of
// the global patch
template<class Type>
tmp<Field<Type>> globalPatchPointValues
(
    const globalPolyPatch& gpp,
    const Field<Type>& values
)
{
    const Field<Type> zoneValues(gpp.patchPointToGlobal(values));
    const labelList& zonePoints = gpp.globalPatch().meshPoints();

    tmp<Field<Type>> tresult(new Field<Type>(zonePoints.size()));
    Field<Type>& result = tmpRef(tresult);

    forAll(zonePoints, pointI)
    {
        result[pointI] = zoneValues[zonePoints[pointI]];
    }

    return tresult;
}


// Geometry of the point values of a patch (patchPointValues), stored on the
// mesh and recalculated when the points of the patch move (fitGeometry)
class fitGeometry
:
    public regIOobject
{
public:

    //- Runtime type information
    TypeName("wallNormalMomentumFitGeometry");

    //- Whether the geometry has been calculated
    bool valid;

    //- The patch, its mesh points and faces, the numbers of points and
    //  faces of the mesh, and the types, starts and sizes of the patches,
    //  when the geometry was calculated: the geometry is recalculated, and
    //  the global patch gathered again, when any of them changes
    const polyPatch* patchPtr;
    labelList meshPoints;
    faceList faces;
    label nMeshPoints;
    label nMeshFaces;
    wordList patchTypes;
    labelList patchStarts;
    labelList patchSizes;

    //- Points of the patch the geometry was calculated for
    pointField points;

    //- Points on the edge of the patch and on its sharp edges
    scalarField edgePoint;
    scalarField sharpPoint;

    //- Linear fits at the points not on the edge of the patch: the
    //  synchronised number of faces, sum of their offsets from the point
    //  and projection onto the tangent plane, and the eigenvectors and
    //  eigenvalues of the fit matrix in that plane
    scalarField linW;
    vectorField linR;
    symmTensorField linP;
    List<FixedList<vector, 2>> linE;
    List<FixedList<scalar, 2>> linLambda;

    //- Whether the fits use the global patch
    bool split;

    //- The global patch; kept while the topology does not change
    autoPtr<globalPolyPatch> gpp;

    //- Index of each face of the patch in the whole patch, and the area
    //  vectors of the faces of the whole patch
    labelList wholeFace;
    vectorField wholeSf;

    //- The quadratic fits of the faces of the whole patch that the faces of
    //  the processor use, and the index of each face of the whole patch in
    //  them (-1 for the others)
    List<faceFit> fits;
    labelList fitIndex;

    //- Whether any processor has a deficient fit
    bool anyDeficient;

    //- Construct from IOobject
    fitGeometry(const IOobject& io)
    :
        regIOobject(io),
        valid(false),
        patchPtr(NULL),
        nMeshPoints(-1),
        nMeshFaces(-1),
        split(false),
        anyDeficient(false)
    {}


    //- The faces of the whole patch
    const faceList& wholeFaces() const
    {
        return split ? gpp().globalPatch().localFaces() : faces;
    }


    //- The faces of each point of the whole patch
    const labelListList& wholePointFaces
    (
        const polyPatch& pp
    ) const
    {
        return split ? gpp().globalPatch().pointFaces() : pp.pointFaces();
    }


    //- Never written
    virtual bool writeData(Ostream&) const
    {
        return false;
    }
};


defineTypeNameAndDebug(fitGeometry, 0);


// Whether two lists have the same values, bit for bit
template<class Type>
bool sameValues(const UList<Type>& a, const UList<Type>& b)
{
    return
        a.size() == b.size()
     && (
            a.size() == 0
         || std::memcmp(&a[0], &b[0], a.size()*sizeof(Type)) == 0
        );
}


// Whether two lists of faces are the same, with the same order of points
bool sameFaces(const faceList& a, const faceList& b)
{
    if (a.size() != b.size())
    {
        return false;
    }

    forAll(a, faceI)
    {
        if (!sameValues<label>(a[faceI], b[faceI]))
        {
            return false;
        }
    }

    return true;
}


// Set globalPoints to the points of the global patch gpp of the patch from
// the current points of the processors, merged by their coordinates as when
// the global patch is gathered (globalPolyPatch). Returns false if they
// merge differently, when the patch must be gathered again
bool mergedGlobalPoints
(
    const polyPatch& pp,
    const globalPolyPatch& gpp,
    pointField& globalPoints
)
{
    typedef List<point> pointList;
    List<pointList> procPoints(Pstream::nProcs());
    procPoints[Pstream::myProcNo()] = pp.localPoints();
    Pstream::gatherList(procPoints);
    Pstream::scatterList(procPoints);

    label nTotal = 0;
    forAll(procPoints, procI)
    {
        nTotal += procPoints[procI].size();
    }

    const labelList& addr = gpp.pointToGlobalAddr();
    globalPoints.setSize(nTotal);
    HashTable<label, point, Hash<point>> pointSet(nTotal);
    label nPoints = 0;
    bool same = true;

    forAll(procPoints, procI)
    {
        const pointList& points = procPoints[procI];

        forAll(points, pointI)
        {
            HashTable<label, point, Hash<point>>::iterator iter =
                pointSet.find(points[pointI]);

            label globalPointI = -1;
            if (iter == pointSet.end())
            {
                pointSet.insert(points[pointI], nPoints);
                globalPoints[nPoints] = points[pointI];
                globalPointI = nPoints++;
            }
            else
            {
                globalPointI = iter();
            }

            if (procI == Pstream::myProcNo() && globalPointI != addr[pointI])
            {
                same = false;
            }
        }
    }

    globalPoints.setSize(nPoints);

    if (nPoints != gpp.globalPatch().points().size())
    {
        same = false;
    }

    return returnReduce(same, andOp<bool>());
}


// Return the geometry of the point values of the patch, (re)calculated if
// the points of the patch have moved or the topology has changed on any
// processor. On a split patch with edge or sharp-edge points, the global
// patch is gathered when the topology changes; when only the points move,
// its points are set from those of the processors, and it is gathered again
// if they merge differently (mergedGlobalPoints)
const fitGeometry& patchFitGeometry(const polyPatch& pp)
{
    const polyMesh& mesh = pp.boundaryMesh().mesh();
    const word name("wallNormalMomentumFitGeometry_" + pp.name());

    if (!mesh.foundObject<fitGeometry>(name))
    {
        regIOobject::store
        (
            new fitGeometry
            (
                IOobject
                (
                    name,
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                )
            )
        );
    }

    fitGeometry& geom =
        const_cast<fitGeometry&>(mesh.lookupObject<fitGeometry>(name));

    const polyBoundaryMesh& bm = pp.boundaryMesh();
    labelList patchStarts(bm.size());
    labelList patchSizes(bm.size());
    forAll(bm, patchI)
    {
        patchStarts[patchI] = bm[patchI].start();
        patchSizes[patchI] = bm[patchI].size();
    }

    // 0: unchanged, 1: the points have moved, 2: the topology has changed
    label change = 0;
    if
    (
        !geom.valid
     || geom.patchPtr != &pp
     || geom.nMeshPoints != mesh.nPoints()
     || geom.nMeshFaces != mesh.nFaces()
     || geom.patchTypes != bm.types()
     || !sameValues(geom.patchStarts, patchStarts)
     || !sameValues(geom.patchSizes, patchSizes)
     || !sameValues(geom.meshPoints, pp.meshPoints())
     || !sameFaces(geom.faces, pp.localFaces())
    )
    {
        change = 2;
    }
    else if (!sameValues(geom.points, pp.localPoints()))
    {
        change = 1;
    }
    reduce(change, maxOp<label>());

    if (change == 0)
    {
        return geom;
    }

    if (change == 2)
    {
        geom.patchPtr = &pp;
        geom.meshPoints = pp.meshPoints();
        geom.faces = pp.localFaces();
        geom.nMeshPoints = mesh.nPoints();
        geom.nMeshFaces = mesh.nFaces();
        geom.patchTypes = bm.types();
        geom.patchStarts = patchStarts;
        geom.patchSizes = patchSizes;
        geom.gpp.clear();
    }
    geom.points = pp.localPoints();
    geom.valid = true;

    markEdgePoints(pp, geom.edgePoint, geom.sharpPoint);

    const vectorField Cf(pp.faceCentres());
    const vectorField Sf(pp.faceAreas());

    // Linear fits: the sums are synchronised before the fit, so that the fit
    // is the same on every processor
    {
        const labelListList& pointFaces = pp.pointFaces();
        const pointField& points = geom.points;
        List<scalar> sumW(pp.nPoints(), 0.0);
        List<vector> sumR(pp.nPoints(), vector::zero);
        List<symmTensor> sumRR(pp.nPoints(), symmTensor::zero);
        List<vector> sumSf(pp.nPoints(), vector::zero);

        forAll(pointFaces, pointI)
        {
            if (geom.edgePoint[pointI] < 0.5)
            {
                const labelList& pFaces = pointFaces[pointI];

                forAll(pFaces, i)
                {
                    const label faceI = pFaces[i];
                    const vector r(Cf[faceI] - points[pointI]);

                    sumW[pointI] += 1;
                    sumR[pointI] += r;
                    sumRR[pointI] += sqr(r);
                    sumSf[pointI] += Sf[faceI];
                }
            }
        }

        syncPatchPoints(pp, sumW, plusEqOp<scalar>(), scalar(0));
        syncPatchPoints(pp, sumR, plusEqOp<vector>(), vector::zero);
        syncPatchPoints(pp, sumRR, plusEqOp<symmTensor>(), symmTensor::zero);
        syncPatchPoints(pp, sumSf, plusEqOp<vector>(), vector::zero);

        geom.linW = sumW;
        geom.linR = sumR;
        geom.linP.setSize(pp.nPoints());
        geom.linP = symmTensor::zero;
        geom.linE.setSize(pp.nPoints());
        geom.linLambda.setSize(pp.nPoints());

        forAll(pointFaces, pointI)
        {
            geom.linE[pointI] = vector::zero;
            geom.linLambda[pointI] = scalar(0);

            // The values at the points on a sharp edge are not used (their
            // faces take the values on their own side of the edge), and the
            // mean normal there can be zero, e.g. on a patch with both sides
            // of a baffle
            if (geom.edgePoint[pointI] < 0.5 && geom.sharpPoint[pointI] < 0.5)
            {
                // phi = phi_p + (r & G), G tangential: eliminating phi_p
                // gives M & G = R, solved in the tangent plane with the
                // directions without data (e.g. the empty direction of a
                // 2-D mesh) left out
                const scalar W = sumW[pointI];
                const vector& R1 = sumR[pointI];
                const vector n(sumSf[pointI]/mag(sumSf[pointI]));
                const symmTensor P(I - sqr(n));
                const symmTensor M
                (
                    symm(P & (sumRR[pointI] - sqr(R1)/W) & P)
                );

                geom.linP[pointI] = P;
                tangentialEigen
                (
                    M, n, geom.linE[pointI], geom.linLambda[pointI]
                );
            }
        }
    }

    bool hasEdgePoints = false;
    forAll(geom.edgePoint, pointI)
    {
        if (geom.edgePoint[pointI] > 0.5 || geom.sharpPoint[pointI] > 0.5)
        {
            hasEdgePoints = true;
        }
    }

    // All processors take the same decision, as the global patch
    // communicates
    geom.split =
        returnReduce(hasEdgePoints, orOp<bool>())
     && returnReduce(label(pp.size() > 0), sumOp<label>()) > 1;

    vectorField wholeCf;
    scalarField wholeEdgePoint;
    scalarField wholeSharpPoint;

    if (geom.split)
    {
        pointField globalPoints;
        if
        (
            geom.gpp.valid()
         && mergedGlobalPoints(pp, geom.gpp(), globalPoints)
        )
        {
            geom.gpp().movePoints(globalPoints);
        }
        else
        {
            geom.gpp.reset(new globalPolyPatch(pp.name(), mesh));
        }

        const globalPolyPatch& gpp = geom.gpp();
        geom.wholeFace = gpp.faceToGlobalAddr();
        wholeCf = gpp.patchFaceToGlobal(Cf);
        geom.wholeSf = gpp.patchFaceToGlobal(Sf);
        wholeEdgePoint = globalPatchPointValues(gpp, geom.edgePoint);
        wholeSharpPoint = globalPatchPointValues(gpp, geom.sharpPoint);
    }
    else
    {
        geom.wholeFace = identity(pp.size());
        wholeCf = Cf;
        geom.wholeSf = Sf;
        wholeEdgePoint = geom.edgePoint;
        wholeSharpPoint = geom.sharpPoint;
    }

    const faceList& faces = pp.localFaces();
    const faceList& wholeFaces = geom.wholeFaces();
    const labelListList& wholePointFaces = geom.wholePointFaces(pp);
    const pointField& wholePoints =
        geom.split ? geom.gpp().globalPatch().localPoints() : geom.points;

    // The faces of the whole patch with edge or sharp-edge points that the
    // faces of the processor use: themselves, and the faces of their points
    // on a sharp edge
    boolList needed(wholeFaces.size(), false);
    forAll(faces, faceI)
    {
        const face& f = faces[faceI];
        const face& wf = wholeFaces[geom.wholeFace[faceI]];

        forAll(f, fp)
        {
            if (geom.edgePoint[f[fp]] > 0.5 || geom.sharpPoint[f[fp]] > 0.5)
            {
                needed[geom.wholeFace[faceI]] = true;
            }

            if (geom.sharpPoint[f[fp]] > 0.5)
            {
                const labelList& pFaces = wholePointFaces[wf[fp]];

                forAll(pFaces, i)
                {
                    needed[pFaces[i]] = true;
                }
            }
        }
    }

    geom.fitIndex.setSize(wholeFaces.size());
    geom.fitIndex = -1;
    label nFits = 0;
    forAll(wholeFaces, faceI)
    {
        if
        (
            needed[faceI]
         && hasEdgePoint(wholeFaces[faceI], wholeEdgePoint, wholeSharpPoint)
        )
        {
            geom.fitIndex[faceI] = nFits++;
        }
    }

    geom.fits.setSize(nFits);
    bool deficient = false;
    forAll(wholeFaces, faceI)
    {
        if (geom.fitIndex[faceI] >= 0)
        {
            faceFit& fit = geom.fits[geom.fitIndex[faceI]];

            makeFaceFit
            (
                wholeFaces,
                wholePoints,
                wholePointFaces,
                wholeCf,
                geom.wholeSf,
                wholeEdgePoint,
                wholeSharpPoint,
                faceI,
                fit
            );

            if (fit.deficient)
            {
                deficient = true;
            }
        }
    }

    geom.anyDeficient = returnReduce(deficient, orOp<bool>());

    return geom;
}


// The value at the point fp of the face faceI of a whole patch, on a sharp
// edge: the weighted mean of the one-sided estimates of the faces of the
// point on the side of the edge of faceI (normals within 45 degrees of its
// normal)
vector sharpSideValue
(
    const faceList& faces,
    const labelListList& pointFaces,
    const vectorField& Sf,
    const List<faceFit>& fits,
    const labelList& fitIndex,
    const List<List<vector>>& estimates,
    const label faceI,
    const label fp
)
{
    const label pointI = faces[faceI][fp];
    const labelList& pFaces = pointFaces[pointI];

    vector sideV(vector::zero);
    scalar sideW = 0;

    forAll(pFaces, i)
    {
        const label faceJ = pFaces[i];

        if
        (
            (Sf[faceI] & Sf[faceJ])
          > sharpEdgeCos*mag(Sf[faceI])*mag(Sf[faceJ])
        )
        {
            const label fpJ = faces[faceJ].which(pointI);
            const label fitJ = fitIndex[faceJ];
            sideV += fits[fitJ].weights[fpJ]*estimates[fitJ][fpJ];
            sideW += fits[fitJ].weights[fpJ];
        }
    }

    return sideV/max(sideW, VSMALL);
}


// Set the values of a field at the vertices of each face of the patch from
// its face values. At the points of the patch they are the values of the
// least-squares linear fit to the faces that share the point, or, at the
// points on the edge of the patch, the average of the quadratic-fit
// estimates of its faces (faceFitEstimates). At a point on a sharp edge of
// the patch, each face takes the weighted mean of the estimates of the
// faces on its own side of the edge, so that the point has one value per
// side.
//
// The linear fits and the means at the edge points are synchronised across
// processor and cyclic boundaries. The quadratic fits, and the values on
// each side of a sharp edge, use the faces of the whole patch: on a patch
// with faces on more than one processor, those of the global patch,
// gathered from all processors, so that they do not depend on the
// decomposition (patchFitGeometry)
void patchPointValues
(
    const polyPatch& pp,
    const fitGeometry& geom,
    const vectorField& faceValues,
    List<List<vector>>& facePointValues
)
{
    const pointField& points = pp.localPoints();
    const faceList& faces = pp.localFaces();
    const labelListList& pointFaces = pp.pointFaces();
    const vectorField Cf(pp.faceCentres());
    const scalarField& edgePoint = geom.edgePoint;
    const scalarField& sharpPoint = geom.sharpPoint;

    // Other points: the value at the point of the least-squares linear fit,
    // in the tangent plane of the point, to the values of the faces that
    // share the point; the sums are synchronised before the fit, so that
    // the fit is the same on every processor
    List<vector> sumPhi(pp.nPoints(), vector::zero);
    List<tensor> sumRPhi(pp.nPoints(), tensor::zero);

    forAll(pointFaces, pointI)
    {
        if (edgePoint[pointI] < 0.5)
        {
            const labelList& pFaces = pointFaces[pointI];

            forAll(pFaces, i)
            {
                const label faceI = pFaces[i];
                const vector r(Cf[faceI] - points[pointI]);

                sumPhi[pointI] += faceValues[faceI];
                sumRPhi[pointI] += r*faceValues[faceI];
            }
        }
    }

    syncPatchPoints(pp, sumPhi, plusEqOp<vector>(), vector::zero);
    syncPatchPoints(pp, sumRPhi, plusEqOp<tensor>(), tensor::zero);

    vectorField pointValues(pp.nPoints(), vector::zero);

    forAll(pointValues, pointI)
    {
        if (edgePoint[pointI] < 0.5)
        {
            const scalar W = geom.linW[pointI];
            const vector& R1 = geom.linR[pointI];
            const symmTensor& P = geom.linP[pointI];
            const tensor R(P & (sumRPhi[pointI] - R1*sumPhi[pointI]/W));
            const tensor G
            (
                tangentialSolve(geom.linE[pointI], geom.linLambda[pointI], R)
            );

            pointValues[pointI] = (sumPhi[pointI] - (R1 & G))/W;
        }
    }


    // The values on the whole patch, and the estimates of the quadratic fits
    // that the faces of the processor use. The values at the points are
    // only used by deficient fits
    const faceList& wholeFaces = geom.wholeFaces();
    const labelListList& wholePointFaces = geom.wholePointFaces(pp);
    vectorField globalFaceValues;
    vectorField globalPointValues;

    if (geom.split)
    {
        globalFaceValues = geom.gpp().patchFaceToGlobal(faceValues);

        if (geom.anyDeficient)
        {
            globalPointValues =
                globalPatchPointValues(geom.gpp(), pointValues);
        }
    }

    const vectorField& wholeFaceValues =
        geom.split ? globalFaceValues : faceValues;
    const vectorField& wholePointValues =
        geom.split ? globalPointValues : pointValues;

    List<List<vector>> estimates(geom.fits.size());
    forAll(geom.fits, fitI)
    {
        faceFitEstimates
        (
            geom.fits[fitI],
            wholeFaces[geom.fits[fitI].faceI],
            wholeFaceValues,
            wholePointValues,
            estimates[fitI]
        );
    }

    // Edge points that are not on a sharp edge: the weighted mean of the
    // estimates of their faces, summed over the faces of each processor and
    // synchronised across processor and cyclic boundaries
    List<vector> sumValues(pp.nPoints(), vector::zero);
    List<scalar> sumWeights(pp.nPoints(), 0.0);

    forAll(faces, faceI)
    {
        const face& f = faces[faceI];
        const label fitI = geom.fitIndex[geom.wholeFace[faceI]];

        forAll(f, fp)
        {
            const label pointI = f[fp];

            if (edgePoint[pointI] > 0.5 && sharpPoint[pointI] < 0.5)
            {
                const scalar w = geom.fits[fitI].weights[fp];
                sumValues[pointI] += w*estimates[fitI][fp];
                sumWeights[pointI] += w;
            }
        }
    }

    syncPatchPoints(pp, sumValues, plusEqOp<vector>(), vector::zero);
    syncPatchPoints(pp, sumWeights, plusEqOp<scalar>(), scalar(0));

    forAll(pointValues, pointI)
    {
        if (edgePoint[pointI] > 0.5 && sharpPoint[pointI] < 0.5)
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

        // The values at the vertices of each face: the point values, except
        // at the points on a sharp edge, where a face takes the value on its
        // side of the edge
        facePointValues.setSize(faces.size());

        forAll(faces, faceI)
        {
            const face& f = faces[faceI];
            List<vector>& values = facePointValues[faceI];
            values.setSize(f.size());

            forAll(f, fp)
            {
                const label pointI = f[fp];

                if (sharpPoint[pointI] < 0.5)
                {
                    values[fp] = pointValues[pointI];
                    continue;
                }

                vector v
                (
                    sharpSideValue
                    (
                        wholeFaces,
                        wholePointFaces,
                        geom.wholeSf,
                        geom.fits,
                        geom.fitIndex,
                        estimates,
                        geom.wholeFace[faceI],
                        fp
                    )
                );

                if (nWedges[pointI] == 1)
                {
                    v = transform(wedgeT[pointI], v);
                }
                else if (nWedges[pointI] > 1)
                {
                    const vector& a = wedgeAxis[pointI];
                    v = a*(a & v);
                }

                values[fp] = v;
            }
        }
    }
}


// Return the surface gradient of a field on the faces of the patch, from its
// values at the patch points: the Gauss theorem on each face, with the edge
// values the averages of their end points
tmp<tensorField> patchSurfaceGradient
(
    const polyPatch& pp,
    const List<List<vector>>& facePointValues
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
        const List<vector>& values = facePointValues[faceI];

        forAll(f, fp)
        {
            const label a = f[fp];
            const label b = f[f.fcIndex(fp)];

            grad[faceI] +=
                ((points[b] - points[a]) ^ n)
               *(0.5*(values[fp] + values[f.fcIndex(fp)]));
        }

        grad[faceI] /= magSf;
    }

    return tgrad;
}

} // End anonymous namespace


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

    // The geometry of the point values, recalculated when the points move
    const fitGeometry& geom = patchFitGeometry(pp);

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
    List<List<vector>> UwFacePoints;
    patchPointValues(pp, geom, Uw, UwFacePoints);
    const tensorField surfaceGradUw(patchSurfaceGradient(pp, UwFacePoints));
    const vectorField kGradUw(k & surfaceGradUw);
    const vectorField dUdn((Uw - UP - kGradUw)/nd);
    const tensorField gradUf(n*dUdn + surfaceGradUw);

    // Face vorticity, curl(U) = 2*(*skew(grad(U))) as in fvc::curl
    const vectorField halfOmegaf(*skew(gradUf));
    const vectorField omegaf(2.0*halfOmegaf);

    // n & curl(omega) at the faces from the circulation of omega round the
    // face, with the vorticity at the points interpolated from the faces.
    // Boundary faces are ordered anticlockwise about their outward normal
    List<List<vector>> omegaFacePoints;
    patchPointValues(pp, geom, omegaf, omegaFacePoints);
    const pointField& points = pp.localPoints();
    const faceList& faces = pp.localFaces();

    scalarField curlOmegaN(patch.size(), 0.0);
    forAll(faces, faceI)
    {
        const face& f = faces[faceI];

        const List<vector>& omegaPoints = omegaFacePoints[faceI];

        scalar circulation = 0;
        forAll(f, fp)
        {
            const label a = f[fp];
            const label b = f[f.fcIndex(fp)];

            circulation +=
                0.5*(omegaPoints[fp] + omegaPoints[f.fcIndex(fp)])
              & (points[b] - points[a]);
        }

        curlOmegaN[faceI] = circulation/patch.magSf()[faceI];
    }

    const scalarField muW(mu.boundaryField()[patchI]);
    const scalarField muCurlOmegaN(muW*curlOmegaN);
    tmp<scalarField> tresult(new scalarField(-muCurlOmegaN));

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
        const scalarField nDfGradMu(n & DfGradMu);

        tmpRef(tresult) += 2.0*nDfGradMu;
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

        const scalarField muTerm(faceViscousNormal(patch, U, muEff));

        term = muTerm/rho.boundaryField()[patch.index()];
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
