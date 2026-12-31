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

#ifdef OPENFOAM_COM

#include "highOrderPatchRemap.H"
#include "SVD.H"
#include "Map.H"
#include "DynamicList.H"
#include "boundBox.H"
#include "treeBoundBox.H"
#include "indexedOctree.H"
#include "treeDataPoint.H"
#include "mathematicalConstants.H"
#include <cmath>

// * * * * * * * * * * * * * * Local helpers * * * * * * * * * * * * * * * //

namespace
{

using namespace Foam;

//- Local tangent frame of a face
struct faceFrame
{
    point c;
    vector n;
    vector t1;
    vector t2;
    scalar h;
};


//- 2-D point in the plane of a frame
struct pt2
{
    scalar x;
    scalar y;
};


//- Centroid, area and unit normal of a polygon given by its points
void polygonGeometry
(
    const List<point>& p,
    point& centroid,
    scalar& area,
    vector& normal
)
{
    point pAvg(Zero);
    forAll(p, i)
    {
        pAvg += p[i];
    }
    pAvg /= p.size();

    vector sumA(Zero);
    vector sumAc(Zero);
    scalar sumMag = 0;
    forAll(p, i)
    {
        const point& a = p[i];
        const point& b = p[(i + 1) % p.size()];
        const vector triA = 0.5*((a - pAvg) ^ (b - pAvg));
        const point triC = (a + b + pAvg)/3.0;
        sumA += triA;
        sumMag += mag(triA);
        sumAc += mag(triA)*triC;
    }

    area = mag(sumA);
    normal = sumA/max(area, VSMALL);
    centroid = sumMag > VSMALL ? sumAc/sumMag : pAvg;
}


//- Collapsed Gauss rule on the reference triangle (0,0), (1,0), (0,1):
//  exact for polynomials of degree 2n - 2. Weights sum to 1/2.
void triangleRule(const label n, List<pt2>& xi, scalarList& w)
{
    // Gauss-Legendre on [0, 1]
    scalarList g(n), gw(n);
    {
        // Newton iteration for the Legendre roots
        for (label i = 0; i < n; ++i)
        {
            scalar x =
                Foam::cos(constant::mathematical::pi*(i + 0.75)/(n + 0.5));
            for (label it = 0; it < 100; ++it)
            {
                scalar p0 = 1, p1 = x;
                for (label k = 2; k <= n; ++k)
                {
                    const scalar p2 = ((2*k - 1)*x*p1 - (k - 1)*p0)/k;
                    p0 = p1;
                    p1 = p2;
                }
                const scalar dp = n*(x*p1 - p0)/(x*x - 1);
                const scalar dx = p1/dp;
                x -= dx;
                if (mag(dx) < 1e-16)
                {
                    break;
                }
            }
            scalar p0 = 1, p1 = x;
            for (label k = 2; k <= n; ++k)
            {
                const scalar p2 = ((2*k - 1)*x*p1 - (k - 1)*p0)/k;
                p0 = p1;
                p1 = p2;
            }
            const scalar dp = n*(x*p1 - p0)/(x*x - 1);
            g[i] = 0.5*(1 - x);
            gw[i] = 1.0/((1 - x*x)*dp*dp);
        }
    }

    xi.setSize(n*n);
    w.setSize(n*n);
    label k = 0;
    for (label i = 0; i < n; ++i)
    {
        for (label j = 0; j < n; ++j)
        {
            const scalar u = g[i];
            const scalar v = g[j];
            xi[k].x = u;
            xi[k].y = v*(1 - u);
            w[k] = gw[i]*gw[j]*(1 - u);
            ++k;
        }
    }
}


//- Signed area of a 2-D polygon
scalar signedArea(const List<pt2>& p)
{
    scalar a = 0;
    forAll(p, i)
    {
        const pt2& u = p[i];
        const pt2& v = p[(i + 1) % p.size()];
        a += u.x*v.y - v.x*u.y;
    }
    return 0.5*a;
}


//- Clip polygon subj by the convex counter-clockwise polygon clip
List<pt2> clipPolygon(const List<pt2>& subj, const List<pt2>& clip)
{
    DynamicList<pt2> out(subj);

    forAll(clip, e)
    {
        const pt2& a = clip[e];
        const pt2& b = clip[(e + 1) % clip.size()];
        const List<pt2> in(out);
        out.clear();

        if (in.empty())
        {
            break;
        }

        auto side = [&](const pt2& p)
        {
            return (b.x - a.x)*(p.y - a.y) - (b.y - a.y)*(p.x - a.x);
        };

        forAll(in, i)
        {
            const pt2& P = in[i];
            const pt2& Q = in[(i + 1) % in.size()];
            const scalar sP = side(P);
            const scalar sQ = side(Q);

            if (sP >= 0)
            {
                out.append(P);
            }
            if ((sP >= 0) != (sQ >= 0))
            {
                const scalar t = sP/(sP - sQ);
                pt2 X;
                X.x = P.x + t*(Q.x - P.x);
                X.y = P.y + t*(Q.y - P.y);
                out.append(X);
            }
        }
    }

    return List<pt2>(out);
}


//- Exponents of the polynomial basis of degree k
void basisExponents
(
    const label k,
    const bool oneD,
    List<labelPair>& e
)
{
    DynamicList<labelPair> d;
    for (label deg = 0; deg <= k; ++deg)
    {
        if (oneD)
        {
            d.append(labelPair(deg, 0));
        }
        else
        {
            for (label a = deg; a >= 0; --a)
            {
                d.append(labelPair(a, deg - a));
            }
        }
    }
    e = d;
}


//- Basis values at a point, in the frame f
void basisValues
(
    const faceFrame& f,
    const List<labelPair>& e,
    const point& x,
    scalarList& phi
)
{
    const vector d = x - f.c;
    const scalar xi = (d & f.t1)/f.h;
    const scalar eta = (d & f.t2)/f.h;
    phi.setSize(e.size());
    forAll(e, m)
    {
        phi[m] = Foam::pow(xi, e[m].first())*Foam::pow(eta, e[m].second());
    }
}


//- Average of the basis of frame fr over a planar polygon (3-D points)
void polygonBasisAverage
(
    const List<point>& p,
    const faceFrame& fr,
    const List<labelPair>& e,
    const List<pt2>& rq,
    const scalarList& rw,
    scalarList& avg
)
{
    point c;
    scalar area;
    vector n;
    polygonGeometry(p, c, area, n);

    avg.setSize(e.size());
    avg = 0;
    scalarList phi;
    scalar sumW = 0;

    forAll(p, i)
    {
        const point& a = c;
        const point& b = p[i];
        const point& d = p[(i + 1) % p.size()];
        const scalar triArea = 0.5*mag((b - a) ^ (d - a));

        forAll(rq, q)
        {
            const point x = a + rq[q].x*(b - a) + rq[q].y*(d - a);
            const scalar wq = 2*triArea*rw[q];
            basisValues(fr, e, x, phi);
            forAll(avg, m)
            {
                avg[m] += wq*phi[m];
            }
            sumW += wq;
        }
    }

    forAll(avg, m)
    {
        avg[m] /= max(sumW, VSMALL);
    }
}

} // End anonymous namespace


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::highOrderPatchRemap::detectTwoD()
{
    if (mag(emptyDir_) > SMALL)
    {
        emptyDir_ /= mag(emptyDir_);
        return;
    }

    const List<const standAlonePatch*> patches({&from_, &to_});

    for (direction d = 0; d < vector::nComponents; ++d)
    {
        scalar lo = GREAT, hi = -GREAT;
        forAll(patches, pI)
        {
            const pointField& pts = patches[pI]->points();
            const faceList& faces = *patches[pI];
            forAll(faces, faceI)
            {
                forAll(faces[faceI], i)
                {
                    lo = min(lo, pts[faces[faceI][i]][d]);
                    hi = max(hi, pts[faces[faceI][i]][d]);
                }
            }
        }

        const scalar span = hi - lo;
        if (span < SMALL)
        {
            continue;
        }

        bool allSpan = true;
        forAll(patches, pI)
        {
            const pointField& pts = patches[pI]->points();
            const faceList& faces = *patches[pI];
            forAll(faces, faceI)
            {
                scalar flo = GREAT, fhi = -GREAT;
                forAll(faces[faceI], i)
                {
                    flo = min(flo, pts[faces[faceI][i]][d]);
                    fhi = max(fhi, pts[faces[faceI][i]][d]);
                }
                if (fhi - flo < (1 - 1e-6)*span)
                {
                    allSpan = false;
                    break;
                }
            }
            if (!allSpan)
            {
                break;
            }
        }

        if (allSpan)
        {
            emptyDir_ = Zero;
            emptyDir_[d] = 1;
            return;
        }
    }
}


void Foam::highOrderPatchRemap::calcWeights()
{
    const bool twoD = mag(emptyDir_) > SMALL;
    const scalar degToRad = constant::mathematical::pi/180.0;

    // Quadrature on the reference triangle
    List<pt2> rq;
    scalarList rw;
    triangleRule(max(order_, label(1)) + 2, rq, rw);

    // Geometry and frames of both patches
    auto frames = [&](const standAlonePatch& patch, List<faceFrame>& fr,
                      scalarField& area, List<List<point>>& poly)
    {
        fr.setSize(patch.size());
        area.setSize(patch.size());
        poly.setSize(patch.size());
        const pointField& pts = patch.points();

        forAll(patch, faceI)
        {
            const face& f = patch[faceI];
            List<point>& p = poly[faceI];
            p.setSize(f.size());
            forAll(f, i)
            {
                p[i] = pts[f[i]];
            }

            faceFrame& F = fr[faceI];
            polygonGeometry(p, F.c, area[faceI], F.n);

            if (area[faceI] < VSMALL)
            {
                FatalErrorInFunction
                    << "Face " << faceI << " has zero area" << exit(FatalError);
            }

            if (twoD)
            {
                F.t1 = emptyDir_ ^ F.n;
                F.t1 /= max(mag(F.t1), VSMALL);
                F.t2 = emptyDir_;
                scalar lo = GREAT, hi = -GREAT;
                forAll(p, i)
                {
                    lo = min(lo, (p[i] - F.c) & F.t1);
                    hi = max(hi, (p[i] - F.c) & F.t1);
                }
                F.h = hi - lo;
            }
            else
            {
                // First tangent along the longest edge
                F.t1 = Zero;
                forAll(p, i)
                {
                    const vector edge = p[(i + 1) % p.size()] - p[i];
                    if (magSqr(edge) > magSqr(F.t1))
                    {
                        F.t1 = edge;
                    }
                }
                F.t1 -= (F.t1 & F.n)*F.n;
                F.t1 /= max(mag(F.t1), VSMALL);
                F.t2 = F.n ^ F.t1;
                F.h = Foam::sqrt(area[faceI]);
            }

            if (F.h < SMALL*Foam::sqrt(area[faceI]) || mag(F.t1) < 0.5)
            {
                FatalErrorInFunction
                    << "Cannot build the tangent frame of face " << faceI
                    << " at " << F.c << " with normal " << F.n
                    << (twoD ? ": the emptyDirection is not tangential" : "")
                    << exit(FatalError);
            }
        }
    };

    List<faceFrame> frFrom, frTo;
    scalarField areaFrom, areaTo;
    List<List<point>> polyFrom, polyTo;
    frames(from_, frFrom, areaFrom, polyFrom);
    frames(to_, frTo, areaTo, polyTo);

    const label nFrom = from_.size();
    const label nTo = to_.size();

    // Reconstructions on the "from" faces: stencil and coefficient matrix
    // (row m: coefficient of basis m, column i: value of stencil face i)
    List<labelList> stencil(nFrom);
    List<scalarRectangularMatrix> coeffs(nFrom);
    List<List<labelPair>> basisOf(nFrom);
    orderUsed_.setSize(nFrom);
    diag_.maxStencilNormalAngle = 0;

    // Octree of the "from" face centroids, for the stencil and intersection
    // searches
    pointField centresFrom(nFrom);
    scalar maxRadiusFrom = 0;
    forAll(centresFrom, faceI)
    {
        centresFrom[faceI] = frFrom[faceI].c;
        forAll(polyFrom[faceI], i)
        {
            maxRadiusFrom =
                max(maxRadiusFrom, mag(polyFrom[faceI][i] - frFrom[faceI].c));
        }
    }
    treeBoundBox treeBb(centresFrom);
    treeBb.inflate(1e-4);
    treeBb.min() -= point::uniform(1e-4*maxRadiusFrom);
    treeBb.max() += point::uniform(1e-4*maxRadiusFrom);
    const indexedOctree<treeDataPoint> tree
    (
        treeDataPoint(centresFrom),
        treeBb,
        10,     // maxLevels
        10,     // maxLeafRatio
        3.0     // maxDuplicity
    );

    // Largest stencil needed: degree order_, including the face itself
    label nNeed = 1;
    {
        List<labelPair> e;
        basisExponents(order_, twoD, e);
        nNeed =
            min
            (
                nFrom,
                max
                (
                    label(e.size()),
                    label(std::ceil(stencilFactor_*(e.size() - 1)))
                )
              + 1
            );
    }

    for (label faceI = 0; faceI < nFrom; ++faceI)
    {
        const faceFrame& F = frFrom[faceI];

        // Candidate neighbours: all faces within a sphere holding at least
        // nNeed centroids, enlarged by 1% so that ties at the cut-off are
        // included
        scalar r = F.h;
        const scalar cosTol = Foam::cos(normalTol_*degToRad);
        auto coplanar = [&](const labelList& all)
        {
            DynamicList<label> keep(all.size());
            forAll(all, i)
            {
                if ((frFrom[all[i]].n & F.n) >= cosTol)
                {
                    keep.append(all[i]);
                }
            }
            return labelList(keep);
        };
        while (true)
        {
            const labelList all(tree.findSphere(F.c, sqr(r)));
            if (coplanar(all).size() >= nNeed || all.size() >= nFrom)
            {
                break;
            }
            r *= 2;
        }
        const labelList cand(coplanar(tree.findSphere(F.c, sqr(1.01*r))));
        const label nCand = cand.size();

        // Candidates sorted by centroid distance
        List<scalar> dist(nCand);
        forAll(dist, j)
        {
            dist[j] = mag(frFrom[cand[j]].c - F.c);
        }
        labelList order(identity(nCand));
        Foam::stableSort
        (
            order,
            [&](const label a, const label b)
            {
                return
                    dist[a] < dist[b]
                 || (dist[a] == dist[b] && cand[a] < cand[b]);
            }
        );

        bool done = false;
        for (label k = order_; k >= 0 && !done; --k)
        {
            List<labelPair> e;
            basisExponents(k, twoD, e);
            const label nb = e.size();

            if (k == 0 || nFrom == 1)
            {
                stencil[faceI] = labelList(1, faceI);
                coeffs[faceI] = scalarRectangularMatrix(1, 1, 1.0);
                basisOf[faceI] = List<labelPair>(1, labelPair(0, 0));
                orderUsed_[faceI] = 0;
                done = true;
                break;
            }

            // Number of neighbours, including all ties at the cut-off
            label nNei =
                min
                (
                    nCand - 1,
                    max(nb, label(std::ceil(stencilFactor_*(nb - 1))))
                );
            if (nNei < nb - 1)
            {
                continue;
            }
            const scalar cut = dist[order[nNei]];
            while
            (
                nNei + 1 < nCand
             && dist[order[nNei + 1]] <= cut*(1 + 1e-6) + VSMALL
            )
            {
                ++nNei;
            }

            labelList st(nNei + 1);
            st[0] = faceI;
            label n = 1;
            for (label i = 0; n <= nNei; ++i)
            {
                if (cand[order[i]] != faceI)
                {
                    st[n++] = cand[order[i]];
                }
            }

            // Averages of the basis over the stencil faces, in frame F
            scalarList avgSelf;
            polygonBasisAverage(polyFrom[faceI], F, e, rq, rw, avgSelf);

            scalarRectangularMatrix A(nNei, nb - 1);
            scalarList w(nNei);
            for (label i = 0; i < nNei; ++i)
            {
                const label j = st[i + 1];
                scalarList avgJ;
                polygonBasisAverage(polyFrom[j], F, e, rq, rw, avgJ);
                w[i] = F.h/max(mag(frFrom[j].c - F.c), SMALL*F.h);
                for (label m = 1; m < nb; ++m)
                {
                    A(i, m - 1) = w[i]*(avgJ[m] - avgSelf[m]);
                }
                const scalar ang =
                    Foam::acos(min(mag(frFrom[j].n & F.n), scalar(1)));
                diag_.maxStencilNormalAngle =
                    max(diag_.maxStencilNormalAngle, ang/degToRad);
            }

            SVD svd(A);
            const scalarDiagonalMatrix& S = svd.S();
            scalar smax = 0, smin = GREAT;
            forAll(S, i)
            {
                smax = max(smax, S[i]);
                smin = min(smin, S[i]);
            }
            if (smin < 1e-10*smax || smax < VSMALL)
            {
                continue;   // stencil does not support degree k
            }

            const scalarRectangularMatrix Ap(svd.VSinvUt());   // (nb-1) x nNei

            scalarRectangularMatrix C(nb, nNei + 1, 0.0);
            for (label m = 1; m < nb; ++m)
            {
                scalar rowSum = 0;
                for (label i = 0; i < nNei; ++i)
                {
                    C(m, i + 1) = Ap(m - 1, i)*w[i];
                    rowSum += C(m, i + 1);
                }
                C(m, 0) = -rowSum;
            }
            // Constant term: the mean over the face itself is its average
            C(0, 0) = 1;
            for (label i = 0; i <= nNei; ++i)
            {
                for (label m = 1; m < nb; ++m)
                {
                    C(0, i) -= avgSelf[m]*C(m, i);
                }
            }

            stencil[faceI] = st;
            coeffs[faceI] = C;
            basisOf[faceI] = e;
            orderUsed_[faceI] = k;
            done = true;
        }
    }

    // Bounding boxes of the "from" faces
    List<boundBox> boxFrom(nFrom);
    forAll(boxFrom, faceI)
    {
        boxFrom[faceI] = boundBox(pointField(polyFrom[faceI]), false);
        boxFrom[faceI].grow(0.5*gapTol_*frFrom[faceI].h + SMALL);
    }

    // Common refinement and weights
    addressing_.setSize(nTo);
    weights_.setSize(nTo);
    scalarField covTo(nTo, 0.0);
    scalarField covFrom(nFrom, 0.0);
    diag_.maxNormalAngle = 0;
    diag_.maxGap = 0;
    scalarList phi;

    for (label sI = 0; sI < nTo; ++sI)
    {
        const faceFrame& T = frTo[sI];
        boundBox boxS(pointField(polyTo[sI]), false);
        boxS.grow(0.5*gapTol_*T.h + SMALL);

        auto to2 = [&](const point& p)
        {
            pt2 q;
            q.x = (p - T.c) & T.t1;
            q.y = (p - T.c) & T.t2;
            return q;
        };

        // Fan triangles of the "to" face, counter-clockwise
        const List<point>& ps = polyTo[sI];
        List<List<pt2>> triS(ps.size());
        const pt2 cS = to2(T.c);
        forAll(ps, i)
        {
            List<pt2> tri({cS, to2(ps[i]), to2(ps[(i + 1) % ps.size()])});
            if (signedArea(tri) < 0)
            {
                Swap(tri[1], tri[2]);
            }
            triS[i] = tri;
        }

        Map<scalar> wMap;

        treeBoundBox searchBb(boxS);
        searchBb.min() -= point::uniform(maxRadiusFrom);
        searchBb.max() += point::uniform(maxRadiusFrom);
        labelList candS(tree.findBox(searchBb));
        Foam::sort(candS);

        forAll(candS, cI)
        {
            const label fI = candS[cI];
            if (!boxS.overlaps(boxFrom[fI]))
            {
                continue;
            }

            const faceFrame& F = frFrom[fI];
            const List<point>& pf = polyFrom[fI];
            const pt2 cF = to2(F.c);
            const List<labelPair>& e = basisOf[fI];
            const label nb = e.size();
            scalarList I(nb, 0.0);
            scalar overlap = 0;

            forAll(pf, i)
            {
                List<pt2> triF({cF, to2(pf[i]), to2(pf[(i + 1) % pf.size()])});
                if (signedArea(triF) < 0)
                {
                    Swap(triF[1], triF[2]);
                }

                forAll(triS, t)
                {
                    const List<pt2> poly = clipPolygon(triF, triS[t]);
                    if (poly.size() < 3)
                    {
                        continue;
                    }

                    for (label v = 1; v + 1 < poly.size(); ++v)
                    {
                        const pt2& a = poly[0];
                        const pt2& b = poly[v];
                        const pt2& c = poly[v + 1];
                        const scalar ar =
                            0.5
                           *(
                                (b.x - a.x)*(c.y - a.y)
                              - (c.x - a.x)*(b.y - a.y)
                            );
                        if (mag(ar) < VSMALL)
                        {
                            continue;
                        }
                        overlap += mag(ar);

                        forAll(rq, q)
                        {
                            const scalar X =
                                a.x + rq[q].x*(b.x - a.x) + rq[q].y*(c.x - a.x);
                            const scalar Y =
                                a.y + rq[q].x*(b.y - a.y) + rq[q].y*(c.y - a.y);
                            point x = T.c + X*T.t1 + Y*T.t2;
                            // Onto the plane of the "from" face
                            x -= ((x - F.c) & F.n)*F.n;
                            basisValues(F, e, x, phi);
                            const scalar wq = 2*mag(ar)*rw[q];
                            forAll(I, m)
                            {
                                I[m] += wq*phi[m];
                            }
                        }
                    }
                }
            }

            if (overlap < 1e-14*areaTo[sI])
            {
                continue;
            }

            const scalar ang =
                Foam::acos(min(mag(F.n & T.n), scalar(1)))/degToRad;
            diag_.maxNormalAngle = max(diag_.maxNormalAngle, ang);
            diag_.maxGap = max(diag_.maxGap, mag((F.c - T.c) & T.n)/T.h);

            if (ang > normalTol_)
            {
                if (warnOnly_)
                {
                    WarningInFunction
                        << "Faces " << fI << " and " << sI << " intersect "
                        << "with normals " << ang << " degrees apart" << endl;
                }
                else
                {
                    FatalErrorInFunction
                        << "Faces " << fI << " (from) and " << sI << " (to) "
                        << "intersect with normals " << ang << " degrees "
                        << "apart, above normalTolerance " << normalTol_
                        << ". The interface patches are not consistent, or "
                        << "the interface is curved, which this mapping does "
                        << "not support" << exit(FatalError);
                }
            }

            const scalar gap = mag((F.c - T.c) & T.n)/T.h;
            if (gap > gapTol_)
            {
                if (warnOnly_)
                {
                    WarningInFunction
                        << "Faces " << fI << " and " << sI << " intersect "
                        << "with a normal gap of " << gap << " face sizes"
                        << endl;
                }
                else
                {
                    FatalErrorInFunction
                        << "Faces " << fI << " (from) and " << sI << " (to) "
                        << "intersect with a normal gap of " << gap
                        << " face sizes, above gapTolerance " << gapTol_
                        << exit(FatalError);
                }
            }

            covTo[sI] += overlap;
            covFrom[fI] += overlap;

            const labelList& st = stencil[fI];
            const scalarRectangularMatrix& C = coeffs[fI];
            forAll(st, i)
            {
                scalar c = 0;
                for (label m = 0; m < nb; ++m)
                {
                    c += I[m]*C(m, i);
                }
                wMap(st[i]) += c/areaTo[sI];
            }
        }

        addressing_[sI] = wMap.sortedToc();
        weights_[sI].setSize(addressing_[sI].size());
        forAll(addressing_[sI], i)
        {
            weights_[sI][i] = wMap[addressing_[sI][i]];
        }
    }

    // Diagnostics
    diag_.orderRequested = order_;
    diag_.minOrderUsed = order_;
    diag_.nReducedOrder = 0;
    forAll(orderUsed_, faceI)
    {
        diag_.minOrderUsed = min(diag_.minOrderUsed, orderUsed_[faceI]);
        if (orderUsed_[faceI] < order_)
        {
            ++diag_.nReducedOrder;
        }
    }
    if (diag_.nReducedOrder > 0)
    {
        WarningInFunction
            << diag_.nReducedOrder << " of " << nFrom << " faces use a "
            << "polynomial of lower degree than " << order_ << " (minimum "
            << diag_.minOrderUsed << "): their stencils cannot support degree "
            << order_ << ". Check the face shapes, the stencilFactor and, for "
            << "a 2-D case, that it is detected (or set emptyDirection)"
            << endl;
    }

    diag_.maxStencil = 0;
    diag_.maxAbsWeight = 0;
    forAll(weights_, sI)
    {
        diag_.maxStencil = max(diag_.maxStencil, weights_[sI].size());
        forAll(weights_[sI], i)
        {
            diag_.maxAbsWeight = max(diag_.maxAbsWeight, mag(weights_[sI][i]));
        }
    }

    diag_.minCoverageTo = GREAT;
    diag_.maxCoverageTo = 0;
    diag_.uncoveredAreaTo = 0;
    diag_.nUncoveredTo = 0;
    DynamicList<label> uncovered;
    forAll(covTo, sI)
    {
        const scalar r = covTo[sI]/areaTo[sI];
        diag_.minCoverageTo = min(diag_.minCoverageTo, r);
        diag_.maxCoverageTo = max(diag_.maxCoverageTo, r);
        diag_.uncoveredAreaTo += mag(areaTo[sI] - covTo[sI]);
        if (mag(1 - r) > coverageTol_)
        {
            ++diag_.nUncoveredTo;
            if (uncovered.size() < 10)
            {
                uncovered.append(sI);
            }
        }
    }
    diag_.minCoverageFrom = GREAT;
    diag_.uncoveredAreaFrom = 0;
    forAll(covFrom, fI)
    {
        diag_.minCoverageFrom =
            min(diag_.minCoverageFrom, covFrom[fI]/areaFrom[fI]);
        diag_.uncoveredAreaFrom += mag(areaFrom[fI] - covFrom[fI]);
    }
    diag_.twoD = twoD;

    if (diag_.nUncoveredTo > 0)
    {
        if (warnOnly_)
        {
            WarningInFunction
                << diag_.nUncoveredTo << " target faces are not fully covered"
                << " (coverage " << diag_.minCoverageTo << " to "
                << diag_.maxCoverageTo << ", e.g. faces " << uncovered
                << "). Their transferred values are not renormalised" << endl;
        }
        else
        {
            FatalErrorInFunction
                << diag_.nUncoveredTo << " target faces are not fully covered"
                << " by the source patch (coverage " << diag_.minCoverageTo
                << " to " << diag_.maxCoverageTo << ", e.g. faces "
                << uncovered << "). Check that the interface patches cover "
                << "the same surface, or set 'incompleteCoverage warn'"
                << exit(FatalError);
        }
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::highOrderPatchRemap::highOrderPatchRemap
(
    const standAlonePatch& fromPatch,
    const standAlonePatch& toPatch,
    const dictionary& dict
)
:
    from_(fromPatch),
    to_(toPatch),
    order_(dict.lookupOrDefault<label>("order", 3)),
    emptyDir_(dict.lookupOrDefault<vector>("emptyDirection", vector::zero)),
    stencilFactor_(dict.lookupOrDefault<scalar>("stencilFactor", 2.0)),
    coverageTol_(dict.lookupOrDefault<scalar>("coverageTolerance", 1e-8)),
    normalTol_(dict.lookupOrDefault<scalar>("normalTolerance", 10.0)),
    gapTol_(dict.lookupOrDefault<scalar>("gapTolerance", 0.1)),
    warnOnly_
    (
        dict.lookupOrDefault<word>("incompleteCoverage", "fatal") == "warn"
    ),
    addressing_(),
    weights_(),
    orderUsed_(),
    diag_()
{
    if (order_ < 0 || order_ > 5)
    {
        FatalErrorInFunction
            << "order " << order_ << " is not supported: use 0 to 5"
            << exit(FatalError);
    }

    const word cov =
        dict.lookupOrDefault<word>("incompleteCoverage", "fatal");
    if (cov != "fatal" && cov != "warn")
    {
        FatalErrorInFunction
            << "incompleteCoverage " << cov << " is not valid: use fatal or "
            << "warn" << exit(FatalError);
    }

    detectTwoD();
    calcWeights();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::highOrderPatchRemap::writeDiagnostics(Ostream& os) const
{
    os  << "highOrderPatchRemap: " << from_.size() << " -> " << to_.size()
        << " faces, " << (diag_.twoD ? "2-D (extruded)" : "surface") << nl
        << "    order requested " << diag_.orderRequested
        << ", minimum used " << diag_.minOrderUsed
        << ", faces with reduced order " << diag_.nReducedOrder << nl
        << "    largest stencil " << diag_.maxStencil
        << ", largest |weight| " << diag_.maxAbsWeight << nl
        << "    coverage of target faces " << diag_.minCoverageTo
        << " to " << diag_.maxCoverageTo
        << ", uncovered target area " << diag_.uncoveredAreaTo
        << ", uncovered source area " << diag_.uncoveredAreaFrom << nl
        << "    largest normal angle " << diag_.maxNormalAngle
        << " deg between intersecting faces, "
        << diag_.maxStencilNormalAngle << " deg within a stencil"
        << ", largest gap/h " << diag_.maxGap << endl;
}


#endif // end of #ifdef OPENFOAM_COM

// ************************************************************************* //
