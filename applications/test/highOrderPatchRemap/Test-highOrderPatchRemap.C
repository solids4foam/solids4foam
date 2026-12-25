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

Application
    Test-highOrderPatchRemap

Description
    Unit tests of highOrderPatchRemap on generated non-matching patches:

    - 2-D interface (faces extruded along z) and a planar 3-D interface whose
      source faces are triangles and quadrilaterals;
    - exact transfer of polynomials of degree <= order;
    - conservation of the integral;
    - convergence order of the transferred face averages of smooth fields,
      at least order + 0.7 between the two finest meshes;
    - order 0 equals the face-area (AMI) transfer and is first order;
    - partial coverage and inconsistent normals are detected.

    The test exits with status 1 if a check fails.

\*---------------------------------------------------------------------------*/

#include "highOrderPatchRemap.H"
#include "dictionary.H"
#include "IOstreams.H"
#include "mathematicalConstants.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace
{

label nFailed = 0;

void check(const bool ok, const string& msg)
{
    Info<< (ok ? "    PASS: " : "    FAILED: ") << msg.c_str() << nl;
    if (!ok)
    {
        ++nFailed;
    }
}


//- Gauss-Legendre points and weights on [0, 1]
void gauss01(const label n, scalarList& x, scalarList& w)
{
    x.setSize(n);
    w.setSize(n);
    for (label i = 0; i < n; ++i)
    {
        scalar z = Foam::cos(constant::mathematical::pi*(i + 0.75)/(n + 0.5));
        scalar dp = 1;
        for (label it = 0; it < 100; ++it)
        {
            scalar p0 = 1, p1 = z;
            for (label k = 2; k <= n; ++k)
            {
                const scalar p2 = ((2*k - 1)*z*p1 - (k - 1)*p0)/k;
                p0 = p1;
                p1 = p2;
            }
            dp = n*(z*p1 - p0)/(z*z - 1);
            const scalar dz = p1/dp;
            z -= dz;
            if (mag(dz) < 1e-16)
            {
                break;
            }
        }
        x[i] = 0.5*(1 - z);
        w[i] = 1.0/((1 - z*z)*dp*dp);
    }
}


//- Smooth or polynomial test functions
scalar fun(const label id, const point& p)
{
    const scalar x = p.x(), y = p.z();
    switch (id)
    {
        case 0: return Foam::cos(3*x + 0.4) + 0.3*x + 0.2*Foam::sin(2*y + 1);
        case 1: return Foam::exp(0.7*x)*Foam::sin(5*x) + Foam::cos(4*y)*x;
        default:
        {
            // polynomial of total degree id - 10 (ids 10..15)
            const label d = id - 10;
            scalar v = 0.7;
            for (label a = 0; a <= d; ++a)
            {
                v +=
                    (0.3 + 0.1*a)
                   *Foam::pow(x - 0.37, a)*Foam::pow(y - 0.21, d - a);
            }
            return v;
        }
    }
}


//- Exact face averages by fan triangulation and a high-degree rule
scalarField faceAverages
(
    const standAlonePatch& patch,
    const label id,
    const bool oneD
)
{
    scalarList g, gw;
    gauss01(10, g, gw);
    scalarField avg(patch.size(), 0.0);
    const pointField& pts = patch.points();

    forAll(patch, faceI)
    {
        const face& f = patch[faceI];
        point c(Zero);
        forAll(f, i)
        {
            c += pts[f[i]];
        }
        c /= f.size();
        scalar sumW = 0, sum = 0;
        forAll(f, i)
        {
            const point& a = c;
            const point& b = pts[f[i]];
            const point& d = pts[f[(i + 1) % f.size()]];
            const scalar ar = 0.5*mag((b - a) ^ (d - a));
            forAll(g, i1)
            {
                forAll(g, i2)
                {
                    const scalar u = g[i1], v = g[i2]*(1 - g[i1]);
                    const scalar wq = 2*ar*gw[i1]*gw[i2]*(1 - g[i1]);
                    point x = a + u*(b - a) + v*(d - a);
                    if (oneD)
                    {
                        x.z() = 0;
                    }
                    sum += wq*fun(id, x);
                    sumW += wq;
                }
            }
        }
        avg[faceI] = sum/sumW;
    }
    return avg;
}


scalarField faceAreas(const standAlonePatch& patch)
{
    scalarField a(patch.size());
    forAll(patch, faceI)
    {
        a[faceI] = patch[faceI].mag(patch.points());
    }
    return a;
}


//- Extruded line patch along x in the plane y = 0; nodes xs, depth dz
standAlonePatch linePatch
(
    const scalarList& xs,
    const scalar dz,
    const bool flip
)
{
    const label n = xs.size() - 1;
    pointField pts(2*(n + 1));
    forAll(xs, i)
    {
        pts[i] = point(xs[i], 0, 0);
        pts[n + 1 + i] = point(xs[i], 0, dz);
    }
    faceList faces(n);
    forAll(faces, i)
    {
        face f(4);
        f[0] = i;
        f[1] = i + 1;
        f[2] = n + 2 + i;
        f[3] = n + 1 + i;
        faces[i] = flip ? f.reverseFace() : f;
    }
    return standAlonePatch(faces, pts);
}


//- Planar patch in the plane y = 0 over [0,1]x[0,1] in (x, z): uniform quads,
//  or perturbed nodes with every second quadrilateral split into triangles
standAlonePatch planePatch(const label n, const bool perturbed, const bool flip)
{
    pointField pts((n + 1)*(n + 1));
    auto id = [&](label i, label j) { return i*(n + 1) + j; };
    for (label i = 0; i <= n; ++i)
    {
        for (label j = 0; j <= n; ++j)
        {
            scalar x = scalar(i)/n, z = scalar(j)/n;
            if (perturbed && i > 0 && i < n && j > 0 && j < n)
            {
                x += 0.2/n*Foam::sin(12.9898*i + 78.233*j);
                z += 0.2/n*Foam::cos(39.3468*i + 11.135*j);
            }
            pts[id(i, j)] = point(x, 0, z);
        }
    }
    DynamicList<face> faces;
    for (label i = 0; i < n; ++i)
    {
        for (label j = 0; j < n; ++j)
        {
            const label a = id(i, j), b = id(i + 1, j);
            const label c = id(i + 1, j + 1), d = id(i, j + 1);
            if (perturbed && (i + j) % 2)
            {
                face t1(3), t2(3);
                t1[0] = a; t1[1] = b; t1[2] = c;
                t2[0] = a; t2[1] = c; t2[2] = d;
                faces.append(flip ? t1.reverseFace() : t1);
                faces.append(flip ? t2.reverseFace() : t2);
            }
            else
            {
                face q(4);
                q[0] = a; q[1] = b; q[2] = c; q[3] = d;
                faces.append(flip ? q.reverseFace() : q);
            }
        }
    }
    return standAlonePatch(faceList(faces), pts);
}


scalarList sineNodes(const label n, const scalar eps)
{
    scalarList x(n + 1);
    forAll(x, i)
    {
        const scalar s = scalar(i)/n;
        x[i] = s + eps/n*Foam::sin(2*constant::mathematical::pi*s*3.3);
    }
    x[0] = 0;
    x[n] = 1;
    return x;
}


scalarList uniformNodes(const label n)
{
    scalarList x(n + 1);
    forAll(x, i)
    {
        x[i] = scalar(i)/n;
    }
    return x;
}

} // End anonymous namespace


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main()
{
    // ---------------------------------------------------------------------
    Info<< "1. 2-D interface: polynomial reproduction and conservation" << nl;
    {
        const standAlonePatch src(linePatch(sineNodes(23, 0.3), 0.1, false));
        const standAlonePatch tgt(linePatch(uniformNodes(16), 0.1, true));
        const scalarField aS(faceAreas(src)), aT(faceAreas(tgt));

        for (label k = 0; k <= 3; ++k)
        {
            dictionary d;
            d.add("order", k);
            const highOrderPatchRemap remap(src, tgt, d);
            if (k == 3)
            {
                remap.writeDiagnostics(Info);
            }
            check(remap.diag().twoD, "2-D case detected");
            for (label deg = 0; deg <= k; ++deg)
            {
                const scalarField uS(faceAverages(src, 10 + deg, true));
                const scalarField uT(faceAverages(tgt, 10 + deg, true));
                const scalarField v(remap.transfer(uS));
                check
                (
                    max(mag(v - uT)) < 1e-11,
                    "order " + Foam::name(k) + " reproduces degree "
                  + Foam::name(deg) + " (error "
                  + Foam::name(max(mag(v - uT))) + ")"
                );
            }
            const scalarField uS(faceAverages(src, 0, true));
            const scalarField v(remap.transfer(uS));
            const scalar cons = mag(sum(aT*v) - sum(aS*uS));
            check(cons < 1e-13, "order " + Foam::name(k)
              + " conserves the integral (" + Foam::name(cons) + ")");
        }
    }

    // ---------------------------------------------------------------------
    Info<< nl << "2. 2-D interface: convergence of face averages" << nl;
    for (label k = 0; k <= 3; ++k)
    {
        for (label id = 0; id <= 1; ++id)
        {
            scalarList err;
            for (label n : {16, 32, 64, 128})
            {
                const standAlonePatch src
                (
                    linePatch(sineNodes(label(1.37*n) + 1, 0.3), 0.1, false)
                );
                const standAlonePatch tgt
                (
                    linePatch(uniformNodes(n), 0.1, true)
                );
                dictionary d;
                d.add("order", k);
                const highOrderPatchRemap remap(src, tgt, d);
                const scalarField v
                (
                    remap.transfer(faceAverages(src, id, true))
                );
                err.append(max(mag(v - faceAverages(tgt, id, true))));
            }
            const scalar p = Foam::log(err[2]/err[3])/Foam::log(2.0);
            Info<< "    order " << k << " field " << id << " max errors "
                << err << " last order " << p << nl;
            if (k == 0)
            {
                check(p > 0.7 && p < 1.5, "order 0 (face-area) is first order");
            }
            else
            {
                check(p > k + 0.7, "order " + Foam::name(k) + " converges at "
                    "order >= " + Foam::name(k + 0.7));
            }
        }
    }

    // ---------------------------------------------------------------------
    Info<< nl << "3. Planar 3-D interface, triangles and quadrilaterals" << nl;
    for (label k = 1; k <= 3; ++k)
    {
        {
            const standAlonePatch src(planePatch(13, true, false));
            const standAlonePatch tgt(planePatch(9, false, true));
            dictionary d;
            d.add("order", k);
            const highOrderPatchRemap remap(src, tgt, d);
            if (k == 3)
            {
                remap.writeDiagnostics(Info);
            }
            check(!remap.diag().twoD, "surface case detected");
            for (label deg = 0; deg <= k; ++deg)
            {
                const scalarField v
                (
                    remap.transfer(faceAverages(src, 10 + deg, false))
                );
                const scalar e =
                    max(mag(v - faceAverages(tgt, 10 + deg, false)));
                check(e < 1e-10, "order " + Foam::name(k) + " reproduces "
                    "degree " + Foam::name(deg) + " (error "
                  + Foam::name(e) + ")");
            }
            const scalarField uS(faceAverages(src, 1, false));
            const scalar cons =
                mag
                (
                    sum(faceAreas(tgt)*remap.transfer(uS))
                  - sum(faceAreas(src)*uS)
                );
            check(cons < 1e-13, "order " + Foam::name(k) + " conserves the "
                "integral (" + Foam::name(cons) + ")");
        }

        scalarList err;
        for (label n : {8, 16, 32, 64})
        {
            const standAlonePatch src
            (
                planePatch(label(1.37*n) + 1, true, false)
            );
            const standAlonePatch tgt(planePatch(n, false, true));
            dictionary d;
            d.add("order", k);
            const highOrderPatchRemap remap(src, tgt, d);
            const scalarField v(remap.transfer(faceAverages(src, 1, false)));
            err.append(max(mag(v - faceAverages(tgt, 1, false))));
        }
        const scalar p = Foam::log(err[2]/err[3])/Foam::log(2.0);
        Info<< "    order " << k << " max errors " << err << " last order "
            << p << nl;
        check(p > k + 0.5, "surface order " + Foam::name(k) + " converges at "
            "order >= " + Foam::name(k + 0.5));
    }

    // ---------------------------------------------------------------------
    Info<< nl << "4. Invalid inputs are detected" << nl;
    {
        // Source covers only x in [0, 0.8]
        scalarList xs(sineNodes(20, 0.3));
        forAll(xs, i)
        {
            xs[i] *= 0.8;
        }
        const standAlonePatch src(linePatch(xs, 0.1, false));
        const standAlonePatch tgt(linePatch(uniformNodes(16), 0.1, true));
        dictionary d;
        d.add("order", 3);
        d.add("incompleteCoverage", "warn");
        const highOrderPatchRemap remap(src, tgt, d);
        check
        (
            remap.diag().nUncoveredTo >= 3 && remap.diag().minCoverageTo < 0.5,
            "partial coverage is reported ("
          + Foam::name(remap.diag().nUncoveredTo) + " faces)"
        );
    }
    {
        // Source tilted by 20 degrees about the x axis
        standAlonePatch src(planePatch(10, true, false));
        const scalar a = 20*constant::mathematical::pi/180;
        pointField pts(src.points());
        forAll(pts, i)
        {
            const point p = pts[i];
            pts[i] = point(p.x(), p.z()*Foam::sin(a), p.z()*Foam::cos(a));
        }
        const standAlonePatch tilted(faceList(src), pts);
        const standAlonePatch tgt(planePatch(8, false, true));
        dictionary d;
        d.add("order", 2);
        d.add("incompleteCoverage", "warn");
        const highOrderPatchRemap remap(tilted, tgt, d);
        check
        (
            remap.diag().maxNormalAngle > 15,
            "inconsistent normals are reported ("
          + Foam::name(remap.diag().maxNormalAngle) + " deg)"
        );
    }

    // ---------------------------------------------------------------------
    Info<< nl << "5. A small normal offset is tolerated" << nl;
    {
        const standAlonePatch src(planePatch(13, true, false));
        const standAlonePatch tgt0(planePatch(9, false, true));
        pointField pts(tgt0.points());
        forAll(pts, i)
        {
            pts[i].y() += 1e-8;
        }
        const standAlonePatch tgt(faceList(tgt0), pts);
        dictionary d;
        d.add("order", 3);
        const highOrderPatchRemap remap(src, tgt, d);
        const scalarField v(remap.transfer(faceAverages(src, 13, false)));
        const scalar e = max(mag(v - faceAverages(tgt0, 13, false)));
        check
        (
            remap.diag().nUncoveredTo == 0 && e < 1e-10,
            "offset 1e-8: full coverage, degree 3 reproduced (error "
          + Foam::name(e) + ")"
        );
    }

    // ---------------------------------------------------------------------
    Info<< nl << "6. Stencils do not cross a corner of the interface" << nl;
    {
        // L-shaped 2-D interface: x from 0 to 1 on y = 0, then y from 0 to 1
        // on x = 1; non-matching source and target
        auto lPatch = [](const label n, const bool flip)
        {
            pointField pts(2*(2*n + 1));
            for (label i = 0; i <= 2*n; ++i)
            {
                const scalar s = scalar(i)/n;
                const point p =
                    s <= 1 ? point(s, 0, 0) : point(1, s - 1, 0);
                pts[i] = p;
                pts[2*n + 1 + i] = p + vector(0, 0, 0.1);
            }
            faceList faces(2*n);
            forAll(faces, i)
            {
                face f(4);
                f[0] = i;
                f[1] = i + 1;
                f[2] = 2*n + 2 + i;
                f[3] = 2*n + 1 + i;
                faces[i] = flip ? f.reverseFace() : f;
            }
            return standAlonePatch(faces, pts);
        };
        const standAlonePatch src(lPatch(13, false));
        const standAlonePatch tgt(lPatch(9, true));
        dictionary d;
        d.add("order", 3);
        d.add("emptyDirection", vector(0, 0, 1));
        const highOrderPatchRemap remap(src, tgt, d);
        remap.writeDiagnostics(Info);
        check
        (
            remap.diag().maxStencilNormalAngle < 1e-6,
            "no stencil contains faces of both legs ("
          + Foam::name(remap.diag().maxStencilNormalAngle) + " deg)"
        );
    }

    Info<< nl << (nFailed ? "FAILED: " : "ALL PASSED: ") << nFailed
        << " failed checks" << nl << endl;

    return nFailed ? 1 : 0;
}


// ************************************************************************* //
