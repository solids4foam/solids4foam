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
    The analytic fibre field of problem 3 of Land et al. (2015), selected in
    setFibreField with "method analyticLand2015" in system/setFibreFieldDict.

    The wall is the region between the truncated ellipsoids

        x = r_s sin(u) cos(v),  y = r_s sin(u) sin(v),  z = r_l cos(u),

    with r_s = rShortEndo + (rShortEpi - rShortEndo) t and
    r_l = rLongEndo + (rLongEpi - rLongEndo) t, where t in [0, 1] is the
    transmural coordinate (0 on the endocardium, 1 on the epicardium) and
    u in [-pi, -acos(zBase/r_l)], as in the problem definition. At a point X
    the coordinate t is the root of

        g(t) = (x^2 + y^2)/r_s(t)^2 + z^2/r_l(t)^2 - 1 = 0,

    which is bracketed by g(0) >= 0 and g(1) <= 0 and found by bisection. The
    fibre direction is

        f = sin(alpha) n(dX/du) + cos(alpha) n(dX/dv),
        alpha = alphaEndo + (alphaEpi - alphaEndo) t,

    with n(a) = a/|a|. For u in (-pi, 0), sin(u) < 0, so, with
    rho = sqrt(x^2 + y^2), e_r = (x, y, 0)/rho and e_z = (0, 0, 1),

        n(dX/du) = n(-(r_s z/r_l) e_r + (r_l rho/r_s) e_z),
        n(dX/dv) = (-y, x, 0)/rho.

    These closed forms are used directly, so no inverse trigonometric
    function, and no branch of u or v, is needed. The field is a unit vector
    tangent to the ellipsoid through the point; its sign follows the
    parametrisation above, but only the fibre direction f f^T enters the
    GuccioneElastic and electroMechanicalLaw laws.

    The direction is singular on the axis (rho = 0). Cells and faces whose
    centres are within axisTolerance of the axis take the sign-aligned average
    of the neighbouring fibres instead. This fallback, which depends on the
    order of the neighbours, has not been verified: meshes with cell or face
    centres on the axis are not supported.

    Entries of setFibreFieldDict (lengths in m, angles in degrees):

        rShortEndo, rShortEpi, rLongEndo, rLongEpi   the radii (required):
            positive, the epicardial ones larger than the endocardial ones
        alphaEndo, alphaEpi     the fibre angles at t = 0 and 1 (required)
        endocardialPatch        the patch with t = 0 (default inside)
        epicardialPatch         the patch with t = 1 (default outside)
        ellipsoidBracketTolerance
            points outside the wall by no more than this, in units of g,
            are clamped to the nearer surface (default 1e-10, not negative)
        axisTolerance
            distance from the axis within which the fibre is averaged
            (default 1e-12 m, not negative)

Author
    Aaron Mullen-Hales, UCD.

\*---------------------------------------------------------------------------*/

#ifndef analyticLand2015FibreField_H
#define analyticLand2015FibreField_H

#include "fvCFD.H"
#include "unitConversion.H"
#include "compatibilityFunctions.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace analyticLand2015
{

/*---------------------------------------------------------------------------*\
                          Struct geometry Declaration
\*---------------------------------------------------------------------------*/

//- Radii of the endocardial (t = 0) and epicardial (t = 1) ellipsoids
struct geometry
{
    scalar rShortEndo;
    scalar rShortEpi;
    scalar rLongEndo;
    scalar rLongEpi;

    //- Short radius of the ellipsoid t
    scalar rs(const scalar t) const
    {
        return rShortEndo + (rShortEpi - rShortEndo)*t;
    }

    //- Long radius of the ellipsoid t
    scalar rl(const scalar t) const
    {
        return rLongEndo + (rLongEpi - rLongEndo)*t;
    }

    //- g(t) of the description: positive outside the ellipsoid t
    scalar g(const vector& X, const scalar t) const
    {
        return
            (sqr(X.x()) + sqr(X.y()))/sqr(rs(t))
          + sqr(X.z())/sqr(rl(t))
          - 1.0;
    }

    //- Normal to the ellipsoid t through X (not normalised)
    vector gradG(const vector& X, const scalar t) const
    {
        return vector
        (
            2*X.x()/sqr(rs(t)),
            2*X.y()/sqr(rs(t)),
            2*X.z()/sqr(rl(t))
        );
    }
};


// * * * * * * * * * * * * * * * Functions * * * * * * * * * * * * * * * * //

//- Transmural coordinate of X by bisection. Points outside the wall by no
//  more than bracketTolerance (in units of g) are clamped to the nearer
//  surface and counted; points further outside are an error
inline scalar transmuralCoordinate
(
    const vector& X,
    const geometry& geom,
    const scalar bracketTolerance,
    label& nClamped
)
{
    const scalar g0 = geom.g(X, 0);
    const scalar g1 = geom.g(X, 1);

    if (g0 < 0)
    {
        if (g0 >= -bracketTolerance)
        {
            ++nClamped;
            return 0;
        }

        FatalErrorInFunction
            << "Point " << X << " is inside the endocardial ellipsoid: "
            << "g(0) = " << g0 << nl
            << "    Check the radii in setFibreFieldDict against the mesh, "
            << "or increase ellipsoidBracketTolerance" << exit(FatalError);
    }

    if (g1 > 0)
    {
        if (g1 <= bracketTolerance)
        {
            ++nClamped;
            return 1;
        }

        FatalErrorInFunction
            << "Point " << X << " is outside the epicardial ellipsoid: "
            << "g(1) = " << g1 << nl
            << "    Check the radii in setFibreFieldDict against the mesh, "
            << "or increase ellipsoidBracketTolerance" << exit(FatalError);
    }

    // g decreases monotonically with t in the wall
    scalar lo = 0;
    scalar hi = 1;

    for (label iter = 0; iter < 60; ++iter)
    {
        const scalar mid = 0.5*(lo + hi);

        if (geom.g(X, mid) > 0)
        {
            lo = mid;
        }
        else
        {
            hi = mid;
        }
    }

    return 0.5*(lo + hi);
}


//- Fibre angle in radians
inline scalar alpha
(
    const scalar t,
    const scalar alphaEndo,
    const scalar alphaEpi
)
{
    return alphaEndo + (alphaEpi - alphaEndo)*t;
}


//- Unit tangents n(dX/du) and n(dX/dv) of the description at a point off
//  the axis
inline void tangents
(
    const vector& X,
    const scalar t,
    const geometry& geom,
    vector& eU,
    vector& eV
)
{
    const scalar rs = geom.rs(t);
    const scalar rl = geom.rl(t);
    const scalar rho = Foam::sqrt(sqr(X.x()) + sqr(X.y()));

    const vector er(X.x()/rho, X.y()/rho, 0);
    const vector ez(0, 0, 1);

    eU = -(rs*X.z()/rl)*er + (rl*rho/rs)*ez;
    eU /= mag(eU);

    eV = vector(-X.y()/rho, X.x()/rho, 0);
}


//- Fibre direction at a point off the axis
inline vector fibre
(
    const vector& X,
    const scalar t,
    const geometry& geom,
    const scalar alphaEndo,
    const scalar alphaEpi
)
{
    vector eU;
    vector eV;
    tangents(X, t, geom, eU, eV);

    const scalar a = alpha(t, alphaEndo, alphaEpi);

    const vector f(Foam::sin(a)*eU + Foam::cos(a)*eV);

    return f/mag(f);
}


//- True within axisTolerance of the axis, where the fibre is singular
inline bool onAxis(const vector& X, const scalar axisTolerance)
{
    return Foam::sqrt(sqr(X.x()) + sqr(X.y())) <= axisTolerance;
}


//- Add value to sum with its sign aligned to the first value added
inline void addSignAligned
(
    vector& sum,
    vector& reference,
    bool& haveReference,
    const vector& value
)
{
    if (!haveReference)
    {
        reference = value;
        haveReference = true;
        sum += value;
    }
    else if ((reference & value) < 0)
    {
        sum -= value;
    }
    else
    {
        sum += value;
    }
}


//- Set and write t, alphaRadians, f0 and f0f, from the entries of
//  setFibreFieldDict
inline void setFibreField(const fvMesh& mesh, const dictionary& dict)
{
    const geometry geom
    {
        readScalar(dict.lookup("rShortEndo")),
        readScalar(dict.lookup("rShortEpi")),
        readScalar(dict.lookup("rLongEndo")),
        readScalar(dict.lookup("rLongEpi"))
    };

    const scalar alphaEndo = degToRad(readScalar(dict.lookup("alphaEndo")));
    const scalar alphaEpi = degToRad(readScalar(dict.lookup("alphaEpi")));

    const word endoPatchName
    (
        dict.lookupOrDefault<word>("endocardialPatch", "inside")
    );
    const word epiPatchName
    (
        dict.lookupOrDefault<word>("epicardialPatch", "outside")
    );

    const scalar bracketTolerance =
        dict.lookupOrDefault<scalar>("ellipsoidBracketTolerance", 1e-10);
    const scalar axisTolerance =
        dict.lookupOrDefault<scalar>("axisTolerance", 1e-12);

    if
    (
        geom.rShortEndo <= 0 || geom.rLongEndo <= 0
     || geom.rShortEpi <= geom.rShortEndo
     || geom.rLongEpi <= geom.rLongEndo
    )
    {
        FatalIOErrorInFunction(dict)
            << "The radii must be positive, and the epicardial radii larger "
            << "than the endocardial ones" << exit(FatalIOError);
    }

    // A negative axisTolerance would leave points on the axis, where the
    // fibre direction divides by zero, to the off-axis formula
    if (bracketTolerance < 0 || axisTolerance < 0)
    {
        FatalIOErrorInFunction(dict)
            << "ellipsoidBracketTolerance and axisTolerance must not be "
            << "negative" << exit(FatalIOError);
    }

    const label endoPatchID = mesh.boundaryMesh().findPatchID(endoPatchName);
    const label epiPatchID = mesh.boundaryMesh().findPatchID(epiPatchName);

    if (endoPatchID < 0 || epiPatchID < 0)
    {
        FatalIOErrorInFunction(dict)
            << "Cannot find the endocardialPatch '" << endoPatchName
            << "' or the epicardialPatch '" << epiPatchName << "'"
            << exit(FatalIOError);
    }

    if (endoPatchID == epiPatchID)
    {
        FatalIOErrorInFunction(dict)
            << "The endocardialPatch and the epicardialPatch are both '"
            << endoPatchName << "'" << exit(FatalIOError);
    }

    Info<< "Analytic Land et al. (2015) fibre field" << nl
        << "    r_s(t) = " << geom.rShortEndo << " + ("
        << geom.rShortEpi - geom.rShortEndo << ") t" << nl
        << "    r_l(t) = " << geom.rLongEndo << " + ("
        << geom.rLongEpi - geom.rLongEndo << ") t" << nl
        << "    alpha(t) = " << radToDeg(alphaEndo) << " + ("
        << radToDeg(alphaEpi - alphaEndo) << ") t degrees" << nl
        << "    t = 0 on patch " << endoPatchName << ", t = 1 on patch "
        << epiPatchName << endl;

    volScalarField t
    (
        IOobject
        (
            "t",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless, 0),
        "calculated"
    );

    volScalarField alphaRadians
    (
        IOobject
        (
            "alphaRadians",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless, 0),
        "calculated"
    );

    volVectorField f0
    (
        IOobject
        (
            "f0",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedVector("zero", dimless, vector::zero),
        "calculated"
    );

    surfaceVectorField f0f
    (
        IOobject
        (
            "f0f",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedVector("zero", dimless, vector::zero)
    );

    label nClamped = 0;
    label nAxisCells = 0;
    label nAxisFaces = 0;

    // Checks of the result: |f| - 1, the normal component of f (f must be
    // tangent to the ellipsoid through the point) and the angle recovered
    // from f against alpha(t)
    scalar maxMagError = 0;
    scalar maxNormalComponent = 0;
    scalar maxAngleError = 0;

    auto check = [&](const vector& X, const scalar tX, const vector& f)
    {
        vector eU;
        vector eV;
        tangents(X, tX, geom, eU, eV);
        const vector n = geom.gradG(X, tX)/mag(geom.gradG(X, tX));

        maxMagError = max(maxMagError, mag(mag(f) - 1));
        maxNormalComponent = max(maxNormalComponent, mag(f & n));

        const scalar a = alpha(tX, alphaEndo, alphaEpi);
        const scalar recovered = Foam::atan2(f & eU, f & eV);
        const scalar angleError = Foam::atan2
        (
            Foam::sin(recovered - a),
            Foam::cos(recovered - a)
        );
        maxAngleError = max(maxAngleError, mag(angleError));
    };

    // Cells
    const vectorField& C = Foam::primitiveField(mesh.C());
    boolList axisCell(mesh.nCells(), false);

    forAll(C, cellI)
    {
        const scalar tC =
            transmuralCoordinate(C[cellI], geom, bracketTolerance, nClamped);

        t[cellI] = tC;
        alphaRadians[cellI] = alpha(tC, alphaEndo, alphaEpi);

        if (onAxis(C[cellI], axisTolerance))
        {
            axisCell[cellI] = true;
            ++nAxisCells;
        }
        else
        {
            f0[cellI] = fibre(C[cellI], tC, geom, alphaEndo, alphaEpi);
            check(C[cellI], tC, f0[cellI]);
        }
    }

    // Cells on the axis take the sign-aligned average of their neighbours
    if (nAxisCells)
    {
        const labelListList& cellCells = mesh.cellCells();

        forAll(axisCell, cellI)
        {
            if (!axisCell[cellI])
            {
                continue;
            }

            vector sum(vector::zero);
            vector reference(vector::zero);
            bool haveReference = false;

            forAll(cellCells[cellI], nbrI)
            {
                const label nbrCellI = cellCells[cellI][nbrI];

                if (!axisCell[nbrCellI])
                {
                    addSignAligned(sum, reference, haveReference, f0[nbrCellI]);
                }
            }

            if (mag(sum) < SMALL)
            {
                FatalErrorInFunction
                    << "Cannot set the fibre of cell " << cellI
                    << " on the axis from its neighbours" << exit(FatalError);
            }

            f0[cellI] = sum/mag(sum);
        }
    }

    // Internal faces
    const vectorField& Cf = Foam::primitiveField(mesh.Cf());
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();

    forAll(Cf, faceI)
    {
        if (onAxis(Cf[faceI], axisTolerance))
        {
            ++nAxisFaces;

            vector sum(vector::zero);
            vector reference(vector::zero);
            bool haveReference = false;
            addSignAligned(sum, reference, haveReference, f0[own[faceI]]);
            addSignAligned(sum, reference, haveReference, f0[nei[faceI]]);

            if (mag(sum) < SMALL)
            {
                FatalErrorInFunction
                    << "Cannot set the fibre of face " << faceI
                    << " on the axis from its owner and neighbour"
                    << exit(FatalError);
            }

            f0f[faceI] = sum/mag(sum);
        }
        else
        {
            const scalar tF = transmuralCoordinate
            (
                Cf[faceI],
                geom,
                bracketTolerance,
                nClamped
            );

            f0f[faceI] = fibre(Cf[faceI], tF, geom, alphaEndo, alphaEpi);
            check(Cf[faceI], tF, f0f[faceI]);
        }
    }

    // Boundary faces: t is exactly 0 on the endocardial patch and 1 on the
    // epicardial patch, whose face centres lie slightly inside the curved
    // surfaces they discretise
#ifdef OPENFOAM_NOT_EXTEND
    volScalarField::Boundary& tBf = t.boundaryFieldRef();
    volScalarField::Boundary& alphaBf = alphaRadians.boundaryFieldRef();
    volVectorField::Boundary& f0Bf = f0.boundaryFieldRef();
    surfaceVectorField::Boundary& f0fBf = f0f.boundaryFieldRef();
#else
    volScalarField::GeometricBoundaryField& tBf = t.boundaryField();
    volScalarField::GeometricBoundaryField& alphaBf =
        alphaRadians.boundaryField();
    volVectorField::GeometricBoundaryField& f0Bf = f0.boundaryField();
    surfaceVectorField::GeometricBoundaryField& f0fBf = f0f.boundaryField();
#endif

    forAll(mesh.boundary(), patchI)
    {
        const vectorField& patchCf = mesh.boundary()[patchI].Cf();
        const labelUList& faceCells = mesh.boundary()[patchI].faceCells();

        forAll(patchCf, faceI)
        {
            const vector& X = patchCf[faceI];

            // t is exactly 0 on the endocardial patch
            scalar tF = 0;
            if (patchI == epiPatchID)
            {
                tF = 1;
            }
            else if (patchI != endoPatchID)
            {
                tF = transmuralCoordinate(X, geom, bracketTolerance, nClamped);
            }

            vector f(vector::zero);
            if (onAxis(X, axisTolerance))
            {
                ++nAxisFaces;
                f = f0[faceCells[faceI]];
            }
            else
            {
                f = fibre(X, tF, geom, alphaEndo, alphaEpi);
                check(X, tF, f);
            }

            tBf[patchI][faceI] = tF;
            alphaBf[patchI][faceI] = alpha(tF, alphaEndo, alphaEpi);
            f0Bf[patchI][faceI] = f;
            f0fBf[patchI][faceI] = f;
        }
    }

    Info<< "    points clamped to a surface within "
        << "ellipsoidBracketTolerance: "
        << returnReduce(nClamped, sumOp<label>()) << nl
        << "    cells on the axis: " << returnReduce(nAxisCells, sumOp<label>())
        << ", faces on the axis: " << returnReduce(nAxisFaces, sumOp<label>())
        << nl
        << "    max ||f| - 1| = " << returnReduce(maxMagError, maxOp<scalar>())
        << nl
        << "    max |f . n| (normal to the ellipsoid) = "
        << returnReduce(maxNormalComponent, maxOp<scalar>()) << nl
        << "    max |recovered angle - alpha(t)| = "
        << radToDeg(returnReduce(maxAngleError, maxOp<scalar>()))
        << " degrees" << nl << endl;

    Info<< "Writing t, alphaRadians, f0 and f0f" << endl;
    t.write();
    alphaRadians.write();
    f0.write();
    f0f.write();
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace analyticLand2015
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
