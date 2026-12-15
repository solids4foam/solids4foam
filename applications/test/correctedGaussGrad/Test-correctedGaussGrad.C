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
    Test-correctedGaussGrad

Description
    Checks that the converged correctedGauss gradient is exact for linear
    fields on a skewed mesh with non-planar faces.

    The interior points of the case's mesh (a unit box) are moved by a
    pseudo-random amount of up to a quarter of the cell size, a function of
    the point position only, so that serial and decomposed runs see the same
    mesh. On a 2-D (one cell thick, empty) mesh the points move in x and y
    only. The linear fields

        D = b + x & G (vector),   q = c + a & x (scalar),

    are set in the cells and on the boundary, whose patches all take the
    condition given by -bc:

      - fixedValue: the exact value;
      - fixedGradient: the exact normal gradient;
      - mixed: valueFraction 0.3, the exact value and normal gradient;
      - directionMixed (vector only): valueFraction n n, as a symmetry or
        normal-displacement condition, the exact value and normal gradient.

    The gradient of each field is then computed with the scheme selected in
    system/fvSchemes for its name, and its largest error, relative to the
    largest exact gradient, is printed as

        <bc> <name>: error <e> calls <n>

    for:

      - grad(D): correctedGauss 1 0.5 with the default lagged start, called
        as a segregated solid model does, gradD = fvc::grad(D), until the
        relative change of a call is below 1e-15 (at most 5000 calls);
      - grad(Dg): correctedGauss started from Gauss on every call, iterated
        to a tolerance in one call;
      - grad(Dl): the same, wrapped by cellLimited with coefficient 0 (no
        limiting), which must leave the coefficient for the wrapper;
      - grad(q): the scalar field, as grad(Dg);
      - grad(Dlin): Gauss linear, whose error must be large, to show that
        the mesh is skewed enough for the check to mean something.

    Usage: Test-correctedGaussGrad -bc <type>

Author
    Philip Cardiff, UCD.

\*---------------------------------------------------------------------------*/

#ifdef OPENFOAM_NOT_EXTEND
    #include "fvCFD.H"
    #include "fixedGradientFvPatchFields.H"
    #include "mixedFvPatchFields.H"
    #include "directionMixedFvPatchFields.H"
#else
    #include "IOstreams.H"
#endif

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef OPENFOAM_NOT_EXTEND

namespace
{

// A pseudo-random number in [-1, 1) from a point position, the same on
// every processor that holds the point
Foam::scalar hash(const Foam::vector& p, const Foam::scalar seed)
{
    const Foam::scalar s =
        Foam::sin(12.9898*p.x() + 78.233*p.y() + 37.719*p.z() + seed)
       *43758.5453;
    return 2*(s - std::floor(s)) - 1;
}


// Set the field to v0 + (x & G) in the cells and on the boundary
template<class Type>
void setLinearField
(
    Foam::GeometricField<Type, Foam::fvPatchField, Foam::volMesh>& f,
    const Type& v0,
    const typename Foam::outerProduct<Foam::vector, Type>::type& G,
    const Foam::word& bc
)
{
    using namespace Foam;

    const fvMesh& mesh = f.mesh();
    const vectorField& C = mesh.C().primitiveField();
    forAll(C, celli)
    {
        f.primitiveFieldRef()[celli] = v0 + (C[celli] & G);
    }

    forAll(f.boundaryField(), patchi)
    {
        fvPatchField<Type>& pf = f.boundaryFieldRef()[patchi];
        const fvPatch& p = pf.patch();
        if (p.coupled() || p.size() == 0)
        {
            continue;
        }

        const vectorField Cf(p.Cf());
        const vectorField n(p.nf());
        Field<Type> value(Cf.size());
        Field<Type> snGrad(Cf.size());
        forAll(Cf, i)
        {
            value[i] = v0 + (Cf[i] & G);
            snGrad[i] = n[i] & G;
        }

        if (bc == "fixedValue")
        {
            pf == value;
        }
        else if (bc == "fixedGradient")
        {
            refCast<fixedGradientFvPatchField<Type>>(pf).gradient() = snGrad;
        }
        else if (bc == "mixed")
        {
            mixedFvPatchField<Type>& mpf =
                refCast<mixedFvPatchField<Type>>(pf);
            mpf.refValue() = value;
            mpf.refGrad() = snGrad;
            mpf.valueFraction() = 0.3;
        }
        else if (bc == "directionMixed")
        {
            directionMixedFvPatchField<Type>& dpf =
                refCast<directionMixedFvPatchField<Type>>(pf);
            dpf.refValue() = value;
            dpf.refGrad() = snGrad;
            dpf.valueFraction() = sqr(n);
        }
    }

    f.correctBoundaryConditions();
}


// The field of the given patch condition, with the constraint patches
// (processor, empty) keeping their own
template<class Type>
Foam::tmp<Foam::GeometricField<Type, Foam::fvPatchField, Foam::volMesh>>
newField
(
    const Foam::fvMesh& mesh,
    const Foam::word& name,
    const Foam::word& bc
)
{
    using namespace Foam;

    wordList types(mesh.boundary().size(), bc);
    forAll(mesh.boundary(), patchi)
    {
        const word& patchType = mesh.boundary()[patchi].type();
        if (polyPatch::constraintType(patchType))
        {
            types[patchi] = patchType;
        }
    }

    return tmp<GeometricField<Type, fvPatchField, volMesh>>
    (
        new GeometricField<Type, fvPatchField, volMesh>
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
            dimensioned<Type>("zero", dimless, pTraits<Type>::zero),
            types
        )
    );
}


// Largest error of a gradient, relative to the largest exact gradient
template<class GradType>
Foam::scalar relativeError(const Foam::Field<GradType>& g, const GradType& G)
{
    return Foam::gMax(Foam::mag(g - G)())/Foam::mag(G);
}

} // End anonymous namespace

#endif


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
#ifdef OPENFOAM_NOT_EXTEND

    argList::addOption
    (
        "bc",
        "word",
        "fixedValue, fixedGradient, mixed or directionMixed"
    );

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

#ifdef OPENFOAM_COM
    const word bc(args.getOrDefault<word>("bc", "fixedValue"));
#else
    const word bc(args.optionLookupOrDefault<word>("bc", "fixedValue"));
#endif
    if
    (
        bc != "fixedValue" && bc != "fixedGradient" && bc != "mixed"
     && bc != "directionMixed"
    )
    {
        FatalErrorInFunction
            << "Unknown -bc " << bc << exit(FatalError);
    }

    // Move the interior points by up to a quarter of the cell size, in the
    // directions of the geometry only. The 2-D case is one cell thick in z
    const boundBox& bb = mesh.bounds();
    // A copy: moving the points clears the mesh's own
    const Vector<label> geomD(mesh.geometricD());
    const bool twoD = mesh.nGeometricD() == 2;
    const scalar minV = gMin(mesh.V().field());
    scalar h = Foam::cbrt(minV);
    if (twoD)
    {
        h = Foam::sqrt(minV/(bb.max().z() - bb.min().z()));
    }
    const scalar amplitude = 0.25*h;
    const scalar tol = 1e-9*bb.mag();

    pointField newPoints(mesh.points());
    forAll(newPoints, pointi)
    {
        const point& p = newPoints[pointi];
        bool onBoundary = false;
        for (direction cmpt = 0; cmpt < vector::nComponents; ++cmpt)
        {
            if
            (
                geomD[cmpt] == 1
             && (
                    mag(p[cmpt] - bb.min()[cmpt]) < tol
                 || mag(p[cmpt] - bb.max()[cmpt]) < tol
                )
            )
            {
                onBoundary = true;
            }
        }
        if (onBoundary)
        {
            continue;
        }

        // In 2-D the front and back copies of a point must move together
        point key(p);
        if (twoD)
        {
            key.z() = 0;
        }

        vector disp(Zero);
        for (direction cmpt = 0; cmpt < vector::nComponents; ++cmpt)
        {
            if (geomD[cmpt] == 1)
            {
                disp[cmpt] = amplitude*hash(key, cmpt);
            }
        }
        newPoints[pointi] += disp;
    }
    mesh.movePoints(newPoints);

    // The exact fields; no variation in an empty direction
    const vector b(0.1, -0.2, 0.3);
    tensor G(1, 2, -0.5, -1.5, 0.7, 0.4, 0.3, -0.8, 1.2);
    const scalar c = 0.4;
    vector a(1.1, -0.6, 0.9);
    for (direction cmpt = 0; cmpt < vector::nComponents; ++cmpt)
    {
        if (geomD[cmpt] != 1)
        {
            a[cmpt] = 0;
            for (direction j = 0; j < vector::nComponents; ++j)
            {
                G(cmpt, j) = 0;
            }
        }
    }

    const wordList names({"D", "Dg", "Dl", "Dlin"});
    PtrList<volVectorField> D(names.size());
    forAll(names, i)
    {
        D.set(i, newField<vector>(mesh, names[i], bc));
        setLinearField(D[i], b, G, bc);
    }

    // The lagged start: called as a segregated solid model calls it
    volTensorField gradD
    (
        IOobject
        (
            "grad(D)",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedTensor("zero", dimless/dimLength, Zero)
    );

    label calls = 0;
    scalar change = GREAT;
    while (calls < 5000 && change > 1e-15)
    {
        const tensorField gOld(gradD.primitiveField());
        gradD = fvc::grad(D[0]);
        ++calls;
        change =
            gMax(mag(gradD.primitiveField() - gOld)())
           /max(gMax(mag(gradD.primitiveField())()), VSMALL);
    }

    Info<< bc << " grad(D): error "
        << relativeError(gradD.primitiveField(), G)
        << " calls " << calls << endl;

    for (label i = 1; i < names.size(); ++i)
    {
        const volTensorField g(fvc::grad(D[i]));
        Info<< bc << " grad(" << names[i] << "): error "
            << relativeError(g.primitiveField(), G) << " calls 1" << endl;
    }

    if (bc != "directionMixed")
    {
        tmp<volScalarField> tq(newField<scalar>(mesh, "q", bc));
        volScalarField& q = tq.ref();
        setLinearField(q, c, a, bc);
        const volVectorField g(fvc::grad(q));
        Info<< bc << " grad(q): error "
            << relativeError(g.primitiveField(), a) << " calls 1" << endl;
    }

    Info<< "End" << endl;

#else

    Info<< "Test-correctedGaussGrad: correctedGauss is not built for"
        << " foam-extend" << endl;

#endif

    return 0;
}


// ************************************************************************* //
