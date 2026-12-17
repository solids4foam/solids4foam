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
    setManufacturedPlateSolution

Description
    Sets the load of the manufacturedSolutionPlate tutorial and writes the
    exact fields. The manufactured deflection is

        w = w0 [a (x/L)^2 + b (x/L)^3 + (x/L)^4] cos(pi y/W),

    where a and b are chosen so that the bending moment and the Kirchhoff
    shear force vanish on the free edge x = L. The deflection and its slope
    vanish on the clamped edge x = 0, and the cosine makes y = 0 and y = W
    symmetry lines. The largest deflection is 0.05 m.

    The load p = D laplacian(laplacian(w)) is set as the internal field of
    the finite area field p, whose boundary conditions are kept as read, and
    the exact deflection and moment sum M = -D laplacian(w) are written as
    the finite area fields wExact and MExact for comparison. The plate
    lengths are taken from the mesh, and the thickness and the material from
    constant/solidProperties and constant/mechanicalProperties. Run it after
    makeFaMesh.

Usage
    setManufacturedPlateSolution

Author
    Ivan Batistic, FSB.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "faCFD.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    faMesh aMesh(mesh);

    // Plate lengths, thickness and material
    const boundBox bb(mesh.points(), false);
    const scalar L = bb.span().x();
    const scalar W = bb.span().y();

    const IOdictionary solidProperties
    (
        IOobject
        (
            "solidProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );
    const dimensionedScalar h
    (
        "plateThickness",
        dimLength,
        solidProperties.subDict("kirchhoffPlateCoeffs")
    );

    const IOdictionary mechanicalProperties
    (
        IOobject
        (
            "mechanicalProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );
    const PtrList<entry> laws(mechanicalProperties.lookup("mechanical"));
    const dimensionedScalar E("E", dimPressure, laws[0].dict());
    const dimensionedScalar nu("nu", dimless, laws[0].dict());

    const scalar D =
        E.value()*pow3(h.value())/(12.0*(1.0 - sqr(nu.value())));

    // Largest deflection of the manufactured solution
    const scalar w0 = 0.05;

    // f = a x^2 + b x^3 + c x^4 with c = 1/L^4, where a and b follow from
    //     f'' - nu k^2 f = 0 and f''' - (2 - nu) k^2 f' = 0 at x = L
    const scalar k = constant::mathematical::pi/W;
    const scalar k2 = sqr(k);
    scalar a = 0;
    scalar b = 0;
    scalar c = 1.0/pow4(L);
    {
        const scalar a11 = 2.0 - nu.value()*k2*sqr(L);
        const scalar a12 = 6.0*L - nu.value()*k2*pow3(L);
        const scalar r1 = -(12.0*sqr(L) - nu.value()*k2*pow4(L))*c;
        const scalar a21 = -(2.0 - nu.value())*k2*2.0*L;
        const scalar a22 = 6.0 - (2.0 - nu.value())*k2*3.0*sqr(L);
        const scalar r2 = -(24.0*L - (2.0 - nu.value())*k2*4.0*pow3(L))*c;
        const scalar det = a11*a22 - a12*a21;

        a = (r1*a22 - a12*r2)/det;
        b = (a11*r2 - a21*r1)/det;

        // Scale the polynomial to the largest deflection w0
        scalar fMax = 0;
        for (label i = 0; i <= 2000; ++i)
        {
            const scalar x = i*L/2000.0;
            fMax = max(fMax, mag(a*sqr(x) + b*pow3(x) + c*pow4(x)));
        }

        a *= w0/fMax;
        b *= w0/fMax;
        c *= w0/fMax;
    }

    Info<< "Reading p" << endl;
    areaScalarField p
    (
        IOobject
        (
            "p",
            runTime.timeName(),
            aMesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        ),
        aMesh
    );

    areaScalarField wExact
    (
        IOobject
        (
            "wExact",
            runTime.timeName(),
            aMesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        aMesh,
        dimensionedScalar("zero", dimLength, 0.0),
        "zeroGradient"
    );

    areaScalarField MExact
    (
        IOobject
        (
            "MExact",
            runTime.timeName(),
            aMesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        aMesh,
        dimensionedScalar("zero", dimPressure*dimArea, 0.0),
        "zeroGradient"
    );

    const vectorField& C = aMesh.areaCentres().primitiveField();

    scalarField& pI = p.primitiveFieldRef();
    scalarField& wI = wExact.primitiveFieldRef();
    scalarField& MI = MExact.primitiveFieldRef();

    forAll(C, faceI)
    {
        const scalar x = C[faceI].x() - bb.min().x();
        const scalar y = C[faceI].y() - bb.min().y();

        const scalar f = a*sqr(x) + b*pow3(x) + c*pow4(x);
        const scalar d2f = 2.0*a + 6.0*b*x + 12.0*c*sqr(x);
        const scalar d4f = 24.0*c;
        const scalar cosky = Foam::cos(k*y);

        wI[faceI] = f*cosky;
        MI[faceI] = -D*(d2f - k2*f)*cosky;
        pI[faceI] = D*(d4f - 2.0*k2*d2f + sqr(k2)*f)*cosky;
    }

    wExact.correctBoundaryConditions();
    MExact.correctBoundaryConditions();

    Info<< nl << "Writing p, wExact and MExact to " << runTime.timeName()
        << endl;
    p.write();
    wExact.write();
    MExact.write();

    Info<< nl << "End" << nl << endl;

    return 0;
}


// ************************************************************************* //
