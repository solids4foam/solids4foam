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
    Test-wallNormalViscousTerm

Description
    Checks the normal viscous term of the wall pressure conditions,
    wallNormalMomentum::faceViscousNormal, against its exact value for a
    divergence-free velocity field, on the patch "wall" of the case.

    The velocity is set at the cell centres and on every boundary face from
    a closed-form field: on a 2-D mesh u = (d psi/dy, -d psi/dx, 0) with
    psi = sin(k1 & x + 0.3) + sin(k2 & x + 1.1), otherwise u = curl(A) with
    A_i = sin(k_i & x + phi_i). All the wave vectors have the length K, so
    that laplacian(u) = -K^2 u. The viscosity is 1, or, with -variableMu,
    mu = 1 + 0.5 x - 0.3 y, for which the exact term is
    n & (mu*laplacian(u) + 2*symm(grad(u)) & grad(mu)). On an axisymmetric
    (wedge) mesh about the z axis the velocity is u_r = -r f'(z)/2,
    u_z = f(z) + r^2, with f = sin(2 z + 0.3).

    The error of the face evaluation is printed, with that of the
    cell-operator evaluation, the finite volume operators laplacian(mu, U)
    + div(mu*dev2(T(grad(U)))) in the cells next to the wall, and the
    errors of the wall pressure increment g/deltaCoeffs that each gives.

    The largest error on the faces next to a sharp edge of the wall, where
    the evaluation does not mix the faces of the two sides (see
    wallNormalMomentum.H), is also printed (cornerLinf: the faces with a
    point on an edge between faces more than 45 degrees apart).

    The gain of the evaluation is the largest magnitude of the term, times
    h^2, for a velocity that is zero on the wall and has components between
    -1 and 1 that vary from cell to cell: the term is linear in the velocity,
    so a gain that is not of order one shows fits with large coefficients of
    opposite signs.

    Usage: Test-wallNormalViscousTerm [-variableMu] [-parallel]
    prints one line, and writes the face centres, the term and the term for
    the varying velocity to faceTerms.dat (faceTerms.parallel.dat in
    parallel) in the case directory; see case/regressionTest.sh for the
    checks.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "wallNormalMomentum.H"
#include "compatibilityFunctions.H"
#include "meshObjectsDeleter.H"
#include "wedgePolyPatch.H"
#include "syncTools.H"
#include "OFstream.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// Length of the wave vectors
static const scalar waveK = 2.0;


// Wave vector of length waveK at the given angles
static vector waveVector(const scalar theta, const scalar phi)
{
    return
        waveK
       *vector
        (
            Foam::cos(theta)*Foam::cos(phi),
            Foam::sin(theta)*Foam::cos(phi),
            Foam::sin(phi)
        );
}


// The exact velocity (twoD: stream function form) and its gradient,
// gradU_ij = d u_j/d x_i
static void exactVelocity
(
    const vector& x,
    const bool twoD,
    vector& U,
    tensor& gradU
)
{
    U = vector::zero;
    gradU = tensor::zero;

    if (twoD)
    {
        const vector k[2] = {waveVector(0.4, 0), waveVector(2.0, 0)};
        const scalar phase[2] = {0.3, 1.1};

        for (label i = 0; i < 2; ++i)
        {
            const scalar c = Foam::cos((k[i] & x) + phase[i]);
            const scalar s = Foam::sin((k[i] & x) + phase[i]);

            U += c*vector(k[i].y(), -k[i].x(), 0);
            gradU += -s*(k[i]*vector(k[i].y(), -k[i].x(), 0));
        }
    }
    else
    {
        const vector k[3] =
        {
            waveVector(0.4, 0.3), waveVector(2.0, -0.5), waveVector(-1.2, 0.9)
        };
        const scalar phase[3] = {0.3, 1.1, -0.7};

        // u = curl(A), A_i = sin(k_i & x + phi_i): the contribution of A_i
        // is c_i k_i x e_i
        for (label i = 0; i < 3; ++i)
        {
            const scalar c = Foam::cos((k[i] & x) + phase[i]);
            const scalar s = Foam::sin((k[i] & x) + phase[i]);

            vector ei(vector::zero);
            ei.component(i) = 1;

            const vector kxe(k[i] ^ ei);

            U += c*kxe;
            gradU += -s*(k[i]*kxe);
        }
    }
}


// The exact axisymmetric velocity about the z axis, u_r = -r df/2,
// u_z = f(z) + r^2 with f = sin(2 z + 0.3), and its vector Laplacian,
// (-r d3f/2) e_r + (d2f + 4) e_z, where dnf is the n-th derivative of f
static void axisymmetricVelocity
(
    const vector& x,
    vector& U,
    vector& laplacianU
)
{
    const scalar k = 2.0;
    const scalar r = Foam::sqrt(sqr(x.x()) + sqr(x.y()));
    const vector er(x.x()/r, x.y()/r, 0);
    const vector ez(0, 0, 1);
    const scalar f = Foam::sin(k*x.z() + 0.3);
    const scalar df = k*Foam::cos(k*x.z() + 0.3);
    const scalar d2f = -sqr(k)*f;
    const scalar d3f = -sqr(k)*df;

    U = -0.5*r*df*er + (f + sqr(r))*ez;
    laplacianU = -0.5*r*d3f*er + (d2f + 4)*ez;
}


int main(int argc, char *argv[])
{
    argList::validOptions.insert("variableMu", "");

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    // Declared after the mesh, so that it runs before the mesh is deleted
    const meshObjectsDeleter deleteMeshObjects(&mesh);

    const bool variableMu = args.optionFound("variableMu");
    const bool twoD = (mesh.nSolutionD() == 2);

    // An axisymmetric (wedge) mesh about the z axis takes the axisymmetric
    // field
    bool axisymmetric = false;
    forAll(mesh.boundaryMesh(), pI)
    {
        if (isA<wedgePolyPatch>(mesh.boundaryMesh()[pI]))
        {
            axisymmetric = true;
        }
    }

    if (axisymmetric && variableMu)
    {
        FatalErrorIn(args.executable())
            << "-variableMu is not implemented on wedge meshes"
            << exit(FatalError);
    }

    const label patchI = mesh.boundaryMesh().findPatchID("wall");

    if (patchI < 0)
    {
        FatalErrorIn(args.executable())
            << "No patch wall" << exit(FatalError);
    }

    volVectorField U
    (
        IOobject
        (
            "U",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        ),
        mesh
    );

    volScalarField mu
    (
        IOobject
        (
            "mu",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("mu", dimensionSet(0, 2, -1, 0, 0, 0, 0), 1.0)
    );

    // Set the exact fields
    {
        const vectorField& C = mesh.C();
        vectorField& UI = U;
        scalarField& muI = mu;

        forAll(C, cellI)
        {
            tensor gradUExact;
            if (axisymmetric)
            {
                vector laplacianU;
                axisymmetricVelocity(C[cellI], UI[cellI], laplacianU);
            }
            else
            {
                exactVelocity(C[cellI], twoD, UI[cellI], gradUExact);
            }

            if (variableMu)
            {
                muI[cellI] = 1.0 + 0.5*C[cellI].x() - 0.3*C[cellI].y();
            }
        }

        forAll(mesh.boundary(), pI)
        {
            const vectorField& Cf = mesh.boundary()[pI].Cf();
            vectorField Ub(Cf.size(), vector::zero);
            scalarField mub(Cf.size(), 1.0);

            forAll(Cf, faceI)
            {
                tensor gradUExact;
                if (axisymmetric)
                {
                    vector laplacianU;
                    axisymmetricVelocity(Cf[faceI], Ub[faceI], laplacianU);
                }
                else
                {
                    exactVelocity(Cf[faceI], twoD, Ub[faceI], gradUExact);
                }

                if (variableMu)
                {
                    mub[faceI] = 1.0 + 0.5*Cf[faceI].x() - 0.3*Cf[faceI].y();
                }
            }

            boundaryFieldRef(U)[pI] == Ub;
            boundaryFieldRef(mu)[pI] == mub;
        }

        U.correctBoundaryConditions();
        mu.correctBoundaryConditions();
    }

    const volTensorField gradU(fvc::grad(U));

    // Face evaluation
    const scalarField gNew
    (
        wallNormalMomentum::faceViscousNormal(mesh.boundary()[patchI], U, mu)
    );

    // Cell-operator evaluation: the finite volume operators in the wall
    // cells
    const volTensorField muDevGradUT(mu*dev2(gradU.T()));
    const surfaceVectorField muDevGradUTf
    (
        mesh.Sf() & linearInterpolate(muDevGradUT)
    );
    const volVectorField viscousOld
    (
        fvc::laplacian(mu, U) + fvc::div(muDevGradUTf)
    );

    const fvPatch& patch = mesh.boundary()[patchI];
    const vectorField n(patch.nf());
    const vectorField viscousOldP
    (
        viscousOld.boundaryField()[patchI].patchInternalField()
    );
    const scalarField gOld(n & viscousOldP);

    // Exact term at the face centres
    const vectorField& Cf = patch.Cf();
    scalarField gExact(patch.size(), 0.0);
    forAll(Cf, faceI)
    {
        vector Uf;
        tensor gradUf(tensor::zero);
        vector laplacianU;

        if (axisymmetric)
        {
            axisymmetricVelocity(Cf[faceI], Uf, laplacianU);
        }
        else
        {
            exactVelocity(Cf[faceI], twoD, Uf, gradUf);
            laplacianU = -sqr(waveK)*Uf;
        }

        if (variableMu)
        {
            const scalar muf = 1.0 + 0.5*Cf[faceI].x() - 0.3*Cf[faceI].y();
            const vector gradMu(0.5, -0.3, 0);

            gExact[faceI] =
                n[faceI]
              & (muf*laplacianU + 2.0*(symm(gradUf) & gradMu));
        }
        else
        {
            gExact[faceI] = n[faceI] & laplacianU;
        }
    }

    // Errors, area weighted
    const scalarField& magSf = patch.magSf();
    const scalar area = gSum(magSf);
    const scalarField deltaInv(1.0/patch.deltaCoeffs());
    const scalarField errNew(gNew - gExact);
    const scalarField errOld(gOld - gExact);
    const scalarField errNewP(errNew*deltaInv);
    const scalarField errOldP(errOld*deltaInv);
    const label nFaces = returnReduce(patch.size(), sumOp<label>());

    // Mesh size: the mean distance of the wall-cell centres from the wall
    const scalar h = gSum(magSf*deltaInv)/area;

    // Faces with a point on a sharp edge of the wall, and the largest error
    // there. As in wallNormalMomentum, a point is on a sharp edge if the
    // normal of one of its faces is more than 22.5 degrees from the mean
    // normal of its faces, which is summed across processors, so that a
    // corner whose sides are on different processors is found
    scalar cornerLinf = 0;
    {
        const polyPatch& pp = patch.patch();
        const labelListList& pointFaces = pp.pointFaces();
        const vectorField nf(pp.faceNormals());
        List<vector> sumN(pp.nPoints(), vector::zero);

        forAll(pointFaces, pointI)
        {
            const labelList& pFaces = pointFaces[pointI];

            forAll(pFaces, i)
            {
                sumN[pointI] += nf[pFaces[i]];
            }
        }

#ifdef OPENFOAM_NOT_EXTEND
        syncTools::syncPointList
        (
            mesh, pp.meshPoints(), sumN, plusEqOp<vector>(), vector::zero
        );
#else
        syncTools::syncPointList
        (
            mesh, pp.meshPoints(), sumN, plusEqOp<vector>(), vector::zero,
            false
        );
#endif

        const scalar cosHalfAngle = Foam::cos(0.5*Foam::acos(0.7));
        List<scalar> sharp(pp.nPoints(), 0.0);

        forAll(pointFaces, pointI)
        {
            const vector nMean(sumN[pointI]/max(mag(sumN[pointI]), VSMALL));
            const labelList& pFaces = pointFaces[pointI];

            forAll(pFaces, i)
            {
                if ((nf[pFaces[i]] & nMean) < cosHalfAngle)
                {
                    sharp[pointI] = 1;
                }
            }
        }

#ifdef OPENFOAM_NOT_EXTEND
        syncTools::syncPointList
        (
            mesh, pp.meshPoints(), sharp, maxEqOp<scalar>(), scalar(0)
        );
#else
        syncTools::syncPointList
        (
            mesh, pp.meshPoints(), sharp, maxEqOp<scalar>(), scalar(0), false
        );
#endif

        const faceList& faces = pp.localFaces();
        forAll(faces, faceI)
        {
            forAll(faces[faceI], fp)
            {
                if (sharp[faces[faceI][fp]] > 0.5)
                {
                    cornerLinf = max(cornerLinf, mag(errNew[faceI]));
                }
            }
        }

        reduce(cornerLinf, maxOp<scalar>());
    }

    // Gain: the term for a cell-to-cell varying velocity, with zero velocity
    // on the boundary and a unit viscosity
    scalar gain = 0;
    scalarField gRough;
    {
        volVectorField roughU("roughU", 0.0*U);
        vectorField& roughUI = roughU;
        const vectorField& C = mesh.C();

        forAll(roughUI, cellI)
        {
            const vector x(C[cellI]/h);

            roughUI[cellI] =
                vector
                (
                    Foam::sin(2.1*x.x() + 2.7*x.y() + 1.9*x.z()),
                    Foam::sin(1.8*x.x() - 2.3*x.y() + 2.9*x.z() + 1),
                    Foam::sin(2.6*x.x() + 1.7*x.y() - 2.2*x.z() + 2)
                );
        }

        const volScalarField unitMu("unitMu", mu/mu);
        gRough = wallNormalMomentum::faceViscousNormal(patch, roughU, unitMu);

        gain = gMax(mag(gRough))*sqr(h);
    }

    // The face centres and the two terms on the faces of all processors
    {
        List<vectorField> allCf(Pstream::nProcs());
        List<scalarField> allNew(Pstream::nProcs());
        List<scalarField> allRough(Pstream::nProcs());
        allCf[Pstream::myProcNo()] = Cf;
        allNew[Pstream::myProcNo()] = gNew;
        allRough[Pstream::myProcNo()] = gRough;
        Pstream::gatherList(allCf);
        Pstream::gatherList(allNew);
        Pstream::gatherList(allRough);

        if (Pstream::master())
        {
            OFstream os
            (
                args.rootPath()/args.globalCaseName()
               /(
                    Pstream::parRun()
                  ? "faceTerms.parallel.dat"
                  : "faceTerms.dat"
                )
            );
            os.precision(16);

            forAll(allCf, procI)
            {
                forAll(allCf[procI], faceI)
                {
                    const vector& c = allCf[procI][faceI];

                    os  << c.x() << ' ' << c.y() << ' ' << c.z() << ' '
                        << allNew[procI][faceI] << ' '
                        << allRough[procI][faceI] << nl;
                }
            }
        }
    }

    Info<< "wallNormalViscousTerm"
        << " nFaces " << nFaces
        << " h " << h
        << " newL1 " << gSum(magSf*mag(errNew))/area
        << " newL2 " << Foam::sqrt(gSum(magSf*sqr(errNew))/area)
        << " newLinf " << gMax(mag(errNew))
        << " oldL1 " << gSum(magSf*mag(errOld))/area
        << " oldL2 " << Foam::sqrt(gSum(magSf*sqr(errOld))/area)
        << " oldLinf " << gMax(mag(errOld))
        << " newPL2 " << Foam::sqrt(gSum(magSf*sqr(errNewP))/area)
        << " oldPL2 " << Foam::sqrt(gSum(magSf*sqr(errOldP))/area)
        << " oldRatio " << gSum(magSf*gOld*gExact)/gSum(magSf*sqr(gExact))
        << " newRatio " << gSum(magSf*gNew*gExact)/gSum(magSf*sqr(gExact))
        << " cornerLinf " << cornerLinf
        << " gain " << gain
        << endl;

    Info<< "End" << endl;

    return 0;
}


// ************************************************************************* //
