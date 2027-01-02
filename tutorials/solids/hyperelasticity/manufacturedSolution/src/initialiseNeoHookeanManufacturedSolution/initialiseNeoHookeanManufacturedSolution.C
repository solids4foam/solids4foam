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
    initialiseNeoHookeanManufacturedSolution

Description
    Writes the exact neoHookean manufactured solution that the d2dt2 scheme
    of D needs before the start time, so that the scheme runs at its full
    order from the first time step instead of starting up from rest.

    For the Euler, backward and BDF schemes, the old-time fields D_0, D_0_0,
    ... hold the exact displacement one, two, ... time steps before the start
    time. OpenFOAM reads them back with the start-time field D as genuine
    old-time levels. The number of levels is

        Euler        1
        backward     3   (the backward ddt applied twice)
        BDF k        2k - 1

    which can be changed with the -nOldTimes option. On the first time step
    the scheme reads one level more than is written: OpenFOAM adds a copy of
    the oldest level when it reads them, which becomes a genuine level when
    the levels are shifted at the start of the step.

    For the NewmarkBeta scheme, NewmarkV(D) and NewmarkA(D) hold the exact
    velocity and acceleration at the start time, which the scheme reads as
    its initial conditions.

    The start-time field D itself is not written: it must already hold the
    exact solution, which is zero for the time functions of the case at
    t = 0 (a warning is printed otherwise). Nothing is written for the
    steadyState scheme.

    By default, the cell values are the exact values at the cell centres, as
    stored by the second-order discretisation and the point reconstructions.
    With the -cellAverage option, they are the exact cell averages, as stored
    by k-exact, integrated with a degree-6 cell quadrature. The boundary
    values are the exact values at the face centres.

Usage
    initialiseNeoHookeanManufacturedSolution [-cellAverage] [-nOldTimes N]

Author
    Ivan Batistic, University of Zagreb.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "neoHookeanManufacturedSolution.H"
#include "fvMeshQuadrature.H"
#include "compatibilityFunctions.H"
#include "calculatedFvPatchFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace
{

using namespace Foam;

// An exact quantity of the manufactured solution: displacement, velocity or
// acceleration, at a point and time
typedef vector (neoHookeanManufacturedSolution::*exactQuantity)
(
    const vector&,
    const scalar
) const;


// Number of old-time levels of D to write for the Euler, backward and BDF
// d2dt2 schemes
label schemeOldTimes(const word& scheme, ITstream& is)
{
    if (scheme == "Euler")
    {
        return 1;
    }
    else if (scheme == "backward")
    {
        return 3;
    }
    else if (scheme == "BDF")
    {
        const label order = readLabel(is);

        return 2*order - 1;
    }

    FatalErrorInFunction
        << "Unknown number of old-time levels for the d2dt2 scheme "
        << scheme << ". Set it with the -nOldTimes option"
        << exit(FatalError);

    return 0;
}


// Set a field to an exact quantity at time t: the cell averages, if a cell
// quadrature is given, or the cell-centre values, and the face-centre values
// on the patches. Constraint patches, e.g. symmetry planes, are evaluated
// from the cells
void setExactValues
(
    volVectorField& fld,
    const neoHookeanManufacturedSolution& mms,
    const exactQuantity quantity,
    const scalar t,
    const fvMeshQuadrature* quadPtr
)
{
    const fvMesh& mesh = fld.mesh();
    vectorField& cellValues = Foam::primitiveFieldRef(fld);

    if (quadPtr)
    {
        auto& quadPoints = compactListListCRef(quadPtr->cellQuadPoints());
        auto& quadWeights = compactListListCRef(quadPtr->cellQuadWeights());
        const scalarField& V = mesh.V();

        forAll(cellValues, cellI)
        {
            vector integral = vector::zero;

            forAll(quadPoints[cellI], qI)
            {
                integral +=
                    quadWeights[cellI][qI]
                   *(mms.*quantity)(quadPoints[cellI][qI], t);
            }

            cellValues[cellI] = integral/V[cellI];
        }
    }
    else
    {
        const vectorField& C = mesh.C();

        forAll(cellValues, cellI)
        {
            cellValues[cellI] = (mms.*quantity)(C[cellI], t);
        }
    }

    // Constraint patches are evaluated in two passes, as the coupled ones,
    // e.g. processor patches, exchange the cell values
    auto& bf = Foam::boundaryFieldRef(fld);

    forAll(bf, patchI)
    {
        if (polyPatch::constraintType(mesh.boundary()[patchI].type()))
        {
            bf[patchI].initEvaluate();
        }
    }

    forAll(bf, patchI)
    {
        if (polyPatch::constraintType(mesh.boundary()[patchI].type()))
        {
            bf[patchI].evaluate();
            continue;
        }

        const vectorField& Cf = mesh.C().boundaryField()[patchI];
        vectorField patchValues(Cf.size());

        forAll(Cf, faceI)
        {
            patchValues[faceI] = (mms.*quantity)(Cf[faceI], t);
        }

        bf[patchI] == patchValues;
    }
}


// Patch types of the Newmark state fields: calculated, except on constraint
// patches
wordList calculatedPatchTypes(const fvMesh& mesh)
{
    wordList patchTypes
    (
        mesh.boundary().size(),
        calculatedFvPatchVectorField::typeName
    );

    forAll(mesh.boundary(), patchI)
    {
        const word& patchType = mesh.boundary()[patchI].type();

        if (polyPatch::constraintType(patchType))
        {
            patchTypes[patchI] = patchType;
        }
    }

    return patchTypes;
}

} // End anonymous namespace


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addBoolOption
    (
        "cellAverage",
        "set the cell values to the exact cell averages (k-exact)"
    );

    argList::addOption
    (
        "nOldTimes",
        "N",
        "number of old-time levels of D to write for the Euler, backward and"
        " BDF schemes (default: from the d2dt2 scheme)"
    );

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

#ifdef OPENFOAM_COM
    const bool cellAverage = args.found("cellAverage");
    const bool setOldTimes = args.found("nOldTimes");
    const label nOldTimesOption =
        setOldTimes ? args.get<label>("nOldTimes") : 0;
#else
    const bool cellAverage = args.optionFound("cellAverage");
    const bool setOldTimes = args.optionFound("nOldTimes");
    const label nOldTimesOption =
        setOldTimes ? args.optionRead<label>("nOldTimes") : 0;
#endif

    ITstream& schemeStream = d2dt2SchemeCompat(mesh, "d2dt2(D)");
    const word scheme(schemeStream);

    if (scheme == "steadyState")
    {
        Info<< "The d2dt2 scheme of D is steadyState: nothing to write" << nl
            << nl << "End" << nl << endl;

        return 0;
    }

    const neoHookeanManufacturedSolution mms(mesh);

    const scalar startTime = runTime.value();
    const scalar deltaT = runTime.deltaTValue();

    // The start-time field D is not written: check that the exact solution
    // vanishes there
    {
        scalar maxStart = 0;
        forAll(mesh.C(), cellI)
        {
            const vector DStart =
                mms.displacement(mesh.C()[cellI], startTime);

            maxStart = max(maxStart, mag(DStart));
        }
        reduce(maxStart, maxOp<scalar>());

        if (maxStart > SMALL)
        {
            WarningInFunction
                << "The exact displacement is not zero at the start time "
                << startTime << " (max " << maxStart << "): the start-time "
                << "field D must hold the exact solution" << endl;
        }
    }

    // The fields are initial data of a high-order scheme, so they are written
    // with at least 15 digits
    if (IOstream::defaultPrecision() < 15)
    {
        IOstream::defaultPrecision(15);
    }

    // Cell quadrature for the cell averages: exact for polynomials of degree
    // 6, so its error is far below the discretisation errors of interest
    autoPtr<fvMeshQuadrature> quadPtr;
    if (cellAverage)
    {
        quadPtr.set(new fvMeshQuadrature(mesh, 6, 6));
    }
    const fvMeshQuadrature* quad = cellAverage ? &quadPtr() : nullptr;

    Info<< "d2dt2 scheme of D: " << scheme << "; writing "
        << (cellAverage ? "cell averages" : "cell-centre values") << nl
        << endl;

    if (scheme == "NewmarkBeta")
    {
        const wordList patchTypes(calculatedPatchTypes(mesh));

        const word names[2] = {"NewmarkV(D)", "NewmarkA(D)"};
        const exactQuantity quantities[2] =
        {
            &neoHookeanManufacturedSolution::velocity,
            &neoHookeanManufacturedSolution::acceleration
        };
        const dimensionSet dims[2] = {dimVelocity, dimAcceleration};

        for (label i = 0; i < 2; ++i)
        {
            volVectorField fld
            (
                IOobject
                (
                    names[i],
                    runTime.timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE,
                    false
                ),
                mesh,
                dimensionedVector("zero", dims[i], vector::zero),
                patchTypes
            );

            setExactValues(fld, mms, quantities[i], startTime, quad);

            Info<< "Writing " << names[i] << " (t = " << startTime << ")"
                << endl;
            fld.write();
        }
    }
    else
    {
        const label nOldTimes =
            setOldTimes
          ? nOldTimesOption
          : schemeOldTimes(scheme, schemeStream);

        // The start-time field, whose patch types the old-time fields take:
        // the high-order schemes reconstruct the old-time fields too
        Info<< "Reading D" << endl;
        const volVectorField D
        (
            IOobject
            (
                "D",
                runTime.timeName(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            ),
            mesh
        );

        word fieldName("D");

        for (label level = 1; level <= nOldTimes; ++level)
        {
            fieldName += "_0";

            const scalar t = startTime - level*deltaT;

            // Not registered: D may hold old-time fields of the same names,
            // read from an earlier run of this utility
            volVectorField D0
            (
                IOobject
                (
                    fieldName,
                    runTime.timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE,
                    false
                ),
                D
            );

            setExactValues
            (
                D0,
                mms,
                &neoHookeanManufacturedSolution::displacement,
                t,
                quad
            );

            Info<< "Writing " << fieldName << " (t = " << t << ")" << endl;
            D0.write();
        }
    }

    Info<< nl << "End" << nl << endl;

    return 0;
}


// ************************************************************************* //
