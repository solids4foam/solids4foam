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
    Test-leastSquaresS4fGrad

Description
    Tests scalar-field gradients against analytical fields on the case mesh.

    Note: Underlying fields are not symmetric, i.e. this means that this
          utility can't be used with cases with symmetry boundary conditions.

    With -moveMesh, the points are moved after each gradient has been
    calculated once, and the gradient is then calculated and compared on the
    moved mesh. This tests the update of the stored least-squares vectors.

    The first two rows are gradients of the same linear field with different
    useBoundaryFaceValues lists: the face values of all patches enter the
    stencil of phi_linear_faceValues, and those of no patch the stencil of
    phi_linear_noFaceValues. Both are exact only if each field has its own
    least-squares vectors.

    With -removeCells, a few cells are removed after these two gradients have
    been calculated once, and all gradients are then calculated on the new
    mesh. This tests the vectors after a change of the mesh topology.

Author
    Ivan Batistic, UCD
    Philip Cardiff, UCD.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "boolIOList.H"
#include "emptyFvPatch.H"
#include "emptyFvPatchFields.H"
#include "fixedDisplacementFvPatchVectorField.H"
#include "fixedValueFvPatchFields.H"
#include "IOmanip.H"
#include "mapPolyMesh.H"
#include "meshObjectsDeleter.H"
#include "processorFvPatch.H"
#include "removeCells.H"
#ifdef OPENFOAM_NOT_EXTEND
    #include "polyTopoChange.H"
#else
    #include "directTopoChange.H"
#endif
#include "compatibilityFunctions.H"

#include <string>

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

struct scalarGradTest
{
    word name;
    scalar (*value)(const vector&);
    vector (*grad)(const vector&);
};


struct errorStats
{
    scalar L2;
    scalar LInf;
    scalar boundaryL2;
    scalar boundaryLInf;
    label nBoundaryCells;
};


scalar mathematicalPi()
{
#ifdef OPENFOAM_NOT_EXTEND
    return constant::mathematical::pi;
#else
    return mathematicalConstant::pi;
#endif
}


bool optionFound(const argList& args, const word& opt)
{
#ifdef OPENFOAM_COM
    return args.found(opt);
#else
    return args.optionFound(opt);
#endif
}


string paddingString(const label width)
{
    return string
    (
        std::string
        (
            static_cast<std::string::size_type>(max(width, label(0))),
            ' '
        )
    );
}


scalar phiXValue(const vector& x)
{
    return x.x();
}


vector phiXGrad(const vector&)
{
    return vector(1.0, 0.0, 0.0);
}


scalar phiLinearValue(const vector& x)
{
    return 1.0 + x.x() + 2.0*x.y() - 0.5*x.z();
}


vector phiLinearGrad(const vector&)
{
    return vector(1.0, 2.0, -0.5);
}


scalar phiQuadraticValue(const vector& x)
{
    return sqr(x.x()) + 0.5*sqr(x.y()) + 0.25*sqr(x.z());
}


vector phiQuadraticGrad(const vector& x)
{
    return vector(2.0*x.x(), x.y(), 0.5*x.z());
}


scalar phiQuadraticCrossValue(const vector& x)
{
    return x.x()*x.y() + 0.25*x.y()*x.z();
}


vector phiQuadraticCrossGrad(const vector& x)
{
    return vector(x.y(), x.x() + 0.25*x.z(), 0.25*x.y());
}


scalar phiTrigonometricValue(const vector& x)
{
    const scalar pi(mathematicalPi());

    return
        Foam::sin(2.0*pi*x.x())*Foam::cos(3.0*pi*x.y())
      + 0.25*Foam::sin(pi*(x.x() + x.y() + x.z()))
      + 0.1*x.x()*x.y()*x.z();
}


vector phiTrigonometricGrad(const vector& x)
{
    const scalar pi(mathematicalPi());

    const scalar common =
        0.25*pi*Foam::cos(pi*(x.x() + x.y() + x.z()));

    return vector
    (
        2.0*pi*Foam::cos(2.0*pi*x.x())*Foam::cos(3.0*pi*x.y())
      + common
      + 0.1*x.y()*x.z(),
       -3.0*pi*Foam::sin(2.0*pi*x.x())*Foam::sin(3.0*pi*x.y())
      + common
      + 0.1*x.x()*x.z(),
        common
      + 0.1*x.x()*x.y()
    );
}


vector activeGradient
(
    const vector& grad,
    const Vector<label>& geometricD
)
{
    vector activeGrad(grad);

    for (direction cmpt=0; cmpt<vector::nComponents; cmpt++)
    {
        if (geometricD[cmpt] <= 0)
        {
            activeGrad[cmpt] = 0.0;
        }
    }

    return activeGrad;
}


boolList boundaryOwnerCells(const fvMesh& mesh)
{
    boolList isBoundaryCell(mesh.nCells(), false);

    forAll(mesh.boundary(), patchI)
    {
        const fvPatch& patch = mesh.boundary()[patchI];

        if
        (
            isA<emptyFvPatch>(patch)
         || isA<processorFvPatch>(patch)
        )
        {
            continue;
        }

        const labelUList& faceCells = patch.faceCells();
        forAll(faceCells, faceI)
        {
            isBoundaryCell[faceCells[faceI]] = true;
        }
    }

    return isBoundaryCell;
}


volScalarField makeField
(
    const scalarGradTest& test,
    const fvMesh& mesh,
    const Time& runTime
)
{
    wordList patchTypes
    (
        mesh.boundary().size(),
        fixedValueFvPatchScalarField::typeName
    );

    forAll(mesh.boundary(), patchI)
    {
        const fvPatch& patch = mesh.boundary()[patchI];

        if (patch.coupled())
        {
            patchTypes[patchI] = patch.type();
        }
        else if (isA<emptyFvPatch>(patch))
        {
            patchTypes[patchI] = emptyFvPatchScalarField::typeName;
        }
    }

    volScalarField field
    (
        IOobject
        (
            test.name,
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless, 0.0),
        patchTypes
    );

    scalarField& fieldI = primitiveFieldRef(field);
    const volVectorField& C = mesh.C();

    forAll(fieldI, cellI)
    {
        fieldI[cellI] = test.value(C[cellI]);
    }

    forAll(field.boundaryField(), patchI)
    {
        fvPatchScalarField& patchField = boundaryFieldRef(field)[patchI];

        if
        (
            patchField.coupled()
         || isA<emptyFvPatchScalarField>(patchField)
        )
        {
            continue;
        }

        scalarField values(patchField.size(), 0.0);
        const vectorField& Cf = patchField.patch().Cf();

        forAll(values, faceI)
        {
            values[faceI] = test.value(Cf[faceI]);
        }

        patchField == values;
    }

    field.correctBoundaryConditions();

    return field;
}


volVectorField makeExactGradField
(
    const scalarGradTest& test,
    const fvMesh& mesh,
    const Time& runTime
)
{
    volVectorField exactGrad
    (
        IOobject
        (
            "gradExact_" + test.name,
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedVector("zero", dimless/dimLength, vector::zero)
    );

    vectorField& exactGradI = primitiveFieldRef(exactGrad);
    const volVectorField& C = mesh.C();
    const Vector<label> geometricD(mesh.geometricD());

    forAll(exactGradI, cellI)
    {
        exactGradI[cellI] = activeGradient(test.grad(C[cellI]), geometricD);
    }

    forAll(exactGrad.boundaryField(), patchI)
    {
        fvPatchVectorField& patchField =
            boundaryFieldRef(exactGrad)[patchI];

        if
        (
            patchField.coupled()
         || isA<emptyFvPatchVectorField>(patchField)
        )
        {
            continue;
        }

        vectorField values(patchField.size(), vector::zero);
        const vectorField& Cf = patchField.patch().Cf();

        forAll(values, faceI)
        {
            values[faceI] =
                activeGradient(test.grad(Cf[faceI]), geometricD);
        }

        patchField == values;
    }

    return exactGrad;
}


boolIOList makeUseBoundaryFaceValues
(
    const volScalarField& field,
    const Time& runTime,
    const volVectorField& D
)
{
    const fvMesh& mesh = field.mesh();
    boolList useBoundaryFaceValuesList(mesh.boundary().size(), false);

    forAll(mesh.boundary(), patchI)
    {
        if
        (
            isA<fixedDisplacementFvPatchVectorField>
            (
                D.boundaryField()[patchI]
            )
        )
        {
            useBoundaryFaceValuesList[patchI] = true;
        }
    }

    return boolIOList
    (
        IOobject
        (
            "useBoundaryFaceValues_" + field.name(),
            runTime.constant(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        useBoundaryFaceValuesList
    );
}


errorStats calcErrorStats
(
    const volScalarField& error,
    const boolList& isBoundaryCell
)
{
    scalar LInf = 0.0;
    scalar sumSqrError = 0.0;
    label nCells = 0;

    scalar boundaryLInf = 0.0;
    scalar boundarySumSqrError = 0.0;
    label nBoundaryCells = 0;

#ifdef OPENFOAM_NOT_EXTEND
    const scalarField& errorI = error.primitiveField();
#else
    const scalarField& errorI = error.internalField();
#endif

    forAll(errorI, cellI)
    {
        const scalar e = errorI[cellI];

        LInf = max(LInf, mag(e));
        sumSqrError += magSqr(e);
        nCells++;

        if (isBoundaryCell[cellI])
        {
            boundaryLInf = max(boundaryLInf, mag(e));
            boundarySumSqrError += magSqr(e);
            nBoundaryCells++;
        }
    }

    reduce(LInf, maxOp<scalar>());
    reduce(sumSqrError, sumOp<scalar>());
    reduce(nCells, sumOp<label>());

    reduce(boundaryLInf, maxOp<scalar>());
    reduce(boundarySumSqrError, sumOp<scalar>());
    reduce(nBoundaryCells, sumOp<label>());

    errorStats stats;
    stats.L2 =
        Foam::sqrt(sumSqrError/max(scalar(nCells), VSMALL));
    stats.LInf = LInf;
    stats.boundaryL2 =
        Foam::sqrt
        (
            boundarySumSqrError/max(scalar(nBoundaryCells), VSMALL)
        );
    stats.boundaryLInf = boundaryLInf;
    stats.nBoundaryCells = nBoundaryCells;

    return stats;
}


// Move the points by a smooth displacement in x, of 2% of the size of the mesh
void movePoints(fvMesh& mesh)
{
    const scalar pi(mathematicalPi());
    const scalar L = mesh.bounds().mag();

    pointField newPoints(mesh.points());
    forAll(newPoints, pointI)
    {
        newPoints[pointI].x() +=
            0.02*L*Foam::sin(2.0*pi*newPoints[pointI].y()/L);
    }

    mesh.movePoints(newPoints);
}


// Remove up to five cells from each processor. The faces that this exposes go
// into the first patch
void removeSomeCells(fvMesh& mesh)
{
#ifdef OPENFOAM_NOT_EXTEND
    polyTopoChange meshMod(mesh);
    const removeCells remover(mesh, true);
#else
    directTopoChange meshMod(mesh);
    const removeCells remover(mesh);
#endif

    // At most half of the cells of a processor, which can have few or none
    const label nRemove = min(label(5), label(mesh.nCells()/2));
    labelList cellsToRemove(nRemove);
    forAll(cellsToRemove, i)
    {
        cellsToRemove[i] = i*(mesh.nCells()/nRemove);
    }

    const labelList exposedFaces(remover.getExposedFaces(cellsToRemove));

    remover.setRefinement
    (
        cellsToRemove,
        exposedFaces,
        labelList(exposedFaces.size(), 0),
        meshMod
    );

    autoPtr<mapPolyMesh> map = meshMod.changeMesh(mesh, false);
    mesh.updateMesh(map());
}


errorStats testGrad
(
    const scalarGradTest& test,
    fvMesh& mesh,
    const Time& runTime,
    const boolList& isBoundaryCell,
    const volVectorField& D,
    const bool writeFields,
    const bool moveMesh
)
{
    if (moveMesh)
    {
        // Calculate the gradient, so that its least-squares vectors are stored
        const volScalarField field(makeField(test, mesh, runTime));
        const boolIOList useBoundaryFaceValuesList
        (
            makeUseBoundaryFaceValues(field, runTime, D)
        );
        fvc::grad(field);

        movePoints(mesh);
    }

    volScalarField field(makeField(test, mesh, runTime));
    volVectorField exactGrad(makeExactGradField(test, mesh, runTime));
    boolIOList useBoundaryFaceValuesList
    (
        makeUseBoundaryFaceValues
        (
            field,
            runTime,
            D
        )
    );

    tmp<volVectorField> tGrad(fvc::grad(field));
    volVectorField grad
    (
        IOobject
        (
            "grad_" + test.name,
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        tGrad()
    );

    volScalarField error
    (
        IOobject
        (
            "magGradError_" + test.name,
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mag(grad - exactGrad)
    );

    if (writeFields)
    {
        field.write();
        grad.write();
        exactGrad.write();
        error.write();
    }

    return calcErrorStats(error, isBoundaryCell);
}


// The gradient errors of two linear fields that use the boundary face values
// on all patches and on none. Both gradients are calculated before either
// error, and, if the mesh moves or cells are removed, again afterwards
void testTwoFields
(
    fvMesh& mesh,
    const Time& runTime,
    const bool moveMesh,
    const bool changeTopology,
    errorStats& faceValuesStats,
    errorStats& noFaceValuesStats
)
{
    const scalarGradTest tests[] =
    {
        {"phi_linear_faceValues", phiLinearValue, phiLinearGrad},
        {"phi_linear_noFaceValues", phiLinearValue, phiLinearGrad}
    };

    PtrList<boolIOList> useBoundaryFaceValues(2);
    forAll(useBoundaryFaceValues, testI)
    {
        useBoundaryFaceValues.set
        (
            testI,
            new boolIOList
            (
                IOobject
                (
                    "useBoundaryFaceValues_" + tests[testI].name,
                    runTime.constant(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                boolList(mesh.boundary().size(), testI == 0)
            )
        );
    }

    for (label testI = 0; testI < 2; testI++)
    {
        fvc::grad(makeField(tests[testI], mesh, runTime));
    }

    if (moveMesh)
    {
        movePoints(mesh);
    }

    if (changeTopology)
    {
        removeSomeCells(mesh);
    }

    const boolList isBoundaryCell(boundaryOwnerCells(mesh));

    for (label testI = 0; testI < 2; testI++)
    {
        const volScalarField field(makeField(tests[testI], mesh, runTime));
        const volVectorField exactGrad
        (
            makeExactGradField(tests[testI], mesh, runTime)
        );

        (testI == 0 ? faceValuesStats : noFaceValuesStats) = calcErrorStats
        (
            mag(fvc::grad(field) - exactGrad)(),
            isBoundaryCell
        );
    }
}


void printErrorStats
(
    const word& fieldName,
    const errorStats& stats,
    const label fieldWidth,
    const label valueWidth
)
{
    const string fieldPadding
    (
        paddingString(max(fieldWidth - label(fieldName.size()), label(1)))
    );

    Info<< fieldName
        << fieldPadding.c_str()
        << setw(valueWidth) << stats.L2
        << setw(valueWidth) << stats.LInf
        << setw(valueWidth) << stats.boundaryL2
        << setw(valueWidth) << stats.boundaryLInf
        << nl;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addBoolOption
    (
        "writeFields",
        "Write analytical fields, gradients and error fields"
    );
    argList::addBoolOption
    (
        "moveMesh",
        "Move the points after calculating each gradient once"
    );
    argList::addBoolOption
    (
        "removeCells",
        "Remove a few cells after calculating the first two gradients once"
    );
    #include "setRootCase.H"

    const bool writeFields = optionFound(args, "writeFields");
    const bool moveMesh = optionFound(args, "moveMesh");
    const bool changeTopology = optionFound(args, "removeCells");

    #include "createTime.H"
    #include "createMesh.H"

    // Any gradient scheme may be tested, also those of foam-extend
    const meshObjectsDeleter deleteMeshObjects(&mesh);

    volVectorField D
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

    const scalarGradTest tests[] =
    {
        {"phi_x", phiXValue, phiXGrad},
        {"phi_linear", phiLinearValue, phiLinearGrad},
        {"phi_quadratic", phiQuadraticValue, phiQuadraticGrad},
        {"phi_quadratic_cross", phiQuadraticCrossValue, phiQuadraticCrossGrad},
        {"phi_trigonometric", phiTrigonometricValue, phiTrigonometricGrad}
    };
    const label nTests = 5;
    const label fieldWidth = 24;
    const label valueWidth = 16;
    const string headerPadding(paddingString(fieldWidth - 5));

    Info<< nl
        << "Testing fvc::grad for scalar analytical fields" << nl
        << "The active gradScheme is read from system/fvSchemes." << nl
        << nl
        << "field" << headerPadding.c_str()
        << setw(valueWidth) << "L2"
        << setw(valueWidth) << "LInf"
        << setw(valueWidth) << "boundaryL2"
        << setw(valueWidth) << "boundaryLInf"
        << nl;

    // First, so that no vectors have been stored yet
    errorStats faceValuesStats;
    errorStats noFaceValuesStats;
    testTwoFields
    (
        mesh,
        runTime,
        moveMesh,
        changeTopology,
        faceValuesStats,
        noFaceValuesStats
    );
    printErrorStats
    (
        "phi_linear_faceValues", faceValuesStats, fieldWidth, valueWidth
    );
    printErrorStats
    (
        "phi_linear_noFaceValues", noFaceValuesStats, fieldWidth, valueWidth
    );

    // After testTwoFields, which can change the number of cells
    const boolList isBoundaryCell(boundaryOwnerCells(mesh));

    for (label testI = 0; testI < nTests; testI++)
    {
        const errorStats stats =
            testGrad
            (
                tests[testI],
                mesh,
                runTime,
                isBoundaryCell,
                D,
                writeFields,
                moveMesh
            );

        printErrorStats(tests[testI].name, stats, fieldWidth, valueWidth);
    }

    Info<< nl << "End" << nl;

    return 0;
}


// ************************************************************************* //
