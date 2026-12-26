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

#include "leastSquaresScheme.H"
#include "compatibilityFunctions.H"
#include "wedgePolyPatch.H"
#include "exchangeProcessorPatchFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(leastSquaresScheme, 0);
defineRunTimeSelectionTable(leastSquaresScheme, dictionary);


// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

void leastSquaresScheme::makeFaceCentreValueCoeffs() const
{
    if
    (
        ownerFaceCentreValueCoeffsPtr_.valid()
     || neighbourFaceCentreValueCoeffsPtr_.valid()
    )
    {
        FatalErrorInFunction
            << "Pointer already set" << abort(FatalError);
    }

    auto& cellStencils =
        compactListListCRef(stencil().cellsStencil());
    const labelUList& owner = mesh_.owner();
    const labelUList& neighbour = mesh_.neighbour();
    const vectorField& faceCentres = mesh_.Cf();

    labelList ownerRowSizes(mesh_.nFaces(), 0);
    labelList neighbourRowSizes(mesh_.nFaces(), 0);

    for (label faceI = 0; faceI < mesh_.nInternalFaces(); ++faceI)
    {
        ownerRowSizes[faceI] = cellStencils[owner[faceI]].size() + 1;
        neighbourRowSizes[faceI] = cellStencils[neighbour[faceI]].size() + 1;
    }

    forAll(mesh_.boundaryMesh(), patchI)
    {
        const polyPatch& patch = mesh_.boundaryMesh()[patchI];
        const labelUList& faceCells = mesh_.boundary()[patchI].faceCells();

        forAll(patch, patchFaceI)
        {
            ownerRowSizes[patch.start() + patchFaceI] =
                cellStencils[faceCells[patchFaceI]].size() + 1;
        }
    }

    ownerFaceCentreValueCoeffsPtr_.set
    (
        new CompactListList<scalar>(ownerRowSizes)
    );
    neighbourFaceCentreValueCoeffsPtr_.set
    (
        new CompactListList<scalar>(neighbourRowSizes)
    );

    CompactListList<scalar>& ownerCoeffs =
        autoPtrRef(ownerFaceCentreValueCoeffsPtr_);
    CompactListList<scalar>& neighbourCoeffs =
        autoPtrRef(neighbourFaceCentreValueCoeffsPtr_);

    for (label faceI = 0; faceI < mesh_.nInternalFaces(); ++faceI)
    {
        UList<scalar> faceOwnerCoeffs = ownerCoeffs[faceI];
        cellValueCoeffsAtPoint
        (
            owner[faceI],
            faceCentres[faceI],
            faceOwnerCoeffs
        );

        UList<scalar> faceNeighbourCoeffs = neighbourCoeffs[faceI];
        cellValueCoeffsAtPoint
        (
            neighbour[faceI],
            faceCentres[faceI],
            faceNeighbourCoeffs
        );
    }

    forAll(mesh_.boundaryMesh(), patchI)
    {
        const polyPatch& patch = mesh_.boundaryMesh()[patchI];
        const labelUList& faceCells = mesh_.boundary()[patchI].faceCells();

        forAll(patch, patchFaceI)
        {
            const label faceI = patch.start() + patchFaceI;
            UList<scalar> faceOwnerCoeffs = ownerCoeffs[faceI];

            cellValueCoeffsAtPoint
            (
                faceCells[patchFaceI],
                faceCentres[faceI],
                faceOwnerCoeffs
            );
        }
    }
}


const CompactListList<scalar>&
leastSquaresScheme::ownerFaceCentreValueCoeffs() const
{
    if (ownerFaceCentreValueCoeffsPtr_.empty())
    {
        makeFaceCentreValueCoeffs();
    }

    return autoPtrRef(ownerFaceCentreValueCoeffsPtr_);
}


const CompactListList<scalar>&
leastSquaresScheme::neighbourFaceCentreValueCoeffs() const
{
    if (neighbourFaceCentreValueCoeffsPtr_.empty())
    {
        makeFaceCentreValueCoeffs();
    }

    return autoPtrRef(neighbourFaceCentreValueCoeffsPtr_);
}


void leastSquaresScheme::makeCellAverageValueCoeffs() const
{
    if (cellAverageValueCoeffsPtr_.valid())
    {
        FatalErrorInFunction
            << "Pointer already set" << abort(FatalError);
    }

    auto& cellStencils =
        compactListListCRef(stencil().cellsStencil());
    auto& quadPoints =
        compactListListCRef(quadrature().cellQuadPoints());
    auto& quadWeights =
        compactListListCRef(quadrature().cellQuadWeights());
    const scalarField& cellVolumes = mesh_.V();

    labelList rowSizes(mesh_.nCells(), 0);

    forAll(rowSizes, cellI)
    {
        rowSizes[cellI] = cellStencils[cellI].size() + 1;
    }

    cellAverageValueCoeffsPtr_.set(new CompactListList<scalar>(rowSizes));

    CompactListList<scalar>& coeffs =
        autoPtrRef(cellAverageValueCoeffsPtr_);

    // The value of the cell polynomial at a point is a weighted sum of the
    // cell values, with weights that depend on the geometry only. The cell
    // average of the polynomial, (1/V) sum_q w_q u(x_q), is therefore also a
    // weighted sum of the cell values, with the quadrature-weighted sum of
    // the point weights. The quadrature weights are cell volumes, so V times
    // the average is the quadrature integral over the cell
    scalarList pointCoeffs;

    forAll(rowSizes, cellI)
    {
        UList<scalar> cellCoeffs = coeffs[cellI];
        cellCoeffs = 0.0;

        pointCoeffs.setSize(rowSizes[cellI]);

        forAll(quadPoints[cellI], qI)
        {
            cellValueCoeffsAtPoint(cellI, quadPoints[cellI][qI], pointCoeffs);

            const scalar w = quadWeights[cellI][qI];

            forAll(cellCoeffs, coeffI)
            {
                cellCoeffs[coeffI] += w*pointCoeffs[coeffI];
            }
        }

        const scalar rV = 1.0/cellVolumes[cellI];

        forAll(cellCoeffs, coeffI)
        {
            cellCoeffs[coeffI] *= rV;
        }
    }
}


const CompactListList<scalar>&
leastSquaresScheme::cellAverageValueCoeffs() const
{
    if (cellAverageValueCoeffsPtr_.empty())
    {
        makeCellAverageValueCoeffs();
    }

    return autoPtrRef(cellAverageValueCoeffsPtr_);
}


template<class Type, class GlobalCells>
inline Type leastSquaresScheme::fieldValue
(
    const label globalCellID,
    const GlobalCells& globalCells,
    const Map<FixedList<label, 2>>& remoteLocation,
    const UList<Type>& localField,
    const List<Field<Type>>& remoteField
) const
{
    if (globalCells.isLocal(globalCellID))
    {
        return localField[globalCells.toLocal(globalCellID)];
    }

    if (debug && !remoteLocation.found(globalCellID))
    {
        FatalErrorInFunction
            << "Remote location mapping not found for global cell ID "
            << globalCellID << abort(FatalError);
    }

    const FixedList<label, 2>& loc = remoteLocation[globalCellID];
    return remoteField[loc[0]][loc[1]];
}


template<class Type, class GlobalCells>
Type leastSquaresScheme::evaluateCellValueCoeffs
(
    const label cellI,
    const UList<scalar>& coeffs,
    const GlobalCells& globalCells,
    const Map<FixedList<label, 2>>& remoteLocation,
    const UList<Type>& localField,
    const List<Field<Type>>& remoteField
) const
{
    auto& cellStencils =
        compactListListCRef(stencil().cellsStencil());
    const UList<label>& cellStencil = cellStencils[cellI];

    if (coeffs.size() != cellStencil.size() + 1)
    {
        FatalErrorInFunction
            << "Coefficient list size " << coeffs.size()
            << " does not match stencil plus owner size "
            << cellStencil.size() + 1 << " for cell " << cellI
            << abort(FatalError);
    }

    Type value = coeffs[cellStencil.size()]*localField[cellI];

    forAll(cellStencil, stencilI)
    {
        value +=
            coeffs[stencilI]
           *fieldValue
            (
                cellStencil[stencilI],
                globalCells,
                remoteLocation,
                localField,
                remoteField
            );
    }

    return value;
}


template<class Type>
void leastSquaresScheme::evaluateFaceCentreValues
(
    const GeometricField<Type, fvPatchField, volMesh>& vf,
    GeometricField<Type, fvsPatchField, surfaceMesh>& ownerValues,
    GeometricField<Type, fvsPatchField, surfaceMesh>& neighbourValues
) const
{
    // Preliminaries
    auto& ownerCoeffs =
        compactListListCRef(ownerFaceCentreValueCoeffs());
    auto& neighbourCoeffs =
        compactListListCRef(neighbourFaceCentreValueCoeffs());

    const leastSquaresStencil& cellStencil = stencil();
    const globalIndex& globalCells = cellStencil.globalCells();
    const Map<FixedList<label, 2>>& remoteLocation =
        cellStencil.remoteCellLocation();

    const labelUList& owner = mesh_.owner();
    const labelUList& neighbour = mesh_.neighbour();
    const UList<Type>& vfI = vf.internalField();
    const List<Field<Type>> remoteField =
        cellStencil.remoteFieldPerProc(vfI);

    Field<Type>& ownerValuesI = Foam::primitiveFieldRef(ownerValues);
    Field<Type>& neighbourValuesI = Foam::primitiveFieldRef(neighbourValues);

    if
    (
        ownerValuesI.size() != mesh_.nInternalFaces()
     || neighbourValuesI.size() != mesh_.nInternalFaces()
    )
    {
        FatalErrorInFunction
            << "Face-centre output fields do not match the mesh"
            << abort(FatalError);
    }

    for (label faceI = 0; faceI < mesh_.nInternalFaces(); ++faceI)
    {
        ownerValuesI[faceI] = evaluateCellValueCoeffs
        (
            owner[faceI],
            ownerCoeffs[faceI],
            globalCells,
            remoteLocation,
            vfI,
            remoteField
        );
        neighbourValuesI[faceI] = evaluateCellValueCoeffs
        (
            neighbour[faceI],
            neighbourCoeffs[faceI],
            globalCells,
            remoteLocation,
            vfI,
            remoteField
        );
    }

    auto& ownerBoundary = Foam::boundaryFieldRef(ownerValues);
    auto& neighbourBoundary = Foam::boundaryFieldRef(neighbourValues);

    // The owner-side values of the processor faces, sent to the neighbouring
    // processors once all are evaluated
    List<Field<Type>> sendValues(mesh_.boundary().size());

    forAll(mesh_.boundary(), patchI)
    {
        const fvPatch& patch = mesh_.boundary()[patchI];
        const labelUList& faceCells = patch.faceCells();
        Field<Type>& patchOwnerValues = ownerBoundary[patchI];
        Field<Type>& patchNeighbourValues = neighbourBoundary[patchI];

        forAll(patch, patchFaceI)
        {
            const label faceI = patch.patch().start() + patchFaceI;

            patchOwnerValues[patchFaceI] = evaluateCellValueCoeffs
            (
                faceCells[patchFaceI],
                ownerCoeffs[faceI],
                globalCells,
                remoteLocation,
                vfI,
                remoteField
            );
        }

        if (isA<processorFvPatch>(patch))
        {
            sendValues[patchI] = patchOwnerValues;
        }
        else
        {
            // There is no second cell reconstruction on a physical boundary.
            // Use a neutral value; boundary-condition policy belongs to the
            // caller, for example alphaStab.
            patchNeighbourValues = patchOwnerValues;
        }
    }

    // The neighbour side of a processor face is the other processor's
    // owner-side value
    List<Field<Type>> receiveValues;
    exchangeProcessorPatchFields(mesh_, sendValues, receiveValues);

    forAll(mesh_.boundary(), patchI)
    {
        if (isA<processorFvPatch>(mesh_.boundary()[patchI]))
        {
            neighbourBoundary[patchI] = receiveValues[patchI];
        }
    }
}


template<class Type>
tmp<GeometricField<Type, fvPatchField, volMesh>>
leastSquaresScheme::evaluateCellAverageValues
(
    const GeometricField<Type, fvPatchField, volMesh>& vf
) const
{
    // The boundary values are copied from vf: there is no cell polynomial on
    // a boundary face
    tmp<GeometricField<Type, fvPatchField, volMesh>> tresult
    (
        new GeometricField<Type, fvPatchField, volMesh>
        (
            IOobject
            (
                "cellAverage(" + vf.name() + ')',
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            vf
        )
    );

    // Cell-average unknowns: the field already holds the cell averages
    if (cellAverageUnknowns())
    {
        return tresult;
    }

    auto& coeffs = compactListListCRef(cellAverageValueCoeffs());

    const leastSquaresStencil& cellStencil = stencil();
    const globalIndex& globalCells = cellStencil.globalCells();
    const Map<FixedList<label, 2>>& remoteLocation =
        cellStencil.remoteCellLocation();

    const UList<Type>& vfI = vf.internalField();
    const List<Field<Type>> remoteField =
        cellStencil.remoteFieldPerProc(vfI);

    Field<Type>& resultI = Foam::primitiveFieldRef(Foam::tmpRef(tresult));

    forAll(resultI, cellI)
    {
        resultI[cellI] = evaluateCellValueCoeffs
        (
            cellI,
            coeffs[cellI],
            globalCells,
            remoteLocation,
            vfI,
            remoteField
        );
    }

    return tresult;
}


// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * //

autoPtr<leastSquaresScheme> leastSquaresScheme::New
(
    const fvMesh& mesh,
    const boolList& includePatchInStencils,
    const dictionary& dict
)
{
    const word schemeType
    (
        dict.lookupOrDefault<word>("type", "movingLeastSquares")
    );

    Info<< "Selecting least-squares reconstruction scheme "
        << schemeType << endl;

#ifdef OPENFOAM_COM
    auto* ctorPtr = dictionaryConstructorTable(schemeType);

    if (!ctorPtr)
    {
        FatalIOErrorInLookup
        (
            dict,
            "leastSquaresScheme",
            schemeType,
            *dictionaryConstructorTablePtr_
        )   << exit(FatalIOError);
    }
#else
    dictionaryConstructorTable::iterator cstrIter =
        dictionaryConstructorTablePtr_->find(schemeType);

    if (cstrIter == dictionaryConstructorTablePtr_->end())
    {
        FatalErrorIn("leastSquaresScheme::New(...)")
            << "Unknown least-squares reconstruction scheme type "
            << schemeType << nl << nl
            << "Valid least-squares reconstruction scheme types are:"
            << nl << dictionaryConstructorTablePtr_->toc()
            << exit(FatalError);
    }

    auto* ctorPtr = cstrIter();
#endif

    return autoPtr<leastSquaresScheme>
    (
        ctorPtr(mesh, includePatchInStencils, dict)
    );
}


// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * //

void leastSquaresScheme::checkMeshSupported(const fvMesh& mesh)
{
    // Wedge patches are present on all processors, even when empty, so the
    // patch scan is checked first, without parallel communication. As a
    // fallback, in all forks a wedge direction is counted in solutionD but
    // not in geometricD
    bool wedge = false;

    forAll(mesh.boundaryMesh(), patchI)
    {
        if (isA<wedgePolyPatch>(mesh.boundaryMesh()[patchI]))
        {
            wedge = true;
            break;
        }
    }

    if (wedge || mesh.nSolutionD() != mesh.nGeometricD())
    {
        FatalErrorInFunction
            << "Axisymmetric (wedge) meshes are not supported by the "
            << "high-order least-squares reconstruction." << nl
            << "The high-order reconstruction supports planar 2-D meshes, "
            << "with vector::Z as the empty direction, and 3-D meshes." << nl
            << "For axisymmetric cases, use a 3-D mesh or the standard "
            << "(second-order) solid model without highOrderCoeffs."
            << exit(FatalError);
    }

    if (mesh.nGeometricD() == 2 && mesh.solutionD()[vector::Z] != -1)
    {
        FatalErrorInFunction
            << "Empty direction should be vector::Z. "
            << "Please change mesh orientation!" << nl
            << "The high-order reconstruction requires planar 2-D meshes "
            << "to be in the x-y plane with an empty z direction; the "
            << "current mesh solution directions are " << mesh.solutionD()
            << exit(FatalError);
    }
}


void leastSquaresScheme::integerPowers(const scalar x, UList<scalar>& xPow)
{
    if (xPow.size())
    {
        xPow[0] = 1.0;
    }

    for (label n = 1; n < xPow.size(); ++n)
    {
        xPow[n] = xPow[n - 1]*x;
    }
}


void leastSquaresScheme::componentPowers
(
    const vector& d,
    FixedList<scalarList, 3>& dPow
)
{
    for (direction cmpt = 0; cmpt < 3; ++cmpt)
    {
        integerPowers(d[cmpt], dPow[cmpt]);
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * //

leastSquaresScheme::leastSquaresScheme(const fvMesh& mesh)
:
    mesh_(mesh),
    ownerFaceCentreValueCoeffsPtr_(),
    neighbourFaceCentreValueCoeffsPtr_(),
    cellAverageValueCoeffsPtr_()
{
    checkMeshSupported(mesh_);
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * //

leastSquaresScheme::~leastSquaresScheme()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * //

void leastSquaresScheme::clearValueCoeffs() const
{
    ownerFaceCentreValueCoeffsPtr_.clear();
    neighbourFaceCentreValueCoeffsPtr_.clear();
    cellAverageValueCoeffsPtr_.clear();
}


void leastSquaresScheme::faceCentreValues
(
    const volScalarField& vf,
    surfaceScalarField& ownerValues,
    surfaceScalarField& neighbourValues
) const
{
    evaluateFaceCentreValues<scalar>(vf, ownerValues, neighbourValues);
}


void leastSquaresScheme::faceCentreValues
(
    const volVectorField& vf,
    surfaceVectorField& ownerValues,
    surfaceVectorField& neighbourValues
) const
{
    evaluateFaceCentreValues<vector>(vf, ownerValues, neighbourValues);
}


tmp<volScalarField> leastSquaresScheme::cellAverageValues
(
    const volScalarField& vf
) const
{
    return evaluateCellAverageValues<scalar>(vf);
}


tmp<volVectorField> leastSquaresScheme::cellAverageValues
(
    const volVectorField& vf
) const
{
    return evaluateCellAverageValues<vector>(vf);
}


autoPtr<CompactListList<vector>>
leastSquaresScheme::extrapolatedPatchFaceQuadValues
(
    const volVectorField& vf,
    const label patchI
) const
{
    // Build the coefficient tables on every processor before the loop over
    // the faces, which may be empty on some of them, as building them can
    // require communication
    (void)ownerFaceCentreValueCoeffs();

    auto& cellStencils = compactListListCRef(stencil().cellsStencil());
    auto& quadPoints = compactListListCRef(quadrature().faceQuadPoints());

    const leastSquaresStencil& cellStencil = stencil();
    const globalIndex& globalCells = cellStencil.globalCells();
    const Map<FixedList<label, 2>>& remoteLocation =
        cellStencil.remoteCellLocation();

    const vectorField& vfI = vf.internalField();
    const List<Field<vector>> remoteField =
        cellStencil.remoteFieldPerProc(vfI);

    const fvPatch& patch = mesh_.boundary()[patchI];
    const labelUList& faceCells = patch.faceCells();
    const label start = patch.patch().start();

    labelList nPoints(patch.size(), 0);

    forAll(nPoints, patchFaceI)
    {
        nPoints[patchFaceI] = quadPoints[start + patchFaceI].size();
    }

    autoPtr<CompactListList<vector>> tresult
    (
        new CompactListList<vector>(nPoints)
    );
    CompactListList<vector>& result = tresult();

    scalarList coeffs;

    forAll(nPoints, patchFaceI)
    {
        const label cellI = faceCells[patchFaceI];

        coeffs.setSize(cellStencils[cellI].size() + 1);

        for (label pointI = 0; pointI < nPoints[patchFaceI]; ++pointI)
        {
            cellValueCoeffsAtPoint
            (
                cellI,
                quadPoints[start + patchFaceI][pointI],
                coeffs
            );

            result[patchFaceI][pointI] = evaluateCellValueCoeffs
            (
                cellI,
                coeffs,
                globalCells,
                remoteLocation,
                vfI,
                remoteField
            );
        }
    }

    return tresult;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
