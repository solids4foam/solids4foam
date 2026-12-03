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

#include "cellZoneInterface.H"
#include "Switch.H"
#include "fvMesh.H"
#include "IOdictionary.H"
#include "volFields.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

    labelList cellMaterialID(const fvMesh& mesh)
    {
        labelList materialID(mesh.nCells(), -1);

        // The materials are the entries of the "mechanical" list in
        // mechanicalProperties, each named after the cell zone it occupies.
        // Looked up where the mechanical model has registered it. Where it has
        // not yet - the gradient can be constructed first, and its stencil is
        // then cached - it is read from the case, so that the answer does not
        // depend on which was built first. A case without the file, a fluid
        // one say, is one material
        autoPtr<IOdictionary> readPropsPtr;

        if (!mesh.foundObject<IOdictionary>("mechanicalProperties"))
        {
            IOobject io
            (
                "mechanicalProperties",
                mesh.time().constant(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            );

#ifdef OPENFOAM_NOT_EXTEND
            if (!io.typeHeaderOk<IOdictionary>(true))
#else
            if (!io.headerOk())
#endif
            {
                return materialID;
            }

            readPropsPtr.reset(new IOdictionary(io));
        }

        const IOdictionary& mechProps =
            readPropsPtr.valid()
          ? readPropsPtr()
          : mesh.lookupObject<IOdictionary>("mechanicalProperties");

        if (!mechProps.found("mechanical"))
        {
            return materialID;
        }

        const PtrList<entry> lawEntries(mechProps.lookup("mechanical"));

        if (lawEntries.size() < 2)
        {
            // A single material fills the mesh whatever zones it carries, so
            // there is no interface anywhere and every cell stays -1
            return materialID;
        }

        forAll(lawEntries, lawI)
        {
            const word& materialName = lawEntries[lawI].keyword();

            const label zoneI = mesh.cellZones().findZoneID(materialName);

            if (zoneI == -1)
            {
                FatalErrorInFunction
                    << "Material '" << materialName << "' in "
                    << "mechanicalProperties has no cell zone of that name."
                    << nl
                    << "With more than one material, each must occupy the "
                    << "cell zone it is named after."
                    << exit(FatalError);
            }

            const labelList& zoneCells = mesh.cellZones()[zoneI];

            forAll(zoneCells, i)
            {
                const label cellI = zoneCells[i];

                if (materialID[cellI] != -1)
                {
                    FatalErrorInFunction
                        << "Cell " << cellI << " is in more than one material "
                        << "zone: " << materialID[cellI] << " and " << lawI
                        << exit(FatalError);
                }

                materialID[cellI] = lawI;
            }
        }

        return materialID;
    }


    tmp<Field<bool>> cellZoneInterface(const fvMesh& mesh, const bool debug)
    {
        const labelUList& owner = mesh.owner();
        const labelUList& neighbour = mesh.neighbour();

        tmp<Field<bool>> tinterface(new Field<bool>(owner.size(), false));
        Field<bool>& interface = tmpRef(tinterface);

        const labelList materialID(cellMaterialID(mesh));

        label nInterfaceFaces = 0;

        forAll(interface, faceI)
        {
            const label ownID = materialID[owner[faceI]];
            const label neiID = materialID[neighbour[faceI]];

            // -1 on both sides is the single-material case, where nothing is
            // an interface
            if (ownID != neiID)
            {
                interface[faceI] = true;
                nInterfaceFaces++;
            }
        }

        if (debug && nInterfaceFaces > 0)
        {
            InfoInFunction
                << nl << "There are " << nInterfaceFaces
                << " faces on a material interface" << nl << endl;
        }

        return tinterface;
    }


    List<boolList> cellZoneInterfaceCoupled(const fvMesh& mesh)
    {
        List<boolList> interface(mesh.boundary().size());

        forAll(mesh.boundary(), patchI)
        {
            interface[patchI].setSize(mesh.boundary()[patchI].size(), false);
        }

        const labelList materialID(cellMaterialID(mesh));

        // Nothing to do for a single material: every cell is -1, so no face
        // can lie between two different materials. Decided over every rank,
        // as what follows communicates and a rank may hold no cells
        bool multiMaterial = false;
        forAll(materialID, cellI)
        {
            if (materialID[cellI] != -1)
            {
                multiMaterial = true;
                break;
            }
        }
        reduce(multiMaterial, orOp<bool>());

        if (!multiMaterial)
        {
            return interface;
        }

        // The material of the cell on the other side of each coupled face.
        // Carried across as a field so that the exchange is the one the mesh
        // already knows how to do, rather than a hand-rolled swap
        volScalarField materialIDField
        (
            IOobject
            (
                "materialID",
                mesh.time().timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh,
            dimensionedScalar("minusOne", dimless, -1.0),
            "zeroGradient"
        );

#ifdef OPENFOAM_NOT_EXTEND
        scalarField& materialIDI = materialIDField.primitiveFieldRef();
#else
        scalarField& materialIDI = materialIDField.internalField();
#endif

        forAll(materialIDI, cellI)
        {
            materialIDI[cellI] = materialID[cellI];
        }

        materialIDField.correctBoundaryConditions();

        forAll(mesh.boundary(), patchI)
        {
            if (!mesh.boundary()[patchI].coupled())
            {
                continue;
            }

            const labelUList& faceCells =
                mesh.boundary()[patchI].faceCells();

            const scalarField nbrMaterialID
            (
                materialIDField.boundaryField()[patchI].patchNeighbourField()
            );

            forAll(nbrMaterialID, faceI)
            {
                const label ownID = materialID[faceCells[faceI]];
                const label neiID = label(nbrMaterialID[faceI]);

                if (ownID != neiID)
                {
                    interface[patchI][faceI] = true;
                }
            }
        }

        return interface;
    }

    // The solid model coefficients sub-dictionary holding the material
    // interface options, or nullptr when there is none
    static const dictionary* solidModelCoeffsDict(const fvMesh& mesh)
    {
        const objectRegistry& db = mesh.time();

        if (!db.foundObject<IOdictionary>("solidProperties"))
        {
            return nullptr;
        }

        const IOdictionary& props =
            db.lookupObject<IOdictionary>("solidProperties");

        if (!props.found("solidModel"))
        {
            return nullptr;
        }

        const word model(props.lookup("solidModel"));
        const word coeffs(model + "Coeffs");

        if (props.found(coeffs))
        {
            return &props.subDict(coeffs);
        }

        // Derived solidModels (e.g. thermalTotalLagRestart,
        // thermalNonLinGeomTotalLagTotalDispSolid) inherit their base-class
        // Coeffs sub-dictionary rather than defining <model>Coeffs.
        static const char* const baseCoeffs[] =
        {
            "nonLinearGeometryTotalLagrangianTotalDisplacementCoeffs",
            "nonLinearGeometryUpdatedLagrangianCoeffs",
            "linearGeometryTotalDisplacementCoeffs"
        };

        for (const char* const fb : baseCoeffs)
        {
            if (props.found(fb))
            {
                return &props.subDict(fb);
            }
        }

        return nullptr;
    }


    // materialInterfaceReconstruction in the solid model coeffs:
    //  - twoSided (default): #708's reconstruction, one stencil per side,
    //    each within its own material
    //  - jointFit: one least-squares stencil over both materials, shared by
    //    the two sides of a material interface face
    word materialInterfaceReconstruction(const fvMesh& mesh)
    {
        const dictionary* dictPtr = solidModelCoeffsDict(mesh);

        if (!dictPtr)
        {
            return word("twoSided");
        }

        const dictionary& dict = *dictPtr;

        // The earlier switch of this branch read backwards (true meant one
        // shared stencil); stop rather than silently use the default
        if (dict.found("twoSidedMaterialInterface"))
        {
            FatalIOErrorInFunction(dict)
                << "twoSidedMaterialInterface has been replaced by "
                << "materialInterfaceReconstruction." << nl
                << "    twoSidedMaterialInterface true  ->  "
                << "materialInterfaceReconstruction jointFit;" << nl
                << "    twoSidedMaterialInterface false ->  "
                << "materialInterfaceReconstruction twoSided;"
                << exit(FatalIOError);
        }

        const word reconstruction
        (
            dict.lookupOrDefault<word>
            (
                "materialInterfaceReconstruction",
                "twoSided"
            )
        );

        if (reconstruction != "twoSided" && reconstruction != "jointFit")
        {
            FatalIOErrorInFunction(dict)
                << "Unknown materialInterfaceReconstruction '"
                << reconstruction << "'." << nl
                << "    Valid reconstructions are twoSided and jointFit"
                << exit(FatalIOError);
        }

        return reconstruction;
    }


    bool jointFitMaterialInterface(const fvMesh& mesh)
    {
        return materialInterfaceReconstruction(mesh) == "jointFit";
    }


    // wideStencilForSparseSamples in the solid model coeffs, default false:
    // in leastSquaresS4fVectors, give a cell the wide stencil when too few
    // samples are left once traction faces and material interfaces are
    // excluded. Off by default, as it changes the gradient of such cells
    // (for example the corner cells of a 2-D mesh with two traction faces)
    bool wideStencilForSparseSamples(const fvMesh& mesh)
    {
        const dictionary* dictPtr = solidModelCoeffsDict(mesh);

        return
            dictPtr
         && dictPtr->lookupOrDefault<Switch>
            (
                "wideStencilForSparseSamples",
                false
            );
    }


} // End namespace Foam


// ************************************************************************* //
