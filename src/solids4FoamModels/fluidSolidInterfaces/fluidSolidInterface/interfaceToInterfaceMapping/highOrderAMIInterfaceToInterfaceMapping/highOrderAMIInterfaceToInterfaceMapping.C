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

#ifdef OPENFOAM_NOT_EXTEND

#include "highOrderAMIInterfaceToInterfaceMapping.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace interfaceToInterfaceMappings
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(highOrderAMIInterfaceToInterfaceMapping, 0);
addToRunTimeSelectionTable
(
    interfaceToInterfaceMapping,
    highOrderAMIInterfaceToInterfaceMapping,
    dictionary
);


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

const highOrderPatchRemap& highOrderAMIInterfaceToInterfaceMapping::remap
(
    const standAlonePatch& fromZone,
    const standAlonePatch& toZone
) const
{
    // The zones are identified by their memory address, as in the AMI
    // mapping; the transfer is built on the reference configuration
    if (&fromZone == &zoneA() && &toZone == &zoneB())
    {
        if (!remapAToBPtr_.valid())
        {
            Info<< "Create high-order face transfer from zoneA to zoneB"
                << endl;
            remapAToBPtr_.reset
            (
                new highOrderPatchRemap(zoneARef(), zoneBRef(), dict())
            );
            remapAToBPtr_().writeDiagnostics(Info);
        }
        return remapAToBPtr_();
    }
    else if (&toZone == &zoneA() && &fromZone == &zoneB())
    {
        if (!remapBToAPtr_.valid())
        {
            Info<< "Create high-order face transfer from zoneB to zoneA"
                << endl;
            remapBToAPtr_.reset
            (
                new highOrderPatchRemap(zoneBRef(), zoneARef(), dict())
            );
            remapBToAPtr_().writeDiagnostics(Info);
        }
        return remapBToAPtr_();
    }

    FatalErrorInFunction
        << "Unknown zones!" << abort(FatalError);

    return remapAToBPtr_();
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

highOrderAMIInterfaceToInterfaceMapping::highOrderAMIInterfaceToInterfaceMapping
(
    const word& type,
    const dictionary& dict,
    const primitivePatch& patchA,
    const primitivePatch& patchB,
    const globalPolyPatch& globalPatchA,
    const globalPolyPatch& globalPatchB
)
:
    amiInterfaceToInterfaceMapping
    (
        type, dict, patchA, patchB, globalPatchA, globalPatchB
    ),
    remapAToBPtr_(nullptr),
    remapBToAPtr_(nullptr)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void highOrderAMIInterfaceToInterfaceMapping::transferFacesZoneToZone
(
    const standAlonePatch& fromZone,
    const standAlonePatch& toZone,
    const Field<scalar>& fromField,
    Field<scalar>& toField
) const
{
    interfaceToInterfaceMapping::checkFieldSizes
    (
        fromZone.size(), toZone.size(), fromField.size(), toField.size()
    );

    toField = remap(fromZone, toZone).transfer(fromField);
}


void highOrderAMIInterfaceToInterfaceMapping::transferFacesZoneToZone
(
    const standAlonePatch& fromZone,
    const standAlonePatch& toZone,
    const Field<vector>& fromField,
    Field<vector>& toField
) const
{
    interfaceToInterfaceMapping::checkFieldSizes
    (
        fromZone.size(), toZone.size(), fromField.size(), toField.size()
    );

    toField = remap(fromZone, toZone).transfer(fromField);
}


void highOrderAMIInterfaceToInterfaceMapping::zoneToZoneFaceWeights
(
    const standAlonePatch& fromZone,
    const standAlonePatch& toZone,
    labelListList& addressing,
    scalarListList& weights
) const
{
    const highOrderPatchRemap& r = remap(fromZone, toZone);
    addressing = r.addressing();
    weights = r.weights();
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace interfaceToInterfaceMappings

} // End namespace Foam

#endif // end of #ifdef OPENFOAM_NOT_EXTEND

// ************************************************************************* //
