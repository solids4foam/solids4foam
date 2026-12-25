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
Class
    highOrderAMIInterfaceToInterfaceMapping

Description
    High-order conservative face transfer between non-matching interface
    zones (see highOrderPatchRemap). Face values are read as face averages;
    on each source face a polynomial of degree "order" that reproduces the
    face average is fitted to nearby faces, and integrated exactly over the
    intersections with the target faces. Polynomials of degree "order" are
    transferred exactly and the integral is conserved.

    Point transfer and all other behaviour are those of the AMI mapping. The
    face transfer weights are returned by zoneToZoneFaceWeights, so the
    quasi-monolithic coupling uses the same transfer in its residual and its
    Jacobian.

    The face transfer is not the transpose of the reverse transfer. The
    transpose of a high-order map is not a consistent load transfer, so the
    quasi-monolithic option conservativeTractionTransfer is not supported with
    this mapping.

    The zones are replicated on every processor (globalPolyPatch), as for the
    other mappings; the weights are computed identically on every processor.

    Example, in constant/fsiProperties:
    \verbatim
        interfaceTransferMethod highOrderAMI;
        highOrderAMICoeffs
        {
            order               3;
            incompleteCoverage  fatal;  // or warn
        }
    \endverbatim

SourceFiles
    highOrderAMIInterfaceToInterfaceMapping.C

\*---------------------------------------------------------------------------*/

#ifdef OPENFOAM_NOT_EXTEND

#ifndef highOrderAMIInterfaceToInterfaceMapping_H
#define highOrderAMIInterfaceToInterfaceMapping_H

#include "amiInterfaceToInterfaceMapping.H"
#include "highOrderPatchRemap.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace interfaceToInterfaceMappings
{

/*---------------------------------------------------------------------------*\
            Class highOrderAMIInterfaceToInterfaceMapping Declaration
\*---------------------------------------------------------------------------*/

class highOrderAMIInterfaceToInterfaceMapping
:
    public amiInterfaceToInterfaceMapping
{
    // Private data

        //- Face transfer from zoneA to zoneB
        mutable autoPtr<highOrderPatchRemap> remapAToBPtr_;

        //- Face transfer from zoneB to zoneA
        mutable autoPtr<highOrderPatchRemap> remapBToAPtr_;


    // Private Member Functions

        //- Return the face transfer for the given pair of zones
        const highOrderPatchRemap& remap
        (
            const standAlonePatch& fromZone,
            const standAlonePatch& toZone
        ) const;

        //- Disallow default bitwise copy construct
        highOrderAMIInterfaceToInterfaceMapping
        (
            const highOrderAMIInterfaceToInterfaceMapping&
        );

        //- Disallow default bitwise assignment
        void operator=(const highOrderAMIInterfaceToInterfaceMapping&);


public:

    //- Runtime type information
    TypeName("highOrderAMI");


    // Constructors

        //- Construct from components
        highOrderAMIInterfaceToInterfaceMapping
        (
            const word& type,
            const dictionary& dict,
            const primitivePatch& patchA,
            const primitivePatch& patchB,
            const globalPolyPatch& globalPatchA,
            const globalPolyPatch& globalPatchB
        );


    //- Destructor
    virtual ~highOrderAMIInterfaceToInterfaceMapping()
    {}


    // Member Functions

        //- Transfer face values (scalars)
        virtual void transferFacesZoneToZone
        (
            const standAlonePatch& fromZone,
            const standAlonePatch& toZone,
            const Field<scalar>& fromField,
            Field<scalar>& toField
        ) const;

        //- Transfer face values (vectors)
        virtual void transferFacesZoneToZone
        (
            const standAlonePatch& fromZone,
            const standAlonePatch& toZone,
            const Field<vector>& fromField,
            Field<vector>& toField
        ) const;

        //- Return the addressing and weights of the face transfer
        virtual void zoneToZoneFaceWeights
        (
            const standAlonePatch& fromZone,
            const standAlonePatch& toZone,
            labelListList& addressing,
            scalarListList& weights
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace interfaceToInterfaceMappings

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

#endif // end of #ifdef OPENFOAM_NOT_EXTEND

// ************************************************************************* //
