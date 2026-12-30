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

InNamespace
    Foam

Description
    Exchange one field per processor patch with the neighbouring processors,
    as used by the high-order least-squares schemes for the values they
    reconstruct at processor faces.

    Every rank sends on all of its processor patches before it receives on
    any of them. The exchange therefore cannot deadlock, whatever the order
    of the processor patches on each rank: a rank may list its neighbours in
    any order, and need not list them in ascending order.

    With foam-extend, which has no PstreamBuffers, the fields are packed per
    neighbouring processor and swapped with Pstream::exchange, so that their
    size is not limited by the buffer of a blocking (buffered) send.

    When several processor patches share the same neighbour, e.g.
    processorCyclic patches, both sides are assumed to list them in the same
    order, as syncTools assumes.

Author
    Philip Cardiff, UCD.

\*---------------------------------------------------------------------------*/

#ifndef exchangeProcessorPatchFields_H
#define exchangeProcessorPatchFields_H

#include "fvMesh.H"
#include "processorFvPatch.H"
#include "Pstream.H"
#ifndef FOAMEXTEND
    #include "PstreamBuffers.H"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

//- Send sendFields[patchI] across every processor patch patchI of mesh and
//  return, in receiveFields[patchI], the field the neighbouring processor
//  sent across the same patch. Both lists are indexed by patch; the entries
//  of the other patches are not used, and are left empty in receiveFields.
//  The field received on a patch must have the size of the field sent on it,
//  as it has when both sides evaluate the same faces and quadrature points.
//  Collective: every rank must call it, including a rank with no processor
//  patches
template<class Type>
void exchangeProcessorPatchFields
(
    const fvMesh& mesh,
    const List<Field<Type>>& sendFields,
    List<Field<Type>>& receiveFields
)
{
    const fvBoundaryMesh& bm = mesh.boundary();

    receiveFields.setSize(bm.size());

    if (!Pstream::parRun())
    {
        return;
    }

#ifdef FOAMEXTEND
    // Pack the fields per neighbouring processor, the patches in order
    List<Field<Type>> sendBufs(Pstream::nProcs());
    {
        labelList nSend(Pstream::nProcs(), 0);

        forAll(bm, patchI)
        {
            if (isA<processorFvPatch>(bm[patchI]))
            {
                const label nbrProcNo =
                    refCast<const processorFvPatch>(bm[patchI]).neighbProcNo();
                nSend[nbrProcNo] += sendFields[patchI].size();
            }
        }

        forAll(sendBufs, procI)
        {
            sendBufs[procI].setSize(nSend[procI]);
        }

        labelList pos(Pstream::nProcs(), 0);

        forAll(bm, patchI)
        {
            if (isA<processorFvPatch>(bm[patchI]))
            {
                const label nbrProcNo =
                    refCast<const processorFvPatch>(bm[patchI]).neighbProcNo();
                const Field<Type>& sendField = sendFields[patchI];
                Field<Type>& buf = sendBufs[nbrProcNo];
                label& i = pos[nbrProcNo];

                forAll(sendField, j)
                {
                    buf[i++] = sendField[j];
                }
            }
        }
    }

    // A size table per call: foam-extend fills it with a listEq combine, so
    // entries left from a previous call would be taken as the sizes of this
    // one
    List<Field<Type>> recvBufs;
    labelListList sizes;
    Pstream::exchange<Field<Type>, Type>(sendBufs, recvBufs, sizes);

    // Unpack in the same patch order
    labelList pos(Pstream::nProcs(), 0);

    forAll(bm, patchI)
    {
        if (isA<processorFvPatch>(bm[patchI]))
        {
            const label nbrProcNo =
                refCast<const processorFvPatch>(bm[patchI]).neighbProcNo();
            const Field<Type>& buf = recvBufs[nbrProcNo];
            label& i = pos[nbrProcNo];
            Field<Type>& receiveField = receiveFields[patchI];
            receiveField.setSize(sendFields[patchI].size());

            if (i + receiveField.size() > buf.size())
            {
                FatalErrorInFunction
                    << "Processor patch " << bm[patchI].name()
                    << " received fewer values than it sent"
                    << abort(FatalError);
            }

            forAll(receiveField, j)
            {
                receiveField[j] = buf[i++];
            }
        }
    }

    // Each neighbour must have sent as many values as were sent to it
    forAll(recvBufs, procI)
    {
        if (pos[procI] != recvBufs[procI].size())
        {
            FatalErrorInFunction
                << "Processor " << procI << " sent "
                << recvBufs[procI].size() << " values and "
                << pos[procI] << " were sent to it"
                << abort(FatalError);
        }
    }
#else
    PstreamBuffers pBufs(Pstream::commsTypes::nonBlocking);

    forAll(bm, patchI)
    {
        if (isA<processorFvPatch>(bm[patchI]))
        {
            UOPstream os
            (
                refCast<const processorFvPatch>(bm[patchI]).neighbProcNo(),
                pBufs
            );
            os << sendFields[patchI];
        }
    }

    pBufs.finishedSends();

    forAll(bm, patchI)
    {
        if (isA<processorFvPatch>(bm[patchI]))
        {
            UIPstream is
            (
                refCast<const processorFvPatch>(bm[patchI]).neighbProcNo(),
                pBufs
            );
            is >> receiveFields[patchI];

            if (receiveFields[patchI].size() != sendFields[patchI].size())
            {
                FatalErrorInFunction
                    << "Processor patch " << bm[patchI].name()
                    << " received " << receiveFields[patchI].size()
                    << " values and sent " << sendFields[patchI].size()
                    << abort(FatalError);
            }
        }
    }
#endif
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
