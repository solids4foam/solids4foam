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

#ifndef OPENFOAM_ORG

#include "freeEdgeStencil.H"
#include "faMesh.H"
#include "DynamicList.H"

// * * * * * * * * * * * * * Static Data Members  * * * * * * * * * * * * * //

const Foam::scalar Foam::freeEdgeStencil::cornerCos = 0.8660254037844387;


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

Foam::labelListList Foam::freeEdgeStencil::edgeNeighbours(const faPatch& p)
{
    const labelListList& pointEdges = p.pointEdges();
    const vectorField n(p.edgeNormals());

    List<DynamicList<label> > dynNbrs(p.size());

    forAll(pointEdges, pointI)
    {
        const labelList& pe = pointEdges[pointI];

        // Two edges are neighbours along the plate edge unless they meet at
        // a corner of the plate inside the patch
        if (pe.size() == 2 && (n[pe[0]] & n[pe[1]]) > cornerCos)
        {
            dynNbrs[pe[0]].append(pe[1]);
            dynNbrs[pe[1]].append(pe[0]);
        }
    }

    labelListList nbrs(p.size());

    forAll(nbrs, edgeI)
    {
        nbrs[edgeI].transfer(dynNbrs[edgeI]);
    }

    return nbrs;
}


Foam::labelListList Foam::freeEdgeStencil::edgeEndPoints(const faPatch& p)
{
    const labelList& pointLabels = p.pointLabels();
    const labelListList& pointEdges = p.pointEdges();
    const vectorField n(p.edgeNormals());

    List<DynamicList<label> > dynEnds(p.size());

    forAll(pointEdges, pointI)
    {
        const labelList& pe = pointEdges[pointI];

        if (pe.size() == 1)
        {
            dynEnds[pe[0]].append(pointLabels[pointI]);
        }
        else if (pe.size() == 2 && (n[pe[0]] & n[pe[1]]) <= cornerCos)
        {
            // Corner of the plate inside the patch
            dynEnds[pe[0]].append(pointLabels[pointI]);
            dynEnds[pe[1]].append(pointLabels[pointI]);
        }
    }

    labelListList ends(p.size());

    forAll(ends, edgeI)
    {
        ends[edgeI].transfer(dynEnds[edgeI]);
    }

    return ends;
}


void Foam::freeEdgeStencil::checkPatchEnds
(
    const areaScalarField& fld,
    const faPatch& p
)
{
    const faBoundaryMesh& boundary = p.boundaryMesh();
    const word type(fld.boundaryField()[p.index()].type());
    const labelList& pointLabels = p.pointLabels();
    const labelListList& pointEdges = p.pointEdges();
    const vectorField n(p.edgeNormals());

    forAll(pointEdges, pointI)
    {
        if (pointEdges[pointI].size() != 1)
        {
            continue;
        }

        forAll(boundary, patchI)
        {
            if (patchI == p.index())
            {
                continue;
            }

            const faPatch& q = boundary[patchI];
            const labelList& qPointLabels = q.pointLabels();
            const faPatchField<scalar>& qfld = fld.boundaryField()[patchI];

            forAll(qPointLabels, qPointI)
            {
                if (qPointLabels[qPointI] != pointLabels[pointI])
                {
                    continue;
                }

                if (qfld.type() != type)
                {
                    // The corner is clamped or supported where the other
                    // edge fixes the value, and lies on a symmetry line
                    // where the other edge is zeroGradient
                    if (!qfld.fixesValue() && qfld.type() != "zeroGradient")
                    {
                        FatalErrorInFunction
                            << "The patch " << p.name() << " has the "
                            << type << " condition for " << fld.name()
                            << " and ends on the patch " << q.name()
                            << ", which has the " << qfld.type()
                            << " condition." << nl
                            << "A free edge can end on a fixed-value edge, "
                            << "on another free edge or on a zeroGradient "
                            << "(symmetry) edge" << abort(FatalError);
                    }

                    continue;
                }

                const vectorField nq(q.edgeNormals());
                const labelList& qe = q.pointEdges()[qPointI];

                forAll(qe, i)
                {
                    if ((n[pointEdges[pointI][0]] & nq[qe[i]]) > cornerCos)
                    {
                        FatalErrorInFunction
                            << "The patches " << p.name() << " and "
                            << q.name() << " both have the " << type
                            << " condition for " << fld.name()
                            << " and join without a corner of the plate "
                            << "between them." << nl
                            << "The condition would treat their common "
                            << "point as a corner: put a smooth plate edge "
                            << "in one patch" << abort(FatalError);
                    }
                }
            }
        }
    }
}


void Foam::freeEdgeStencil::checkEdgeStencils
(
    const faPatch& p,
    const labelListList& nbrs,
    const labelListList& ends
)
{
    const vectorField& Ce = p.edgeCentres();

    forAll(nbrs, edgeI)
    {
        if
        (
            nbrs[edgeI].size() != 2
         && !(nbrs[edgeI].size() == 1 && ends[edgeI].size() == 1)
        )
        {
            FatalErrorInFunction
                << "Edge " << edgeI << " at " << Ce[edgeI] << " of the patch "
                << p.name() << " has no neighbouring edge to differentiate "
                << "along the plate edge." << nl
                << "The free edge conditions need at least two edges "
                << "between two corners of the plate, where a corner is a "
                << "point at which the edge normal turns by 30 degrees or "
                << "more" << abort(FatalError);
        }
    }
}


bool Foam::freeEdgeStencil::fixesValueAtPoint
(
    const areaScalarField& fld,
    const faPatch& p,
    const label pointI
)
{
    const faBoundaryMesh& boundary = p.boundaryMesh();

    forAll(boundary, patchI)
    {
        if (patchI == p.index() || !fld.boundaryField()[patchI].fixesValue())
        {
            continue;
        }

        const labelList& pointLabels = boundary[patchI].pointLabels();

        forAll(pointLabels, pI)
        {
            if (pointLabels[pI] == pointI)
            {
                // The free edge conditions take the field not to vary
                // along the fixed-value edge: warn once if it does
                static bool warned = false;
                const scalarField& pf = fld.boundaryField()[patchI];

                if (!warned && pf.size() && max(pf) - min(pf) > SMALL)
                {
                    warned = true;

                    WarningInFunction
                        << "The free edge conditions take " << fld.name()
                        << " not to vary along the fixed-value patch "
                        << boundary[patchI].name() << " at its corner with "
                        << "the free edge patch " << p.name() << ", but the "
                        << "patch holds non-uniform values: the corner "
                        << "treatment is inaccurate" << endl;
                }

                return true;
            }
        }
    }

    return false;
}


Foam::scalar Foam::freeEdgeStencil::maxMagFixedValueAtPoint
(
    const areaScalarField& fld,
    const faPatch& p,
    const label pointI
)
{
    const faBoundaryMesh& boundary = p.boundaryMesh();

    scalar maxMag = 0;

    forAll(boundary, patchI)
    {
        if (patchI == p.index() || !fld.boundaryField()[patchI].fixesValue())
        {
            continue;
        }

        const labelList& pointLabels = boundary[patchI].pointLabels();
        const scalarField& pf = fld.boundaryField()[patchI];

        forAll(pointLabels, pI)
        {
            if (pointLabels[pI] == pointI)
            {
                const labelList& pe = boundary[patchI].pointEdges()[pI];

                forAll(pe, i)
                {
                    maxMag = max(maxMag, mag(pf[pe[i]]));
                }
            }
        }
    }

    return maxMag;
}


Foam::vectorField Foam::freeEdgeStencil::edgeTangents
(
    const faPatch& p,
    const labelListList& nbrs
)
{
    const vectorField& Ce = p.edgeCentres();

    vectorField t(p.size(), vector::zero);
    boolList visited(p.size(), false);

    forAll(nbrs, startI)
    {
        if (visited[startI])
        {
            continue;
        }

        // Walk back to the start of the chain holding this edge; a closed
        // loop is walked from this edge
        label prev = -1;
        label cur = startI;

        while (nbrs[cur].size() == 2)
        {
            const label next =
                (nbrs[cur][0] == prev) ? nbrs[cur][1] : nbrs[cur][0];

            if (next == startI)
            {
                break;
            }

            prev = cur;
            cur = next;
        }

        // The edge behind the first edge of a closed loop is its other
        // neighbour
        prev = (nbrs[cur].size() == 2) ? nbrs[cur][1] : -1;

        // Walk forward along the chain assigning the tangents
        while (true)
        {
            visited[cur] = true;

            const labelList& nbr = nbrs[cur];
            label next = -1;

            if (nbr.size() == 2)
            {
                next = (nbr[0] == prev) ? nbr[1] : nbr[0];
            }
            else if (nbr.size() == 1 && nbr[0] != prev)
            {
                next = nbr[0];
            }

            const vector from = (prev == -1) ? Ce[cur] : Ce[prev];
            const vector to = (next == -1) ? Ce[cur] : Ce[next];

            t[cur] = (to - from)/(mag(to - from) + VSMALL);

            if (next == -1 || visited[next])
            {
                break;
            }

            prev = cur;
            cur = next;
        }
    }

    return t;
}

#endif // OPENFOAM_ORG

// ************************************************************************* //
