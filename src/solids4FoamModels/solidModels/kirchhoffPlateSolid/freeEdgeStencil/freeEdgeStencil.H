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

Namespace
    Foam::freeEdgeStencil

Description
    Connectivity of the edges along a finite area patch, used by the free
    edge conditions of the Kirchhoff plate model to differentiate along the
    plate edge and to classify its corners.

Author
    Ivan Batistic, FSB.

SourceFiles
    freeEdgeStencil.C

\*---------------------------------------------------------------------------*/

#ifndef freeEdgeStencil_H
#define freeEdgeStencil_H

#include "faPatch.H"
#include "areaFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Namespace freeEdgeStencil Declaration
\*---------------------------------------------------------------------------*/

namespace freeEdgeStencil
{
    //- Cosine of the largest angle between the normals of two consecutive
    //  edges of a smooth plate edge (30 degrees): where the normals of two
    //  edges of the same patch turn by more, the plate has a corner there
    //  and the edges are not differentiated across it
    extern const scalar cornerCos;

    //- For each edge of the patch, the other edges of the patch that share
    //  one of its points and continue the plate edge smoothly: two for an
    //  edge inside the patch, one for an edge at an end of the patch or at a
    //  corner of the plate inside the patch
    labelListList edgeNeighbours(const faPatch& p);

    //- For each edge of the patch, its points that are not shared with
    //  another edge of the patch or that are corners of the plate inside
    //  the patch, i.e. the corners of the plate on the edge
    labelListList edgeEndPoints(const faPatch& p);

    //- Stop with an error if an end of the patch joins another patch with
    //  the same condition for the field without a corner of the plate
    //  between them: the neighbours of an edge are searched for within its
    //  patch, so a smooth plate edge has to be one patch. Stop as well if
    //  it ends on a patch whose condition is neither that one, nor
    //  fixed-value, nor zeroGradient: the corner treatment covers only
    //  these
    void checkPatchEnds(const areaScalarField& fld, const faPatch& p);

    //- Stop with an error if an edge of the patch cannot be differentiated
    //  along the plate edge: it needs two neighbours, or one neighbour and
    //  one corner of the plate. A smooth plate edge that holds a single
    //  edge between two corners has neither
    void checkEdgeStencils
    (
        const faPatch& p,
        const labelListList& nbrs,
        const labelListList& ends
    );

    //- True if the point lies on another patch where the field fixes its
    //  value, i.e. the corner joins a clamped or supported edge. Any
    //  fixed-value condition counts, whatever its value: the free edge
    //  conditions take the displacement not to vary along that edge, and a
    //  warning is issued once if that patch holds non-uniform values
    bool fixesValueAtPoint
    (
        const areaScalarField& fld,
        const faPatch& p,
        const label pointI
    );

    //- Largest magnitude of the field at the point on the edges of the
    //  other patches that fix its value; zero if there is no such patch
    scalar maxMagFixedValueAtPoint
    (
        const areaScalarField& fld,
        const faPatch& p,
        const label pointI
    );

    //- Unit tangent of each edge of the patch, oriented consistently along
    //  each chain of connected edges so that the edge values can be
    //  differentiated along the patch
    vectorField edgeTangents(const faPatch& p, const labelListList& nbrs);

} // End namespace freeEdgeStencil

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
