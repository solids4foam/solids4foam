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

#include "twoDPointCorrectorS4f.H"
#include "polyMesh.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::twoDPointCorrectorS4f::twoDPointCorrectorS4f(const polyMesh& mesh)
:
    mesh_(mesh),
    corrector_(mesh)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::twoDPointCorrectorS4f::correctPoints(pointField& p) const
{
    // Evaluate the mesh directions on every processor: the evaluation is
    // collective and OpenFOAM's corrector first reaches it inside its loop
    // over the edges normal to the plane, which a processor with no cells
    // never enters
    (void) mesh_.geometricD();

    // OpenFOAM's corrector stops on a processor with no empty or wedge faces
    // ("Cannot determine normal vector from patches"), and such a processor
    // has no points to correct
    if (mesh_.nCells())
    {
        corrector_.correctPoints(p);
    }
}


// ************************************************************************* //
