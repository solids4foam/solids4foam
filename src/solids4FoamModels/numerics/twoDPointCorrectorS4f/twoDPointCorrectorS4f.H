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
    Foam::twoDPointCorrectorS4f

Description
    Applies OpenFOAM's twoDPointCorrector, the 2-D correction of a mesh
    motion point field, in a way that works in parallel when some processors
    hold no cells of the mesh, e.g. with a coupled fluid-solid decomposition.

    OpenFOAM's corrector finds the plane normal from the local empty or wedge
    faces and stops if there are none, so it is applied only on processors
    holding cells; the others have nothing to correct. Every processor
    evaluates polyMesh::geometricD() first: its lazy evaluation is collective
    and, on OpenFOAM.com, is repeated after mesh motion, so it would otherwise
    be reached only by the processors that correct points and deadlock.

    correctPoints must therefore be called on every processor.

\*---------------------------------------------------------------------------*/

#ifndef twoDPointCorrectorS4f_H
#define twoDPointCorrectorS4f_H

#include "twoDPointCorrector.H"
#include "polyMesh.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                   Class twoDPointCorrectorS4f Declaration
\*---------------------------------------------------------------------------*/

class twoDPointCorrectorS4f
{
    // Private Data

        //- Reference to the mesh
        const polyMesh& mesh_;

        //- OpenFOAM's corrector, applied on processors holding cells
        const twoDPointCorrector corrector_;


    // Private Member Functions

        //- No copy construct
        twoDPointCorrectorS4f(const twoDPointCorrectorS4f&) = delete;

        //- No copy assignment
        void operator=(const twoDPointCorrectorS4f&) = delete;


public:

    // Constructors

        //- Construct from mesh
        explicit twoDPointCorrectorS4f(const polyMesh& mesh)
        :
            mesh_(mesh),
            corrector_(mesh)
        {}


    //- Destructor
    ~twoDPointCorrectorS4f() = default;


    // Member Functions

        //- Is 2-D correction required, i.e. is the mesh a wedge or slab
        bool required() const
        {
            return corrector_.required();
        }

        //- Correct the motion points; collective, so it must be called on
        //  every processor
        void correctPoints(pointField& p) const
        {
            // Evaluate the mesh directions on every processor: the
            // evaluation is collective and OpenFOAM's corrector first reaches
            // it inside its loop over the edges normal to the plane, which a
            // processor with no cells never enters
            (void) mesh_.geometricD();

            // OpenFOAM's corrector stops on a processor with no empty or
            // wedge faces ("Cannot determine normal vector from patches"),
            // and such a processor has no points to correct
            if (mesh_.nCells())
            {
                corrector_.correctPoints(p);
            }
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
