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

SourceFiles
    twoDPointCorrectorS4f.C

\*---------------------------------------------------------------------------*/

#ifndef twoDPointCorrectorS4f_H
#define twoDPointCorrectorS4f_H

#include "twoDPointCorrector.H"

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
        explicit twoDPointCorrectorS4f(const polyMesh& mesh);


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
        void correctPoints(pointField& p) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
