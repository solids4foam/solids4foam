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
    Foam::accumulatedStabilisation

Description
    Momentum stabilisation traction for an incremental solid model that moves
    its mesh, which keeps the contributions of the earlier time steps.

    The traction at the faces is

        t = r*(Q & tOld) + phi*dt

    where dt is the contribution of the displacement increment, tOld is the
    traction at the end of the last time step and Q is the rotation of the
    time step. In materials without history, r and phi are 1, so that the
    stabilisation is that of the total displacement and does not depend on the
    size of the time steps.

    The earlier contributions relax with plastic flow or damage, as the elastic
    stiffness that scales them would otherwise carry a part of the load:

        r = exp(-lambda)
        phi = (1 - r)/lambda
        lambda = (1 - g)*2*mu*|de|/|s|

    where |de| is the magnitude of the deviatoric strain increment, |s| is that
    of the deviatoric stress, mu is the elastic shear modulus and g is the
    ratio of the stress increment to the elastic one, limited to 0 to 1. This
    is the rate at which the stress relaxes in J2 plasticity. lambda is at most
    50, so that it is finite where the stress vanishes. It is that of the last
    time step, so that it does not change within a time step.

    lambda is zero in the cells of laws that declare no persistent state.

    mu is taken from the implicit stiffness and the bulk modulus, as for
    isotropic elasticity: impK = kappa + 4/3*mu.

    The traction and lambda are written for a restart.

SourceFiles
    accumulatedStabilisation.C

\*---------------------------------------------------------------------------*/

#ifndef accumulatedStabilisation_H
#define accumulatedStabilisation_H

#include "volFields.H"
#include "surfaceFields.H"
#include "boolList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                  Class accumulatedStabilisation Declaration
\*---------------------------------------------------------------------------*/

class accumulatedStabilisation
{
    // Private data

        //- Reference to the mesh
        const fvMesh& mesh_;

        //- Numbers of internal faces and of all faces, to notice a change of
        //  the topology, as the data below is not mapped
        const label nInternalFaces_;
        const label nFaces_;

        //- Cells of the laws that keep history
        const boolList historyCells_;

        //- Elastic shear modulus in the cells
        const scalarField mu_;

        //- Stress at the end of the last time step
        symmTensorField sigmaOld_;

        //- Traction at the end of the last time step
        surfaceVectorField tractionOld_;

        //- The same, as it is kept and written.
        //  The traction changes sign with the orientation of its face.
        //  decomposePar turns faces round: it changes the sign of a surface
        //  vector field for this on foam-extend only. On the other variants,
        //  the product with the face normal is kept, as it has no orientation
#ifdef OPENFOAM_NOT_EXTEND
        surfaceTensorField traction_;
#else
        surfaceVectorField traction_;
#endif

        //- Relaxation of the last time step
        volScalarField lambda_;


    // Private Member Functions

        //- Rotation of a time step from the gradient of its displacement
        //  increment, from the spin at the middle of the step
        static tensor stepRotation(const tensor& gradDD);

        //- Rotate vectors with the steps at their faces
        static void rotate(vectorField& t, const tensorField& gradDD);

        //- Relax the earlier contributions t, and add those of the increment
        static void relaxAndAdd
        (
            vectorField& t,
            const scalarField& lambda,
            const vectorField& dt
        );

        //- Read object for a field that a continued run needs
        IOobject restartIO(const word& name, const bool write) const;

        //- Set lambda from the increments of the time step
        void updateLambda
        (
            const volTensorField& gradDD,
            const volSymmTensorField& sigma
        );

        //- Disallow default bitwise copy construct
        accumulatedStabilisation(const accumulatedStabilisation&);

        //- Disallow default bitwise assignment
        void operator=(const accumulatedStabilisation&);


public:

    // Constructors

        //- Construct from the stress, the implicit stiffness, the bulk
        //  modulus, and the cells whose law keeps history. The fields are
        //  written for a restart if asked
        accumulatedStabilisation
        (
            const volSymmTensorField& sigma,
            const volScalarField& impK,
            const volScalarField& kappa,
            const boolList& historyCells,
            const bool writeRestart
        );


    // Member Functions

        //- Stabilisation traction, from the contribution of the displacement
        //  increment and its gradient
        tmp<surfaceVectorField> traction
        (
            const surfaceVectorField& increment,
            const volTensorField& gradDD
        ) const;

        //- Keep the traction at the end of the time step, before the mesh
        //  moves
        void endTimeStep
        (
            const surfaceVectorField& increment,
            const volTensorField& gradDD,
            const volSymmTensorField& sigma
        );

        //- Store the kept traction on the moved mesh
        void storeTraction();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
