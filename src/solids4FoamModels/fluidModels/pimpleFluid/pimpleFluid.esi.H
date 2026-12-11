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
    pimpleFluid

Description
    pimpleFoam fluid model from OpenFOAM-v2012.

Author
    Ported by Philip Cardiff, UCD.
    Extension to Robin coupling and thermal analysed by Zeljko Tukovic, Zagreb.

SourceFiles
    pimpleFluid.esi.C

\*---------------------------------------------------------------------------*/

#ifndef pimpleFluid_H
#define pimpleFluid_H

#include "fluidModel.H"
#include "singlePhaseTransportModel.H"
#include "turbulentTransportModel.H"
#include "CorrectPhi.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace fluidModels
{

/*---------------------------------------------------------------------------*\
                        Class pimpleFluid Declaration
\*---------------------------------------------------------------------------*/

class pimpleFluid
:
    public fluidModel
{
    // Private data

        //- Pointer to the velocity surface field
        autoPtr<surfaceVectorField> Uf_;

        //- rAU field
        volScalarField rAU_;

        //- Reference pressure cell
        label pRefCell_;

        //- Reference pressure value
        scalar pRefValue_;

        //- Transport model
        singlePhaseTransportModel laminarTransport_;

        //- Turbulence model
        autoPtr<incompressible::turbulenceModel> turbulence_;

        //- Fluid density [kg/m3]
        dimensionedScalar rho_;

        //- Correct phi flag
        const bool correctPhi_;

        //- Check Courant number flag
        const bool checkMeshCourantNo_;

        // Move mesh in the outer corrector loop flag
        const bool moveMeshOuterCorrectors_;

        //- Build the Robin FSI interface flux from the old wall velocity
        //  (true) rather than the old fluid face velocity Uf (false). The
        //  latter carries any fluid-wall velocity mismatch over to the next
        //  time step, so interface leakage accumulates
        const bool robinFluxFromWallVelocity_;

        //- Build the explicit part of the Robin interface flux from the mesh
        //  flux, so that the converged interface flux equals the mesh flux
        //  (no leakage through the moving wall), as for a Dirichlet velocity
        //  condition
        const bool robinKinematicConsistency_;

        //- Patches with a fixed pressure and one of two kinds of velocity
        //  condition. (1) A condition that fixes the boundary value:
        //  fixedValue, or mixed (including a mixed condition with a zero
        //  value fraction, i.e. a prescribed normal gradient). There
        //  constrainHbyA sets HbyA_b = U_b, and the flux is
        //  U_b.S_f - rAU snGrad(p)|S_f|, which differs from the boundary
        //  velocity flux by a term proportional to the time-step; on these
        //  patches HbyA_b carries the pressure gradient of the boundary cell,
        //  so the flux is the boundary velocity flux to O(rAU h), i.e.
        //  O(deltaT h): formally first order in time at a fixed mesh, with a
        //  coefficient that vanishes with h (the same order as a standard
        //  fixed-pressure outlet). (2) A fixedGradient condition, or one
        //  derived from it, which does not fix the value. There HbyA_b is
        //  the cell value, and the flux that of the cell-centre velocity, an
        //  O(h) flux error that becomes an O(h^2/deltaT) pressure error in
        //  the boundary cells; on these patches the increment
        //  (U_b - U_P).S_f = (snGrad(U)/deltaCoeffs).S_f is added to the
        //  flux. Other velocity conditions, e.g. inletOutlet, are rejected.
        //  Read from the PIMPLE dictionary; empty by default
        labelList fluxConsistentPatches_;

        //- Cumulative continuity errors
        scalar cumulativeContErr_;

        //- Solve energy equation
        Switch solveEnergyEq_;

        //- Temperature field
        autoPtr<volScalarField> TPtr_;

        //- Thermal conductivity field
        autoPtr<volScalarField> lambdaEffPtr_;

    // Private Member Functions

        //- Correct phi function
        void correctPhi();

        //- Solve pressure equation
        void solvePEqn
        (
            const scalar& UUrf,
            const fvVectorMatrix& ddtUEqn,
            const fvVectorMatrix& HUEqn
        );

        //- Update phi for Robin FSI boundary conditions
        void updateRobinFsiInterface(surfaceScalarField& phiHbyA);

        //- Add the gradient flux of the movingWallPressure patches
        void addMovingWallPressureFlux(surfaceScalarField& phiHbyA);

        //- Set phiHbyA on fluxConsistentPatches to
        //  (U_b + rAtU_b grad(p)_P).S_f, or add (U_b - U_P).S_f where the
        //  velocity condition is a fixedGradient
        void correctFluxConsistentPatches
        (
            surfaceScalarField& phiHbyA,
            const volScalarField& rAtU
        ) const;

        //- Solve energy equation if requred
        void solveEnergyEq();

        //- Return Boussinesq momentu source term
        tmp<volVectorField> boussinesqMomentumSource() const;

        //- Disallow default bitwise copy construct
        pimpleFluid(const pimpleFluid&);

        //- Disallow default bitwise assignment
        void operator=(const pimpleFluid&);


public:

    //- Runtime type information
    TypeName("pimpleFluid");

    // Constructors

        //- Construct from components
        pimpleFluid
        (
            Time& runTime,
            const word& region = dynamicFvMesh::defaultRegion
        );


    // Destructor

        virtual ~pimpleFluid()
        {}


    // Member Functions

        // Access

            //- Patch viscous force (N/m2)
            virtual tmp<vectorField> patchViscousForce
            (
                const label patchID
            ) const;

            //- Patch pressure force (N/m2)
            virtual tmp<scalarField> patchPressureForce
            (
                const label patchID
            ) const;

            //- Set temperature and heat flux at specified patch
            virtual void setTemperatureAndHeatFlux
            (
                fvPatchScalarField& patch,
                const scalarField& temperature,
                const scalarField& heatFlux
            );

            //- Set temperature and heat flux at specified patch
            virtual void setTemperatureAndHeatFlux
            (
                const label interfaceI,
                const label patchID,
                const scalarField& faceZoneTemperature,
                const scalarField& faceZoneHeatFlux
            );

            //- Set temperature and heat flux at specified patch
            virtual void setEqInterHeatTransferCoeff
            (
                fvPatchScalarField& patch,
                const scalarField& heatTransferCoeff
            );

            //- Set eq interface heat transfer coeff at specified patch
            virtual void setEqInterHeatTransferCoeff
            (
                const label interfaceI,
                const label patchID,
                const scalarField& faceZoneHeatTransferCoeff
            );

            //- Patch temperature
            virtual tmp<scalarField> patchTemperature
            (
                const label patchID
            ) const;

            //- Patch heat flux (W/m2)
            virtual tmp<scalarField> patchHeatFlux(const label patchID) const;

            //- Patch heat transfer coefficient
            virtual tmp<scalarField> patchHeatTransferCoeff
            (
                const label patchID
            ) const;

        // Edit

            //- Evolve the fluid model
            virtual bool evolve();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fluidModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
