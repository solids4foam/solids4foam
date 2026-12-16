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
    fluidSolidInterface

Description
    Virtual base class for fluid-solid interface coupling.

    Each interface pairs a solid patch with a fluid patch, or, with
    fluidPatch none, with an immersed body of the fluid (see
    fsiImmersedInterface), which the solid patch drives and from which it
    takes the traction; an immersed interface needs no mapping and does not
    move the fluid mesh.

Author
    Zeljko Tukovic, FSB Zagreb.
    Philip Cardiff, UCD.
    Extended to multiple interfaces by Danial Khazaei

SourceFiles
    fluidSolidInterface.C

\*---------------------------------------------------------------------------*/

#ifndef fluidSolidInterface_H
#define fluidSolidInterface_H

#include "physicsModel.H"
#include "IOdictionary.H"
#include "dynamicFvMesh.H"
#include "autoPtr.H"
#include "runTimeSelectionTables.H"
#include "fluidModel.H"
#include "solidModel.H"
#include "dynamicFvMesh.H"
#include "interfaceToInterfaceMapping.H"
#include "fsiImmersedInterface.H"
#include "fluidMeshMotionCoupler.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class fluidSolidInterface Declaration
\*---------------------------------------------------------------------------*/

class fluidSolidInterface
:
    public physicsModel,
    public IOdictionary
{
    // Private data

        //- FSI properties dictionary
        dictionary& fsiProperties_;

        //- Flow solver
        autoPtr<fluidModel> fluid_;

        //- Solid solver
        autoPtr<solidModel> solid_;

        //- Solid interface patch names
        wordList solidPatchNames_;

        //- Fluid interface patch Names
        wordList fluidPatchNames_;

        //- Solid interface patch indices
        labelList solidPatchIndices_;

        //- Fluid interface patch indices
        labelList fluidPatchIndices_;

        //- Number of global poly patches
        label nGlobalPatches_;

        //- Mapping objects for passing fields between the pairs of solid and
        //  fluid interfaces
        //  e.g. this could be RBF or GGI or a direct map or other
        //  Unset for the immersed interfaces
        mutable PtrList<interfaceToInterfaceMapping> interfaceToInterfaceList_;

        //- Is each interface immersed: the solid interface patch drives an
        //  immersed body of the fluid (fluidPatch none), and there is no
        //  fluid patch and no mapping
        List<bool> immersedInterfaces_;

        //- Immersed interfaces, unset for the interfaces with a fluid patch
        PtrList<fsiImmersedInterface> immersedInterfaceList_;

        //- Global patches of the closure patches of the immersed interfaces
        PtrList<PtrList<globalPolyPatch>> immersedClosurePatches_;

        //- Outer correction loop stoping tolerance
        const scalar outerCorrTolerance_;

        //- Maximal number of outer correctors
        const label nOuterCorr_;

        //- Allow unconverged coupling steps to be accepted
        const Switch allowUnconvergedCoupling_;

        //- Optional additional mesh correction step after FSI loop
        const Switch additionalMeshCorrection_;

        //- Fsi coupling on/off
        Switch coupled_;

        //- Optional: enable coupling after specified time
        const scalar couplingStartTime_;

        //- Predictor on/off: move the fluid interface with the full solid
        //  predictor displacement, rather than the relaxed one, in the first
        //  FSI iteration of each time-step. The interface displacement is an
        //  increment within the time-step, so a relaxed first iteration makes
        //  the interface stop, or with backward time differencing reverse, as
        //  seen by the fluid, and on cases with a strong added-mass effect the
        //  resulting fluid force can make the solid diverge (#489). It
        //  requires the solid predictor (predictSolid), without which the
        //  first residual is zero. Defaults to on
        const Switch predictor_;

        //- Current time step index
        mutable label curTimeIndex_;

        //- Interface deformation limit
        const scalar interfaceDeformationLimit_;

        //- List of fluid zones point displacements
        List<vectorField> fluidZonesPointsDispls_;

        //- List of fluid zones ref. point displacements
        List<vectorField> fluidZonesPointsDisplsRef_;

        //- List of fluid zones previous point displacements
        List<vectorField> fluidZonesPointsDisplsPrev_;

        //- List of solid zones point displacements
        List<vectorField> solidZonesPointsDispls_;

        //- List of solid zones ref. point displacements
        List<vectorField> solidZonesPointsDisplsRef_;

        //- List of fluid zones face tractions
        List<vectorField> fluidZonesTractions_;

        //- List of fluid zones reference face tractions
        List<vectorField> fluidZonesTractionsRef_;

        //- List of solid zones face tractions mapped from the fluid
        List<vectorField> solidZonesTractions_;

        //- List of solid zones reference face tractions
        List<vectorField> solidZonesTractionsRef_;

        //- List of interfaces point displacements
        List<vectorField> interfacesPointsDispls_;

        //- List of interfaces ref. point displacements
        List<vectorField> interfacesPointsDisplsPrev_;

        //- Incremental or absolute residual calculation approach
        const Switch incrementalResiduals_;

        //- Require all residual measures to satisfy the tolerance instead of
        //  using the legacy minimum-based combination
        const Switch requireAllResidualMeasures_;

        //- Optional absolute interface residual tolerance [m]: a step is also
        //  converged if the maximum point residual (displacement-increment
        //  mismatch if incrementalResiduals) is below it. Disabled if not
        //  positive.
        const scalar outerCorrAbsoluteTolerance_;

        //- Transfer the fluid viscous traction and pressure separately, and
        //  apply the pressure along the solid face normals, instead of
        //  transferring the total fluid traction. The interface-mean
        //  pressure is applied exactly on the solid faces and only the
        //  variation about it is interpolated, so a fluid interface that
        //  does not reproduce the solid surface (faceted or chamfered edges,
        //  a different area) no longer turns the mean pressure into a
        //  spurious net load
        const Switch separatePressureTransfer_;

        //- Pressure-change tolerance for Robin interfaces: the normalised
        //  change in interface pressure between FSI iterations. The default
        //  is 10*outerCorrTolerance, as for the kinematic residual below;
        //  the pressure change is normalised by the largest interface
        //  pressure norm in the time step, so on cases with a large mean
        //  interface pressure the relative residual bottoms out at the
        //  floors of the inner solvers
        const scalar robinPressureTolerance_;

        //- Tolerance for the Robin kinematic residual: the interface flux
        //  relative to the mesh motion (leakage), normalised by the
        //  throughput plus the interface motion flux (at least the optional
        //  reference flux, see robinFluxReferenceVelocity_); it is only
        //  tested if the Robin condition is kinematically consistent with the
        //  mesh motion, otherwise it is reported
        const scalar robinFluxTolerance_;

        //- Robin convergence test: residual (default) requires the latest
        //  displacement, pressure-change and kinematic residuals to satisfy
        //  their tolerances; iterationError also estimates the remaining
        //  iteration error from the observed contraction rates, requires it
        //  for slowly contracting iterations, stops early for quickly
        //  contracting ones and accepts stalled iterations close to the
        //  tolerances
        const word robinConvergence_;

        //- Contraction rate at or above which a residual below its
        //  tolerance must also satisfy the iteration-error estimate
        const scalar robinSlowRate_;

        //- Contraction rate at or above which the iterations are stalled
        const scalar robinStallRate_;

        //- Number of successive contraction rates used to detect a stall
        const label robinStallIterations_;

        //- A stall is accepted as converged if the residuals are within this
        //  factor of their tolerances (inner-solver floors); otherwise the
        //  iterations continue
        const scalar robinStallToleranceFactor_;

        //- Optional reference velocity for the Robin kinematic residual: the
        //  leakage is normalised by at least this velocity times the Robin
        //  interface area, so that a flow at or near rest (no throughput and
        //  no interface motion) does not leave the residual without a scale;
        //  0 (default) disables the floor
        const scalar robinFluxReferenceVelocity_;

        //- Optional reference pressure for the Robin pressure residual (in
        //  the units of the fluid solution pressure): the pressure change is
        //  normalised by at least this pressure; 0 (default) disables the
        //  floor
        const scalar robinPressureReference_;

        //- Robin-condition flag for each interface
        List<bool> robinInterfaces_;

        //- Pressure at the previous FSI iteration on each Robin interface
        List<scalarField> robinPressurePrev_;

        //- Largest pressure norm in the current time step per interface
        List<scalar> maxRobinPressureNorm_;

        //- Current maximum normalized Robin pressure residual
        scalar robinPressureResidual_;

        //- Current maximum normalized Robin leakage-flux residual
        scalar robinFluxResidual_;

        //- Largest boundary-throughput plus interface-motion flux in the
        //  current time step
        scalar maxRobinKinematicNorm_;

        //- Residual histories of the current time step: displacement,
        //  pressure and kinematic residuals
        DynamicList<scalar> robinDispHistory_;
        DynamicList<scalar> robinPressureHistory_;
        DynamicList<scalar> robinFluxHistory_;

        //- Robin convergence state of the latest FSI iteration: 0 not
        //  converged, 1 converged, 2 stalled within the stall tolerance
        label robinConvergenceState_;

        //- Are all Robin conditions kinematically consistent with the mesh
        //  motion (then the leakage is used as a kinematic residual)
        bool robinKinematicConsistency_;

        //- Has the warning about relaxed Robin coupling been issued
        bool robinRelaxationWarned_;

        //- Have the fields been initialised once, i.e. is the base-class
        //  constructor, which calls initializeFields() before the derived
        //  coupling interface exists, finished
        bool fieldsInitialized_;

        //- Has the hint about the Robin reference scales been issued
        bool robinReferenceHintIssued_;

        //- List of current FSI residuals
        List<vectorField> residuals_;

        //- List of Previous FSI residuals
        List<vectorField> residualsPrev_;

        //- List of maximal residuals norm
        List<scalar> maxResidualsNorm_;

        //- List of maximal interfaces displacements norm
        List<scalar> maxIntsDisplsNorm_;

        //- Outer corrector
        label outerCorr_;

        //- Switch to enable writing o FSI residual to file
        const Switch writeResidualsToFile_;

        //- Residual file pointer
        autoPtr<OFstream> residualFilePtr_;

        //- Interpolator update frequency
        label interpolatorUpdateFrequency_;

        //- List of accumulated fluid side interfaces displacements
        mutable PtrList<vectorIOField>
        accumulatedFluidInterfacesDisplacementsList_;

        //- Coupler passing the interface motion to the fluid mesh motion
        //  solver
        autoPtr<fluidMeshMotionCoupler> fluidMeshMotionPtr_;

    // Private Member Functions

        //- Calculate interface-to-interface list
        void calcInterfaceToInterfaceList() const;

        //- Create the immersed interfaces from the immersedInterfaces
        //  dictionary
        void makeImmersedInterfaces();

        //- Points of a solid global patch at the start of the time step:
        //  the mesh patch points, plus the old total displacement for a
        //  solid that does not move its mesh; or the current points, with
        //  the current total displacement
        tmp<pointField> solidZonePointsOld
        (
            const globalPolyPatch& gp,
            const bool current = false
        ) const;

        //- Set the points at the start of the time step of the immersed
        //  interfaces
        void updateImmersedInterfacePoints0();

        //- Accumulated fluid interfaces displacements
        void calcAccumulatedFluidInterfacesDisplacements() const;

        //- Return accumulated interfaces displacements
        PtrList<vectorIOField>& accumulatedFluidInterfacesDisplacements();

        //- Disallow default bitwise copy construct
        fluidSolidInterface(const fluidSolidInterface&);

        //- Disallow default bitwise assignment
        void operator=(const fluidSolidInterface&);

protected:
    // Protected Member Functions

        //- Return the fluid mesh motion coupler, creating it on first use
        fluidMeshMotionCoupler& fluidMeshMotion();

        //- Update the coupled switch based on the couplingStartTime
        bool updateCoupled();

        //- Is it a new time step? This function return true the first time
        //  it is called in a time step
        bool newTimeStep() const;

        //- Stop if the fluid velocity on a coupled interface patch is a
        //  static condition (fixedValue or noSlip), which ignores the
        //  interface motion. Called by the selector for the couplings that
        //  move the fluid interface with the solid
        void checkFluidInterfaceVelocity();

        //- Return sub-dictionary
        dictionary& fsiProperties()
        {
            return fsiProperties_;
        }

        //- Return true if the current residuals satisfy all active criteria
        bool couplingConverged(const scalar displacementResidual) const;

        //- Return the current normalized Robin pressure residual
        scalar robinPressureResidual() const
        {
            return robinPressureResidual_;
        }

        //- Return the current normalized Robin leakage-flux residual
        scalar robinFluxResidual() const
        {
            return robinFluxResidual_;
        }

        //- Return the Robin convergence state of the latest iteration
        label robinConvergenceState() const
        {
            return robinConvergenceState_;
        }

        //- Write the residuals of the latest FSI iteration to the residual
        //  file (master only)
        void writeResidualLine(const scalar residualNorm);

        //- Evaluate the Robin convergence state from the residual histories
        void evaluateRobinConvergence();

        //- Return true if any interface uses a Robin pressure condition
        bool hasRobinInterface() const;

public:

    //- Runtime type information
    TypeName("fluidSolidInterface");


    // Declare run-time constructor selection table

        declareRunTimeSelectionTable
        (
            autoPtr,
            fluidSolidInterface,
            dictionary,
            (
                Time& runTime,
                const word& region
            ),
            (runTime, region)
        );


    // Constructors

        //- Construct from components
        fluidSolidInterface
        (
            const word& type,
            Time& runTime,
            const word& region = dynamicFvMesh::defaultRegion
        );


    // Selectors

        //- Select constructed from fluid and solid meshes
        static autoPtr<fluidSolidInterface> New
        (
            Time& runTime,
            const word& region
        );


    // Destructor

        virtual ~fluidSolidInterface();


public:


    // Member Functions

        // Access

            //- Return reference to the fluid mesh
            dynamicFvMesh& fluidMesh()
            {
                return fluid_().mesh();
            }

            //- Return const reference to the fluid mesh
            const dynamicFvMesh& fluidMesh() const
            {
                return fluid_().mesh();
            }

            //- Return reference to the solid mesh
            dynamicFvMesh& solidMesh()
            {
                return solid_().mesh();
            }

            //- Return const reference to the solid mesh
            const dynamicFvMesh& solidMesh() const
            {
                return solid_().mesh();
            }

            //- Return time
            // to-do: consider storing a reference to time
            const Time& runTime() const
            {
                return fluid_().mesh().time();
            }

            //- Return sub-dictionary
            const dictionary& fsiProperties() const
            {
                return fsiProperties_;
            }

            //- Return fluid model
            const fluidModel& fluid() const
            {
                return fluid_();
            }

            //- Return fluid model
            fluidModel& fluid()
            {
                return fluid_();
            }

            //- Return solid model
            const solidModel& solid() const
            {
                return solid_();
            }

            //- Return solid model
            solidModel& solid()
            {
                return solid_();
            }

            //- Return solid patch indices
            const labelList& solidPatchIndices() const
            {
                return solidPatchIndices_;
            }

            //- Return fluid patch indices
            const labelList& fluidPatchIndices() const
            {
                return fluidPatchIndices_;
            }

            //- Return number of global poly patches
            const label& nGlobalPatches() const
            {
                return nGlobalPatches_;
            }

            //- Return the number of fluid-solid interfaces
            label nInterfaces() const
            {
                return nGlobalPatches_;
            }

            //- Is the interface immersed (no fluid patch)?
            bool immersedInterface(const label interfaceI) const
            {
                return immersedInterfaces_[interfaceI];
            }

            //- Is any interface immersed?
            bool anyImmersedInterface() const;

            //- Return the fluid zone (global patch) of an interface; for an
            //  immersed interface, the solid zone, which the immersed
            //  surface follows point by point
            const standAlonePatch& fluidZone(const label interfaceI) const;

            //- Return the solid zone (global patch) of an interface
            const standAlonePatch& solidZone(const label interfaceI) const;

            //- Return the name of the fluid side of an interface, for
            //  reports: the fluid patch name, or the immersed body name
            word fluidInterfaceName(const label interfaceI) const;

            //- Return the total traction (viscous and pressure) exerted by
            //  the fluid on the faces of the fluid zone of an interface; for
            //  an immersed interface, minus the traction on the solid faces
            //  from the immersed boundary
            virtual tmp<vectorField> fluidZoneTraction
            (
                const label interfaceI
            ) const;

            //- Return outer corrector loop tolerance
            scalar outerCorrTolerance() const
            {
                return outerCorrTolerance_;
            }

            //- Return max numter of outer correctors
            label nOuterCorr() const
            {
                return nOuterCorr_;
            }

            //- Allow unconverged coupling steps to be accepted
            const Switch& allowUnconvergedCoupling() const
            {
                return allowUnconvergedCoupling_;
            }

            //- Return reference to writeResidualToFile switch
            const Switch& writeResidualsToFile() const
            {
                return writeResidualsToFile_;
            }

            //- Return reference to the residualFile
            OFstream& residualFile();

            //- Is it fluid and solid coupled
            const Switch& coupled() const
            {
                return coupled_;
            }

            //- Is it fluid and solid coupled
            Switch& coupled()
            {
                return coupled_;
            }

            //- Return predictor switch
            const Switch& predictor() const
            {
                return predictor_;
            }

            //- Return relaxation factor
            scalar interfaceDeformationLimit() const
            {
                return interfaceDeformationLimit_;
            }

            //- Return fluid zones points displacements
            List<vectorField>& fluidZonesPointsDispls()
            {
                return fluidZonesPointsDispls_;
            }

            //- Return fluid zones ref. points displacements
            List<vectorField>& fluidZonesPointsDisplsRef()
            {
                return fluidZonesPointsDisplsRef_;
            }

            //- Return fluid zones previous points displacements
            List<vectorField>& fluidZonesPointsDisplsPrev()
            {
                return fluidZonesPointsDisplsPrev_;
            }

            //- Return solid zones points displacements
            List<vectorField>& solidZonesPointsDispls()
            {
                return solidZonesPointsDispls_;
            }

            //- Return solid zones ref. points displacements
            List<vectorField>& solidZonesPointsDisplsRef()
            {
                return solidZonesPointsDisplsRef_;
            }

            //- Return interfaces points displacements
            List<vectorField>& interfacesPointsDispls()
            {
                return interfacesPointsDispls_;
            }

            //- Return fluid zones face tractions
            List<vectorField>& fluidZonesTractions()
            {
                return fluidZonesTractions_;
            }

            //- Return fluid zones reference face tractions
            List<vectorField>& fluidZonesTractionsRef()
            {
                return fluidZonesTractionsRef_;
            }

            //- Return solid zones face tractions
            List<vectorField>& solidZonesTractions()
            {
                return solidZonesTractions_;
            }

            //- Return solid zones reference face tractions
            List<vectorField>& solidZonesTractionsRef()
            {
                return solidZonesTractionsRef_;
            }

            //- Return interfaces previous points displacements
            List<vectorField>& interfacesPointsDisplsPrev()
            {
                return interfacesPointsDisplsPrev_;
            }

            //- Return current fsi residuals
            List<vectorField>& residuals()
            {
                return residuals_;
            }

            //- Return previous fsi residuals
            List<vectorField>& residualsPrev()
            {
                return residualsPrev_;
            }

            //- Return current outer iteration
            label& outerCorr()
            {
                return outerCorr_;
            }

            //- Return const current outer iteration
            const label& outerCorr() const
            {
                return outerCorr_;
            }

            //- Return maximal residuals norm
            List<scalar>& maxResidualsNorm()
            {
                return maxResidualsNorm_;
            }

            //- Return const maximal residuals norm
            const List<scalar>& maxResidualsNorm() const
            {
                return maxResidualsNorm_;
            }

            //- Return interfaces displacements norm
            List<scalar>& maxIntsDisplsNorm()
            {
                return maxIntsDisplsNorm_;
            }

            //- Return const interfaces displacements norm
            const List<scalar>& maxIntsDisplsNorm() const
            {
                return maxIntsDisplsNorm_;
            }

            //- Return const access to the interface-to-interface list
            const PtrList<interfaceToInterfaceMapping>&
                interfaceToInterfaceList() const;

            //- Return const access to the additional mesh correction switch
            const Switch& additionalMeshCorrection() const
            {
                return additionalMeshCorrection_;
            }


        // Edit

            //- Return the current force on the interface given the zone and
            //  zone traction field
            vector totalForceOnInterface
            (
                const standAlonePatch& zone, const vectorField& zoneTraction
            ) const;

            //- Update the size of the time-step
            virtual void setDeltaT(Time& runTime);

            //- Evolve the interface
            virtual bool evolve() = 0;

            //- Initialize fields
            virtual void initializeFields();

            //- Update interpolator
            virtual void updateInterpolatorAndGlobalPatches();

            //- Move fluid mesh
            virtual void moveFluidMesh();

            //- Update interface force
            virtual void updateForce();

            //- Update separately interface viscous force and pressure
            virtual void updateViscousForceAndPressure();

            //- Update interface force
            virtual scalar updateResidual();

            //- Update elasticWallPressure boundary condition acceleration, if
            //  found
            virtual void updateElasticWallPressureAcceleration();

            //- Is the fluid interface moved to the solid interface in every
            //  FSI iteration (no under-relaxation or acceleration of the
            //  interface displacement)? The Robin interface flux is then made
            //  consistent with the mesh motion; with a relaxed interface the
            //  mesh motion lags the solid and must not enter the flux
            virtual bool fluidMeshFollowsSolid() const
            {
                return false;
            }

            //- Does the coupling move the fluid interface with the solid? If
            //  so, the selector checks that the fluid velocity condition on
            //  the interface follows the motion
            virtual bool movesFluidInterface() const
            {
                return true;
            }

            //- Does the coupling itself set the fluid velocity on the
            //  interface to the solid velocity, e.g. as part of a monolithic
            //  system? If so, the fluid interface velocity condition is
            //  expected to be fixedValue and is not checked
            virtual bool imposesFluidInterfaceVelocity() const
            {
                return false;
            }

            //- Sync the fluidZonePointsDispl field across processors
            virtual void syncFluidZonePointsDispl
            (
                List<vectorField>& fluidZonesPointsDispls
            );

            //- Write fields
            virtual void writeFields(const Time& runTime);

            //- This function is called at the end of the simulation
            virtual void end();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
