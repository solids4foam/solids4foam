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
    newtonQuasiMonolithicCouplingInterface

Description
    Monolithic fluid-solid interaction solver with Newton-Raphson solution
    algorithm, based on the quasi-monolithic approach described by Jaiman and
    Joshi, 2022, Computational Mechanics of Fluid-Structure Interaction
    Computational Methods for Coupled Fluid-Structure Analysis.

    The approach implemented here is a finite volume version of the method
    described in Algorithm 2 of Chapter 6 in Jaiman and Joshi.

    This "quasi" monolithic approach solves for velocity and pressure in the
    fluid domain and velocity in the solid domain in the same linearised
    monolithic system.

Author
    Philip Cardiff, UCD. All rights reserved.

SourceFiles
    newtonQuasiMonolithicCouplingInterface.C

\*---------------------------------------------------------------------------*/

#ifndef newtonQuasiMonolithicCouplingInterface_H
#define newtonQuasiMonolithicCouplingInterface_H

#include "fluidSolidInterface.H"
#include "foamPetscSnesHelper.H"
#include "foamPetscSnesSolver.H"
#include "labelPairHashes.H"
#include "colouredFiniteDifferenceJacobian.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace fluidSolidInterfaces
{

/*---------------------------------------------------------------------------*\
                        Class newtonQuasiMonolithicCouplingInterface Declaration
\*---------------------------------------------------------------------------*/

class newtonQuasiMonolithicCouplingInterface
:
    public fluidSolidInterface,
    public petscSnesSystem
{
    // Private enumerations and typedefs

        //- Residual blocks of the per-block Newton convergence test
        enum convergenceBlock
        {
            MOMENTUM_BLOCK,
            CONTINUITY_BLOCK,
            FLUID_BLOCK,
            SOLID_BLOCK,
            N_CONVERGENCE_BLOCKS
        };

        //- A value for each block of the per-block convergence test
        typedef FixedList<scalar, N_CONVERGENCE_BLOCKS> blockScalarList;


    // Private data

        //- Scale factor for the fluid equations to preserve the condition
        //  number of the monlithic system
        const scalar fluidSystemScaleFactor_;

        //- Scale factor for the solid equations to preserve the condition
        //  number of the monlithic system
        const scalar solidSystemScaleFactor_;

        //- Pass the viscous stress from the fluid to the solid
        //  Defaults to yes
        const Switch passViscousStress_;

        //- Transfer the fluid interface forces to the solid with the
        //  transpose of the solid-to-fluid velocity transfer, instead of
        //  interpolating the traction, so that the total interface force and
        //  power are conserved on a non-conformal interface. The solid
        //  applies the traction on the undeformed face areas. Defaults to no
        const Switch conservativeTractionTransfer_;

        //- Report interface normal flux defect diagnostics
        const Switch interfaceFluxDiagnostics_;

        //- Difference between the mapped and the stored mesh-motion
        //  interface face displacement at the start of the coupling; the
        //  face displacement itself now follows the offset point
        //  displacement (#697), so this records that the offsets are set
        autoPtr<vectorField> interfaceDOffsetPtr_;

        //- Offset subtracted from the mapped solid interface point
        //  displacement on the local fluid patch points
        autoPtr<vectorField> interfacePointDOffsetPtr_;

        //- Is the fluid mesh moved by a solid model (motionSolver
        //  solids4foamSolidModel)? Otherwise, it is moved by an OpenFOAM
        //  motion solver through the fluid mesh motion coupler
        bool solidModelMeshMotion_;

        //- For an OpenFOAM motion solver: the fluid interface point
        //  displacement from the reference points (points0), which the mesh
        //  is moved to. It is the counterpart of the pointD of a solid model
        //  mesh motion, and is written for restarts
        autoPtr<pointVectorField> interfacePointDPtr_;

        //- For an OpenFOAM motion solver: the reference (points0) positions
        //  of the local fluid interface patch points
        autoPtr<vectorField> interfacePoints0Ptr_;

        //- For an OpenFOAM motion solver: the solid interface velocity
        //  mapped to the local fluid interface patch faces
        vectorField interfaceU_;

        //- Solid zone faces giving the value on each fluid zone face
        mutable autoPtr<labelListList> fluidFaceSolidFacesPtr_;

        //- Weights of the solid zone faces giving each fluid zone face value
        mutable autoPtr<scalarListList> fluidFaceSolidWeightsPtr_;

        //- Fluid zone faces giving the value on each solid zone face
        mutable autoPtr<labelListList> solidFaceFluidFacesPtr_;

        //- Weights of the fluid zone faces giving each solid zone face value
        mutable autoPtr<scalarListList> solidFaceFluidWeightsPtr_;

        //- Accumulated signed leakage from interface flux defect
        scalar accumulatedInterfaceFluxLeakage_;

        //- Number of sub-regions: 2 == fluid + solid
        const label nRegions_;

        //- Pointer to sub-matrices
        Mat* subMatsPtr_;

        //- PETSc index set for the fluid unknowns
        mutable IS isFluid_;

        //- PETSc index set for the fluid velocity unknowns
        mutable IS isFluidVelocity_;

        //- PETSc index set for the fluid pressure unknowns
        mutable IS isFluidPressure_;

        //- PETSc index set for the solid unknowns
        mutable IS isSolid_;

        //- Flag to indicate the fluid index fields have been set
        mutable bool configuredNestedFluidSplit_;

        //- Solver of the monolithic system
        autoPtr<foamPetscSnesSolver> solverPtr_;

        //- Converted monolithic MPIAIJ preconditioner matrix (owned)
        Mat Pmat_;

        //- Solid block of the preconditioning matrix: "compact" (default,
        //  the solid model's component-wise approximation) or
        //  "colouredFiniteDifference" (the Jacobian of the solid residual,
        //  with the interface traction held fixed)
        const word solidJacobian_;

        //- When to recompute the coloured finite-difference solid block:
        //  "adaptive" (default: as deltaTChange, and also when the Krylov
        //  iterations per Newton iteration of a time step exceed
        //  solidJacobianRebuildKrylovRatio times those of the first step after
        //  the last build), "deltaTChange" (once, again at the second step,
        //  and when the time step or the previous time step changes) or
        //  "always" (at every Jacobian evaluation)
        const word solidJacobianRebuild_;

        //- adaptive: ratio of Krylov iterations per Newton iteration to the
        //  reference that triggers a rebuild
        const scalar solidJacobianRebuildKrylovRatio_;

        //- adaptive: reference Krylov iterations per Newton iteration (first
        //  step after the last build; negative: not yet set)
        scalar solidFdKrylovRef_;

        //- adaptive: rebuild requested at the next Jacobian evaluation
        bool solidFdRebuildRequest_;

        //- Print a directional-derivative check of the finite-difference
        //  solid block after each build
        const Switch solidJacobianCheck_;

        //- Coloured finite-difference solid block, created on first use
        autoPtr<colouredFiniteDifferenceJacobian> solidFdJacobianPtr_;

        //- Time step and previous time step at the last build of the
        //  finite-difference solid block
        scalar solidFdJacobianDeltaT_;
        scalar solidFdJacobianDeltaT0_;

        //- Time index at the last build of the finite-difference solid block
        label solidFdJacobianTimeIndex_;

        //- Relative change of the time step or the previous time step that
        //  triggers a rebuild with solidJacobianRebuild deltaTChange
        const scalar solidJacobianRebuildTolerance_;

        //- Largest accepted relative difference of the directional check
        //  made after the first build (a larger one stops the run)
        const scalar solidJacobianCheckTolerance_;

        //- Build time of the finite-difference solid block at the start of
        //  the current time step (automatic: excluded from the trial time)
        scalar solidFdBuildTimeStepStart_;

        //- Is the finite-difference solid block used in the current time
        //  step (fixed for compact/colouredFiniteDifference; chosen per step
        //  for automatic)
        bool useFdSolidJacobian_;

        //- automatic: the block selected by the last trial (used outside the
        //  trial steps)
        bool solidJacobianSelection_;

        //- automatic: initial number of time steps between paired trials;
        //  the interval doubles while the selection does not change
        const label solidJacobianTrialInterval_;

        //- automatic: relative margin by which the other block must be
        //  faster before the selection changes (hysteresis)
        const scalar solidJacobianSwitchMargin_;

        //- automatic: coupled time steps solved, current trial interval,
        //  step of the next trial, and the solve times of the last trial
        label solidJacobianStep_;
        label solidJacobianInterval_;
        label solidJacobianNextTrial_;
        scalar solidJacobianTrialTime_[2];

        //- Per-block Newton convergence test (default; PETSc option
        //  -s4f_block_convergence false selects the PETSc test on the norm
        //  of the scaled coupled residual). The settings below are read from
        //  the PETSc options before each solve
        bool blockConvergence_{true};

        //- Test the fluid momentum and continuity blocks separately
        //  (default), rather than the fluid block as a whole
        bool blockConvergenceSplitFluid_{true};

        //- Take the step reference from the first Newton iteration only
        bool blockConvergenceInitialReference_{false};

        //- Accept a small Newton step (snes_stol) as convergence
        bool blockConvergenceAcceptStol_{false};

        //- SNES step tolerance, used with blockConvergenceAcceptStol_
        scalar blockConvergenceStol_{0};

        //- Relative, absolute and floor tolerances of each block
        blockScalarList blockConvergenceRtol_{0, 0, 0, 0};
        blockScalarList blockConvergenceAtol_{0, 0, 0, 0};
        blockScalarList blockConvergenceFloor_{0, 0, 0, 0};

        //- Step reference of each block: the larger of its unscaled norms at
        //  the first two Newton iterations of the current solve
        blockScalarList blockConvergenceStepRef_{0, 0, 0, 0};

        //- Run reference of each block: the largest step reference of the
        //  converged solves so far in the run
        blockScalarList blockConvergenceRunRef_{0, 0, 0, 0};

        //- Written copy of the run references, read on a restart
        autoPtr<IOdictionary> blockConvergenceRefDictPtr_;


    // Private Member Functions

        //- Select the solid block for the coming time step (solidJacobian
        //  automatic) and rebuild the solver state if it changes
        void selectSolidJacobian();

        //- Record the solve time of the time step just completed and update
        //  the automatic selection after a paired trial
        void recordSolidJacobianSolveTime(const scalar solveTime);

        //- adaptive rebuild: compare the Krylov iterations per Newton
        //  iteration of the time step just solved with the reference
        void checkSolidJacobianQuality();

        //- The blocks that the per-block convergence test checks
        labelList blockConvergenceTested() const;

        //- Read the settings of the per-block convergence test from the
        //  PETSc options, and set up the test for the coming solve
        void setBlockConvergence(SNES snes);

        //- Make the isFluid, isFluidVelocity, isFluidPressure and isSolid
        //  index sets (the name is historical: there is no mesh-motion set)
        void makeIsFluidIsMotionIsSolid() const;

        //- Return isFluid pointer
        IS isFluid() const
        {
            if (isFluid_ == nullptr)
            {
                makeIsFluidIsMotionIsSolid();
            }

            return isFluid_;
        }

        //- Return isFluidVelocity pointer
        IS isFluidVelocity() const
        {
            if (isFluidVelocity_ == nullptr)
            {
                makeIsFluidIsMotionIsSolid();
            }

            return isFluidVelocity_;
        }

        //- Return isFluidPressure pointer
        IS isFluidPressure() const
        {
            if (isFluidPressure_ == nullptr)
            {
                makeIsFluidIsMotionIsSolid();
            }

            return isFluidPressure_;
        }

        //- Return isSolid pointer
        IS isSolid() const
        {
            if (isSolid_ == nullptr)
            {
                makeIsFluidIsMotionIsSolid();
            }

            return isSolid_;
        }

        //- Return the solver of the monolithic system
        foamPetscSnesSolver& solver();

        //- Return the assembly of the fluid region
        const foamPetscMeshAssembly& fluidAssembly() const;

        //- Return the assembly of the solid region
        const foamPetscMeshAssembly& solidAssembly() const;

        //- Return a reference to the mesh motion solver
        foamPetscSnesHelper& motion();

        //- Return a reference to the mesh motion solver cast as a solid
        //  model
        solidModel& motionSolid();

        //- Return the fluid mesh motion interface point displacement: the
        //  pointD of a solid model mesh motion, or interfacePointDPtr_
        pointVectorField& motionPointD();

        //- For an OpenFOAM motion solver: create the interface point
        //  displacement and the reference interface points
        void makeInterfacePointD();

        //- Move the fluid mesh to the mesh motion interface point
        //  displacement
        void updateFluidMesh();

        //- Calculate the interface face transfer addressing and weights in
        //  both directions from the interface-to-interface mapping. For a
        //  conformal interface (directMap), each face has one unit weight;
        //  for a non-conformal interface (AMI), the weights are the face
        //  overlap areas divided by the area of the receiving face
        void calcInterfaceFaceWeights() const;

        //- Return the solid zone faces giving each fluid zone face value
        const labelListList& fluidFaceSolidFaces() const;

        //- Return the weights of the solid zone faces for each fluid face
        const scalarListList& fluidFaceSolidWeights() const;

        //- Return the fluid zone faces giving each solid zone face value
        const labelListList& solidFaceFluidFaces() const;

        //- Return the weights of the fluid zone faces for each solid face
        const scalarListList& solidFaceFluidWeights() const;

        //- Transfer a solid zone face field to the fluid zone faces
        template<class Type>
        tmp<Field<Type>> solidZoneToFluidZone
        (
            const Field<Type>& solidZoneField
        ) const;

        //- Transfer a fluid zone face field to the solid zone faces
        template<class Type>
        tmp<Field<Type>> fluidZoneToSolidZone
        (
            const Field<Type>& fluidZoneField
        ) const;

        //- Apply the transpose of the solid-to-fluid zone face transfer to a
        //  fluid zone face field, e.g. to distribute face forces
        template<class Type>
        tmp<Field<Type>> fluidZoneToSolidZoneTranspose
        (
            const Field<Type>& fluidZoneField
        ) const;

        //- Return the local solid interface face areas on which the solid
        //  applies the interface traction
        tmp<scalarField> solidInterfaceMagSf() const;

        //- Stop unless the time step is fixed: adjustTimeStep is off and
        //  deltaT equals the previous time step, as the extrapolation of the
        //  convecting flux uses constant time-step coefficients
        void checkFixedTimeStep() const;

        //- Destroy the submatrices and free the array of their handles
        void destroySubMats();

        //- Create the empty submatrices and nested matrix given the
        //  corresponding solution lengths and block sizes
        //  Note: we pass a reference to the subMats pointer to allow us to
        //  change (e.g. allocate) the pointer
        void createSubMatsAndMat
        (
            Mat& jac,
            Mat*& subMatsPtr,
            const labelPairList& nBlocksAndBlockSize,
            const labelPairHashSet& nullSubMats = labelPairHashSet()
        ) const;

        //- Initialise the Afs Jacobian matrix
        //  This represents the solid velocity coupling in the fluid equations
        label initialiseAfs
        (
            Mat Afs,
            const fvMesh& fluidMesh,
            const label fluidBlockSize,
            const label solidBlockSize,
            const bool twoD
        ) const;

        //- Initialise the Asf Jacobian matrix
        //  This represents the fluid coupling in the solid equations
        label initialiseAsf
        (
            Mat Afs,
            const fvMesh& solidMesh,
            const label fluidBlockSize,
            const label solidBlockSize,
            const bool twoD
        ) const;

        //- Insert the Afs matrix coefficients
        //  This represents the solid coupling in the fluid equations
        //  This does NOT zero the entries first
        label formAfs
        (
            Mat Afs,
            const label fluidBlockSize,
            const label solidBlockSize,
            const bool twoD
        );

        //- Insert Asf matrix coefficients
        //  This represents how the fluid affects the solid equations
        //  This does NOT zero the entries first
        label formAsf
        (
            Mat Asf,
            const label fluidBlockSize,
            const label solidBlockSize,
            const bool twoD
        );

        //- Map the velocity from the mesh motion to the fluid interface
        void mapInterfaceMotionUToFluidU();

        //- Set the normal gradient of the fluid pressure on the interface
        //  from the normal momentum equation, if the pressure condition
        //  there is fixedGradient (see
        //  newtonIcoFluid::updatePressureGradientBoundaries). A zeroGradient
        //  pressure instead gives a first-order error in the interface
        //  pressure and the added mass
        void setInterfacePressureGradient();

        //- Return current geometric interface mesh flux
        scalarField currentInterfaceMeshPhi() const;

        //- Return current fluid-boundary normal velocity flux
        scalarField currentInterfaceVelocityPhi() const;

        //- Report interface pressure flux defect diagnostics: the defect
        //  between the interface velocity flux and the mesh flux
        void reportInterfaceFluxDiagnostics();

        //- Map the displacement and velocity from the solid to the mesh motion
        //  interface. Three fields are mapped: D, U and pointD. For an
        //  OpenFOAM motion solver, the velocity is mapped to interfaceU_ and
        //  pointD to interfacePointDPtr_
        void mapInterfaceSolidToMeshMotion();

        //- Update the solid displacement gradient from D with the scheme the
        //  solid uses for its residual, so that the point displacements match
        //  those of the accepted time steps
        void updateSolidGradD(const volVectorField& D);

        //- Set the interface displacement offsets from the difference between
        //  the mapped solid interface displacement and the mesh motion
        //  interface displacement at the start of the coupling, which is
        //  zero for an undeformed start and recovers the offset on a restart
        void setInterfaceDisplacementOffsets();

        //- Retrieve UFluid, p and USolid from the PETSc solution vector
        void retrieveSolution
        (
            Vec solution,
            volVectorField& UFluid,
            volScalarField& p,
            volVectorField& USolid,
            const label fluidBlockSize,
            const label solidBlockSize,
            const bool twoD
        ) const;

        //- Seed the PETSc solution vector from the current UFluid, p
        //  and USolid fields. Applies the inverse fluid pressure
        //  unknown scale (pHat = p/pressureUnknownScale) so the Vec
        //  stores the SNES-side unknowns consistently
        void seedSolution
        (
            Vec solution,
            const volVectorField& UFluid,
            const volScalarField& p,
            const volVectorField& USolid,
            const label fluidBlockSize,
            const label solidBlockSize,
            const bool twoD
        ) const;

        //- Disallow default bitwise copy construct
        newtonQuasiMonolithicCouplingInterface
        (
            const newtonQuasiMonolithicCouplingInterface&
        );

        //- Disallow default bitwise assignment
        void operator=(const newtonQuasiMonolithicCouplingInterface&);


public:

    //- Runtime type information
    TypeName("NewtonQuasiMonolithic");


    // Constructors

        //- Construct from components
        newtonQuasiMonolithicCouplingInterface
        (
            Time& runTime,
            const word& region = dynamicFvMesh::defaultRegion
        );


    // Destructor

        virtual ~newtonQuasiMonolithicCouplingInterface()
        {
            destroySubMats();

            // Free the converted preconditioner matrix
            MatDestroy(&Pmat_);

            // Free index sets
            ISDestroy(&isFluid_);
            ISDestroy(&isFluidVelocity_);
            ISDestroy(&isFluidPressure_);
            ISDestroy(&isSolid_);
        }


    // Member Functions

        // Edit

            //- The time step is fixed: it is not adjusted
            virtual void setDeltaT(Time& runTime) override;

            //- The solid velocity is imposed on the fluid interface as part
            //  of the monolithic system
            virtual bool imposesFluidInterfaceVelocity() const override
            {
                return true;
            }

            //- Evolve the interface
            virtual bool evolve() override;

            //- Initialise the Jacobian matrix
            //  This procedure should set the size and non-zero structure of
            //  the matrix
            virtual label initialiseJacobian(Mat& jac) override;

            //- Initialise the solution vector
            //  This procedure should set the size of the solution vector
            virtual label initialiseSolution(Vec& x) override;

            //- Called after the PETSc options are pushed, before SNESSolve()
            virtual void customiseSolver(SNES snes) override;

            //- Called after the solver rebuilds its SNES object
            virtual void resetCustomSolverState() override;

            //- Per-block convergence test (default): the solve converges
            //  only when the unscaled residual of each block (fluid momentum,
            //  fluid continuity and solid by default) meets its own
            //  tolerances, independent of the system scaling
            virtual void checkSnesConvergence
            (
                SNES snes,
                const label it,
                const double xnorm,
                const double snorm,
                int& reason
            ) override;

            //- Calculate the residual (PETSc array) given the solution (PETSc
            //  array) vector
            virtual label formResidual
            (
                Vec f,        // Residual
                const Vec x   // Solution
            ) override;

            //- Form the Jacobian of the governing equation
            virtual label formJacobian
            (
                Mat jac,     // Jacobian
                const Vec x  // Solution
            ) override;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fluidSolidInterfaces


} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
