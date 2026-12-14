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
    newtonIcoFluid

Description
    Incompressible Newtonian laminar fluid model solved used a Jacobian-free
    Newton-Krylov approach via a PETSc SNES interface.

    Optional entries in newtonIcoFluidCoeffs:

        // Include the convection term (default yes). Without it, the model
        // solves the unsteady Stokes equations, on static meshes only
        convection      no;

        // High-order (k-exact least-squares) residual, in the format of the
        // solid models' highOrderCoeffs with velocity in place of
        // displacement. The stress, the convective flux and the volume flux
        // are integrated over the face quadrature points of the
        // reconstructions of U and p, and the second-order Jacobian is kept
        // as the preconditioner. It needs a static mesh, a serial run, a
        // pressure stabilisation that supports it, e.g. alpha, no momentum
        // stabilisation or addDivPhiUDamping, the same polynomialOrder for
        // velocity and pressure, a velocity condition that fixes the value on
        // every patch that is not empty, div(phi,U) Gauss linear (the central
        // convective flux, the only one implemented) with convection, and
        // snes_mf_operator, as the assembled Jacobian stays second order.
        // On fine meshes the default differencing parameter of the
        // matrix-free product leaves a rounding floor in the linear
        // residual, so a larger one (mat_mffd_err 1e-6) and a ksp_rtol above
        // the floor (1e-6) keep GMRES from stalling at the iteration limit.
        // The written phi is the second-order flux, not the high-order
        // volume flux that the residual uses
        highOrderCoeffs
        {
            highOrderResidual yes;

            velocity
            {
                type                    kExactLeastSquares;
                polynomialOrder         3;
                faceStencilExtraCells   20;
                weightFunctionCoeffs
                {
                    type    radiallySymmetricExponential;
                    k       6;
                }
            }

            pressure
            {
                // As for velocity
            }
        }

    On OpenFOAM.com, fvOptions sources acting on U are added to the momentum
    residual, also the high-order one, as fvOptions(U) & U per unit mass. An
    explicit source enters with its cell values, which for the high-order
    residual must be the cell averages of the body force. An implicit part
    multiplies the cell-average velocity, which is only second order where
    its coefficient varies within a cell.

Author
    Philip Cardiff, UCD.

SourceFiles
    newtonIcoFluid.C

\*---------------------------------------------------------------------------*/

#ifndef newtonIcoFluid_H
#define newtonIcoFluid_H

#include "fluidModel.H"
#include "singlePhaseTransportModel.H"
#ifdef OPENFOAM_COM
    #include "turbulentTransportModel.H"
    #include "CorrectPhi.H"
#elif defined(OPENFOAM_ORG)
    #include "singlePhaseTransportModel.H"
    #include "kinematicMomentumTransportModel.H"
#else
    #include "turbulenceModel.H"
#endif
#include "foamPetscSnesHelper.H"
#include "solidModel.H"
#include "stabilisationModel.H"
#include "leastSquaresReconstruction.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace fluidModels
{

/*---------------------------------------------------------------------------* \
                        Class newtonIcoFluid Declaration
\*---------------------------------------------------------------------------*/

class newtonIcoFluid
:
    public fluidModel,
    public foamPetscSnesHelper
{
    // Private data

        //- Pointer to the velocity surface field
        autoPtr<surfaceVectorField> Uf_;

        //- rAU field
        //  Smoothing coefficient in the pressure equation
        mutable autoPtr<surfaceScalarField> rAUfPtr_;

        //- Time history of the Rhie-Chow correction (opt-in
        //  RhieChowTimeHistory), as face-normal velocity corrections w,
        //  where the face-flux correction is w*|Sf|: the accepted correction
        //  of the current time-step (rhieChowW), and of the previous two
        //  time-steps (rhieChowW0, rhieChowW00). Choi (1999); Cubero and
        //  Fueyo (2007)
        mutable autoPtr<surfaceScalarField> rhieChowWPtr_;
        mutable autoPtr<surfaceScalarField> rhieChowW0Ptr_;
        mutable autoPtr<surfaceScalarField> rhieChowW00Ptr_;

        //- Time index at which the history was last shifted
        mutable label rhieChowShiftTimeIndex_;

        //- Reference pressure cell
        label pRefCell_;

        //- Reference pressure value
        scalar pRefValue_;

        //- Transport model
        singlePhaseTransportModel laminarTransport_;

        //- Turbulence model
#ifdef OPENFOAM_ORG
        autoPtr<incompressible::momentumTransportModel> turbulence_;
#else
        autoPtr<incompressible::turbulenceModel> turbulence_;
#endif

        //- Fluid density [kg/m3]
        dimensionedScalar rho_;

        //- Momentum stabilisation model
        autoPtr<stabilisationModel> momentumStabilisationPtr_;

        //- Pressure stabilisation model
        autoPtr<stabilisationModel> pressureStabilisationPtr_;

        //- Scale factor applied to the pressure-equation residual and
        //  Jacobian rows relative to the momentum equations
        const scalar pressureScaleFactor_;

        //- Set the gradient of a fixedGradient or fixedGradientCorrected
        //  pressure on a wall with fixed velocity from the wall-normal
        //  momentum equation (updatePressureGradientBoundary), rather than
        //  keeping the gradient given. Off by default; the quasi-monolithic
        //  coupling needs it on its interface
        const Switch momentumBalanceWallPressure_;

        //- Store pressure in the PETSc solution vector as p/pScale.
        //  When disabled (default) the PETSc Vec stores physical
        //  pressure unchanged
        const Switch scaleMixedPetScFields_;

        //- Scale type used for the PETSc pressure unknown.
        //  Valid options: "none", "user"/"scalar", "dynamicHead"
        const word pressureUnknownScaleType_;

        //- Pressure scale used for pHat = p/pressureUnknownScale_.
        //  Defaults to 1 (no-op); intended to give matrix-free SNES
        //  (-snes_mf_operator) comparable velocity and pressure
        //  magnitudes in the PETSc Vec
        scalar pressureUnknownScale_;

        //- Effective scale applied to the pressure-equation residual
        //  and the pressure-row Jacobian entries.
        //  Equals pressureScaleFactor_ today; introduced for symmetry
        //  with the solid-side scaling pattern
        scalar pressureEqnScale_;

        //- Number of unknowns per cell, used by PETSc SNES solver
        const label blockSize_;

        //- Include the convection term; without it, the model solves the
        //  unsteady Stokes equations, on static meshes only
        const Switch convection_;

        //- Use the high-order (k-exact least-squares) residual
        Switch highOrderResidual_;

        //- Optional file for recording the time step sizes and number of
        //  nonlinear iterations
        autoPtr<OFstream> tsLogPtr_;


    // Viscous cache

        //- Mesh-dependent part of the least-squares surface fit of the wall
        //  velocity on one fixed-velocity patch (see viscousStressTranspose).
        //  The neighbours of a face are its edge neighbours in the whole
        //  patch, so that the fit does not depend on the decomposition: on a
        //  patch with faces on more than one processor they are addressed in
        //  the global patch (wallGlobalPatches_), otherwise in the local one
        class wallVelocityFit
        {
        public:

            //- True if the patch has faces on more than one processor
            bool split;

            //- Global patch index of every local face (split patches only)
            labelList toGlobal;

            //- Neighbour faces kept by the sharp-edge filter, per face, in
            //  the global patch if split and in the local patch otherwise
            labelListList nbrs;

            //- Tangential distance vectors d to the neighbours (in the order
            //  of nbrs), followed by the wedge images, per face
            List<vectorField> d;

            //- Inverse-square-distance weights w, in the same order
            List<scalarField> w;

            //- Unit normals
            vectorField n;

            //- Inverse of the regularised distance tensor; zero where the
            //  neighbours resolve no tangential direction
            tensorField invDdReg;
        };

        //- Surface-fit geometry of every fixed-velocity patch (unset for the
        //  other patches), for the mesh points fitPoints_
        mutable PtrList<wallVelocityFit> wallFits_;

        //- Global copies of the fixed-velocity patches that have faces on
        //  more than one processor (unset for the other patches): the
        //  topology of the whole patch, so that the fit sees the neighbour
        //  faces across the processor boundaries, and the gather of the
        //  wall velocity. Built once; the topology does not change
        mutable PtrList<globalPolyPatch> wallGlobalPatches_;

        //- Wedge transformations, for the images of the wall faces across
        //  the wedge planes
        mutable List<tensor> wedgeT_;

        //- Mesh points the surface-fit geometry was evaluated for
        mutable pointField fitPoints_;

        //- The transpose part of the viscous stress, its divergence, the
        //  viscous Laplacian and the time derivative of the velocity,
        //  evaluated together once for each velocity state
        //  (updateViscousCache) and shared by the momentum residual, the
        //  wall pressure gradient and the interface traction. The velocity
        //  gradient they are evaluated with is the registered gradU() of the
        //  fluid model, which the same evaluation sets first
        mutable autoPtr<volTensorField> cachedNuDevGradUTPtr_;
        mutable autoPtr<volVectorField> cachedDivNuDevGradUTPtr_;
        mutable autoPtr<volVectorField> cachedLaplacianUPtr_;
        mutable autoPtr<volVectorField> cachedDdtUPtr_;

        //- The velocity state the cached fields were evaluated for: the
        //  internal and boundary values of U, the time index and the
        //  time-step size (and the mesh points, fitPoints_)
        mutable vectorField cachedUInternal_;
        mutable List<vectorField> cachedUBoundary_;
        mutable label cachedTimeIndex_;
        mutable scalar cachedDeltaT_;

        //- The inputs of the last evaluation outside the key: the boundary
        //  snGrad of the velocity that the gradient scheme took, on the
        //  non-coupled patches, and the flux
        mutable List<vectorField> cachedUSnGrad_;
        mutable scalarField cachedPhiInternal_;
        mutable List<scalarField> cachedPhiBoundary_;

        //- False after invalidateViscousCache, until the next evaluation
        mutable bool viscousCacheValid_;

        //- True after unpackSolution, until the next use of the cache, which
        //  then also compares the inputs outside the key
        mutable bool viscousCacheUnpacked_;

        //- True after the high-order residual replaced gradU() by the
        //  least-squares gradient, until the next unpackSolution, which then
        //  invalidates the cache
        bool viscousCacheGradUReplaced_;


    // Private Member Functions

        // Make the rAUf field
        void makeRAUf() const;

        // Return a const reference to the rAU field
        const surfaceScalarField& rAUf() const;

        // Return a const reference to the rAU field
        surfaceScalarField& rAUf();

        //- Return the highOrderCoeffs sub-dictionary for the given field
        //  role (velocity or pressure)
        const dictionary& highOrderCoeffs(const word& fieldRole) const;

        //- Return true for the patches on which the field fixes the value,
        //  which are included in the least-squares reconstruction stencils
        template<class Type>
        static boolList fixedValuePatchMask
        (
            const GeometricField<Type, fvPatchField, volMesh>& field
        );

        //- Calculate the face traction (the stress, less the convective flux
        //  when convection is on, integrated over each face with the face
        //  quadrature and divided by the face area) and the face volume flux
        //  from the high-order reconstructions of U and p
        void highOrderFaceFluxes
        (
            const volVectorField& U,
            const volScalarField& p,
            surfaceVectorField& traction,
            surfaceScalarField& flux
        ) const;

        //- Correct phi function
        void correctPhi();

        //- True if the surface-fit geometry is for the current mesh points
        bool fitGeometryCurrent() const;

        //- True if the inputs of the cached fields outside the key are those
        //  of the last evaluation: the snGrad of the velocity conditions on
        //  the non-coupled patches, which a condition may evaluate with the
        //  registered gradU(), and the flux
        bool unkeyedInputsCurrent() const;

        //- Evaluate the surface-fit geometry (wallFits_, wedgeT_) for the
        //  current mesh points
        void updateWallVelocityFits() const;

        //- Set the wall value of the transpose stress on every boundary with
        //  fixed velocity from the boundary velocity, with the surface-fit
        //  geometry
        void setWallViscousStressTranspose
        (
            volTensorField& nuDevGradUT,
            const volScalarField& nuEff
        ) const;

        //- Transpose part of the viscous stress, nuEff*dev2(T(gradU)), as
        //  in the divDevReff of pimpleFluid. On boundaries with fixed velocity
        //  the boundary value is n*q, set from the wall velocity only:
        //      q = nuEff*((I - n n) & (G_s & n) - n*tr(G_s))
        //  with G_s the least-squares surface gradient of the wall velocity,
        //  i.e. n & grad(U)^T at fixed n with the normal derivative from
        //  continuity (zero velocity divergence)
        tmp<volTensorField> viscousStressTranspose
        (
            const volTensorField& gradU
        ) const;

        //- Evaluate the cached fields if the velocity, the mesh points, the
        //  time index or the time step changed since the last evaluation.
        //  The registered velocity gradient gradU() is set first, as the
        //  boundary conditions may look it up when the other fields are
        //  evaluated (a non-orthogonal correction of the wall snGrad).
        //  Collective: the decision is agreed by all processors, as the
        //  evaluation communicates across processor boundaries
        void updateViscousCache() const;

        //- Cached transpose part of the viscous stress,
        //  nuEff*dev2(T(grad(U))), for the current velocity state
        const volTensorField& cachedViscousStressTranspose() const;

        //- Cached divergence of the transpose part of the viscous stress,
        //  div(nuEff*dev2(T(grad(U)))), for the current velocity state
        const volVectorField& cachedDivViscousStressTranspose() const;

        //- Cached viscous Laplacian, laplacian(nuEff, U), for the current
        //  velocity state
        const volVectorField& cachedLaplacianU() const;

        //- Cached time derivative, ddt(U), for the current velocity state
        const volVectorField& cachedDdtU() const;

        //- Restore the flow fields and mesh after a failed PETSc solve
        void restoreOldTimeState
        (
            const pointField& oldPoints,
            const bool meshMoved
        );

        //- Solve pressure equation
        void solvePEqn
        (
            const scalar& UUrf,
            const fvVectorMatrix& ddtUEqn,
            const fvVectorMatrix& HUEqn
        );

#ifdef USE_PETSC
        //- Copy the PETSc solution vector x into the U and p fields,
        //  applying the pressure unknown scale
        //  (p = pressureUnknownScale_ * pHat) and correcting boundary
        //  conditions. Vec is a pointer type, so it is taken by value
        void unpackSolution(const Vec x);

        //- Copy the current U and p fields into the PETSc solution
        //  vector x, applying the inverse pressure unknown scale
        //  (pHat = p/pressureUnknownScale_).
        //  Vec is a pointer type, so it is taken by value
        void packSolution(Vec x);

        //- Apply equation under-relaxation to the velocity equation
        //  using an implicit diagonal source term
        void relaxVelocityEqn(fvVectorMatrix& UEqn) const;
#endif

        //- Disallow default bitwise copy construct
        newtonIcoFluid(const newtonIcoFluid&);

        //- Disallow default bitwise assignment
        void operator=(const newtonIcoFluid&);


public:

    //- Runtime type information
    TypeName("newtonIcoFluid");

    // Constructors

        //- Construct from components
        newtonIcoFluid
        (
            Time& runTime,
            const word& region = dynamicFvMesh::defaultRegion
        );


    // Destructor

        virtual ~newtonIcoFluid()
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

            //- Patch viscous force (N/m2) integrated over the reference mesh
            virtual tmp<vectorField> patchViscousForce
            (
                const label patchID, const solidModel& motion
            ) const;

            //- Return a reference to the turbulence model
#ifdef OPENFOAM_ORG
            incompressible::momentumTransportModel& turbulence()
#else
            incompressible::turbulenceModel& turbulence()
#endif
            {
                if (turbulence_.empty())
                {
                    FatalErrorInFunction
                        << "Pointer not set" << abort(FatalError);
                }

                return autoPtrRef(turbulence_);
            }

            //- Reference to the fluid density
            const dimensionedScalar& rho() const
            {
                return rho_;
            }

            //- Return const reference to the momentum stabilisation
            const stabilisationModel& momentumStabilisation() const
            {
                return momentumStabilisationPtr_();
            }

            //- Return const reference to the pressure stabilisation
            const stabilisationModel& pressureStabilisation() const
            {
                return pressureStabilisationPtr_();
            }

            //- Return true if the high-order residual is active
            bool highOrderResidual() const
            {
                return highOrderResidual_;
            }

            //- Return the least-squares reconstruction scheme of U
            const leastSquaresScheme& velocityLeastSquares() const;

            //- Return the least-squares reconstruction scheme of p
            const leastSquaresScheme& pressureLeastSquares() const;

            //- Return the pressure-equation scaling factor
            scalar pressureScaleFactor() const
            {
                return pressureScaleFactor_;
            }

            //- Return the PETSc pressure unknown scale, i.e. the scale s
            //  in pHat = p / s used to store pressure in the SNES vector.
            //  Equals 1 (no-op) unless scaleMixedPetScFields is enabled
            scalar pressureUnknownScale() const
            {
                return pressureUnknownScale_;
            }



        // Edit

            //- Update the size of the time-step
            virtual void setDeltaT(Time& runTime);

            //- Evolve the fluid model
            virtual bool evolve();

            //- Return a const reference to the rAU field
            void clearRAUf();

            //- Is the time history of the Rhie-Chow correction enabled
            //  (RhieChowTimeHistory)?
            bool rhieChowTimeHistory() const;

            //- Read (on a restart) or create the Rhie-Chow history fields
            void makeRhieChowHistory() const;

            //- Coefficients of the time scheme of ddt(U), as the installed
            //  backwardDdtScheme uses them (Euler for the first time-step).
            //  Euler and BDF 1 give Euler's; other schemes, including BDF 2
            //  to 6, are fatal
            void rhieChowTimeCoeffs
            (
                scalar& coefft,
                scalar& coefft0,
                scalar& coefft00
            ) const;

            //- Rhie-Chow coefficient with a time-step independent spatial
            //  part: gamma = 1/(a_f + coefft/deltaT), where a_f is the
            //  interpolated spatial diagonal of the momentum equation
            tmp<surfaceScalarField> rhieChowGamma
            (
                const surfaceScalarField& phiStab
            ) const;

            //- The time-history part of the Rhie-Chow face flux,
            //  gamma*|Sf|*(coefft0*w^n - coefft00*w^(n-1))/deltaT, on the
            //  internal and coupled faces; the history is shifted first if
            //  this is a new time-step
            tmp<surfaceScalarField> rhieChowHistoryFlux
            (
                const surfaceScalarField& gamma
            ) const;

            //- Set the accepted Rhie-Chow correction of this time-step from
            //  the current solution: w = (-gamma*|Sf|*B + history)/|Sf|. Call
            //  after an accepted solve; repeated calls in one time-step (e.g.
            //  partitioned coupling iterations) overwrite it, and it enters
            //  the history at the start of the next time-step
            void storeRhieChowHistory(const bool extrapolatedFlux);

            //- Set phi to the (relative) flux the residual uses, and return
            //  the absolute flux (formResidual)
            tmp<surfaceScalarField> setResidualFlux
            (
                const bool extrapolatedFlux
            );

            //- Mark the cached viscous fields as out of date. The cache also
            //  checks the velocity, the mesh points, the time index and the
            //  time step itself; this is for changes it cannot see, such as
            //  a new effective viscosity or a gradU() replaced after the
            //  evaluation (the high-order residual, at the next unpackSolution)
            void invalidateViscousCache() const;

#ifdef OPENFOAM_COM
            //- fvOptions momentum source per unit mass (e.g. a body force or
            //  a manufactured-solution source), evaluated as
            //  "fvOptions(U) & U"
            tmp<volVectorField> fvOptionsMomentumSource();
#endif

            //- Set the normal gradient of the (kinematic) pressure on a
            //  patch with fixedGradient pressure and fully prescribed
            //  velocity, at which the fluid moves with the boundary (a
            //  no-slip wall or a fluid-solid interface), from the normal
            //  momentum equation:
            //      dp/dn = n & (div(nuEff*(grad(U) + T(grad(U))))
            //                 - dU/dt + f)
            //  with the viscous term evaluated at the boundary faces (see
            //  wallNormalMomentum), where dU/dt is the acceleration of the
            //  boundary faces and f the fvOptions body force per unit mass
            //  in the adjacent cells, if any. The
            //  convective term, which vanishes at a no-slip wall that moves
            //  with the mesh, is neglected. A zeroGradient pressure at such a
            //  boundary gives first-order errors in the boundary pressure and
            //  in the pressure gradient of the cells next to it
            //  For fixedGradientCorrected, grad(p) is first set from the
            //  current pressure, unless updateGradp is false (the caller
            //  has set it)
            void updatePressureGradientBoundary
            (
                const label patchI,
                const bool updateGradp = true
            );

            //- Is the wall pressure gradient set from the wall-normal
            //  momentum equation (momentumBalanceWallPressure)?
            bool momentumBalanceWallPressure() const
            {
                return momentumBalanceWallPressure_;
            }

            //- Call updatePressureGradientBoundary on every wall patch with
            //  fixedGradient pressure (not a condition derived from it) and
            //  fully prescribed velocity
            void updatePressureGradientBoundaries();

            //- Set gradp() from the current pressure, with the normal
            //  derivative on non-coupled boundaries equal to the boundary
            //  snGrad (as the OpenFOAM gradient schemes set it; added for
            //  leastSquaresS4f). Every evaluation of the pressure gradient
            //  used by the momentum residual and the pressure stabilisation
            //  should call this
            void updatePressureGradient();

#ifdef USE_PETSC
            //- Initialise the Jacobian matrix
            //  This procedure should set the size and non-zero structure of
            //  the matrix
            virtual label initialiseJacobian(Mat& jac) override;

            //- Initialise the solution vector
            //  This procedure should set the size of the solution vector
            virtual label initialiseSolution(Vec& x) override;

            //- Calculate the residual (PETSc array) given the solution (PETSc
            //  array) vector
            virtual label formResidual
            (
                Vec f,         // Residual
                const Vec x    // Solution
            ) override
            {
                return formResidual(f, x, false);
            }

            //- Calculate the residual (PETSc array) given the solution (PETSc
            //  array) vector, with optional flux extrapolation
            virtual label formResidual
            (
                Vec f,         // Residual
                const Vec x,   // Solution
                const bool extrapolatedFlux
            );

            //- Form the Jacobian of the governing equation
            virtual label formJacobian
            (
                Mat jac,       // Jacobian
                const Vec x    // Solution
            ) override
            {
                return formJacobian(jac, x, false);
            }

            //- Form the Jacobian of the governing equation, with optional
            //  flux extrapolation
            virtual label formJacobian
            (
                Mat jac,                    // Jacobian
                const Vec x,                // Solution
                const bool extrapolatedFlux
            );

            //- Apply a SIMPLE-type segregated preconditioner
            //  Approximately solves y = M^{-1} x using one SIMPLE iteration
            //  when PETSc uses the `physics` preconditioner
            virtual label precondition
            (
                Vec y,         // Output: y = M^{-1} x
                const Vec x    // Input: vector to be preconditioned
            ) override;

            //- As foamPetscSnesHelper::customiseSolver, and stop if the
            //  high-order residual is used without a matrix-free operator
            virtual void customiseSolver(SNES snes) override;


#endif // USE_PETSC
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fluidModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
