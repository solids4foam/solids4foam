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
    solidModel

Description
    Virtual base class for solid mechanics models

    Restarting: set "restart yes;" in the solid model's coefficients
    dictionary, from the start of the run, to request writing of the fields a
    run continued from a later time needs: DD and its old-time levels, D_0,
    D_0_0, pointD_0, pointDD, grad(D), grad(D)_0 and grad(DD). The default is
    "no"; keep it "yes" in the continued run too. When a run continues from a
    time without grad(D)_0, this class stops if "restart" is not set at all,
    and warns if it is "no"; a material with history then still stops. The
    incremental (DD) models also stop with "restart no" when D is present at
    the start time. See the "Restarting a Solid Model" section of
    solidModels/README.md.

Author
    Zeljko Tukovic, FSB Zagreb.
    Philip Cardiff, UCD.

SourceFiles
    solidModel.C

\*---------------------------------------------------------------------------*/

#ifndef solidModel_H
#define solidModel_H

#include "physicsModel.H"
#include "dynamicFvMesh.H"
#include "IOdictionary.H"
#include "scalarIOField.H"
#include "autoPtr.H"
#include "runTimeSelectionTables.H"
#include "thermalModel.H"
#include "nonLinearGeometry.H"
#include "uniformDimensionedFields.H"
#include "globalPolyPatch.H"
#include "setCellDisplacements.H"
#include "OFstream.H"
#include "fvMatricesFwd.H"
#include "PackedBoolList.H"
#include "meshDual.H"
#include "meshObjectsDeleter.H"
#include "twoDPointCorrectorS4f.H"
#include "checkConvergence.H"
#include "boolIOList.H"
#include "compatibilityFunctions.H"
#include "mechanicalConstitutiveLawTangentRequest.H"
#include "stabilisationModel.H"
#include "CompactListList.H"
#ifdef OPENFOAM_NOT_EXTEND
    #include "enhancedVolPointInterpolation.H"
#else
    #include "newLeastSquaresVolPointInterpolation.H"
#endif
#ifdef OPENFOAM_COM
    #include "Enum.H"
    #include "fvOptions.H"
#else
    #include "NamedEnum.H"
#endif

#include "leastSquaresReconstruction.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward declaration
class mechanicalConstitutiveLawManager;
class integrationPointTopology;

/*---------------------------------------------------------------------------* \
                           Class solidModel Declaration
\*---------------------------------------------------------------------------*/

class solidModel
:
    public physicsModel,
    public regIOobject
{
public:

        //- Solution algorithms
        enum solutionAlgorithm
        {
            PETSC_SNES,
            IMPLICIT_COUPLED,
            IMPLICIT_SEGREGATED,
            EXPLICIT
        };

        //- Solution algorithm names
#ifdef OPENFOAM_COM
        static const Enum<solutionAlgorithm> solutionAlgorithmNames_;
#else
        static const NamedEnum<solutionAlgorithm, 4> solutionAlgorithmNames_;
#endif

private:

    // Private data

        //- Is the mesh shared with, and owned by, another model?
        const bool sharedMesh_;

        //- Pointer to the mesh if we created it
        autoPtr<dynamicFvMesh> meshOwnerPtr_;

        //- Deletes the mesh objects directly before the mesh, if we created it
        meshObjectsDeleter meshObjectsDeleter_;

        //- Pointer to the mesh
        //  This always points to the mesh we use (owned or borrowed)
        dynamicFvMesh* meshPtr_;

        //- Dual mesh
        mutable autoPtr<meshDual> dualMeshPtr_;

        //- Solid properties dictionary
        mutable IOdictionary solidProperties_;

        //- Derived solidModel type
        const word type_;

        //- Solution algorithm, e.g. coupled, segregated, explicit, SNES
        //  This enum is used by some of the solid models but not all
        const solutionAlgorithm solutionAlgorithm_;

        //- Thermal model
        mutable autoPtr<thermalModel> thermalPtr_;

        //- Boundary flag fields used by the leastSquaresS4f gradient scheme
        //  D field
        boolIOList useBoundaryFaceValuesD_;

        //- Boundary flag fields used by the leastSquaresS4f gradient scheme
        //  DD field
        boolIOList useBoundaryFaceValuesDD_;

        //- Boundary flag fields used by the leastSquaresS4f gradient scheme
        //  p field
        boolIOList useBoundaryFaceValuesp_;

        //- Total displacement field header
        IOobject Dheader_;

        //- Increment of displacement field header
        IOobject DDheader_;

        //- Point total displacement field header
        IOobject pointDheader_;

        //- Total displacement field
        volVectorField D_;

        //- Increment of displacement field
        //  DD = D - D.oldTime()
        volVectorField DD_;

        //- Velocity field
        mutable autoPtr<volVectorField> UPtr_;

        //- Point mesh
        const pointMesh& pMesh_;

        //- Point total displacement field
        pointVectorField pointD_;

        //- Point increment of displacement field
        //  pointDD = pointD - pointD.oldTime()
        pointVectorField pointDD_;

        //- Gradient of total displacement
        volTensorField gradD_;

        //- Gradient of total displacement at face quadrature points
        //  In use by high-order discretisation
        mutable autoPtr<CompactListList<tensor>> gradDQuadPtr_;

        //- Gradient of total displacement at face quadrature points, at the
        //  previous time step.
        //  A history-dependent law evaluated at quadrature points needs this,
        //  and the current field is rebuilt each call, so this is reconstructed
        //  from D.oldTime() on first use and copied at the end of every step
        mutable autoPtr<CompactListList<tensor>> gradDQuad0Ptr_;

        //- Copy one compact list-list onto another.
        //  OpenFOAM.org gives CompactListList no copy constructor and no copy
        //  assignment. setSize() must be used rather than assigning offsets:
        //  OpenFOAM.org also stores the row count separately
        static void copyQuadGradient
        (
            const CompactListList<tensor>& src,
            CompactListList<tensor>& dst
        )
        {
            dst.setSize(src.sizes());
            dst.m() = src.m();
        }

        //- Gradient of the displacement increment
        volTensorField gradDD_;

        //- Stress field
        //  This is the engineering stress for linear geometry approaches, and
        //  true (Cauchy) stress for nonlinear geometry (large strain)
        //  approaches
        volSymmTensorField sigma_;

        //- Cauchy stress at face quadrature points
        //  In use by high-order discretisation
        mutable autoPtr<CompactListList<symmTensor>> sigmaQuadPtr_;

        //- The neighbour side of the material interfaces, with more than one
        //  material: the displacement gradient, now and at the previous time
        //  step, and the stress at the quadrature points of the faces between
        //  two materials, each reconstructed from, and evaluated by, the face
        //  neighbour's material. gradDQuad and sigmaQuad hold the owner side.
        //  One row per face; only the rows of the interface faces are
        //  non-empty
        mutable autoPtr<CompactListList<tensor>> gradDQuadNeiPtr_;
        mutable autoPtr<CompactListList<tensor>> gradDQuadNei0Ptr_;
        mutable autoPtr<CompactListList<symmTensor>> sigmaQuadNeiPtr_;

        //- With more than one material, the owner side's weight of each face
        //  between two materials as the interface traction combines the two
        //  sides (on a processor face, this processor's side), and the factor
        //  by which the interface stabilisation scales the momentum
        //  stabilisation of those faces. Filled by the residual and passed to
        //  the high-order Jacobian; 0.5 and 1 on the other faces
        mutable autoPtr<surfaceScalarField> materialInterfaceOwnerWeightPtr_;
        mutable autoPtr<surfaceScalarField> materialInterfaceStabMultiplierPtr_;

        //- The interfaceTractionWeighting of highOrderCoeffs, as an index
        //  into the weightings, read on first use (-1 until then)
        mutable label interfaceTractionWeighting_;

        //- The interfaceStabilisationScaleFactor of highOrderCoeffs, read
        //  and checked on first use (-1 until then)
        mutable scalar interfaceStabilisationScale_;

        //- Time-step index used to determine when it is a new time-step
        mutable label curTimeIndex_;

        //- Density
        mutable autoPtr<volScalarField> rhoPtr_;

        //- Gravitational acceleration
        const uniformDimensionedVectorField g_;

        //- Damping coefficient
        const dimensionedScalar dampingCoeff_;

        //- Optional stabilisation term for momentum equation
        autoPtr<stabilisationModel> momentumStabilisationPtr_;

        //- Optional stabilisation term for pressure equation
        autoPtr<stabilisationModel> pressureStabilisationPtr_;

        //- Reciprocal of the momentum equation diagonal, face-interpolated
        //  Used as the stabilisation diffusivity in the pressure equation,
        //  analogous to rAUf in pressure-velocity coupling
        mutable autoPtr<surfaceScalarField> rAUfPtr_;

        //- Leave the inertia out of rAUf, so that the pressure stabilisation
        //  does not depend on the time step
        const Switch timeStepIndependentPressureStabilisation_;

        //- Scale of the pressure unknown and pressure rows of the mixed
        //  PETSc system (setMixedPressureScale)
        scalar mixedPressureScale_;

        //- Write frequency for residuals information
        const int infoFrequency_;

        //- Maximum number of momentum correctors
        const int nCorr_;

        //- Switch to write the residual field
        const Switch writeResidualField_;

        //- Switch to enable/disable enforce linear to help convergence
        Switch enforceLinear_;

        //- Under-relaxation method
        //  It can be 'fixed' or 'Aitken'
        const word relaxationMethod_;

        //- Aitken's under-relaxation factor field
        volScalarField aitkenAlpha_;

        //- Aitken's residual field
        volVectorField aitkenResidual_;

        //- Ptr list of global poly patches
        //  This is a copy of a patch which is reconstructed in full on each
        //  processor. This is convenient for interpolating between two patches
        //  in parallel, as used, for example, in the fluid-solid interaction
        //  procedure
        mutable PtrList<globalPolyPatch> globalPatchesPtrList_;

        //- Optional: set displacement at internal cells
        mutable autoPtr<setCellDisplacements> setCellDispsPtr_;

        //- The mechanicalConstitutiveLaw framework, built on first use
        mutable autoPtr<mechanicalConstitutiveLawManager> mechanicalManagerPtr_;

        //- constant/mechanicalProperties, built on first use
        mutable autoPtr<IOdictionary> mechanicalPropertiesPtr_;

        //- Whether the Jacobian tangent request has been resolved
        mutable bool jacobianTangentCached_;

        //- Cached Jacobian tangent request
        mutable tangentRequest jacobianTangent_;

        //- Whether the case said anything about restart at all.
        //  Read before restart_ below, because looking that up adds it to the
        //  dictionary and the silence cannot be recovered afterwards. Silence
        //  and a deliberate 'no' are different things: one is a user who has
        //  not thought about restarting, and the other is one who has
        const Switch restartSpecified_;

        //- Optional: restart flag (default: no)
        //  Write out all fields required for a consistent restart; see the
        //  class description for the fields and the checks on continuing
        const Switch restart_;

        //- Whether a continued run has the kinematic history, the old-time
        //  displacement gradient, that a constitutive history is measured
        //  against. True for a run from the start, which has none to restore
        bool restartKinematicsAvailable_;

        //- Store rho*d2d2t(D) for efficiency
        mutable autoPtr<volVectorField> rhoD2dt2DPtr_;

        //- TwoD point corrector object
        twoDPointCorrectorS4f twoDCorrector_;

        //- Flag indicating if the case is 2-D or 3-D
        const bool twoD_;

        //- Flag indicating that the pressure equation should be solved
        const Switch solvePressure_;

        //- Calculate Jacobian using high order
        Switch highOrderJacobian_;

        //- High-order residual calculation
        Switch highOrderResidual_;

        //- Pressure
        //  Hydrostatic component of the stress tensor: p = -hyd(sigma)
        mutable autoPtr<volScalarField> pPtr_;

        // Hydrostatic stress smoothing (solvePressureEqn). See
        // smoothHydrostaticStress()

            //- Whether the law entries have been read for the setting
            mutable bool hydrostaticSmoothingRead_;

            //- Whether the law entries ask for the smoothing
            mutable bool hydrostaticSmoothingRequested_;

            //- Whether the request has been checked against the solid model
            mutable bool hydrostaticSmoothingChecked_;

            //- Scale factor on the smoothing diffusivity
            mutable scalar pressureSmoothingScaleFactor_;

            //- Smoothed hydrostatic stress, J times the mean Cauchy stress.
            //  A case's solver and relaxation entries for it use this name
            autoPtr<volScalarField> sigmaHydPtr_;

            //- Which sigmaHyd patches the leastSquaresS4f gradient uses: none
            autoPtr<boolIOList> useBoundaryFaceValuesSigmaHydPtr_;

            //- Gradient of sigmaHyd, lagged by one outer iteration
            autoPtr<volVectorField> gradSigmaHydPtr_;

            //- The law's volumetric response, dU/dJ, before smoothing
            autoPtr<volScalarField> smoothingVolumetricResponsePtr_;

        //- The implicit-gradient fields the laws read, owned and solved by
        //  the solid model. See solveImplicitGradientFields()
        mutable PtrList<volScalarField> implicitGradientFields_;

#ifdef OPENFOAM_COM
        //- fvOptions
        fv::options& fvOptions_;
#endif

    // Private Member Functions

        //- Disable solution in the out-of-plane direction for axisymmetric
        //  cases
        void checkWedges() const;

        //- Make the thermal model
        void makeThermalModel() const;

        //- Make the mechanicalProperties dictionary
        void makeMechanicalProperties() const;

        //- Refuse 'useMechanicalConstitutiveLawManager no', whose legacy
        //  mechanical model has been removed, and note the entries that only
        //  that model used and that are now ignored
        void checkRemovedMechanicalModelEntries() const;

        //- Make the rho field
        void makeRho() const;

        //- Make the U field
        void makeU() const;

        //- Make the p field
        void makeP() const;

        //- Read the hydrostatic smoothing setting from the law entries
        void readHydrostaticSmoothing() const;

        //- Make the sigma at face quadrature points field
        void makeSigmaQuad() const;

        //- Make the gradD at face quadrature points field
        void makeGradDQuad() const;

        //- Return root high-order coefficients dictionary, or an empty
        //  dictionary when highOrderCoeffs is absent
        const dictionary& highOrderCoeffsDict() const;

        //- Return high-order coefficients for displacement
        const dictionary& displacementHighOrderCoeffs() const;

        //- Return high-order coefficients for pressure
        const dictionary& pressureHighOrderCoeffs() const;

        //- Return stabilisation dictionary, creating default entries if needed
        dictionary& stabilisationDict();

        //- For calculating the position of the patch/face zone in the deformed
        //  configuration, we need to move the mesh by the point displacement
        //  field. For moving mesh approach (updated Lagrangian) we need the
        //  pointDD field, whereas for linear geometry (small strain) and total
        //  Lagrangian approaches, we need the pointD field. This function will
        //  check which field to return
        const pointVectorField& pointDorPointDD() const;

        //- Make setCellDisplacements
        void makeSetCellDisps() const;

        //- Return a reference to setCellDisplacements
        const setCellDisplacements& setCellDisps() const;

        //- Make the implicit-gradient fields the laws read, once the
        //  framework is built and before any law is evaluated, so that the
        //  first evaluation finds them
        void makeImplicitGradientFields() const;

        //- Disallow default bitwise copy construct
        solidModel(const solidModel&);

        //- Disallow default bitwise assignment
        void operator=(const solidModel&);


protected:

        //- Return the IOobject of a field whose name the owner of a shared
        //  mesh may also use, e.g. U, p or rho: on a shared mesh, the field
        //  is private to the solid model, i.e. not registered, read or
        //  written, so that it does not clash with the owner's field
        IOobject sharedMeshIOobject
        (
            const word& name,
            const fileName& instance,
            const IOobject::readOption r,
            const IOobject::writeOption w
        ) const;

        //- The mechanicalConstitutiveLaw framework, constructed on first use
        mechanicalConstitutiveLawManager& mechanicalManager() const;

        //- constant/mechanicalProperties, constructed on first use
        const IOdictionary& mechanicalProperties() const;

        //- Correct point displacement boundary conditions, symmetry planes and
        //  empty directions after interpolation.
        //
        //  Protected because a solid model that does its own point
        //  interpolation has to finish it the same way. It also applies the
        //  two-dimensional correction
        void correctPointDisplacement(pointVectorField& pointD) const;

        //- Enforce small-strain traction boundary conditions on the complete
        //  mechanical face traction
        void enforceTractionBoundaries
        (
            surfaceVectorField& traction,
            const volVectorField& D,
            const surfaceVectorField& n
        ) const;

        //- Extrapolate solidTraction patch values from adjacent cells
        void enableTractionBoundaryExtrapolation(volVectorField& D) const;

        //- Initial density, from the mechanicalConstitutiveLaw framework.
        //
        //  For the models that build their own rho field in the constructor
        //  initialiser list, where solidModel::rho() is not yet what they want
        tmp<volScalarField> initialRho() const;

        //- Displacement gradient at the face quadrature points.
        //
        //  hofvc::fGrad(). With more than one material the stencils keep to
        //  one material, and a face between two materials is reconstructed
        //  here from its owner's: see materialInterfaceQuad()
        void gradQuad
        (
            const volVectorField& D,
            CompactListList<tensor>& gradDQuad
        ) const;

        // Material interfaces with the high-order face quadrature
        //
        //  With more than one material, a face between two materials is
        //  evaluated from each side: the owner side in gradDQuad and
        //  sigmaQuad, and the neighbour side in gradDQuadNei and sigmaQuadNei,
        //  each reconstructed only from cells of its own material and
        //  evaluated by its own law, with its own history. The face traction
        //  is the weighted mean of the two sides' tractions
        //  (combineInterfaceTraction), so that neither material is preferred
        //  and the result does not depend on the order of the materials. The
        //  two sides are held together by the momentum stabilisation, whose
        //  stiffness on these faces is the series stiffness of the two
        //  materials (interfaceSeriesStiffness), and whose scale factor on
        //  these faces is interfaceStabilisationScaleFactor
        //  (addInterfaceStabilisation). On a processor face each processor
        //  evaluates its own side, as that face's owner, and the other
        //  side's traction, stiffness and distance are exchanged across the
        //  processor patch, so that both processors form the same, opposite,
        //  traction

            //- Is the high-order face quadrature used with more than one
            //  material?
            bool materialInterfaceQuad() const;

            //- Refuse what is not supported with more than one material: the
            //  high-order Jacobian, and the high-order face quadrature in a
            //  model that does not evaluate both sides of the interfaces
            void checkHighOrderMaterials() const;

            //- Does this solid model evaluate the neighbour side of the
            //  material interfaces? A model that does not is refused more
            //  than one material with the high-order face quadrature
            virtual bool supportsMaterialInterfaceQuad() const
            {
                return false;
            }

            //- Displacement gradient at the neighbour-side quadrature points
            CompactListList<tensor>& gradDQuadNei() const;

            //- Displacement gradient at the neighbour-side quadrature points,
            //  at the previous time step
            const CompactListList<tensor>& gradDQuadNei0() const;

            //- Stress at the neighbour-side quadrature points
            CompactListList<symmTensor>& sigmaQuadNei() const;

            //- Calculate the displacement gradient at the neighbour-side
            //  quadrature points
            void gradQuadInterfaceNeighbour
            (
                const volVectorField& D,
                CompactListList<tensor>& gradDQuadNei
            ) const;

            //- The integration-point topology of the neighbour side, for the
            //  mechanical law manager's flat-list updates
            const integrationPointTopology& interfaceNeighbourTopology() const;

            //- The interfaceTractionWeighting, read and checked on first
            //  use, as an index into the weightings
            label interfaceTractionWeighting() const;

            //- Replace the traction on each face between two materials,
            //  which holds the owner side's, by the weighted mean of the two
            //  sides' tractions. The weights are set by
            //  interfaceTractionWeighting in highOrderCoeffs, from each
            //  side's stiffness scale a = K/delta, with K = impK and delta
            //  the normal distance from the cell centre to the face:
            //  - average (default): one half each
            //  - harmonic: proportional to 1/a, the more compliant side
            //    counting more
            //  - stiffnessWeighted: proportional to a, the stiffer side
            //    counting more
            //  - stiffer, softer: that side's traction alone
            //  All are symmetric in the two sides, so the result does not
            //  depend on the order of the materials
            void combineInterfaceTraction
            (
                surfaceVectorField& traction,
                const surfaceVectorField& neighbourTraction,
                const volScalarField& impK
            ) const;

            //- Set impKf on the faces between two materials to the series
            //  stiffness of the two sides, |n & d|/(delta_o/K_o + delta_n/K_n),
            //  which is impK where the two materials are the same
            void interfaceSeriesStiffness
            (
                surfaceScalarField& impKf,
                const volScalarField& impK
            ) const;

            //- The interfaceStabilisationScaleFactor, read and checked on
            //  first use. The momentum stabilisation must be a single
            //  model: in high order a "multiple" can combine only alpha
            //  models, its scaleFactor is the outer factor alone, and one
            //  alpha model with the combined scaleFactor is the same
            scalar interfaceStabilisationScale() const;

            //- Set the momentum stabilisation on each face between two
            //  materials to interfaceStabilisationScaleFactor (in
            //  highOrderCoeffs, default 1) times impKf times the jump between
            //  the two sides' reconstructions over the cell-centre distance,
            //  in place of the stabilisation's own scaleFactor. Each side's
            //  traction depends only on its own material's cells, so this
            //  penalty is all that couples the two sides. With the small
            //  scaleFactor used inside a material (e.g. 0.1) the jump is
            //  barely constrained and the Krylov solver stalls (k-exact);
            //  with 1, the penalty matches the two-point coupling of the
            //  approximate Jacobian, impKf/delta, on these faces
            void addInterfaceStabilisation
            (
                surfaceVectorField& traction,
                const surfaceScalarField& impKf
            ) const;

            //- The interface owner weights of the last residual evaluation,
            //  for the high-order Jacobian; null with one material and
            //  before the first residual evaluation
            const surfaceScalarField* materialInterfaceOwnerWeight() const;

            //- The interface stabilisation multipliers of the last residual
            //  evaluation, for the high-order Jacobian; null with one
            //  material and before the first residual evaluation
            const surfaceScalarField* materialInterfaceStabMultiplier() const;

        //- Refuse a multi-material run whose gradient scheme is not
        //  material-aware.
        //
        //  A solid model takes its displacement gradient straight from
        //  fvc::grad() on the primary mesh. Across a material interface, where
        //  the displacement is continuous but its gradient jumps, that is
        //  valid only if a cell's stencil stays within its own material: a
        //  material-aware least-squares gradient does that, by drawing a
        //  cell's stencil only from cells of its own material, and
        //  leastSquaresS4f provides that guarantee
        void checkFrameworkGradScheme(const word& fieldName) const;

        //- Copy the quadrature gradient into its old-time store, at the end
        //  of the time step, while the current field holds the converged
        //  value. It is rebuilt on each evaluation, so there is nothing else
        //  to take it from.
        //
        //  Separate from updateTotalFields() so that a model overriding that
        //  can still roll the history over: the two do unrelated work, and a
        //  model wanting one does not necessarily want the other
        void rollOverQuadratureHistory();

        //- Does the case ask for the hydrostatic stress to be smoothed?
        //  That is solvePressureEqn, read from the law entry in
        //  mechanicalProperties
        bool hydrostaticSmoothingRequested() const;

        //- Can this solid model smooth the hydrostatic stress? Only one that
        //  asks for its stress as isochoric stress plus volumetric response
        //  when smoothHydrostaticStress() says so, and registers its momentum
        //  diagonal as DEqnA, can. Checked by New(), so that a model which
        //  cannot refuses the request rather than ignoring it
        virtual bool supportsHydrostaticSmoothing() const
        {
            return false;
        }

        //- Is the hydrostatic stress to be smoothed on this run?
        //
        //  solvePressureEqn replaces the explicit hydrostatic stress with the
        //  solution of
        //
        //      sigmaHyd - lap(rDAf, sigmaHyd)
        //    = sigmaHydExplicit - div(rDAf*interpolate(grad(sigmaHyd)) & Sf)
        //
        //  with rDAf = scale*interpolate(impK/DEqnA) and grad(sigmaHyd) lagged
        //  by one outer iteration. The two Laplacians differ only by the
        //  compact-minus-wide-stencil difference, so this damps the
        //  checkerboard a segregated solve of a nearly incompressible
        //  material leaves in its hydrostatic stress. It depends on the
        //  momentum matrix and so is a solid-model stabilisation, not part of
        //  the material, and a law does not do it.
        //
        //  When this answers yes, the solid model asks for the split stress
        //  into smoothingVolumetricResponse() and then calls
        //  addSmoothedHydrostaticStress(). Checked once: refuses the mixed
        //  formulation (which solves for the pressure itself), any
        //  algorithm but the implicit segregated one, and a law that cannot
        //  separate its volumetric response
        bool smoothHydrostaticStress() const;

        //- Storage for the law's volumetric response on the smoothing path
        volScalarField& smoothingVolumetricResponse();

        //- Can this solid model solve the implicit-gradient fields the laws
        //  read? Only one that calls solveImplicitGradientFields() after
        //  each cell-centred stress update can. Checked by New(), so that a
        //  model which cannot refuses such a law rather than running it with
        //  the fields frozen at their initial values
        virtual bool supportsImplicitGradientFields() const
        {
            return false;
        }

        //- Can this solid model leave the inertia out of the coefficient of
        //  its pressure stabilisation?
        //
        //  No unless the model says otherwise. Only one that solves for the
        //  pressure (solvePressure) and sets the coefficient with
        //  updateRAUf() can. Checked by New(), so that a model which cannot
        //  refuses timeStepIndependentPressureStabilisation rather than
        //  ignoring it
        virtual bool supportsTimeStepIndependentPressureStabilisation() const
        {
            return false;
        }

        //- Solve each implicit-gradient field a law reads,
        //
        //      phi - div(l^2 grad(phi)) = source,
        //
        //  with the source the current state the law names, from the stress
        //  update just made, and zero flux on the boundary. In the cells of
        //  a law that does not read it, source and l are zero; the face
        //  diffusivity is the harmonic mean of the cells' l^2, so no flux
        //  crosses into them. The laws read the solution at the next
        //  evaluation, lagged by one outer iteration, as Whelan et al.
        //  (2025) and Peerlings et al. (1996) solve it
        void solveImplicitGradientFields();

        //- Smooth the hydrostatic stress and add it to sigma, which on entry
        //  holds the isochoric stress, with smoothingVolumetricResponse()
        //  holding the volumetric response.
        //
        //  The quantity smoothed is J times the volumetric response, the
        //  hydrostatic Kirchhoff stress, and the result is divided by J
        //  again; JPtr is null for small strain. impK is the solid model's
        //  implicit stiffness. Only the cell-centred stress is smoothed: the
        //  face stress takes its hydrostatic part explicitly
        void addSmoothedHydrostaticStress
        (
            volSymmTensorField& sigma,
            const volScalarField& impK,
            const volScalarField* JPtr
        );

        //- The implicit stiffness taken from the mechanicalConstitutiveLaw
        //  framework.
        //
        //  Shared by the solid models, because the field is registered under
        //  "impK" and looked up by that name by the contact and cohesive zone
        //  models, so its name, dimensions and boundary types are not free
        tmp<volScalarField> lawImpK
        (
            mechanicalConstitutiveLawManager& manager,
            const tangentRequest req,
            const word& fieldName = "impK"
        ) const;

        //- Set the scale s of the mixed displacement-pressure PETSc system
        //  (solvePressure) to the volume average of the implicit stiffness
        //  impK, the laws' deviatoric scalar tangent. The PETSc pressure
        //  unknown is p/s and the pressure rows are multiplied by s, which
        //  leaves the roots unchanged. Set once, at construction, because
        //  the PETSc solution vector keeps p/s between time steps
        void setMixedPressureScale(const volScalarField& impK);

        //- Scale of the mixed PETSc system: p = mixedPressureScale()*pHat,
        //  with pHat the PETSc pressure unknown; the pressure rows of the
        //  residual and Jacobian are multiplied by it
        scalar mixedPressureScale() const
        {
            return mixedPressureScale_;
        }

        //- Deformation gradient at the quadrature points, F = I + gradD.T(),
        //  from a total displacement gradient there. Sized and offset to
        //  match the gradient, so every list handed to the constitutive
        //  framework shares one row structure, as it requires
        static void quadDeformationGradient
        (
            const CompactListList<tensor>& gradD,
            autoPtr<CompactListList<tensor>>& FPtr
        );

        //- Inverse and determinant of a deformation gradient at the
        //  quadrature points
        static void quadInverseAndJacobian
        (
            const CompactListList<tensor>& F,
            autoPtr<CompactListList<tensor>>& FinvPtr,
            autoPtr<CompactListList<scalar>>& JPtr
        );

        //- Set the tangential rows of the displacement gradient on the
        //  solidTraction patches (the patch types are those of D()) to the
        //  surface gradient of the displacement over each face, keeping the
        //  normal row of the adjacent cell. The boundary gradient is
        //  otherwise the adjacent cell value, half a cell from the face, so
        //  the deformed face area and normal with which the traction is
        //  applied are only first-order accurate; they depend on the
        //  tangential rows alone. The displacement at the patch points is
        //  extrapolated with the cell gradients from the adjacent fixed-value
        //  faces where there are any, else from the cells next to the
        //  adjacent traction faces. On wedge meshes the hoop row keeps the
        //  cell value
        void correctTractionPatchGradient
        (
            const volVectorField& D,
            volTensorField& gradD
        ) const;


    // Protected member functions

        //- Create a stabilisation model from the given stabilisation sub-dict
        autoPtr<stabilisationModel> createStabilisation
        (
            const word& name,
            const dimensionSet& dims
        );

        //- Reset the momentum stabilisation model with the given dimensions
        void resetMomentumStabilisation(const dimensionSet& dims);

        //- Reset the pressure stabilisation model with the given dimensions
        void resetPressureStabilisation(const dimensionSet& dims);

        //- Make the dual mesh from the mesh
        void makeDualMesh() const;

        //- Const-access to the dual mesh to mesh map object
        const dualMeshToMeshMap& dualMeshMap() const
        {
            return dualMesh().dualMeshMap();
        }

        //- Return non-const reference to solid properties dictionary
        IOdictionary& solidProperties()
        {
            return solidProperties_;
        }

        //- Return non-const reference to solidModelCoeffs dictionary
        dictionary& solidModelDict();

        //- Return non-const reference to the thermal model
        thermalModel& thermal();

        //- Return non-const reference to the density
        volScalarField& rho();

        //- Optional: cells can be forced to a specified displacement in the
        //  linear system
        void setCellDisps(fvVectorMatrix& DEqn);

        //- Apply fixed or Aitken's adaptive under-relaxation to the field
        void relaxField(volVectorField& D, int iCorr);

        //- Return write frequency for residuals information
        int infoFrequency() const
        {
            return infoFrequency_;
        }

        //- Return maximum number of correctors
        int nCorr() const
        {
            return nCorr_;
        }

        //- Return const reference to momentum stabilisation
        const stabilisationModel& momentumStabilisation() const
        {
            return momentumStabilisationPtr_();
        }

        //- Return const reference to pressure stabilisation
        const stabilisationModel& pressureStabilisation() const
        {
            return pressureStabilisationPtr_();
        }

        //- Update the momentum stabilisation for the primary displacement
        //  field (D, or DD for incremental models) and its gradient
        //  With highOrderResidual, a model that supports it uses the
        //  displacement least-squares scheme; otherwise the gradient is used
        void updateMomentumStabilisation
        (
            const volVectorField& D,
            const volTensorField& gradD
        ) const;

        //- Update the pressure stabilisation for p and its gradient
        //  With highOrderResidual, a model that supports it uses the
        //  pressure least-squares scheme; otherwise the gradient is used
        void updatePressureStabilisation
        (
            const volScalarField& p,
            const volVectorField& gradp
        ) const;

        //- Allocate the rAUf field
        void makeRAUf() const;

        //- Return const access to rAUf (lazy construction)
        const surfaceScalarField& rAUf() const;

        //- Return non-const access to rAUf (lazy construction)
        surfaceScalarField& rAUf();

        //- Set rAUf to the face-interpolated reciprocal of the diagonal of
        //  the approximate momentum equation for the primary displacement
        //  field (D, or DD for incremental models). The equation contains the
        //  inertia unless timeStepIndependentPressureStabilisation is on
        void updateRAUf
        (
            const surfaceScalarField& impKf,
            const volVectorField& D,
            const word& laplacianName
        );

        //- Make rhoD2dt2D
        void makeRhoD2dt2D() const;

        //- Return non-const access to rhoD2dt2D
        volVectorField& rhoD2dt2D() const;

        //- Return whether the pressure equation is solved
        const Switch& solvePressure() const
        {
            return solvePressure_;
        }

        //- Non-const access to the pressure
        volScalarField& p();

        //- Const access to the pressure
        const volScalarField& p() const;

#ifdef OPENFOAM_COM
        //- Return non-const access to fvOptions
        fv::options& fvOptions()
        {
            return fvOptions_;
        }
#endif

public:

    //- Runtime type information
    TypeName("solidModel");


    // Declare run-time constructor selection table

        declareRunTimeSelectionTable
        (
            autoPtr,
            solidModel,
            dictionary,
            (
                Time& runTime,
                const word& region
            ),
            (runTime, region)
        );


    // Constructors

        //- Construct from components
        solidModel
        (
            const word& type,
            Time& runTime,
            const word& region = dynamicFvMesh::defaultRegion
        );


    // Selectors

        //- Select constructed from time
        static autoPtr<solidModel> New(Time& runTime, const word& region);


    // Destructor

        virtual ~solidModel();


    // Member Functions

        // Access

            //- Return mesh
            const dynamicFvMesh& mesh() const
            {
                return *meshPtr_;
            }

            //- Return non-const mesh
            dynamicFvMesh& mesh()
            {
                return *meshPtr_;
            }

            //- Is the mesh shared with, and owned by, another model? e.g.
            //  the moving fluid mesh, for the solids4foamSolidModel mesh
            //  motion solver. The solid model then does not update the mesh,
            //  change the mesh's moving flag or clear the owner's solver
            //  performance records, and its fields whose names the owner may
            //  also use, and g, are private (see sharedMeshIOobject)
            bool sharedMesh() const
            {
                return sharedMesh_;
            }

            //- Return dualMesh
            const meshDual& dualMesh() const;

            //- Return non-const dualMesh
            meshDual& dualMesh();

            //- Return point mesh
            const pointMesh& pMesh() const
            {
                return pMesh_;
            }

            //- Return time
            const Time& runTime() const
            {
                return meshPtr_->time();
            }

            //- Return solid properties dictionary
            const dictionary& solidProperties() const
            {
                return solidProperties_;
            }

            //- Const access to the solution algorithm enum
            const solutionAlgorithm& solutionAlg() const
            {
                return solutionAlgorithm_;
            }

            //- Return true if the high-order residual discretisation is active
            bool highOrderResidual() const
            {
                return
                    solutionAlg() == solutionAlgorithm::PETSC_SNES
                 && highOrderResidual_;
            }

            //- Return true if the high-order Jacobian is active
            bool highOrderJacobian() const
            {
                return
                    solutionAlg() == solutionAlgorithm::PETSC_SNES
                 && highOrderJacobian_;
            }

            //- Requested fidelity of the material tangent used to build the
            //  Jacobian, from the 'jacobianTangent' entry of the solid model
            //  coefficients dictionary.
            //  Each solid model supplies its own default, because today's
            //  defaults differ: the cell-centred models want a scalar tangent,
            //  the vertex-centred ones a fourth-order one. Existing cases
            //  therefore keep their behaviour without dictionary changes.
            //  This entry is orthogonal to highOrderJacobian(), which selects
            //  a different discrete operator rather than a tangent fidelity.
            //  The deprecated 'approximateJacobian' switch is still read, and
            //  maps yes to scalar and no to fourthOrder
            tangentRequest jacobianTangent
            (
                const tangentRequest deflt
            ) const;

            //- Is it a new time step? This function return true the first time
            //  it is called in a time step
            bool newTimeStep() const;

            //- Return const-reference to the density
            const volScalarField& rho() const;

            //- Return const reference to solidModelCoeffs dictionary
            const dictionary& solidModelDict() const;

            //- Return const reference to the thermal model
            const thermalModel& thermal() const;

            //- Return the volume-to-point interpolation for this mesh
#ifdef OPENFOAM_NOT_EXTEND
            const enhancedVolPointInterpolation& volToPoint() const;
#else
            const newLeastSquaresVolPointInterpolation& volToPoint() const;
#endif

            //- Return non-const reference to D
            virtual volVectorField& D()
            {
                return D_;
            }

            //- Return const reference to D
            virtual const volVectorField& D() const
            {
                return D_;
            }

            //- Return non-const reference to DD
            virtual volVectorField& DD()
            {
                return DD_;
            }

            //- Return const reference to DD
            virtual const volVectorField& DD() const
            {
                return DD_;
            }

            //- Return non-const reference to U
            virtual volVectorField& U()
            {
                if (UPtr_.empty())
                {
                    makeU();
                }

                return autoPtrRef(UPtr_);
            }

            //- Return const reference to U
            virtual const volVectorField& U() const
            {
                if (UPtr_.empty())
                {
                    makeU();
                }

                return autoPtrRef(UPtr_);
            }

            //- Return non-const reference to UPtr
            virtual autoPtr<volVectorField>& UPtr()
            {
                return UPtr_;
            }

            //- Return non-const reference to pointD
            virtual pointVectorField& pointD()
            {
                return pointD_;
            }

            //- Return const reference to pointD
            virtual const pointVectorField& pointD() const
            {
                return pointD_;
            }

            //- Return non-const reference to pointDD
            virtual pointVectorField& pointDD()
            {
                return pointDD_;
            }

            //- Return const reference to pointDD
            virtual const pointVectorField& pointDD() const
            {
                return pointDD_;
            }

            //- Return velocity at a point
            virtual vector pointU(const label pointID) const;

            //- Return non-const reference to gradD
            virtual volTensorField& gradD()
            {
                return gradD_;
            }

            //- Return const reference to gradD
            virtual const volTensorField& gradD() const
            {
                return gradD_;
            }

            //- Return non-const reference to gradD at face quadrature points
            virtual CompactListList<tensor>& gradDQuad()
            {
                if (gradDQuadPtr_.empty())
                {
                    makeGradDQuad();
                }

                return autoPtrRef(gradDQuadPtr_);
            }

            //- Gradient of total displacement at face quadrature points at
            //  the previous time step
            virtual const CompactListList<tensor>& gradDQuad0() const;

            //- Return const reference to gradD at face quadrature points
            virtual const CompactListList<tensor>& gradDQuad() const
            {
                if (gradDQuadPtr_.empty())
                {
                    makeGradDQuad();
                }

                return autoPtrRef(gradDQuadPtr_);
            }

            //- Return non-const reference to gradDD
            virtual volTensorField& gradDD()
            {
                return gradDD_;
            }

            //- Return const reference to gradDD
            virtual const volTensorField& gradDD() const
            {
                return gradDD_;
            }

            //- Return non-const reference to sigma
            virtual volSymmTensorField& sigma()
            {
                return sigma_;
            }

            //- Return const reference to sigma
            virtual const volSymmTensorField& sigma() const
            {
                return sigma_;
            }

            //- Return non-const reference to sigma at face quarature points
            virtual CompactListList<symmTensor>& sigmaQuad()
            {
                if (sigmaQuadPtr_.empty())
                {
                    makeSigmaQuad();
                }

                return autoPtrRef(sigmaQuadPtr_);
            }

            //- Return const reference to sigma at face quadrature points
            virtual const CompactListList<symmTensor>& sigmaQuad() const
            {
                if (sigmaQuadPtr_.empty())
                {
                    makeSigmaQuad();
                }

                return autoPtrRef(sigmaQuadPtr_);
            }

            //- Return nonlinear geometry enumerator
            virtual nonLinearGeometry::nonLinearType nonLinGeom() const = 0;

            //- Return const reference to the gravitational acceleration
            const uniformDimensionedVectorField& g() const
            {
                return g_;
            }

            //- Return const access to the damping coefficient
            const dimensionedScalar& dampingCoeff() const
            {
                return dampingCoeff_;
            }

            //- Each solidModel must indicate whether D or DD is the primary
            //  solution variable
            virtual volVectorField& solutionD() = 0;

            //- Const-reference to the twoD point corrector object
            const twoDPointCorrectorS4f& twoDCorrector() const
            {
                return twoDCorrector_;
            }

            //- Apply the 2-D point correction to the given points; collective,
            //  so it must be called on every processor, including those
            //  holding no points of this region
            void twoDCorrectPoints(vectorField& points) const;

            //- Is the model two-dimensional
            const bool& twoD() const
            {
                return twoD_;
            }
            //- Return the displacement least-squares reconstruction scheme
            //  for the high order discretisation
            const leastSquaresScheme& displacementLeastSquares() const;

            //- Return the pressure least-squares reconstruction scheme
            //  for the high order discretisation
            const leastSquaresScheme& pressureLeastSquares() const;

            //- Face zone point displacement increment
            virtual tmp<vectorField> faceZonePointDisplacementIncrement
            (
                const label interfaceI
            ) const;

            //- Face zone point displacement increment
            virtual tmp<vectorField> faceZonePointDisplacementOld
            (
                const label interfaceI
            ) const;

            //- Face zone acceleration
            virtual tmp<vectorField> faceZoneAcceleration
            (
                const label interfaceI
            ) const;

            //- Face zone temperature
            virtual tmp<scalarField> faceZoneTemperature
            (
                const label interfaceI
            ) const
            {
                NotImplemented;
                return tmp<scalarField>(new scalarField());
            }

            //- Face zone heat flux
            virtual tmp<scalarField> faceZoneHeatFlux
            (
                const label interfaceI
            ) const
            {
                NotImplemented;
                return tmp<scalarField>(new scalarField());
            }

            //- Face zone heat transfer coeff (delta/lambda)
            virtual tmp<scalarField> faceZoneHeatTransferCoeff
            (
                const label interfaceI
            ) const
            {
                NotImplemented;
                return tmp<scalarField>(new scalarField());
            }

            //- Return enforceLinear switch
            const Switch& enforceLinear() const
            {
                return enforceLinear_;
            }

            //- Return enforceLinear switch
            Switch& enforceLinear()
            {
                return enforceLinear_;
            }

            //- Return restart switch
            const Switch& restart() const
            {
                return restart_;
            }

            //- Does this model take an incremental approach?
            //  i.e. does it solve for DD instead of D?
            //  This defaults to false but can be overwritten
            virtual bool incremental() const
            {
                return false;
            }

            //- Does this model move the mesh?
            virtual bool movingMesh() const
            {
                return false;
            }

            //- This function will check that the D field was read from disk
            virtual void DisRequired();

            //- This function will check that the DD field was read from disk
            virtual void DDisRequired();

            //- This function will check that the pointD field was read from
            //  disk
            virtual void pointDisRequired();

            //- Make the global poly patches
            void makeGlobalPatches
            (
                const wordList& patchNames,
                const bool currentConfiguration = true
            ) const;

            //- Return const-access to the global poly patches
            const PtrList<globalPolyPatch>& globalPatches() const;

            //- Clear global poly patches
            void clearGlobalPatches() const;

            //- Synchronise global patches with the deformed solid points
            //  The deformed patch points are the mesh patch points displaced
            //  by pointDorPointDD(), which is the displacement increment for
            //  moving mesh (updated Lagrangian) approaches and the total
            //  displacement for the others.  This is the same expression
            //  makeGlobalPatches() uses to build the zone in the first place
            //
            //  For a moving mesh this is only correct while the mesh still
            //  holds the points that pointDD is measured from, that is before
            //  moveMesh() is called for the current time step.  Calling it
            //  after the mesh has been moved, but before pointDD is reset,
            //  would add the same increment a second time
            //
            //  All current callers satisfy this: the only caller is
            //  fluidSolidInterface::updateResidual(), and every coupling
            //  scheme calls that before solid().updateTotalFields(), which is
            //  where the mesh is moved
            //
            //  Note: this is a collective operation in parallel
            void syncGlobalPatches() const;

        // Edit

            //- Return the initial shear modulus from the
            //  mechanicalConstitutiveLaw framework, i.e. 3/4 of the
            //  deviatoric scalar tangent at zero strain
            tmp<volScalarField> shearModulus() const;

            //- Interpolate displacement to points on the primary mesh
            //  Public so that coupling algorithms which update the solid
            //  displacement directly, e.g. monolithic FSI, can keep the
            //  point displacement consistent
            void interpolatePointDisplacement
            (
                const volVectorField& D,
                const volTensorField& gradD,
                pointVectorField& pointD
            );

            //- Set traction at specified patch
            virtual void setTraction
            (
                fvPatchVectorField& tractionPatch,
                const vectorField& traction
            );

            //- Set traction component at specified patch quadrature points
            virtual void setTractionQuadrature
            (
                fvPatchVectorField& tractionPatch,
                const CompactListList<vector>& traction
            );

            //- Set traction at specified patch
            virtual void setTraction
            (
                const label interfaceI,
                const label patchID,
                const vectorField& faceZoneTraction
            );

            //- Set pressure at specified patch
            virtual void setPressure
            (
                fvPatchVectorField& tractionPatch,
                const scalarField& pressure
            );

            //- Set pressure at specified patch
            virtual void setPressure
            (
                const label interfaceI,
                const label patchID,
                const scalarField& faceZonePressure
            );

            //- Set temperature and heat flux at specified patch
            virtual void setTemperatureAndHeatFlux
            (
                const label interfaceI,
                const label patchID,
                const scalarField& faceZoneTemperature,
                const scalarField& faceZoneHeatFlux
            )
            {
                NotImplemented;
            }

            //- Set equivalent interface heat transfer coefficient
            virtual void setEqInterHeatTransferCoeff
            (
                const label interfaceI,
                const label patchID,
                const scalarField& faceZoneHTC
            )
            {
                NotImplemented;
            }

            //- Let the material model recalculate the density
            virtual void recalculateRho();

            //- Clear least-squares reconstruction data
            virtual void clearLeastSquaresData();

            //- Check if solid model is diverging using the Jacobian field
            virtual Switch& checkEnforceLinear(const volScalarField& J);

            //- Check if solid model is diverging using the Jacobian field
            virtual Switch& checkEnforceLinear(const surfaceScalarField& J);

            //- Update the size of the time-step
            virtual void setDeltaT(Time& runTime)
            {}

            //- Evolve the solid model
            virtual bool evolve() = 0;

            //- Traction boundary surface normal gradient
            //  Given the user-specified boundary patch traction, this function
            //  should return the surface normal gradient
            //  This function is used by traction-type boundary conditions to
            //  set the boundary gradient
            virtual tmp<Foam::vectorField> tractionBoundarySnGrad
            (
                const vectorField& traction,
                const scalarField& pressure,
                const fvPatch& patch
            ) const = 0;

            //- Update total accumulated fields
            virtual void updateTotalFields();

            //- Write fields
            virtual void writeFields(const Time& runTime);

            //- Move the mesh by the provided point displacement field
            //  Note: any global patches must be synchronised before this is
            //  called.  syncGlobalPatches() displaces the mesh points by
            //  pointDD, so once the mesh itself has been moved by pointDD the
            //  same increment would be counted twice.  In fluid-solid
            //  interaction this is reached from updateTotalFields(), after
            //  the coupling loop has finished
            virtual void moveMesh
            (
                const pointField& oldPoints,
                const pointVectorField& pointDD
            );

            //- End of the program
            virtual void end();

        // Coupling

            //- Return a coupling field by name.
            //  Used by electro-mechanical coupling to extract fields such as
            //  the deformation gradient from the solid model.
            //  Default implementation triggers a FatalError.
            virtual tmp<volTensorField> couplingField
            (
                const word& fieldName
            ) const;

            //- Write function must be defined for regIOobjects
            virtual bool writeData(Ostream&) const
            {
                return false;
            }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
