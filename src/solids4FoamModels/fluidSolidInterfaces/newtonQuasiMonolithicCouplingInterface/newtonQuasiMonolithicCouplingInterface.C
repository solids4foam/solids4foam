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

#ifdef USE_PETSC

#ifdef OPENFOAM_COM

#include <limits>
#include "newtonQuasiMonolithicCouplingInterface.H"
#include "addToRunTimeSelectionTable.H"
#include "interfaceToInterfaceMapping.H"
#include "fixedValueFvPatchFields.H"
#include "fixedGradientFvPatchFields.H"
#include "fixedDisplacementFvPatchVectorField.H"
#include "solidTractionFvPatchVectorField.H"
#include "newtonIcoFluid.H"
#include "OStringStream.H"
#include "linGeomVelocitySolid.H"
#include "nonLinGeomTotalLagVelocitySolid.H"
#include "dynamicMotionSolverFvMesh.H"
#include "motionSolver.H"
#include "meshMotionSolidModelFvMotionSolver.H"
#include "meshMotionTotalDispSolid.H"
#include "nonLinGeomTotalLagTotalDispSolid.H"
#include "fluidMeshMotionCoupler.H"
#include "velocityFluidMeshMotionCoupler.H"
#include "displacementFluidMeshMotionCoupler.H"
#include "points0MotionSolver.H"
#include "fixedValuePointPatchFields.H"
#include "calculatedPointPatchFields.H"
#include "globalIndex.H"
#include "labelPairHashes.H"
#include "compatibilityFunctions.H"
#include "fvcMeshPhi.H"
#include "petscErrorHandling.H"
#include "clockTime.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace fluidSolidInterfaces
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(newtonQuasiMonolithicCouplingInterface, 0);
addToRunTimeSelectionTable
(
    fluidSolidInterface, newtonQuasiMonolithicCouplingInterface, dictionary
);

namespace
{

// Stop unless the interface condition of a field is one of the given types
// exactly. The coupling sets the interface values itself: a condition merely
// derived from one of these types, e.g. newMovingWallVelocity for the fluid
// velocity, would set its own values when the boundary conditions are
// corrected, and silently decouple the two regions
template<class PatchField>
void checkInterfaceConditionType
(
    const PatchField& patchField,
    const word& fieldName,
    const wordList& allowedTypes
)
{
    if (!allowedTypes.found(patchField.type()))
    {
        string required;
        forAll(allowedTypes, typeI)
        {
            if (typeI > 0)
            {
                required += " or ";
            }
            required += "'";
            required += allowedTypes[typeI];
            required += "'";
        }

        FatalErrorInFunction
            << "The " << fieldName << " condition on the interface patch "
            << patchField.patch().name() << " is '" << patchField.type()
            << "', but the quasi-monolithic coupling needs exactly "
            << required.c_str() << ", not a condition derived from it: the "
            << "coupling sets the interface values itself" << exit(FatalError);
    }
}


// Stop unless the solid interface condition is solidTraction exactly, with a
// traction that only the coupling sets: no traction or pressure time series
// or field, which would replace or add to it every time-step, and no
// under-relaxation of the patch gradient
void checkSolidInterfaceTraction(const fvPatchVectorField& patchField)
{
    checkInterfaceConditionType
    (
        patchField,
        "solid " + patchField.internalField().name(),
        wordList(1, solidTractionFvPatchVectorField::typeName)
    );

    const solidTractionFvPatchVectorField& tractionPatch =
        refCast<const solidTractionFvPatchVectorField>(patchField);

    if
    (
        tractionPatch.prescribedLoad()
     || mag(tractionPatch.relaxationFactor() - 1) > SMALL
    )
    {
        FatalErrorInFunction
            << "The solidTraction condition on the solid interface patch "
            << patchField.patch().name() << " must not prescribe a traction "
            << "or pressure series or field, or an under-relaxation factor: "
            << "the quasi-monolithic coupling sets the interface traction"
            << exit(FatalError);
    }

    // The solid applies the traction minus the pressure: a pressure read
    // from the boundary condition would add to the fluid load
    const scalarField& pressure = tractionPatch.pressure();
    forAll(pressure, faceI)
    {
        if (mag(pressure[faceI]) > 0)
        {
            FatalErrorInFunction
                << "The solidTraction condition on the solid interface patch "
                << patchField.patch().name() << " has a nonzero pressure: "
                << "the quasi-monolithic coupling sets the complete interface "
                << "traction, and the pressure would be applied in addition "
                << "to it. Set the pressure to uniform 0 on "
                << patchField.patch().name() << exit(FatalError);
        }
    }
}


// Warn about conditions that change between a fixed value and a zero gradient
// with the sign of the face flux. They read the flux of the previous residual
// evaluation, so where the flow reverses, the residual is not a function of
// the unknowns alone and the Newton solve can stall
template<class Type>
void warnFlowDirectionSwitch
(
    const GeometricField<Type, fvPatchField, volMesh>& field
)
{
    wordHashSet switching;
    switching.insert("inletOutlet");
    switching.insert("uniformInletOutlet");
    switching.insert("outletInlet");
    switching.insert("freestream");
    switching.insert("freestreamVelocity");
    switching.insert("pressureInletOutletVelocity");
    switching.insert("pressureInletOutletParSlipVelocity");
    switching.insert("rotatingPressureInletOutletVelocity");
    switching.insert("fixedNormalInletOutletVelocity");
    switching.insert("totalPressure");
    switching.insert("uniformTotalPressure");

    forAll(field.boundaryField(), patchI)
    {
        const fvPatchField<Type>& patchField = field.boundaryField()[patchI];

        if (switching.found(patchField.type()))
        {
            WarningInFunction
                << "The " << patchField.type() << " condition of "
                << field.name() << " on patch " << patchField.patch().name()
                << " switches with the direction of the flow. If the flow "
                << "reverses on this patch, the Newton solve can stall and "
                << "stop the run." << nl
                << "    Consider a zeroGradient velocity with a prescribed "
                << "pressure (see the README of the coupling)" << endl;
        }
    }
}


PetscBool petscOptionEnabled(const char* name)
{
    PetscBool enabled = PETSC_FALSE;
    PetscOptionsGetBool(nullptr, nullptr, name, &enabled, nullptr);

    return enabled;
}


// Names of the blocks of the per-block convergence test, in the order of
// newtonQuasiMonolithicCouplingInterface::convergenceBlock
const char* const blockConvergenceNames[] =
{
    "momentum",
    "continuity",
    "fluid",
    "solid"
};

// Default floor tolerance of a block, relative to its run reference
const scalar blockConvergenceDefaultFloor = 1e-7;


// Dictionary written at full double precision whatever the writePrecision,
// so that the run references of the per-block convergence test read back
// exactly on a restart
class fullPrecisionIOdictionary
:
    public IOdictionary
{
public:

    fullPrecisionIOdictionary(const IOobject& io)
    :
        IOdictionary(io)
    {}

    virtual bool writeData(Ostream& os) const
    {
        const int oldPrecision =
            os.precision(std::numeric_limits<scalar>::max_digits10);

        const bool ok = IOdictionary::writeData(os);

        os.precision(oldPrecision);

        return ok;
    }
};


}


// * * * * * * * * * * * Private Member Functions* * * * * * * * * * * * * * //


void newtonQuasiMonolithicCouplingInterface::makeIsFluidIsMotionIsSolid() const
{
    if
    (
        isFluid_ != nullptr
     || isFluidVelocity_ != nullptr
     || isFluidPressure_ != nullptr
     || isSolid_ != nullptr
    )
    {
        FatalErrorInFunction
            << "Pointer already set" << exit(FatalError);
    }

    const bool twoD = fluid().twoD();

    // Fluid block parameters
    const label fluidBlockn = fluid().mesh().nCells();
    const label fluidBlockSize = twoD ? 3 : 4;
    const label fluidLocalSize = fluidBlockn*fluidBlockSize;

    // Solid block parameters (needed early for global start calculation)
    const label solidBlockn = solid().mesh().nCells();
    const label solidBlockSize = twoD ? 2 : 3;
    const label solidLocalSize = solidBlockn*solidBlockSize;

    // The Vec layout is per-process interleaved: each process owns
    // [proc_fluid, proc_solid] as a contiguous chunk. We need the IS
    // global indices to match this layout, NOT block-wise numbering.
    const label totalLocalSize = fluidLocalSize + solidLocalSize;
    const globalIndex vecGI(totalLocalSize);
    const label vecGlobalStart = vecGI.localStart();
    const label localFluidStart = vecGlobalStart;

    // Fluid IS: each process owns its local portion of the fluid indices
    ISCreateStride
    (
        PETSC_COMM_WORLD, fluidLocalSize, localFluidStart, 1, &isFluid_
    );

    // Fluid velocity field IS: velocity DOF indices within the fluid block
    {
        const label nVelPerCell = twoD ? 2 : 3;
        const label nVel = fluidBlockn*nVelPerCell;

        List<PetscInt> idx(nVel);

        PetscInt k = 0;
        for (label c = 0; c < fluidBlockn; ++c)
        {
            const PetscInt base = localFluidStart + c*fluidBlockSize;
            idx[k++] = base + 0;
            idx[k++] = base + 1;
            if (!twoD)
            {
                idx[k++] = base + 2;
            }
        }

        ISCreateGeneral
        (
            PETSC_COMM_WORLD,
            idx.size(),
            idx.begin(),
            PETSC_COPY_VALUES,
            &isFluidVelocity_
        );
    }

    // Fluid pressure field IS: pressure DOF indices within the fluid block
    {
        List<PetscInt> idx(fluidBlockn);

        for (label c = 0; c < fluidBlockn; ++c)
        {
            const PetscInt base = localFluidStart + c*fluidBlockSize;
            idx[c] = base + (fluidBlockSize - 1);
        }

        ISCreateGeneral
        (
            PETSC_COMM_WORLD,
            idx.size(),
            idx.begin(),
            PETSC_COPY_VALUES,
            &isFluidPressure_
        );
    }

    // Solid IS: each process owns its local portion, offset by the local
    // fluid size within this process's chunk of the Vec
    {
        ISCreateStride
        (
            PETSC_COMM_WORLD,
            solidLocalSize,
            vecGlobalStart + fluidLocalSize,
            1,
            &isSolid_
        );
    }
}


foamPetscSnesSolver& newtonQuasiMonolithicCouplingInterface::solver()
{
    if (solverPtr_.empty())
    {
        FatalErrorInFunction
            << "Solver not created" << abort(FatalError);
    }

    return solverPtr_();
}


const foamPetscMeshAssembly&
newtonQuasiMonolithicCouplingInterface::fluidAssembly() const
{
    return refCast<const foamPetscSnesHelper>(fluid()).assembly();
}


const foamPetscMeshAssembly&
newtonQuasiMonolithicCouplingInterface::solidAssembly() const
{
    return refCast<const foamPetscSnesHelper>(solid()).assembly();
}


foamPetscSnesHelper& newtonQuasiMonolithicCouplingInterface::motion()
{
    // Only available for the meshMotionSolidModelFvMotionSolver mesh motion
    // solver

    if (!isA<dynamicMotionSolverFvMesh>(fluidMesh()))
    {
        FatalErrorInFunction
            << "The mesh motion solver is not "
            << meshMotionSolidModelFvMotionSolver::typeName
            << exit(FatalError);
    }

    if
    (
        !isA<meshMotionSolidModelFvMotionSolver>
        (
            refCast<dynamicMotionSolverFvMesh>(fluidMesh()).motion()
        )
    )
    {
        FatalErrorInFunction
            << "The mesh motion solver is not "
            << meshMotionSolidModelFvMotionSolver::typeName
            << exit(FatalError);
    }

    // Cast the fluid mesh to a dynamicMotionSolverFvMesh then access its motion
    // solver and cast it to a foamPetscSnesHelper
    // This will only suceed if using a motion solver based on a
    // foamPetscSnesHelper solver
    const foamPetscSnesHelper& motion =
        refCast<const foamPetscSnesHelper>
        (
            refCast<const meshMotionSolidModelFvMotionSolver>
            (
                refCast<dynamicMotionSolverFvMesh>(fluidMesh()).motion()
            ).model()
        );

    // Cast away the const-ness (sorry)
    return const_cast<foamPetscSnesHelper&>(motion);
}


solidModel& newtonQuasiMonolithicCouplingInterface::motionSolid()
{
    return refCast<solidModel>(motion());
}


pointVectorField& newtonQuasiMonolithicCouplingInterface::motionPointD()
{
    if (solidModelMeshMotion_)
    {
        return motionSolid().pointD();
    }

    if (interfacePointDPtr_.empty())
    {
        makeInterfacePointD();
    }

    return interfacePointDPtr_();
}


void newtonQuasiMonolithicCouplingInterface::makeInterfacePointD()
{
    if (interfacePointDPtr_.valid() || interfacePoints0Ptr_.valid())
    {
        FatalErrorInFunction
            << "Pointer already set" << abort(FatalError);
    }

    const label fluidPatchID = fluidSolidInterface::fluidPatchIndices()[0];
    const polyPatch& fluidPatch = fluidMesh().boundaryMesh()[fluidPatchID];

    // The reference points of the fluid mesh, as used by the displacement
    // motion solvers: constant/polyMesh/points0, or else the points of the
    // initial mesh
    const pointIOField points0(points0MotionSolver::points0IO(fluidMesh()));

    interfacePoints0Ptr_.reset
    (
        new vectorField(points0, fluidPatch.meshPoints())
    );

    // The interface point displacement is read on a restart, so that the
    // interface displacement offset is recovered (see
    // setInterfaceDisplacementOffsets); otherwise it is the current
    // displacement of the fluid interface points
    IOobject io
    (
        "interfacePointD",
        fluidMesh().time().timeName(),
        fluidMesh(),
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    );

    if (io.typeHeaderOk<pointVectorField>(true))
    {
        Info<< "Reading " << io.name() << endl;

        interfacePointDPtr_.reset
        (
            new pointVectorField(io, pointMesh::New(fluidMesh()))
        );
    }
    else
    {
        wordList patchTypes
        (
            fluidMesh().boundaryMesh().size(),
            calculatedPointPatchVectorField::typeName
        );
        patchTypes[fluidPatchID] = fixedValuePointPatchVectorField::typeName;

        interfacePointDPtr_.reset
        (
            new pointVectorField
            (
                IOobject
                (
                    io.name(),
                    io.instance(),
                    io.db(),
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                pointMesh::New(fluidMesh()),
                dimensionedVector(dimLength, Zero),
                patchTypes
            )
        );

        boundaryFieldRef(interfacePointDPtr_())[fluidPatchID] ==
            vectorField(fluidMesh().points(), fluidPatch.meshPoints())
          - interfacePoints0Ptr_();
    }

    checkInterfaceConditionType
    (
        interfacePointDPtr_().boundaryField()[fluidPatchID],
        io.name(),
        wordList(1, fixedValuePointPatchVectorField::typeName)
    );
}


void newtonQuasiMonolithicCouplingInterface::updateFluidMesh()
{
    if (solidModelMeshMotion_)
    {
        // The mesh motion solid model takes the interface displacement from
        // its pointD
        fluidMesh().update();

        return;
    }

    // Set the change of the fluid interface points from their current
    // positions to the interface point displacement in the motion solver,
    // as the partitioned couplings do, and move the fluid mesh
    const label fluidPatchID = fluidSolidInterface::fluidPatchIndices()[0];
    const polyPatch& fluidPatch = fluidMesh().boundaryMesh()[fluidPatchID];
    const vectorField& interfacePointD =
        refCast<const fixedValuePointPatchVectorField>
        (
            motionPointD().boundaryField()[fluidPatchID]
        );

    fluidMeshMotion().setPatchMotion
    (
        fluidPatchID,
        interfacePoints0Ptr_()
      + interfacePointD
      - vectorField(fluidMesh().points(), fluidPatch.meshPoints())
    );

    fluidMeshMotion().commit();

    fluidMesh().update();
}


void newtonQuasiMonolithicCouplingInterface::calcInterfaceFaceWeights() const
{
    if (fluidFaceSolidFacesPtr_.valid())
    {
        FatalErrorInFunction
            << "Pointer already set!" << abort(FatalError);
    }

    if (interfaceToInterfaceList().size() != 1)
    {
        FatalErrorInFunction
            << "Currently, only one interface is allowed when using "
            << typeName << abort(FatalError);
    }

    // The mapping is constructed with the fluid zone as zoneA and the solid
    // zone as zoneB
    const interfaceToInterfaceMapping& interfaceMap =
        interfaceToInterfaceList()[0];
    const standAlonePatch& fluidZone = interfaceMap.zoneA();
    const standAlonePatch& solidZone = interfaceMap.zoneB();

    fluidFaceSolidFacesPtr_.reset(new labelListList());
    fluidFaceSolidWeightsPtr_.reset(new scalarListList());
    interfaceMap.zoneToZoneFaceWeights
    (
        solidZone,
        fluidZone,
        fluidFaceSolidFacesPtr_(),
        fluidFaceSolidWeightsPtr_()
    );

    solidFaceFluidFacesPtr_.reset(new labelListList());
    solidFaceFluidWeightsPtr_.reset(new scalarListList());
    interfaceMap.zoneToZoneFaceWeights
    (
        fluidZone,
        solidZone,
        solidFaceFluidFacesPtr_(),
        solidFaceFluidWeightsPtr_()
    );

    if
    (
        fluidFaceSolidFacesPtr_().size() != fluidZone.size()
     || solidFaceFluidFacesPtr_().size() != solidZone.size()
    )
    {
        FatalErrorInFunction
            << "The interface face transfer addressing has the wrong size"
            << abort(FatalError);
    }

    // Report the range of the weight sums, which are 1 where a face is fully
    // covered by the other side of the interface
    const scalarListList& fluidW = fluidFaceSolidWeightsPtr_();
    scalarField fluidWSum(fluidW.size(), 0.0);
    forAll(fluidW, faceI)
    {
        fluidWSum[faceI] = sum(fluidW[faceI]);
    }

    const scalarListList& solidW = solidFaceFluidWeightsPtr_();
    scalarField solidWSum(solidW.size(), 0.0);
    forAll(solidW, faceI)
    {
        solidWSum[faceI] = sum(solidW[faceI]);
    }

    Info<< "Interface face transfer weight sums (" << interfaceMap.type()
        << "): fluid faces min " << min(fluidWSum) << " max "
        << max(fluidWSum) << ", solid faces min " << min(solidWSum)
        << " max " << max(solidWSum) << endl;
}


const labelListList&
newtonQuasiMonolithicCouplingInterface::fluidFaceSolidFaces() const
{
    if (fluidFaceSolidFacesPtr_.empty())
    {
        calcInterfaceFaceWeights();
    }

    return fluidFaceSolidFacesPtr_();
}


const scalarListList&
newtonQuasiMonolithicCouplingInterface::fluidFaceSolidWeights() const
{
    if (fluidFaceSolidWeightsPtr_.empty())
    {
        calcInterfaceFaceWeights();
    }

    return fluidFaceSolidWeightsPtr_();
}


const labelListList&
newtonQuasiMonolithicCouplingInterface::solidFaceFluidFaces() const
{
    if (solidFaceFluidFacesPtr_.empty())
    {
        calcInterfaceFaceWeights();
    }

    return solidFaceFluidFacesPtr_();
}


const scalarListList&
newtonQuasiMonolithicCouplingInterface::solidFaceFluidWeights() const
{
    if (solidFaceFluidWeightsPtr_.empty())
    {
        calcInterfaceFaceWeights();
    }

    return solidFaceFluidWeightsPtr_();
}


template<class Type>
tmp<Field<Type>> newtonQuasiMonolithicCouplingInterface::solidZoneToFluidZone
(
    const Field<Type>& solidZoneField
) const
{
    const labelListList& addr = fluidFaceSolidFaces();
    const scalarListList& w = fluidFaceSolidWeights();

    tmp<Field<Type>> tresult(new Field<Type>(addr.size(), Zero));
    Field<Type>& result = tresult.ref();

    forAll(result, fluidFaceI)
    {
        forAll(addr[fluidFaceI], i)
        {
            result[fluidFaceI] +=
                w[fluidFaceI][i]*solidZoneField[addr[fluidFaceI][i]];
        }
    }

    return tresult;
}


template<class Type>
tmp<Field<Type>> newtonQuasiMonolithicCouplingInterface::fluidZoneToSolidZone
(
    const Field<Type>& fluidZoneField
) const
{
    const labelListList& addr = solidFaceFluidFaces();
    const scalarListList& w = solidFaceFluidWeights();

    tmp<Field<Type>> tresult(new Field<Type>(addr.size(), Zero));
    Field<Type>& result = tresult.ref();

    forAll(result, solidFaceI)
    {
        forAll(addr[solidFaceI], i)
        {
            result[solidFaceI] +=
                w[solidFaceI][i]*fluidZoneField[addr[solidFaceI][i]];
        }
    }

    return tresult;
}


template<class Type>
tmp<Field<Type>>
newtonQuasiMonolithicCouplingInterface::fluidZoneToSolidZoneTranspose
(
    const Field<Type>& fluidZoneField
) const
{
    const labelListList& addr = fluidFaceSolidFaces();
    const scalarListList& w = fluidFaceSolidWeights();

    tmp<Field<Type>> tresult
    (
        new Field<Type>(solidFaceFluidFaces().size(), Zero)
    );
    Field<Type>& result = tresult.ref();

    forAll(addr, fluidFaceI)
    {
        forAll(addr[fluidFaceI], i)
        {
            result[addr[fluidFaceI][i]] +=
                w[fluidFaceI][i]*fluidZoneField[fluidFaceI];
        }
    }

    return tresult;
}


tmp<scalarField>
newtonQuasiMonolithicCouplingInterface::solidInterfaceMagSf() const
{
    const label solidPatchID = fluidSolidInterface::solidPatchIndices()[0];
    const fvPatch& solidPatch = solidMesh().boundary()[solidPatchID];
    const solidTractionFvPatchVectorField& solidTractionPatch =
        refCast<const solidTractionFvPatchVectorField>
        (
            solid().D().boundaryField()[solidPatchID]
        );

    tmp<scalarField> tmagSf(new scalarField(solidPatch.magSf()));

    if
    (
        solid().nonLinGeom() != nonLinearGeometry::LINEAR_GEOMETRY
     && !solidTractionPatch.useUndeformedArea()
    )
    {
        // Deformed solid face areas, as used by the solid
        const tensorField F
        (
            I + solid().gradD().boundaryField()[solidPatchID].T()
        );

        tmagSf.ref() = mag(det(F)*(inv(F)().T() & solidPatch.Sf()));
    }

    return tmagSf;
}


void newtonQuasiMonolithicCouplingInterface::checkFixedTimeStep() const
{
    const Time& runTime = fluidMesh().time();

    if (runTime.controlDict().getOrDefault("adjustTimeStep", false))
    {
        FatalIOErrorInFunction(runTime.controlDict())
            << "The " << typeName << " coupling needs a fixed time step. "
            << "Set adjustTimeStep no" << exit(FatalIOError);
    }

    if
    (
        mag(runTime.deltaTValue() - runTime.deltaT0Value())
      > 1e-5*runTime.deltaT0Value()
    )
    {
        FatalErrorInFunction
            << "The " << typeName << " coupling needs a fixed time step, "
            << "but deltaT is " << runTime.deltaTValue() << " and the "
            << "previous time step " << runTime.deltaT0Value() << " at time "
            << runTime.timeName() << exit(FatalError);
    }
}


void newtonQuasiMonolithicCouplingInterface::destroySubMats()
{
    if (subMatsPtr_ != nullptr)
    {
        for (label i = 0; i < nRegions_*nRegions_; ++i)
        {
            MatDestroy(&subMatsPtr_[i]);
        }

        delete[] subMatsPtr_;
        subMatsPtr_ = nullptr;
    }
}


void newtonQuasiMonolithicCouplingInterface::createSubMatsAndMat
(
    Mat& jac,
    Mat*& subMatsPtr,
    const labelPairList& nBlocksAndBlockSize,
    const labelPairHashSet& nullSubMats
) const
{
    const label nRegions = nBlocksAndBlockSize.size();

    // Create arrays (vectors) of IS objects for rows and columns.
    // These will indicate where in the matrix the different regions are
    // located.
    // Each process must specify its own global index range within each
    // region, accounting for DOFs on preceding processes (parallel fix).
    std::vector<IS> isRow(nRegions), isCol(nRegions);

    // The Vec layout is per-process interleaved: each process owns
    // [region0_local, region1_local, ...] as a contiguous chunk.
    // Compute total local size to get the Vec global start for this process.
    label totalLocalSize = 0;
    for (label r = 0; r < nRegions; ++r)
    {
        totalLocalSize +=
            nBlocksAndBlockSize[r].first()*nBlocksAndBlockSize[r].second();
    }
    const globalIndex vecGI(totalLocalSize);
    const label vecGlobalStart = vecGI.localStart();

    label cumulativeLocalSize = 0;
    for (label r = 0; r < nRegions; ++r)
    {
        const label nBlocks = nBlocksAndBlockSize[r].first();
        const label blockSize = nBlocksAndBlockSize[r].second();
        const label regionLocalSize = nBlocks*blockSize;

        // Global start index for this process's region r DOFs
        const label first = vecGlobalStart + cumulativeLocalSize;

        // Create an IS that covers the indices for region r
        ISCreateStride
        (
            PETSC_COMM_WORLD, regionLocalSize, first, 1, &isRow[r]
        );
        ISCreateStride
        (
            PETSC_COMM_WORLD, regionLocalSize, first, 1, &isCol[r]
        );
        cumulativeLocalSize += regionLocalSize;
    }

    // Create an array of submatrices.
    // Each submatrix represents the coupling between region i and
    // region j.
    // For example, subMat[i*nRegions + i] might be the matrix for
    // region i, while subMat[i*nRegions + j] (i != j) are the coupling
    // matrices.
    subMatsPtr = new Mat[nRegions*nRegions]();
    for (label i = 0; i < nRegions; ++i)
    {
        for (label j = 0; j < nRegions; ++j)
        {
            // Create the submatrix for regions i and j.
            Mat subA = nullptr;

            // Skip this submatrix as it is specified as null
            labelPair subMatID(i, j);
            if (nullSubMats.found(subMatID))
            {
                continue;
            }

            MatCreate(PETSC_COMM_WORLD, &subA);

            const label nRowBlocks = nBlocksAndBlockSize[i].first();
            const label rowBlockSize = nBlocksAndBlockSize[i].second();
            const label nRowsLocal = nRowBlocks*rowBlockSize;
            const label nRowsGlobal = returnReduce(nRowsLocal, sumOp<label>());

            const label nColBlocks = nBlocksAndBlockSize[j].first();
            const label colBlockSize = nBlocksAndBlockSize[j].second();
            const label nColsLocal = nColBlocks*colBlockSize;
            const label nColsGlobal = returnReduce(nColsLocal, sumOp<label>());

            if (debug)
            {
                Info<< "subMat(" << i << "," << j << ") " << nl
                    << "nRowsLocal = " << nRowsLocal << nl
                    << "nColsLocal = " << nColsLocal << endl;
            }

            MatSetSizes
            (
                subA,
                nRowsLocal,
                nColsLocal,
                nRowsGlobal,
                nColsGlobal
            );
            MatSetFromOptions(subA);
            MatSetType(subA, MATMPIAIJ);

            // Store subA in row-major order at index [i*nRegions + j]
            subMatsPtr[i*nRegions + j] = subA;
        }
    }

    // Create the nest matrix using the index sets and submatrices
    jac = Mat();
    MatCreateNest
    (
        PETSC_COMM_WORLD,
        nRegions,
        isRow.data(),
        nRegions,
        isCol.data(),
        (Mat*)subMatsPtr,
        &jac
    );

    // Cleanup IS objects.
    for (label r = 0; r < nRegions; ++r)
    {
        ISDestroy(&isRow[r]);
        ISDestroy(&isCol[r]);
    }
}


label newtonQuasiMonolithicCouplingInterface::initialiseAfs
(
    Mat Afs,
    const fvMesh& fluidMesh,
    const label fluidBlockSize,
    const label solidBlockSize,
    const bool twoD
) const
{
    if (debug)
    {
        InfoInFunction
            << "Initialising" << endl;
    }

    // Each fluid interface face couples to the solid cells adjacent to the
    // solid interface faces that give its value: one for a conformal
    // interface, and those that overlap it for a non-conformal interface

    // Initially, we only allow one FSI interface
    if (interfaceToInterfaceList().size() != 1)
    {
        FatalErrorInFunction
            << "Currently, only one interface is allowed when using "
            << typeName << abort(FatalError);
    }

    // Interface mapping between the fluid (zoneA) and solid (zoneB) zones
    const interfaceToInterfaceMapping& interfaceMap =
        interfaceToInterfaceList()[0];

    // CAREFUL: we are setting non-zeros here based on the scalar rows, not
    // the block rows

    // Set matrix type to AIJ (since BAIJ does not support non-square
    // blocks)
    CHKERRQ(MatSetType(Afs, MATMPIAIJ));

    // Total number of scalar rows in the fluid region
    const label scalarRowN = fluidMesh.nCells()*fluidBlockSize;

    // Allocate per-scalar-row nonzeros, initialised to 0
    std::vector<label> d_nnz(scalarRowN, 0);
    std::vector<label> o_nnz(scalarRowN, 0);

    // Set non-zeros for each interface fluid cell
    // In parallel, we need to determine if the coupled solid cell is on
    // this processor (d_nnz) or another processor (o_nnz)
    const label fluidPatchID = fluidSolidInterface::fluidPatchIndices()[0];
    const fvPatch& fluidPatchRef = fluidMesh.boundary()[fluidPatchID];
    const labelList& fluidFaceCells = fluidPatchRef.faceCells();

    // Build zone-level global solid cell IDs
    const globalPolyPatch& fluidGlobalPatch = interfaceMap.globalPatchA();
    const globalPolyPatch& solidGlobalPatch = interfaceMap.globalPatchB();

    const label solidPatchID = fluidSolidInterface::solidPatchIndices()[0];
    const fvPatch& solidPatchRef = solidMesh().boundary()[solidPatchID];
    const labelList& solidFaceCells = solidPatchRef.faceCells();

    const globalIndex& solidGlobalCells =
        solidAssembly().globalCells();

    // Local field: global cell ID for each local solid interface face
    scalarField localSolidGlobalCellIDs(solidPatchRef.size(), 0);
    forAll(solidPatchRef, faceI)
    {
        localSolidGlobalCellIDs[faceI] =
            solidGlobalCells.toGlobal(solidFaceCells[faceI]);
    }

    // Broadcast to zone level (all processors get the full array)
    const scalarField zoneSolidGlobalCellIDs
    (
        solidGlobalPatch.patchFaceToGlobal(localSolidGlobalCellIDs)
    );

    // Zone-level face transfer: fluid zone face <- solid zone faces
    const labelListList& fluidFaceSolidFacesRef = fluidFaceSolidFaces();
    const labelList& fluidFaceToZone = fluidGlobalPatch.faceToGlobalAddr();

    // Fluid cell - solid cell pairs already counted: two interface faces
    // can couple the same pair of cells
    labelPairHashSet coupledCells;

    // Loop over LOCAL fluid interface faces
    forAll(fluidPatchRef, fluidFaceI)
    {
        const label fluidCellID = fluidFaceCells[fluidFaceI];

        // Map local fluid face -> zone fluid face -> zone solid faces
        const label fluidZoneFaceI = fluidFaceToZone[fluidFaceI];
        const labelList& solidZoneFaces =
            fluidFaceSolidFacesRef[fluidZoneFaceI];

        forAll(solidZoneFaces, i)
        {
            const label globalSolidCellID =
                label(zoneSolidGlobalCellIDs[solidZoneFaces[i]]);

            if (!coupledCells.insert(labelPair(fluidCellID, globalSolidCellID)))
            {
                continue;
            }

            // Check if the coupled solid cell is on this processor
            const bool solidCellLocal =
                solidGlobalCells.isLocal(globalSolidCellID);

            // Calculate the row index for this cells first scalar equation
            label rowI = fluidCellID*fluidBlockSize;

            // Accumulate the number of non-zeros (a corner cell may have
            // multiple faces on the interface, each coupling to a different
            // solid cell)
            if (solidCellLocal)
            {
                d_nnz[rowI++] += solidBlockSize;
                d_nnz[rowI++] += solidBlockSize;
                d_nnz[rowI++] += solidBlockSize;

                if (!twoD)
                {
                    d_nnz[rowI++] += solidBlockSize;
                }
            }
            else
            {
                o_nnz[rowI++] += solidBlockSize;
                o_nnz[rowI++] += solidBlockSize;
                o_nnz[rowI++] += solidBlockSize;

                if (!twoD)
                {
                    o_nnz[rowI++] += solidBlockSize;
                }
            }
        }
    }

    // Allocate parallel matrix using AIJ
    CHKERRQ
    (
        MatMPIAIJSetPreallocation(Afs, 0, d_nnz.data(), 0, o_nnz.data())
    );

    // Raise an error if mallocs are required during matrix assembly
    CHKERRQ(MatSetOption(Afs, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_TRUE));

    return 0;
}


label newtonQuasiMonolithicCouplingInterface::initialiseAsf
(
    Mat Asf,
    const fvMesh& solidMesh,
    const label fluidBlockSize,
    const label solidBlockSize,
    const bool twoD
) const
{
    if (debug)
    {
        InfoInFunction
            << "Initialising" << endl;
    }

    // Interface mapping between the fluid (zoneA) and solid (zoneB) zones
    const interfaceToInterfaceMapping& interfaceMap =
        interfaceToInterfaceList()[0];

    // CAREFUL: we are setting non-zeros her based on the scalar rows, not
    // the block rows

    // Set matrix type to AIJ (since BAIJ does not support non-square
    // blocks)
    CHKERRQ(MatSetType(Asf, MATMPIAIJ));

    // Total number of scalar rows in the solid region
    const label scalarRowN = solidMesh.nCells()*solidBlockSize;

    // Allocate per-scalar-row nonzeros, initialised to 0
    std::vector<label> d_nnz(scalarRowN, 0);
    std::vector<label> o_nnz(scalarRowN, 0);

    // Set non-zeros for each interface solid cell
    // In parallel, we need to determine if the coupled fluid cell is on
    // this processor (d_nnz) or another processor (o_nnz)
    const label solidPatchID = fluidSolidInterface::solidPatchIndices()[0];
    const fvPatch& solidPatchRef = solidMesh.boundary()[solidPatchID];
    const labelList& solidFaceCells = solidPatchRef.faceCells();

    // Build zone-level global fluid cell IDs
    const globalPolyPatch& fluidGlobalPatch = interfaceMap.globalPatchA();
    const globalPolyPatch& solidGlobalPatch = interfaceMap.globalPatchB();

    const label fluidPatchID = fluidSolidInterface::fluidPatchIndices()[0];
    const fvPatch& fluidPatchRef = fluidMesh().boundary()[fluidPatchID];
    const labelList& fluidFaceCells = fluidPatchRef.faceCells();

    const globalIndex& fluidGlobalCells =
        fluidAssembly().globalCells();

    // Local field: global cell ID for each local fluid interface face
    scalarField localFluidGlobalCellIDs(fluidPatchRef.size(), 0);
    forAll(fluidPatchRef, faceI)
    {
        localFluidGlobalCellIDs[faceI] =
            fluidGlobalCells.toGlobal(fluidFaceCells[faceI]);
    }

    // Broadcast to zone level (all processors get the full array)
    const scalarField zoneFluidGlobalCellIDs
    (
        fluidGlobalPatch.patchFaceToGlobal(localFluidGlobalCellIDs)
    );

    // Zone-level face transfer: solid zone face <- fluid zone faces
    const labelListList& solidFaceFluidFacesRef = solidFaceFluidFaces();
    const labelList& solidFaceToZone = solidGlobalPatch.faceToGlobalAddr();

    // Solid cell - fluid cell pairs already counted: two interface faces
    // can couple the same pair of cells
    labelPairHashSet coupledCells;

    // Loop over LOCAL solid interface faces
    forAll(solidPatchRef, solidFaceI)
    {
        const label solidCellID = solidFaceCells[solidFaceI];

        // Map local solid face -> zone solid face -> zone fluid faces
        const label solidZoneFaceI = solidFaceToZone[solidFaceI];
        const labelList& fluidZoneFaces =
            solidFaceFluidFacesRef[solidZoneFaceI];

        forAll(fluidZoneFaces, i)
        {
            const label globalFluidCellID =
                label(zoneFluidGlobalCellIDs[fluidZoneFaces[i]]);

            if (!coupledCells.insert(labelPair(solidCellID, globalFluidCellID)))
            {
                continue;
            }

            // Check if the coupled fluid cell is on this processor
            const bool fluidCellLocal =
                fluidGlobalCells.isLocal(globalFluidCellID);

            // Calculate the row index for this cells first scalar equation
            label rowI = solidCellID*solidBlockSize;

            // Accumulate the number of non-zeros (a corner cell may have
            // multiple faces on the interface, each coupling to a different
            // fluid cell)
            // e.g., The x-momentum equation could have a coefficient for the
            // fluid x/y/z velocity and fluid pressure
            if (fluidCellLocal)
            {
                d_nnz[rowI++] += fluidBlockSize;
                d_nnz[rowI++] += fluidBlockSize;

                if (!twoD)
                {
                    d_nnz[rowI++] += fluidBlockSize;
                }
            }
            else
            {
                o_nnz[rowI++] += fluidBlockSize;
                o_nnz[rowI++] += fluidBlockSize;

                if (!twoD)
                {
                    o_nnz[rowI++] += fluidBlockSize;
                }
            }
        }
    }

    // Allocate parallel matrix using AIJ
    CHKERRQ
    (
        MatMPIAIJSetPreallocation(Asf, 0, d_nnz.data(), 0, o_nnz.data())
    );

    // Raise an error if mallocs are required during matrix assembly
    CHKERRQ(MatSetOption(Asf, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_TRUE));

    return 0;
}


label newtonQuasiMonolithicCouplingInterface::formAfs
(
    Mat Afs,
    const label fluidBlockSize,
    const label solidBlockSize,
    const bool twoD
)
{
    // This function incorporates the effect of the solid interface velocity on
    // the fluid interface velocity field

    // Global cells for the fluid and solid regions
    const globalIndex& fluidGlobalCells =
        fluidAssembly().globalCells();
    const globalIndex& solidGlobalCells =
        solidAssembly().globalCells();

    // The fluid interface is a prescribed velocity (fixedValue) condition
    // where we assume the fluid wall velocity is equal to the mesh velocity of
    // the adjacent cell centre. This approximation is sufficiently
    // accurate as a preconditioner for the matrix and will not affect the
    // converged solution (which is entirely governed by formResidual)

    if (fluidSolidInterface::fluidPatchIndices().size() != 1)
    {
        FatalErrorInFunction
            << "Only one interface patch is currently allowed"
            << abort(FatalError);
    }

    // Interface mapping between the fluid (zoneA) and solid (zoneB) zones
    const interfaceToInterfaceMapping& interfaceMap =
        interfaceToInterfaceList()[0];

    // Lookup the fluid interface patch
    const label fluidPatchID = fluidSolidInterface::fluidPatchIndices()[0];
    const fvPatch& fluidPatch = fluidMesh().boundary()[fluidPatchID];
    const labelList& fluidFaceCells = fluidPatch.faceCells();

    const fvPatchVectorField& fluidPatchU =
        fluid().U().boundaryField()[fluidPatchID];

    // The fluid velocity on the interface must be fixedValue, not a
    // condition derived from it, such as newMovingWallVelocity, which the
    // partitioned couplings use
    checkInterfaceConditionType
    (
        fluidPatchU,
        "fluid " + fluid().U().name(),
        wordList(1, fixedValueFvPatchVectorField::typeName)
    );

    // Patch viscosity
    const scalarField fluidPatchNuEff
    (
        refCast<fluidModels::newtonIcoFluid>
        (
            fluid()
        ).turbulence().nuEff(fluidPatchID)
    );

    // Fluid interface area vectors
    const vectorField& fluidPatchSf = fluidPatch.Sf();

    // Lookup the motion ddt scheme
    // NOTE: we should match the solid's ddt scheme
    const word solidDdtScheme =
        word(solidMesh().ddtScheme("ddt(" + solid().D().name() +')'));

    // The known fluid boundary face value is now replaced by the adjacent
    // solid cell velocity
    scalarField fluidPatchDiffusionCoeffs(fluidPatch.size(), 0.0);
    vectorField fluidPatchPressureCoeffs(fluidPatch.size(), vector::zero);

    // Diffusion coefficient is nu*|Sf|/(|n & d|) for the momentum equation
    fluidPatchDiffusionCoeffs =
        fluidPatchNuEff*fluidPatch.magSf()*fluidPatch.deltaCoeffs();

    // Pressure coefficient from div(U)
    fluidPatchPressureCoeffs = -fluidPatchSf;

    // Keep the existing full-vector momentum coupling as direct no-slip
    const scalar momentumInterfaceScale = 1.0;
    const scalar pressureScale =
        refCast<const fluidModels::newtonIcoFluid>
        (
            fluid()
        ).pressureScaleFactor();

    // First we will insert the contribution to the fluid momentum equation
    // coming from the diffusion term

    // Second we will insert the contribution to the fluid continuity
    // (pressure) equation, where the div(U) term should use the adjacent
    // solid cell velocity instead of the known boundary face velocity

    // Build zone-level global solid cell IDs for parallel face mapping
    const globalPolyPatch& fluidGlobalPatch = interfaceMap.globalPatchA();
    const globalPolyPatch& solidGlobalPatch = interfaceMap.globalPatchB();

    const label solidPatchID = fluidSolidInterface::solidPatchIndices()[0];
    const fvPatch& solidPatch = solidMesh().boundary()[solidPatchID];
    const labelList& solidFaceCells = solidPatch.faceCells();

    // Local field: global cell ID for each local solid interface face
    scalarField localSolidGlobalCellIDs(solidPatch.size(), 0);
    forAll(solidPatch, faceI)
    {
        localSolidGlobalCellIDs[faceI] =
            solidGlobalCells.toGlobal(solidFaceCells[faceI]);
    }

    // Broadcast to zone level (all processors get the full array)
    const scalarField zoneSolidGlobalCellIDs
    (
        solidGlobalPatch.patchFaceToGlobal(localSolidGlobalCellIDs)
    );

    // Zone-level face transfer and local-to-zone addressing
    const labelListList& fluidFaceSolidFacesRef = fluidFaceSolidFaces();
    const scalarListList& fluidFaceSolidWeightsRef = fluidFaceSolidWeights();
    const labelList& fluidFaceToZone = fluidGlobalPatch.faceToGlobalAddr();

    forAll(fluidPatch, fluidFaceI)
    {
        // Fluid cell adjacent to the interface
        const label fluidCellID = fluidFaceCells[fluidFaceI];

        // Map local fluid face -> zone fluid face -> zone solid faces
        const label fluidZoneFaceI = fluidFaceToZone[fluidFaceI];
        const labelList& solidZoneFaces =
            fluidFaceSolidFacesRef[fluidZoneFaceI];
        const scalarList& solidZoneWeights =
            fluidFaceSolidWeightsRef[fluidZoneFaceI];

        // Global block row ID of fluid matrix
        const label globalBlockRowI =
            fluidGlobalCells.toGlobal(fluidCellID);

        // The fluid interface velocity is the weighted sum of the solid
        // interface face velocities, which are approximated by the adjacent
        // solid cell velocities
        forAll(solidZoneFaces, i)
        {
            const scalar w = solidZoneWeights[i];

            // Get global solid cell ID from the zone-level array
            const label globalSolidCellID =
                label(zoneSolidGlobalCellIDs[solidZoneFaces[i]]);

            // Global block column ID of solid matrix
            const label globalBlockColI = globalSolidCellID;

            // CAREFUL: we cannot use MatSetValuesBlocked as it only works
            // with square block coefficients, so we will insert the scalar
            // coefficients manually

            // Calculate the scalar global row ID (not the block row ID)
            label globalRowI = globalBlockRowI*fluidBlockSize;
            label globalColI = globalBlockColI*solidBlockSize;

            // Momentum coefficient for this face
            PetscScalar value =
                w*momentumInterfaceScale
               *fluidPatchDiffusionCoeffs[fluidFaceI];

            // Manually insert the 3 scalar coefficients (2 in 2-D) for the
            // momentum coupling
            // Note that the pressure equation coupling is inserted after
            // (further below in this function)
            CHKERRQ
            (
                MatSetValues
                (
                    Afs, 1, &globalRowI, 1, &globalColI, &value, ADD_VALUES
                )
            );

            globalRowI++;
            globalColI++;
            CHKERRQ
            (
                MatSetValues
                (
                    Afs, 1, &globalRowI, 1, &globalColI, &value, ADD_VALUES
                )
            );

            if (!twoD)
            {
                globalRowI++;
                globalColI++;
                CHKERRQ
                (
                    MatSetValues
                    (
                        Afs, 1, &globalRowI, 1, &globalColI,
                        &value, ADD_VALUES
                    )
                );
            }

            // Secondly we will insert the contributions for the pressure
            // equation

            // Manually insert the 3 scalar coefficients (2 in 2-D)
            value =
                w*pressureScale
               *fluidPatchPressureCoeffs[fluidFaceI][vector::X];

            globalRowI++; // pressure equation
            globalColI = globalBlockColI*solidBlockSize; // x velocity
            CHKERRQ
            (
                MatSetValues
                (
                    Afs, 1, &globalRowI, 1, &globalColI, &value, ADD_VALUES
                )
            );

            value =
                w*pressureScale
               *fluidPatchPressureCoeffs[fluidFaceI][vector::Y];
            globalColI++; // y velocity
            CHKERRQ
            (
                MatSetValues
                (
                    Afs, 1, &globalRowI, 1, &globalColI, &value, ADD_VALUES
                )
            );

            if (!twoD)
            {
                value =
                    w*pressureScale
                   *fluidPatchPressureCoeffs[fluidFaceI][vector::Z];
                globalColI++; // z velocity
                CHKERRQ
                (
                    MatSetValues
                    (
                        Afs, 1, &globalRowI, 1, &globalColI,
                        &value, ADD_VALUES
                    )
                );
            }
        }
    }

    return 0;
}


label newtonQuasiMonolithicCouplingInterface::formAsf
(
    Mat Asf,
    const label fluidBlockSize,
    const label solidBlockSize,
    const bool twoD
)
{
    if (debug)
    {
        Info<< "Forming Asf" << endl;
    }

    // The solid interface is a prescribed traction condition, where we
    // approximate the traction on the fluid side of the interface using a
    // compact stencil. For pressure, we assume the traction on a fluid
    // interface face is equal to the pressure at the centre of the adjacent
    // fluid cell. For the viscous stress (when passViscousStress is enabled),
    // we use the snGrad approximation: the viscous traction depends on the
    // adjacent fluid cell velocity through the boundary face gradient.
    // This approximation is sufficiently accurate as a preconditioner for
    // the matrix and will not affect the converged solution (which is
    // entirely governed by formResidual)

    if (fluidSolidInterface::solidPatchIndices().size() != 1)
    {
        FatalError
            << "Only one interface patch is currently allowed"
            << abort(FatalError);
    }

    // Lookup the interface map from the solid faces to the fluid faces
    const interfaceToInterfaceMapping& interfaceMap =
        interfaceToInterfaceList()[0];

    // Zone-level face transfer and local-to-zone addressing for parallel
    const labelListList& solidFaceFluidFacesRef = solidFaceFluidFaces();
    const scalarListList& solidFaceFluidWeightsRef = solidFaceFluidWeights();
    const globalPolyPatch& fluidGlobalPatch = interfaceMap.globalPatchA();
    const globalPolyPatch& solidGlobalPatch = interfaceMap.globalPatchB();
    const labelList& solidFaceToZone = solidGlobalPatch.faceToGlobalAddr();

    // Lookup the fluid interface patch
    const label fluidPatchID = fluidSolidInterface::fluidPatchIndices()[0];
    const fvPatch& fluidPatch = fluidMesh().boundary()[fluidPatchID];
    const labelList& fluidFaceCells = fluidPatch.faceCells();

    // Lookup the solid interface patch
    const label solidPatchID = fluidSolidInterface::solidPatchIndices()[0];
    const fvPatch& solidPatch = solidMesh().boundary()[solidPatchID];
    const labelList& solidFaceCells = solidPatch.faceCells();

    // The approximate force on the solid interface is the solid face area
    // times the fluid face unit normal times the adjacent fluid cell centre
    // pressure; the fluid normal is used, as in the residual, because on a
    // non-conformal curved interface the fluid and solid normals differ. We
    // also need to multiply by the fluid density, if the kinematic pressure
    // is used
    // To-do: determine on the fly whether kinematic or dynamic pressure is
    // used
    const fvPatchVectorField& solidPatchD =
        solid().D().boundaryField()[solidPatchID];
    checkSolidInterfaceTraction(solidPatchD);

    // Todo: add rho() to the fluidModel base class
    fluidModels::newtonIcoFluid& newtonFluid =
        refCast<fluidModels::newtonIcoFluid>(fluid());

    // Build zone-level global fluid cell IDs for parallel face mapping
    const globalIndex& fluidGlobalCells =
        fluidAssembly().globalCells();

    scalarField localFluidGlobalCellIDs(fluidPatch.size(), 0);
    forAll(fluidPatch, faceI)
    {
        localFluidGlobalCellIDs[faceI] =
            fluidGlobalCells.toGlobal(fluidFaceCells[faceI]);
    }

    const scalarField zoneFluidGlobalCellIDs
    (
        fluidGlobalPatch.patchFaceToGlobal(localFluidGlobalCellIDs)
    );

    // Pressure coupling coefficients:
    // solid |Sf| * rho * pressureUnknownScale, times the fluid normal.
    // The pHat-column factor pressureUnknownScale_ implements the chain
    // rule for the scaled pressure unknown
    //   ∂(solid traction residual)/∂pHat
    //     = pressureUnknownScale_ * ∂(solid traction residual)/∂p
    // It equals 1 (no-op) when scaleMixedPetScFields is disabled
    const scalar pressureUnknownScale = newtonFluid.pressureUnknownScale();
    const scalarField pressureCoeffs
    (
        solidPatch.magSf()
       *newtonFluid.rho().value()
       *pressureUnknownScale
    );

    // Fluid interface unit normals at the zone level for parallel access
    const vectorField zoneFluidNf
    (
        fluidGlobalPatch.patchFaceToGlobal(vectorField(fluidPatch.nf()))
    );

    // Viscous coupling coefficients (only when passViscousStress is enabled)
    // The viscous traction from the fluid on the solid is:
    //   t_viscous = -rho * nf & (nuEff * (gradU + gradU^T))
    // Using the snGrad approximation for the boundary face gradient:
    //   d(t_viscous_i)/d(U_cell_k)
    //       = rho*nuEff*deltaCoeffs*(delta_ik + nf_i*nf_k)
    // So the force contribution is:
    //   d(F_i)/d(U_cell_k)
    //       = rho*nuEff*deltaCoeffs*|Sf|*(delta_ik + nf_i*nf_k)
    // where |Sf| is the solid face area times the transfer weight of the
    // fluid face, which is the overlap area of the two faces
    // The residual traction (newtonIcoFluid patchViscousForce) is
    // n & (-devReff), whose exact snGrad derivative is
    // delta_ik + nf_i*nf_k/3, as dev2 removes two thirds of the normal
    // part; the symmetric-gradient form above is kept, as it only enters the
    // preconditioner
    // In parallel, the viscous coefficients are on the fluid side so we
    // broadcast them to the zone level for cross-processor access
    scalarField zoneViscDiffCoeffs;
    if (passViscousStress_)
    {
        const scalarField fluidPatchNuEff
        (
            newtonFluid.turbulence().nuEff(fluidPatchID)
        );

        scalarField localViscDiffCoeffs
        (
            newtonFluid.rho().value()
           *fluidPatchNuEff
           *fluidPatch.deltaCoeffs()
        );

        // Broadcast to zone level for parallel access
        zoneViscDiffCoeffs =
            fluidGlobalPatch.patchFaceToGlobal(localViscDiffCoeffs);
    }

    const globalIndex& solidGlobalCells =
        solidAssembly().globalCells();

    const scalarField& solidPatchMagSf = solidPatch.magSf();

    forAll(solidPatch, solidFaceI)
    {
        // Map local solid face -> zone solid face -> zone fluid faces
        const label solidZoneFaceI = solidFaceToZone[solidFaceI];
        const labelList& fluidZoneFaces =
            solidFaceFluidFacesRef[solidZoneFaceI];
        const scalarList& fluidZoneWeights =
            solidFaceFluidWeightsRef[solidZoneFaceI];

        // Solid cell is local
        const label solidCellID = solidFaceCells[solidFaceI];

        // Global block row ID of solid matrix
        const label globalBlockRowI =
            solidGlobalCells.toGlobal(solidCellID);

        // The solid interface traction is the weighted sum of the fluid
        // interface face tractions, which are approximated from the adjacent
        // fluid cells
        forAll(fluidZoneFaces, faceI)
        {
            const label fluidZoneFaceI = fluidZoneFaces[faceI];
            const scalar w = fluidZoneWeights[faceI];

            // Get global fluid cell ID from the zone-level array
            const label globalFluidCellID =
                label(zoneFluidGlobalCellIDs[fluidZoneFaceI]);

            // Global block column ID of fluid matrix
            const label globalBlockColI = globalFluidCellID;

            // CAREFUL: we cannot use MatSetValuesBlocked as it only works with
            // square block coefficients, so we will insert the scalar
            // coefficients manually

            // --- Pressure coupling ---
            // The column corresponds to the pressure equation in the fluid cell
            {
                label globalRowI = globalBlockRowI*solidBlockSize;
                const label globalColI =
                    globalBlockColI*fluidBlockSize + (fluidBlockSize - 1);

                // Manually insert the 3 scalar coefficients (2 in 2-D)
                PetscScalar value =
                    w*pressureCoeffs[solidFaceI]
                   *zoneFluidNf[fluidZoneFaceI][vector::X];
                CHKERRQ
                (
                    MatSetValues
                    (
                        Asf, 1, &globalRowI, 1, &globalColI, &value, ADD_VALUES
                    )
                );

                globalRowI++;
                value =
                    w*pressureCoeffs[solidFaceI]
                   *zoneFluidNf[fluidZoneFaceI][vector::Y];
                CHKERRQ
                (
                    MatSetValues
                    (
                        Asf, 1, &globalRowI, 1, &globalColI, &value, ADD_VALUES
                    )
                );

                if (!twoD)
                {
                    globalRowI++;
                    value =
                        w*pressureCoeffs[solidFaceI]
                       *zoneFluidNf[fluidZoneFaceI][vector::Z];
                    CHKERRQ
                    (
                        MatSetValues
                        (
                            Asf, 1, &globalRowI, 1, &globalColI,
                            &value, ADD_VALUES
                        )
                    );
                }
            }

            // --- Viscous stress coupling ---
            // The columns correspond to the velocity equations in the fluid
            // cell
            if (passViscousStress_)
            {
                // Use zone-level coefficients for parallel access
                const scalar D =
                    zoneViscDiffCoeffs[fluidZoneFaceI]
                   *w*solidPatchMagSf[solidFaceI];
                const vector& nf = zoneFluidNf[fluidZoneFaceI];

                // Number of velocity components
                const label nVelCmpts = twoD ? 2 : 3;

                for (label i = 0; i < nVelCmpts; ++i)
                {
                    for (label k = 0; k < nVelCmpts; ++k)
                    {
                        // d(F_i)/d(U_k) = D * (delta_ik + nf_i*nf_k)
                        PetscScalar value =
                            D*((i == k ? 1.0 : 0.0) + nf[i]*nf[k]);

                        PetscInt globalRowI =
                            globalBlockRowI*solidBlockSize + i;
                        PetscInt globalColI =
                            globalBlockColI*fluidBlockSize + k;

                        CHKERRQ
                        (
                            MatSetValues
                            (
                                Asf, 1, &globalRowI, 1, &globalColI,
                                &value, ADD_VALUES
                            )
                        );
                    }
                }
            }
        }
    }

    return 0;
}


void newtonQuasiMonolithicCouplingInterface::mapInterfaceMotionUToFluidU()
{
    // Lookup the fluid interface patch
    const label fluidPatchID = fluidSolidInterface::fluidPatchIndices()[0];
    fvPatchVectorField& fluidPatchU =
        boundaryFieldRef(fluid().U())[fluidPatchID];
    checkInterfaceConditionType
    (
        fluidPatchU,
        "fluid " + fluid().U().name(),
        wordList(1, fixedValueFvPatchVectorField::typeName)
    );

    // The mesh motion patch is the same as the fluid patch
    const label motionPatchID = fluidPatchID;

    // Map the motion interface velocity to the fluid interface
    const vectorField& motionPatchU =
        solidModelMeshMotion_
      ? static_cast<const vectorField&>
        (
            motionSolid().U().boundaryField()[motionPatchID]
        )
      : interfaceU_;

    forAll(fluidPatchU, fluidFaceI)
    {
        fluidPatchU[fluidFaceI] = motionPatchU[fluidFaceI];
    }
}


void newtonQuasiMonolithicCouplingInterface::setInterfacePressureGradient()
{
    // The fluid sets the gradient of a fixedGradient interface pressure from
    // the current interface velocity, and updates the interface pressure that
    // gives the solid traction
    refCast<fluidModels::newtonIcoFluid>(fluid())
        .updatePressureGradientBoundary
        (
            fluidSolidInterface::fluidPatchIndices()[0]
        );
}


scalarField
newtonQuasiMonolithicCouplingInterface::currentInterfaceMeshPhi() const
{
    const label fluidPatchID = fluidSolidInterface::fluidPatchIndices()[0];

    // The mesh flux of the fluid velocity's time scheme, as subtracted in the
    // ALE convective flux (fvc::makeRelative): for backward, the BDF2
    // combination of the swept volumes of the last two steps. The mesh
    // phi() alone is the swept volume of the last step over deltaT (Euler),
    // which differs from the interface velocity flux by O(deltaT)
    return scalarField
    (
        fvc::meshPhi(fluid().U())().boundaryField()[fluidPatchID]
    );
}


scalarField
newtonQuasiMonolithicCouplingInterface::currentInterfaceVelocityPhi() const
{
    const label fluidPatchID = fluidSolidInterface::fluidPatchIndices()[0];
    const fvPatch& fluidPatch = fluidMesh().boundary()[fluidPatchID];
    const fvPatchVectorField& fluidPatchU =
        fluid().U().boundaryField()[fluidPatchID];

    return scalarField(fluidPatchU & fluidPatch.Sf());
}


void
newtonQuasiMonolithicCouplingInterface::reportInterfaceFluxDiagnostics()
{
    if (!interfaceFluxDiagnostics_)
    {
        return;
    }

    // Interface flux in the continuity equation (the interface velocity
    // flux) and the flux swept by the moving fluid interface
    const scalarField phiG(currentInterfaceMeshPhi());
    const scalarField phiGamma(currentInterfaceVelocityPhi());
    const scalarField epsilon(phiGamma - phiG);

    const scalar sumEpsilon = gSum(epsilon);
    const scalar sumAbsEpsilon = gSum(mag(epsilon));
    const scalar maxAbsEpsilon = gMax(mag(epsilon));
    const scalar sumAbsPhiG = gSum(mag(phiG));
    const scalar sumAbsPhiGamma = gSum(mag(phiGamma));

    accumulatedInterfaceFluxLeakage_ +=
        fluidMesh().time().deltaTValue()*sumEpsilon;

    Info<< "Interface pressure flux defect:"
        << " sum_epsilon=" << sumEpsilon
        << " sum_abs_epsilon=" << sumAbsEpsilon
        << " max_abs_epsilon=" << maxAbsEpsilon
        << " accumulated_leakage="
        << accumulatedInterfaceFluxLeakage_
        << " sum_abs_Phi_g=" << sumAbsPhiG
        << " sum_abs_Phi_Gamma=" << sumAbsPhiGamma
        << " rel_g=" << sumAbsEpsilon/(sumAbsPhiG + SMALL)
        << " rel_Gamma=" << sumAbsEpsilon/(sumAbsPhiGamma + SMALL)
        << endl;

    // Interface force balance: the force of the fluid on the interface,
    // integrated over the fluid faces, and the force applied to the solid,
    // integrated over the solid faces with the areas the solid uses. These
    // differ only through the interface transfer on a non-conformal interface
    const label fluidPatchID = fluidSolidInterface::fluidPatchIndices()[0];
    const fvPatch& fluidPatch = fluidMesh().boundary()[fluidPatchID];

    vectorField fluidTraction
    (
      - fluid().patchPressureForce(fluidPatchID)*fluidPatch.nf()
    );

    if (passViscousStress_)
    {
        fluidTraction += fluid().patchViscousForce(fluidPatchID);
    }

    const vector fluidForce = -gSum(fluidTraction*fluidPatch.magSf());

    const label solidPatchID = fluidSolidInterface::solidPatchIndices()[0];
    const solidTractionFvPatchVectorField& solidTractionPatch =
        refCast<const solidTractionFvPatchVectorField>
        (
            solid().D().boundaryField()[solidPatchID]
        );

    const vector solidForce =
        gSum(solidTractionPatch.traction()*solidInterfaceMagSf());

    Info<< "Interface force balance:"
        << " fluid=" << fluidForce
        << " solid=" << solidForce
        << " rel_imbalance="
        << mag(solidForce - fluidForce)/(mag(fluidForce) + VSMALL)
        << endl;
}


void newtonQuasiMonolithicCouplingInterface::mapInterfaceSolidToMeshMotion()
{
    // Map solid interface motion to the mesh motion interface

    // Lookup the interface map from the fluid faces to the solid faces
    const interfaceToInterfaceMapping& interfaceMap =
        interfaceToInterfaceList()[0];

    // Global patches for parallel face data transfer
    const globalPolyPatch& fluidGlobalPatch = interfaceMap.globalPatchA();
    const globalPolyPatch& solidGlobalPatch = interfaceMap.globalPatchB();
    const labelList& fluidFaceToZone = fluidGlobalPatch.faceToGlobalAddr();

    // Lookup the fluid mesh interface patch
    const label fluidPatchID = fluidSolidInterface::fluidPatchIndices()[0];

    // Lookup the mesh motion velocity field of a solid model mesh motion. An
    // OpenFOAM motion solver only takes the interface point displacement,
    // and the interface velocity is stored in interfaceU_
    vectorField* motionPatchUPtr = &interfaceU_;
    if (solidModelMeshMotion_)
    {
        // fixedDisplacement is handled where the interface displacement is
        // set (its stored total displacement is set too), unless it takes
        // its displacement from a time series or sets the point displacement
        // from the face values, which the coupling sets separately
        const fvPatchVectorField& motionPatchD =
            motionSolid().D().boundaryField()[fluidPatchID];

        checkInterfaceConditionType
        (
            motionPatchD,
            "mesh motion solid model " + motionSolid().D().name(),
            wordList
            ({
                fixedValueFvPatchVectorField::typeName,
                fixedDisplacementFvPatchVectorField::typeName
            })
        );

        if (isA<fixedDisplacementFvPatchVectorField>(motionPatchD))
        {
            const fixedDisplacementFvPatchVectorField& fixedDispPatch =
                refCast<const fixedDisplacementFvPatchVectorField>
                (
                    motionPatchD
                );

            if
            (
                fixedDispPatch.timeVarying()
             || fixedDispPatch.enforcePointPatchField()
            )
            {
                FatalErrorInFunction
                    << "The fixedDisplacement condition of the mesh motion "
                    << "solid model on the interface patch "
                    << motionPatchD.patch().name() << " must have "
                    << "enforcePointPatchField no and no displacementSeries: "
                    << "the quasi-monolithic coupling sets the interface "
                    << "displacement and point displacement itself"
                    << exit(FatalError);
            }
        }

        motionPatchUPtr = &boundaryFieldRef(motionSolid().U())[fluidPatchID];
    }
    else
    {
        interfaceU_.setSize(fluidMesh().boundary()[fluidPatchID].size());
    }
    vectorField& motionPatchU = *motionPatchUPtr;

    // Lookup the solid interface patch
    const label solidPatchID = fluidSolidInterface::solidPatchIndices()[0];

    // Map the solid interface velocity to the motion interface
    // In parallel, we broadcast solid data to zone level, transfer solid to
    // fluid zone faces, then extract local fluid values
    // The interface displacement is set from the transferred point
    // displacements at the end of this function (#697)
    // The solid velocity on the interface is extrapolated from the
    // adjacent cell centres with the cell gradient, as the solidTraction
    // condition does for D; the boundary value of the velocity is the
    // cell value, which would give a first-order interface velocity
    const volTensorField gradU(fvc::grad(solid().U()));
    const vectorField solidPatchU
    (
        solid().U().boundaryField()[solidPatchID].patchInternalField()
      + (
            (
                solidMesh().boundary()[solidPatchID].Cf()
              - solidMesh().boundary()[solidPatchID].Cn()
            )
          & gradU.boundaryField()[solidPatchID].patchInternalField()
        )
    );

    // Broadcast to zone level
    const vectorField zoneSolidU
    (
        solidGlobalPatch.patchFaceToGlobal(solidPatchU)
    );

    // Transfer from the solid zone to the fluid zone
    const vectorField fluidZoneU(solidZoneToFluidZone(zoneSolidU));

    // Extract the local fluid values
    forAll(motionPatchU, fluidFaceI)
    {
        motionPatchU[fluidFaceI] = fluidZoneU[fluidFaceToZone[fluidFaceI]];
    }

    if (interfaceToInterfaceList().size() != 1)
    {
        FatalErrorInFunction
            << "Only one interface allowed" << abort(FatalError);
    }

    const standAlonePatch& fluidZone =
        fluid().globalPatches()[0].globalPatch();
    const standAlonePatch& solidZone =
        solid().globalPatches()[0].globalPatch();

    // Get the solid interface patch pointD field
    const vectorField solidPatchPointD
    (
        solid().pointD().boundaryField()[solidPatchID].patchInternalField()
    );

    // Solid point zone pointD
    const vectorField solidZonePointD
    (
        solid().globalPatches()[0].patchPointToGlobal(solidPatchPointD)
    );

    // Prepare the fluid mesh interface pointD field
    vectorField fluidZonePointD(fluidZone.nPoints(), vector::zero);

    // Transfer the point displacements
    interfaceToInterfaceList()[0].transferPointsZoneToZone
    (
        solidZone,
        fluidZone,
        solidZonePointD,
        fluidZonePointD
    );

    // Map the zone field to the patch
    const vectorField meshPatchPointD
    (
        fluid().globalPatches()[0].globalPointToPatch(fluidZonePointD)
    );

    // Check the motion pointD interface patch type is fixed value
    pointVectorField& meshMotionPointD = motionPointD();
    checkInterfaceConditionType
    (
        meshMotionPointD.boundaryField()[fluidPatchID],
        "mesh motion " + meshMotionPointD.name(),
        wordList(1, fixedValuePointPatchVectorField::typeName)
    );

    // The mesh interface point displacement, relative to the start offset
    const vectorField motionPatchPointD
    (
        interfacePointDOffsetPtr_.valid()
      ? vectorField(meshPatchPointD - interfacePointDOffsetPtr_())
      : meshPatchPointD
    );

    // Set the mesh interface pointD
    // Use "==" to reassign fixedValue
    boundaryFieldRef(meshMotionPointD)[fluidPatchID] == motionPatchPointD;

    // An OpenFOAM motion solver moves only the points, so the interface faces
    // follow them
    if (solidModelMeshMotion_)
    {
        // Set the mesh interface face displacement to the average of the
        // face's point displacements, so the faces follow the interface
        // points (#697). A face-to-face transfer of the solid face values is
        // piecewise constant over each solid face: where the solid is coarser
        // than the fluid it departs from the interface points by up to half
        // the solid face size times the rotation, which crushes fluid cells
        // at solid corners
        const faceList& fluidPatchFaces =
            fluidMesh().boundaryMesh()[fluidPatchID].localFaces();
        vectorField faceD(fluidPatchFaces.size(), vector::zero);
        forAll(fluidPatchFaces, fluidFaceI)
        {
            const face& f = fluidPatchFaces[fluidFaceI];
            forAll(f, fpI)
            {
                faceD[fluidFaceI] += motionPatchPointD[f[fpI]];
            }
            faceD[fluidFaceI] /= f.size();
        }

        fvPatchVectorField& motionPatchD =
            boundaryFieldRef(motionSolid().D())[fluidPatchID];
        motionPatchD == faceD;

        // fixedDisplacement patches overwrite the value with an internally
        // stored totalDisp field, so we must set that
        if (isA<fixedDisplacementFvPatchVectorField>(motionPatchD))
        {
            refCast<fixedDisplacementFvPatchVectorField>(motionPatchD)
                .totalDisp() = faceD;
        }
    }

    // Correct boundary conditions to enforce the new patch values on the
    // internal field
    meshMotionPointD.correctBoundaryConditions();
}


void newtonQuasiMonolithicCouplingInterface::updateSolidGradD
(
    const volVectorField& D
)
{
    if (solid().highOrderResidual())
    {
        solid().gradD() = solid().displacementLeastSquares().grad(D);
    }
    else
    {
        solid().gradD() = fvc::grad(D);
    }
}


void newtonQuasiMonolithicCouplingInterface::setInterfaceDisplacementOffsets()
{
    const label fluidPatchID = fluidSolidInterface::fluidPatchIndices()[0];

    if (!solidModelMeshMotion_)
    {
        // An OpenFOAM motion solver only takes the interface point
        // displacement
        pointPatchVectorField& motionPatchPointD =
            boundaryFieldRef(motionPointD())[fluidPatchID];

        const vectorField startPointD
        (
            refCast<fixedValuePointPatchVectorField>(motionPatchPointD)
        );

        interfacePointDOffsetPtr_.clear();
        updateSolidGradD(solid().D());
        solid().interpolatePointDisplacement
        (
            solid().D(), solid().gradD(), solid().pointD()
        );
        solid().pointD().correctBoundaryConditions();
        mapInterfaceSolidToMeshMotion();

        interfacePointDOffsetPtr_.reset
        (
            new vectorField
            (
                refCast<fixedValuePointPatchVectorField>(motionPatchPointD)
              - startPointD
            )
        );

        Info<< "Interface displacement offset between the solid and the "
            << "fluid mesh at the start: max "
            << gMax(mag(interfacePointDOffsetPtr_())) << endl;

        motionPatchPointD == startPointD;
        motionPointD().correctBoundaryConditions();

        return;
    }

    fvPatchVectorField& motionPatchD =
        boundaryFieldRef(motionSolid().D())[fluidPatchID];
    fvPatchVectorField& motionPatchU =
        boundaryFieldRef(motionSolid().U())[fluidPatchID];
    pointPatchVectorField& motionPatchPointD =
        boundaryFieldRef(motionSolid().pointD())[fluidPatchID];

    // The mesh motion interface state at the start
    const vectorField motionD(motionPatchD);
    const vectorField motionU(motionPatchU);
    const vectorField motionPointD
    (
        refCast<fixedValuePointPatchVectorField>(motionPatchPointD)
    );

    // The mapped solid interface state at the start
    interfaceDOffsetPtr_.clear();
    interfacePointDOffsetPtr_.clear();
    updateSolidGradD(solid().D());
    solid().interpolatePointDisplacement
    (
        solid().D(), solid().gradD(), solid().pointD()
    );
    solid().pointD().correctBoundaryConditions();
    mapInterfaceSolidToMeshMotion();

    interfaceDOffsetPtr_.reset(new vectorField(motionPatchD - motionD));
    interfacePointDOffsetPtr_.reset
    (
        new vectorField
        (
            refCast<fixedValuePointPatchVectorField>(motionPatchPointD)
          - motionPointD
        )
    );

    Info<< "Interface displacement offset between the solid and the fluid "
        << "mesh at the start: max "
        << gMax(mag(interfacePointDOffsetPtr_())) << endl;

    // Restore the mesh motion interface state
    motionPatchD == motionD;
    if (isA<fixedDisplacementFvPatchVectorField>(motionPatchD))
    {
        refCast<fixedDisplacementFvPatchVectorField>(motionPatchD).totalDisp() =
            motionD;
    }
    motionPatchU == motionU;
    motionPatchPointD == motionPointD;
    motionSolid().pointD().correctBoundaryConditions();
}


void newtonQuasiMonolithicCouplingInterface::retrieveSolution
(
    Vec solution,
    volVectorField& UFluid,
    volScalarField& p,
    volVectorField& USolid,
    const label fluidBlockSize,
    const label solidBlockSize,
    const bool twoD
) const
{
    const PetscScalar *xx;
    VecGetArrayRead(solution, &xx);

    // Retrieve the fluid velocity
    fluidAssembly().ExtractFieldComponents
    (
        xx,
        primitiveFieldRef(UFluid),
        0, // Location of U
        fluidBlockSize,
        twoD ? labelList({0,1}) : labelList({0,1,2})
    );
    UFluid.correctBoundaryConditions();

    // Retrieve the fluid pressure. The PETSc Vec stores pHat = p/scale
    // when newtonIcoFluid's pressure unknown scaling is active, so undo
    // it here to recover the physical pressure field
    fluidAssembly().ExtractFieldComponents
    (
        xx,
        primitiveFieldRef(p),
        fluidBlockSize - 1, // Location of p component
        fluidBlockSize
    );
    const scalar pressureUnknownScale =
        refCast<const fluidModels::newtonIcoFluid>(fluid())
       .pressureUnknownScale();
    if (mag(pressureUnknownScale - 1.0) > SMALL)
    {
        primitiveFieldRef(p) *= pressureUnknownScale;
    }

    // Pressure conditions that depend on the outlet flow rate, e.g.
    // windkesselPressure, read phi, so set it from the current velocity
    const_cast<fluidModels::newtonIcoFluid&>
    (
        refCast<const fluidModels::newtonIcoFluid>(fluid())
    ).setResidualFlux();
    p.correctBoundaryConditions();

    // Retrieve the solid velocity
    const label solidFirstEqnID = UFluid.size()*fluidBlockSize;
    solidAssembly().ExtractFieldComponents
    (
        &xx[solidFirstEqnID],
        primitiveFieldRef(USolid),
        0, // Location of first component
        solidBlockSize,
        twoD ? labelList({0,1}) : labelList({0,1,2})
    );
    USolid.correctBoundaryConditions();

    VecRestoreArrayRead(solution, &xx);
}


void newtonQuasiMonolithicCouplingInterface::seedSolution
(
    Vec solution,
    const volVectorField& UFluid,
    const volScalarField& p,
    const volVectorField& USolid,
    const label fluidBlockSize,
    const label solidBlockSize,
    const bool twoD
) const
{
    PetscScalar *xx;
    VecGetArray(solution, &xx);

    // Insert the fluid velocity. The vol*Field implicitly slices to
    // Field<Type>& (its internal field) for the const-ref argument
    fluidAssembly().InsertFieldComponents<vector>
    (
        UFluid,
        xx,
        0, // Location of U
        fluidBlockSize,
        twoD ? labelList({0,1}) : labelList({0,1,2})
    );

    // Insert the fluid pressure as the scaled unknown
    // pHat = p / pressureUnknownScale (no-op when scale == 1)
    const scalar pressureUnknownScale =
        refCast<const fluidModels::newtonIcoFluid>(fluid())
       .pressureUnknownScale();
    if (mag(pressureUnknownScale - 1.0) > SMALL)
    {
        scalarField pHat(p);
        pHat /= pressureUnknownScale;
        fluidAssembly().InsertFieldComponents<scalar>
        (
            pHat,
            xx,
            fluidBlockSize - 1, // Location of p component
            fluidBlockSize
        );
    }
    else
    {
        fluidAssembly().InsertFieldComponents<scalar>
        (
            p,
            xx,
            fluidBlockSize - 1, // Location of p component
            fluidBlockSize
        );
    }

    // Insert the solid velocity at the per-process solid offset
    const label solidFirstEqnID = UFluid.size()*fluidBlockSize;
    solidAssembly().InsertFieldComponents<vector>
    (
        USolid,
        &xx[solidFirstEqnID],
        0, // Location of first component
        solidBlockSize,
        twoD ? labelList({0,1}) : labelList({0,1,2})
    );

    VecRestoreArray(solution, &xx);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

newtonQuasiMonolithicCouplingInterface::newtonQuasiMonolithicCouplingInterface
(
    Time& runTime,
    const word& region
)
:
    fluidSolidInterface(typeName, runTime, region),
    fluidSystemScaleFactor_
    (
        fsiProperties().lookupOrDefault<word>("systemScaling", "userDefined")
     == "forceBalanced"
      ? refCast<const fluidModels::newtonIcoFluid>(fluid()).rho().value()
      : fsiProperties().lookupOrDefault<scalar>
        (
            "fluidSystemScaleFactor",
            1.0 //gAverage(1.0/fluid().nf().primitiveField())
        )
    ),
    solidSystemScaleFactor_
    (
        fsiProperties().lookupOrDefault<word>("systemScaling", "userDefined")
     == "forceBalanced"
      ? 1.0
      : fsiProperties().lookupOrDefault<scalar>
        (
            "solidSystemScaleFactor",
            gAverage
            (
                1.0
               /(
                   solid().shearModulus()().primitiveField()
                  *runTime.deltaTValue()
                )
            )
        )
    ),
    passViscousStress_
    (
        fsiProperties().lookupOrDefault<Switch>("passViscousStress", true)
    ),
    conservativeTractionTransfer_
    (
        fsiProperties().lookupOrDefault<Switch>
        (
            "conservativeTractionTransfer",
            false
        )
    ),
    interfaceFluxDiagnostics_
    (
        fsiProperties().lookupOrDefault<Switch>
        (
            "interfaceFluxDiagnostics",
            false
        )
    ),
    interfaceDOffsetPtr_(),
    interfacePointDOffsetPtr_(),
    solidModelMeshMotion_(false),
    interfacePointDPtr_(),
    interfacePoints0Ptr_(),
    interfaceU_(),
    fluidFaceSolidFacesPtr_(),
    fluidFaceSolidWeightsPtr_(),
    solidFaceFluidFacesPtr_(),
    solidFaceFluidWeightsPtr_(),
    accumulatedInterfaceFluxLeakage_(0.0),
    nRegions_(2),
    subMatsPtr_(nullptr),
    isFluid_(nullptr),
    isFluidVelocity_(nullptr),
    isFluidPressure_(nullptr),
    isSolid_(nullptr),
    configuredNestedFluidSplit_(false),
    solverPtr_(),
    Pmat_(nullptr),
    solidJacobian_
    (
        fsiProperties().lookupOrDefault<word>("solidJacobian", "compact")
    ),
    solidJacobianRebuild_
    (
        fsiProperties().lookupOrDefault<word>
        (
            "solidJacobianRebuild",
            "adaptive"
        )
    ),
    solidJacobianRebuildKrylovRatio_
    (
        fsiProperties().lookupOrDefault<scalar>
        (
            "solidJacobianRebuildKrylovRatio",
            1.5
        )
    ),
    solidFdKrylovRef_(-1),
    solidFdRebuildRequest_(false),
    solidJacobianCheck_
    (
        fsiProperties().lookupOrDefault<Switch>("solidJacobianCheck", false)
    ),
    solidFdJacobianPtr_(),
    solidFdJacobianDeltaT_(-1),
    solidFdJacobianDeltaT0_(-1),
    solidFdJacobianTimeIndex_(-1),
    solidJacobianRebuildTolerance_
    (
        fsiProperties().lookupOrDefault<scalar>
        (
            "solidJacobianRebuildTolerance",
            0.05
        )
    ),
    solidJacobianCheckTolerance_
    (
        fsiProperties().lookupOrDefault<scalar>
        (
            "solidJacobianCheckTolerance",
            1e-4
        )
    ),
    solidFdBuildTimeStepStart_(0),
    useFdSolidJacobian_(solidJacobian_ == "colouredFiniteDifference"),
    solidJacobianSelection_(false),
    solidJacobianTrialInterval_
    (
        fsiProperties().lookupOrDefault<label>("solidJacobianTrialInterval", 20)
    ),
    solidJacobianSwitchMargin_
    (
        fsiProperties().lookupOrDefault<scalar>
        (
            "solidJacobianSwitchMargin", 0.1
        )
    ),
    solidJacobianStep_(0),
    solidJacobianInterval_(solidJacobianTrialInterval_),
    solidJacobianNextTrial_(2),
    solidJacobianTrialTime_{-1, -1},
    blockConvergence_(true),
    blockConvergenceSplitFluid_(true),
    blockConvergenceInitialReference_(false),
    blockConvergenceAcceptStol_(false),
    blockConvergenceStol_(0),
    blockConvergenceRtol_(0.0),
    blockConvergenceAtol_(0.0),
    blockConvergenceFloor_(0.0),
    blockConvergenceStepRef_(0.0),
    blockConvergenceRunRef_(0.0),
    blockConvergenceRefDictPtr_()
{
    // The coupling builds the interface traction itself, from the fluid
    // pressure and viscous stress, in the residual and the Jacobian; the
    // separate transfer of the pressure of the partitioned couplings is not
    // implemented
    if
    (
        fsiProperties().lookupOrDefault<Switch>
        (
            "separatePressureTransfer", false
        )
    )
    {
        FatalIOErrorInFunction(fsiProperties())
            << "separatePressureTransfer is not supported by the "
            << typeName << " coupling: remove it or set it to no"
            << exit(FatalIOError);
    }

    if
    (
        solidJacobian_ != "compact"
     && solidJacobian_ != "colouredFiniteDifference"
     && solidJacobian_ != "automatic"
    )
    {
        FatalIOErrorInFunction(fsiProperties())
            << "Unknown solidJacobian " << solidJacobian_
            << ": valid options are compact, colouredFiniteDifference and "
            << "automatic" << exit(FatalIOError);
    }

    if (solidJacobianTrialInterval_ < 2 || solidJacobianSwitchMargin_ < 0)
    {
        FatalIOErrorInFunction(fsiProperties())
            << "solidJacobianTrialInterval must be at least 2 and "
            << "solidJacobianSwitchMargin non-negative" << exit(FatalIOError);
    }

    if
    (
        solidJacobianRebuild_ != "adaptive"
     && solidJacobianRebuild_ != "deltaTChange"
     && solidJacobianRebuild_ != "always"
    )
    {
        FatalIOErrorInFunction(fsiProperties())
            << "Unknown solidJacobianRebuild " << solidJacobianRebuild_
            << ": valid options are adaptive, deltaTChange and always"
            << exit(FatalIOError);
    }

    if (solidJacobianRebuildKrylovRatio_ <= 1)
    {
        FatalIOErrorInFunction(fsiProperties())
            << "solidJacobianRebuildKrylovRatio must be greater than 1"
            << exit(FatalIOError);
    }

    {
        // Row scaling of the coupled residual. "forceBalanced" multiplies the
        // fluid rows (kinematic, per unit density) by the fluid density and
        // leaves the solid rows (forces) unscaled, so that the momentum
        // residuals of both regions enter the residual norm, and hence the
        // nonlinear convergence test, as forces. With left preconditioning
        // the row scaling does not change the Krylov iterates (the
        // preconditioner is built from the scaled rows); it changes the
        // stopping tests only
        const word systemScaling
        (
            fsiProperties().lookupOrDefault<word>
            (
                "systemScaling",
                "userDefined"
            )
        );

        if (systemScaling != "userDefined" && systemScaling != "forceBalanced")
        {
            FatalIOErrorInFunction(fsiProperties())
                << "Unknown systemScaling " << systemScaling
                << ": valid options are userDefined and forceBalanced"
                << exit(FatalIOError);
        }

        if
        (
            systemScaling == "forceBalanced"
         && (
                fsiProperties().found("fluidSystemScaleFactor")
             || fsiProperties().found("solidSystemScaleFactor")
            )
        )
        {
            FatalIOErrorInFunction(fsiProperties())
                << "systemScaling forceBalanced sets the fluid and solid "
                << "scale factors: remove fluidSystemScaleFactor and "
                << "solidSystemScaleFactor" << exit(FatalIOError);
        }
    }

    if (solidJacobian_ == "colouredFiniteDifference")
    {
        Info<< "The solid block of the preconditioning matrix is the coloured "
            << "finite-difference Jacobian of the solid residual (rebuilt: "
            << solidJacobianRebuild_ << ")" << endl;
    }
    else if (solidJacobian_ == "automatic")
    {
        Info<< "The solid block of the preconditioning matrix is selected "
            << "automatically between the compact and the coloured "
            << "finite-difference Jacobian by paired trials of the solve time "
            << "(first trial interval " << solidJacobianTrialInterval_
            << " steps, margin " << solidJacobianSwitchMargin_ << ")" << endl;
    }

    // On a restart, deltaT0 is the previous time step read from the start
    // time; Time::operator++() replaces it with deltaT before the first step
    checkFixedTimeStep();

    if (solid().twoD() != fluid().twoD())
    {
        FatalErrorInFunction
            << "Either the solid and fluid are both 2-D or both not 2-D"
            << exit(FatalError);
    }

    if
    (
        !isA<foamPetscSnesHelper>(fluid()) || !isA<foamPetscSnesHelper>(solid())
    )
    {
        FatalErrorInFunction
            << "You must use solid and fluid models derived from the "
            << "foamPetscSnesHelper class" << exit(FatalError);
    }

    if (!isA<dynamicMotionSolverFvMesh>(fluidMesh()))
    {
        FatalErrorInFunction
            << "The fluid dynamic mesh must be dynamicMotionSolverFvMesh"
            << exit(FatalError);
    }

    solidModelMeshMotion_ =
        isA<meshMotionSolidModelFvMotionSolver>
        (
            refCast<dynamicMotionSolverFvMesh>(fluidMesh()).motion()
        );

    if (!solidModelMeshMotion_)
    {
        // The fluid mesh is moved by an OpenFOAM motion solver, through the
        // fluid mesh motion coupler of the partitioned couplings, which
        // checks the interface condition of the motion solver
        const fluidMeshMotionCoupler& coupler = fluidMeshMotion();
        const word motionSolverType
        (
            refCast<dynamicMotionSolverFvMesh>(fluidMesh()).motion().type()
        );

        if
        (
            !isA<velocityFluidMeshMotionCoupler>(coupler)
         && !isA<displacementFluidMeshMotionCoupler>(coupler)
        )
        {
            FatalErrorInFunction
                << "The fluid mesh motion solver " << motionSolverType
                << " (fluidMeshMotion coupler " << coupler.type()
                << ") is not supported by " << typeName << "." << nl
                << "Use " << meshMotionSolidModelFvMotionSolver::typeName
                << ", a velocity-based motion solver with a pointMotionU "
                << "field (e.g. velocityLaplacian) or a displacement-based "
                << "motion solver with a pointDisplacement field (e.g. "
                << "displacementLaplacian)" << exit(FatalError);
        }

        // The coupler checks that the motion solver's interface point
        // condition is derived from fixedValue; the coupling needs it to be
        // fixedValue exactly, or the condition would set its own values
        const word motionFieldName
        (
            isA<velocityFluidMeshMotionCoupler>(coupler)
          ? "pointMotionU"
          : "pointDisplacement"
        );

        checkInterfaceConditionType
        (
            fluidMesh().lookupObject<pointVectorField>
            (
                motionFieldName
            ).boundaryField()[fluidSolidInterface::fluidPatchIndices()[0]],
            "fluid mesh motion " + motionFieldName,
            wordList(1, fixedValuePointPatchVectorField::typeName)
        );

        Info<< "The fluid mesh is moved by the " << motionSolverType
            << " motion solver after the interface displacement is "
            << "predicted" << endl;

        // Create the interface point displacement, which is read on a
        // restart
        motionPointD();
    }
    else
    {
        // The mesh motion solid model must be solved with PETSc SNES. The
        // motion solver refuses solid models that move their own mesh
        const solidModel& motionModel =
            refCast<const meshMotionSolidModelFvMotionSolver>
            (
                refCast<dynamicMotionSolverFvMesh>(fluidMesh()).motion()
            ).model();

        if
        (
            !isA<foamPetscSnesHelper>(motionModel)
         || motionModel.solutionAlg()
         != solidModel::solutionAlgorithm::PETSC_SNES
        )
        {
            FatalErrorInFunction
                << "The fluid mesh motion solid model must be solved with "
                << "PETSc SNES for the quasi-monolithic coupling: set" << nl
                << "    solutionAlgorithm    "
                << solidModel::solutionAlgorithmNames_
                   [
                       solidModel::solutionAlgorithm::PETSC_SNES
                   ]
                << ";" << nl
                << "in the " << motionModel.type() << "Coeffs of "
                << "constant/" << fluidMesh().name() << "/solidProperties, "
                << "with a solid model that supports it, e.g. "
                << solidModels::meshMotionTotalDispSolid::typeName
                << " or "
                << solidModels::nonLinGeomTotalLagTotalDispSolid::typeName
                << exit(FatalError);
        }
    }

    // The solid and fluid models; the residual and the Jacobian assume them
    if
    (
        !isA<solidModels::nonLinGeomTotalLagVelocitySolid>(solid())
     && !isA<solidModels::linGeomVelocitySolid>(solid())
    )
    {
        FatalErrorInFunction
            << "The solid model must be of type "
            << solidModels::nonLinGeomTotalLagVelocitySolid::typeName
            << " or " << solidModels::linGeomVelocitySolid::typeName
            << " for the quasi-monolithic coupling, not " << solid().type()
            << exit(FatalError);
    }

    if (!isA<fluidModels::newtonIcoFluid>(fluid()))
    {
        FatalErrorInFunction
            << "The fluid model must be of type "
            << fluidModels::newtonIcoFluid::typeName
            << " for the quasi-monolithic coupling, not " << fluid().type()
            << exit(FatalError);
    }

    // Conditions that switch with the direction of the flow
    warnFlowDirectionSwitch(fluid().U());
    warnFlowDirectionSwitch(fluid().p());

    if (fluid().fluidProperties().lookupOrDefault<Switch>("predictor", false))
    {
        WarningInFunction
            << "The predictor of newtonIcoFluid is not used by the "
            << "quasi-monolithic coupling" << endl;
    }

    // The interface pressure gradient must come from the wall-normal momentum
    // equation, which newtonIcoFluid does only on request
    if
    (
        !refCast<const fluidModels::newtonIcoFluid>
        (
            fluid()
        ).momentumBalanceWallPressure()
    )
    {
        FatalErrorInFunction
            << "The quasi-monolithic coupling needs "
            << "'momentumBalanceWallPressure yes;' in the newtonIcoFluidCoeffs "
            << "of the fluid's fluidProperties" << exit(FatalError);
    }

    const bool interfacePressureGradient =
        fluid().p().boundaryField()
        [
            fluidSolidInterface::fluidPatchIndices()[0]
        ].type() == fixedGradientFvPatchScalarField::typeName
     || fluid().p().boundaryField()
        [
            fluidSolidInterface::fluidPatchIndices()[0]
        ].type() == "fixedGradientCorrected";

    if (interfacePressureGradient)
    {
        Info<< "The fluid interface pressure gradient is set from the normal "
            << "momentum equation at the interface" << endl;
    }
    else
    {
        WarningInFunction
            << "The fluid pressure condition on the interface is not "
            << "fixedGradient, so the interface pressure and the added mass "
            << "are only first-order accurate in space. Use a fixedGradient "
            << "condition, whose gradient the coupling sets from the normal "
            << "momentum equation" << endl;
    }

    if (conservativeTractionTransfer_)
    {
        Info<< "The fluid interface forces are transferred to the solid "
            << "conservatively" << endl;

        // The transferred forces are divided by the undeformed solid face
        // areas, so a nonlinear-geometry solid must apply the traction on
        // these areas
        const label solidPatchID = fluidSolidInterface::solidPatchIndices()[0];
        if
        (
            solid().nonLinGeom() != nonLinearGeometry::LINEAR_GEOMETRY
         && !refCast<const solidTractionFvPatchVectorField>
            (
                solid().D().boundaryField()[solidPatchID]
            ).useUndeformedArea()
        )
        {
            FatalErrorInFunction
                << "conservativeTractionTransfer requires the solid interface "
                << "patch " << solidMesh().boundary()[solidPatchID].name()
                << " to set 'useUndeformedArea yes'" << exit(FatalError);
        }
    }
    else
    {
        // The fluid traction is transferred per unit deformed area, so a
        // nonlinear-geometry solid must apply it on the deformed areas
        const label solidPatchID = fluidSolidInterface::solidPatchIndices()[0];
        if
        (
            solid().nonLinGeom() != nonLinearGeometry::LINEAR_GEOMETRY
         && refCast<const solidTractionFvPatchVectorField>
            (
                solid().D().boundaryField()[solidPatchID]
            ).useUndeformedArea()
        )
        {
            FatalErrorInFunction
                << "The solid interface patch "
                << solidMesh().boundary()[solidPatchID].name()
                << " sets 'useUndeformedArea yes', which requires "
                << "'conservativeTractionTransfer yes'" << exit(FatalError);
        }
    }

    Info<< "fluidSystemScaleFactor = " << fluidSystemScaleFactor_ << nl
        << "solidSystemScaleFactor = " << solidSystemScaleFactor_ << nl
        << "interfaceFluxDiagnostics = "
        << interfaceFluxDiagnostics_
        << endl;

    // Allocate the old-time values without shifting a history that was read
    // on a restart: storeOldTime() would copy the current values into the
    // old-time levels, so that the predictors of the first step after a
    // restart would, e.g., take the solid velocity at t^(n-1) for that at
    // t^(n-2)
    fluid().U().oldTime().oldTime();
    fluid().p().oldTime();
    solid().U().oldTime().oldTime();
    // The solid needs D and its old-time and old-old-time values
    solid().D().oldTime().oldTime();
    if (solidModelMeshMotion_)
    {
        motionSolid().D().oldTime();
    }
    solid().sigma().oldTime();

    // Create the solver of the monolithic system. The PETSc options are read
    // from the solvers/UpU sub-dictionary of system/fvSolution, or from the
    // options file
    solverPtr_.set
    (
        new foamPetscSnesSolver
        (
            *this,
            "UpU",
            fileName
            (
                fsiProperties().lookupOrDefault<fileName>
                (
                    "optionsFile", "petscOptions"
                )
            ),
            fluid().mesh(),
            fsiProperties().lookupOrDefault<Switch>("stopOnPetscError", true),
            runTime.system()
        )
    );
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void newtonQuasiMonolithicCouplingInterface::setDeltaT(Time&)
{
    // The time step is fixed (checkFixedTimeStep)
}


bool newtonQuasiMonolithicCouplingInterface::evolve()
{
    // Algorithm 2 from Jaiman and Joshi, adapted to a finite volume framework
    //
    // Time advancement from t^(n-1) → t^n
    //
    // 1. Start from known solutions at previous time steps:
    //      UFluid[n-1], UFluid[n-2], USolid[n-1], USolid[n-2], and D[n-1]
    //    where
    //      UFluid : fluid velocity
    //      USolid : solid velocity
    //      D      : solid displacement  (or we could have used position)
    //
    // 2. Advance to the new time level t^n:
    //
    //    (a) Explicitly update the solid displacement field D[n]:
    //          D[n] = D[n-1] + (3*dt/2)*USolid[n-1] - (dt/2)*USolid[n-2]
    //
    //    (b) Determine new positions of the vertices on the fluid domain
    //        mesh given D[n] on the fluid-solid interface, where D is known on
    //        the interface from the step (a)
    //
    //    (c) Update the fluid mesh motion based on the result from (b),
    //        i.e. fluidMesh.update()
    //
    //    (d) Evaluate the fluid flux (phi) of the current fluid velocity and
    //        the fluid mesh flux (phiMotion); the convecting flux of the
    //        fluid residual and Jacobian is that of the Newton iterate
    //
    //    (e) Compute the element-level stabilisation parameters : this step is
    //        not required in our finite volume implementation. Instead, we will
    //        incorporate typical finite volume stabilisation terms (e.g.,
    //        Rhie-Chow) when forming the monolithic system in step (f)
    //
    //    (f) Solve the coupled monolithic system for UFluid[n], pFluid[n], and
    //        USolid[n] using the fluid mesh from step (c) and the
    //        linearised mesh flux from step (d)
    //
    // Notes:
    //  - This formulation is second-order accurate in time and fully
    //    stabilised.
    //  - The algorithm couples the fluid and solid fields in a quasi-monolithic
    //    manner, ensuring consistent interface kinematics and dynamics.

    checkFixedTimeStep();

    // Check if coupling switch needs to be updated
    if (!coupled())
    {
        updateCoupled();
    }

    if (!coupled())
    {
        if (solidModelMeshMotion_)
        {
            motionSolid().D().correctBoundaryConditions();
            motionSolid().pointD().correctBoundaryConditions();
            motionSolid().U().correctBoundaryConditions();
        }

        return fluid().evolve();
    }

    Time& time = physicsModel::runTime();
    volVectorField& UFluid = fluid().U();
    surfaceScalarField& phi = fluid().phi();
    volScalarField& p = fluid().p();
    volVectorField& USolid = solid().U();
    volVectorField& D = solid().D();
    const bool twoD = fluid().twoD();
    const label fluidBlockSize = twoD ? 3 : 4;
    const label solidBlockSize = twoD ? 2 : 3;

    if (!interfacePointDOffsetPtr_.valid())
    {
        setInterfaceDisplacementOffsets();
    }

    // Choose the solid block of the preconditioning matrix for this step
    selectSolidJacobian();

    const dimensionedScalar& deltaT = time.deltaT();

    // Ensure boundary conditions are up-to-date
    UFluid.correctBoundaryConditions();
    p.correctBoundaryConditions();
    USolid.correctBoundaryConditions();
    D.correctBoundaryConditions();
    if (solidModelMeshMotion_)
    {
        motionSolid().D().correctBoundaryConditions();
    }

    //    (a) Explicitly predict the solid displacement field D[n], which
    //        moves the fluid mesh, with the variable-step second-order
    //        Adams-Bashforth formula (r = dt/dt0):
    //          D[n] = D[n-1] + dt*((1 + r/2)*USolid[n-1]
    //                 - (r/2)*USolid[n-2])
    //        which is (3*dt/2)*USolid[n-1] - (dt/2)*USolid[n-2] for a
    //        constant time-step. After the solve, the solid sets D[n] from
    //        the converged velocity with the backward scheme
    const scalar r = deltaT.value()/time.deltaT0Value();
    D = D.oldTime()
      + (deltaT*(1.0 + 0.5*r))*USolid.oldTime()
      - (deltaT*(0.5*r))*USolid.oldTime().oldTime();

    updateSolidGradD(D);

    // Interpolate cell displacements to vertices
    solid().interpolatePointDisplacement
    (
        D, solid().gradD(), solid().pointD()
    );
    solid().pointD().correctBoundaryConditions();


    //    (b) Determine new positions of the vertices on the fluid domain
    //        mesh given D[n] on the fluid-solid interface, where D is known
    //        on the interface from the step (a)

    // Map the solid interface displacement, velocity and point displacement
    // to the mesh motion interface
    mapInterfaceSolidToMeshMotion();


    //    (c) Update the fluid mesh motion based on the result from (b),
    //        i.e. fluidMesh.update()
    // This updates DMotion based on the interface D which was set in
    // step (b). In addition, this function moves the fluid mesh using this
    // D field. An OpenFOAM motion solver instead moves the fluid mesh
    // from the interface point displacement
    updateFluidMesh();

    // Print the mesh Courant number
    {
        const scalarField sumPhi
        (
            fvc::surfaceSum(mag(fluidMesh().phi()))().primitiveField()
        );

        const scalar meshCoNum =
            0.5*gMax(sumPhi/fluidMesh().V().field())*deltaT.value();

        const scalar meanMeshCoNum =
            0.5
           *(gSum(sumPhi)/gSum(fluidMesh().V().field()))*deltaT.value();

        Info<< "Fluid mesh Courant number mean: " << meanMeshCoNum
            << " max: " << meshCoNum << endl;
    }


    //    (d) Evaluate the fluid flux (phi) of the current fluid velocity on
    //        the moved mesh; the fluid residual and Jacobian recompute it
    //        from each Newton iterate
    phi = fvc::interpolate(UFluid) & fluidMesh().Sf();

    // Print the Courant number
    {
        const scalarField sumPhi
        (
            fvc::surfaceSum(mag(phi))().primitiveField()
        );

        const scalar CoNum =
            0.5*gMax(sumPhi/fluidMesh().V().field())*deltaT.value();

        const scalar meanCoNum =
            0.5
           *(gSum(sumPhi)/gSum(fluidMesh().V().field()))*deltaT.value();

        Info<< "Fluid Courant number mean: " << meanCoNum
            << " max: " << CoNum << endl;
    }

    // In Jamain and Joshi, they update the motionU (fluid mesh velocity)
    // based on the current, old and old-old fluid mesh positions (or
    // equivalently the displacements) using a 2nd order method. These mesh
    // velocities are used in the linearised convection term.
    // In OpenFOAM, mesh.phi() will already return a 2nd order
    // approximation of the fluid mesh fluid (velocity times area at the
    // faces), which is also consistent with the geometric conservation law,
    // assuming we use a 2nd order time discretisation.
    // So we don't need to do anything here; we just need to use mesh.phi()


    //    (e) Compute the element-level stabilisation parameters : this step
    //        is not required in our finite volume implementation. Instead,
    //        we will incorporate typical finite volume stabilisation terms
    //        (e.g., Rhie-Chow) when forming the monolithic system in
    //        step (f)


    //    (f) Solve the coupled monolithic system for UFluid[n], pFluid[n],
    //        and USolid[n] using the fluid mesh from step (c) and the
    //        linearised mesh flux from step (d)

    // Seed the global PETSc Vec from the current fluid U, fluid p
    // and solid U fields. Without this, the first SNES residual
    // evaluation overwrites the OF fields with the contents of an
    // uninitialised Vec, wiping out the user-supplied initial
    // conditions and producing a spurious boundary/internal
    // pressure mismatch on iteration 0 whenever any fixedValue
    // pressure boundary differs from zero
    seedSolution
    (
        solver().solution(),
        UFluid, p, USolid,
        fluidBlockSize, solidBlockSize,
        twoD
    );

    // We will call PETSc SNES to form and solve the coupled monolithic
    // system. Note that this will call formResidual, formJacobian,
    // initialiseResidual, initialiseJacobian as defined above.
    // Only the fluid mesh is frozen during the solve; the system stays
    // nonlinear through the convecting flux, and with a finite-strain solid
    // (nonLinearGeometryTotalLagrangianVelocity) or a nonlinear
    // mechanical law, so the SNES options must allow several Newton
    // iterations
    Info<< "Solving the monolithic momentum-continuity system for Up using "
        << "PETSc SNES" << endl;
    clockTime solveTimer;
    const int solveStatus = solver().solve(true);
    const scalar solveTime = solveTimer.elapsedTime();

    if (solveStatus < 0)
    {
        FatalErrorInFunction
            << "PETSc SNES failed to converge at time " << time.timeName()
            << " (SNES converged reason " << solveStatus << "). The "
            << typeName << " coupling needs a fixed time step, so a failed "
            << "time step is not retried with a smaller one: check the PETSc "
            << "options of the UpU solver (system/fvSolution), or run the "
            << "case again from the start with a smaller deltaT"
            << exit(FatalError);
    }

    recordSolidJacobianSolveTime(solveTime);
    checkSolidJacobianQuality();

    // Retrieve the solution from PETSc and copy into UFluid, p, and USolid
    retrieveSolution
    (
        solver().solution(),
        UFluid, p, USolid,
        fluidBlockSize, solidBlockSize,
        twoD
    );

    mapInterfaceSolidToMeshMotion();
    mapInterfaceMotionUToFluidU();
    setInterfacePressureGradient();
    reportInterfaceFluxDiagnostics();

    // Store the converged Rhie-Chow correction of this time-step, for its
    // time history (opt-in RhieChowTimeHistory)
    {
        fluidModels::newtonIcoFluid& newtonFluid =
            refCast<fluidModels::newtonIcoFluid>(fluid());
        if (newtonFluid.rhieChowTimeHistory())
        {
            newtonFluid.storeRhieChowHistory();
        }
    }

    // Correct the viscosity of a non-Newtonian fluid, or a turbulence model,
    // with the converged velocity, for the next time step
    refCast<fluidModels::newtonIcoFluid>(fluid()).correctViscosity();

    // Set the solid displacement from the converged velocity: during the
    // solve, D held the predicted displacement that moved the fluid mesh
    refCast<solidModels::nonLinGeomTotalLagVelocitySolid>
    (
        solid()
    ).updateDisplacement();

    // Map the final solid interface displacement to the mesh motion
    // interface. The fluid mesh is not moved again, but the mesh motion
    // fields written at this time then hold it, so that a restart from this
    // time recovers the offset at the start of the coupling rather than the
    // error of the last displacement predictor
    mapInterfaceSolidToMeshMotion();

    // End the solid time step, as the partitioned couplings do: this closes
    // the time step of the mechanical laws (history-dependent laws) and rolls
    // over the face quadrature gradient history of the high-order residual
    solid().updateTotalFields();

    return true;
}


label newtonQuasiMonolithicCouplingInterface::initialiseJacobian(Mat& jac)
{
    // The monolithic fluid-solid interaction system can be expressed in
    // linearised Ax=b form, where the matrix A is
    //
    //     *-----------*
    //     | Aff | Afs |
    //     |-----------|
    //     | Asf | Ass |
    //     *-----------*
    //
    // The diagonal submatrices are
    //  - Aff: fluid equations (momentum and pressure)
    //  - Ass: solid equations (momentum)
    //
    // The off diagonal submatrices, which represent coupling between
    // equations, are
    //  - Afs: solid terms (interface velocity) in the fluid equations
    //  - Asf: fluid terms (pressure on interface) in solid equation

    const bool twoD = fluid().twoD();

    const label fluidBlockSize = twoD ? 3 : 4;
    const label solidBlockSize = twoD ? 2 : 3;

    // For brevity and convenience, we will store the size and blockSize of the
    // regions in a labelPairList
    const labelPairList nBlocksAndBlockSize
    (
        {
            {fluidMesh().nCells(), fluidBlockSize},
            {solidMesh().nCells(), solidBlockSize}
        }
    );

    // Release the sub-matrices of the previous Jacobian when the SNES object
    // is rebuilt
    destroySubMats();
    createSubMatsAndMat(jac, subMatsPtr_, nBlocksAndBlockSize);

    // Get access to the sub-matrices
    PetscInt nr, nc;
    Mat **subMats;
    CHKERRQ(MatNestGetSubMats(jac, &nr, &nc, &subMats));

    // Initialise the diagonal submatrices:
    //  - Aff: fluid equations (momentum and pressure)
    //  - Ass: solid equations (momentum)

    // Aff
    // Use the region assembly: the global numbering and processor-neighbour
    // data are mesh-specific
    // The fluid block needs the wide stencil of the newtonIcoFluid pressure
    // stabilisation
    fluidAssembly().initialiseJacobian
    (
        subMats[0][0], fluidBlockSize, false, true
    );
    PetscObjectSetName((PetscObject)subMats[0][0], "Aff");

    // Ass
    // Use the region assembly: the global numbering and processor-neighbour
    // data are mesh-specific
    solidAssembly().initialiseJacobian(subMats[1][1], solidBlockSize, false);
    PetscObjectSetName((PetscObject)subMats[1][1], "Ass");

    // Initialise the diagonal submatrices:
    //  - Afs: solid velocity terms (interface) in the fluid equations
    //  - Asf: fluid terms (pressure on interface) in solid equations

    // Afs
    initialiseAfs
    (
        subMats[0][1], fluidMesh(), fluidBlockSize, solidBlockSize, twoD
    );
    PetscObjectSetName((PetscObject)subMats[0][1], "Afs");

    // Asf
    initialiseAsf
    (
        subMats[1][0], solidMesh(), fluidBlockSize, solidBlockSize, twoD
    );
    PetscObjectSetName((PetscObject)subMats[1][0], "Asf");

    return 0;
}


label newtonQuasiMonolithicCouplingInterface::initialiseSolution(Vec& x)
{
    const bool twoD = fluid().twoD();

    const label fluidBlockSize = twoD ? 3 : 4;
    const label solidBlockSize = twoD ? 2 : 3;

    label n = 0;
    label N = 0;

    // For brevity and convenience, we will store the size and blockSize of the
    // regions in a labelPairList
    const labelPairList nBlocksAndBlockSize
    (
        {
            {fluidMesh().nCells(), fluidBlockSize},
            {solidMesh().nCells(), solidBlockSize}
        }
    );

    // Count number of local blocks and local scalar equations
    forAll(nBlocksAndBlockSize, regionI)
    {
        const label nBlocksRegionI = nBlocksAndBlockSize[regionI].first();
        const label blockSizeRegionI = nBlocksAndBlockSize[regionI].second();
        n += nBlocksRegionI*blockSizeRegionI;
    }

    // Global system size: total number of scalar equation across all
    // processors
    N = returnReduce(n, sumOp<label>());

    x = Vec();
    CHKERRQ(VecCreate(PETSC_COMM_WORLD, &x));
    CHKERRQ(VecSetSizes(x, n, N));
    CHKERRQ(VecSetType(x, VECMPI));
    CHKERRQ(PetscObjectSetName((PetscObject) x, "Solution"));
    CHKERRQ(VecSetFromOptions(x));
    CHKERRQ(VecZeroEntries(x));

    return 0;
}


void newtonQuasiMonolithicCouplingInterface::customiseSolver(SNES snes)
{
    KSP ksp; PC pc; const char* pct = nullptr;
    SNESGetKSP(snes, &ksp);
    KSPGetPC(ksp, &pc);
    PCGetType(pc, &pct);

    // If a split preconditioner is used, let it know where the fluid unknowns
    // and solid unknowns are located. Guard with configuredNestedFluidSplit_ to
    // avoid duplicate IS registration (formJacobian also sets IS).
    if
    (
        pct
     && !std::strcmp(pct, PCFIELDSPLIT)
     && !configuredNestedFluidSplit_
    )
    {
        Info<< "    Defining the fluid-solid field indices for the fluid-solid"
            << nl << "    split preconditioner" << endl;
        PCFieldSplitSetIS(pc, "fluid", isFluid());
        PCFieldSplitSetIS(pc, "solid", isSolid());
        configuredNestedFluidSplit_ = true;
    }

    setBlockConvergence(snes);
}


void newtonQuasiMonolithicCouplingInterface::resetCustomSolverState()
{
    configuredNestedFluidSplit_ = false;

    // Destroy the converted preconditioner matrix so it is rebuilt and given
    // to the new SNES object
    if (Pmat_ != nullptr)
    {
        MatDestroy(&Pmat_);
        Pmat_ = nullptr;
    }
}


labelList newtonQuasiMonolithicCouplingInterface::blockConvergenceTested() const
{
    if (blockConvergenceSplitFluid_)
    {
        return labelList({MOMENTUM_BLOCK, CONTINUITY_BLOCK, SOLID_BLOCK});
    }

    return labelList({FLUID_BLOCK, SOLID_BLOCK});
}


void newtonQuasiMonolithicCouplingInterface::setBlockConvergence(SNES snes)
{
    PetscBool enabled = PETSC_TRUE;
    PetscOptionsGetBool
    (
        nullptr, nullptr, "-s4f_block_convergence", &enabled, nullptr
    );
    blockConvergence_ = enabled;

    if (!blockConvergence_)
    {
        return;
    }

    PetscBool splitFluid = PETSC_TRUE;
    PetscBool initialReference = PETSC_FALSE;
    PetscBool acceptStol = PETSC_FALSE;
    PetscOptionsGetBool
    (
        nullptr,
        nullptr,
        "-s4f_block_convergence_split_fluid",
        &splitFluid,
        nullptr
    );
    PetscOptionsGetBool
    (
        nullptr,
        nullptr,
        "-s4f_block_convergence_initial_reference",
        &initialReference,
        nullptr
    );
    PetscOptionsGetBool
    (
        nullptr,
        nullptr,
        "-s4f_block_convergence_accept_stol",
        &acceptStol,
        nullptr
    );
    blockConvergenceSplitFluid_ = splitFluid;
    blockConvergenceInitialReference_ = initialReference;
    blockConvergenceAcceptStol_ = acceptStol;

    PetscReal snesAtol = 0;
    PetscReal snesRtol = 0;
    PetscReal snesStol = 0;
    PetscInt maxIt = 0;
    PetscInt maxFuncs = 0;
    SNESGetTolerances
    (
        snes, &snesAtol, &snesRtol, &snesStol, &maxIt, &maxFuncs
    );
    blockConvergenceStol_ = snesStol;

    // Unless a small step is accepted, disable the step criterion of the
    // SNES: SNESNEWTONLS can otherwise return SNES_CONVERGED_SNORM_RELATIVE
    // after a failed line search without calling the convergence test
    if (!blockConvergenceAcceptStol_ && snesStol > 0)
    {
#if PETSC_VERSION_GE(3, 22, 0)
        // Negative values have special meanings from PETSc 3.22 (e.g. an
        // unlimited function count), so leave the other tolerances as they
        // are rather than passing back the values read above
        SNESSetTolerances
        (
            snes,
            PETSC_CURRENT,
            PETSC_CURRENT,
            0.0,
            PETSC_CURRENT,
            PETSC_CURRENT
        );
#else
        SNESSetTolerances(snes, snesAtol, snesRtol, 0.0, maxIt, maxFuncs);
#endif
    }

    // Tolerances: rtol (default snes_rtol) relative to the step reference,
    // floor (default blockConvergenceDefaultFloor) relative to the run
    // reference, atol (default 0) in the units of the unscaled block. The
    // momentum and continuity blocks take the fluid tolerances by default
    const label order[N_CONVERGENCE_BLOCKS] =
    {
        FLUID_BLOCK,
        SOLID_BLOCK,
        MOMENTUM_BLOCK,
        CONTINUITY_BLOCK
    };
    for (const label b : order)
    {
        const bool fluidPart = (b == MOMENTUM_BLOCK || b == CONTINUITY_BLOCK);
        const word prefix =
            word("-s4f_block_convergence_") + blockConvergenceNames[b] + "_";

        PetscReal rtol =
            fluidPart ? blockConvergenceRtol_[FLUID_BLOCK] : snesRtol;
        PetscOptionsGetReal
        (
            nullptr, nullptr, (prefix + "rtol").c_str(), &rtol, nullptr
        );

        PetscReal atol = fluidPart ? blockConvergenceAtol_[FLUID_BLOCK] : 0;
        PetscOptionsGetReal
        (
            nullptr, nullptr, (prefix + "atol").c_str(), &atol, nullptr
        );

        PetscReal floorTol =
            fluidPart
          ? blockConvergenceFloor_[FLUID_BLOCK]
          : blockConvergenceDefaultFloor;
        PetscOptionsGetReal
        (
            nullptr, nullptr, (prefix + "floor").c_str(), &floorTol, nullptr
        );

        blockConvergenceRtol_[b] = rtol;
        blockConvergenceAtol_[b] = atol;
        blockConvergenceFloor_[b] = floorTol;
    }

    // First solve of the run: read the run references written at the start
    // time, if any, and report the settings. The time has already been
    // advanced, so the start time is given explicitly
    if (!blockConvergenceRefDictPtr_)
    {
        const Time& runTime = fluidMesh().time();

        blockConvergenceRefDictPtr_.reset
        (
            new fullPrecisionIOdictionary
            (
                IOobject
                (
                    "blockConvergenceReferences",
                    runTime.timeName(runTime.startTime().value()),
                    "uniform",
                    fluidMesh(),
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                )
            )
        );

        // The references are stored as one scalar per block, which reads
        // back whatever the writeFormat (a list of scalars is written as
        // text by the dictionary but read as raw data in binary format).
        // Files written as a list are read as text, in either format
        if
        (
            blockConvergenceRefDictPtr_().found("runReference")
         && !blockConvergenceRefDictPtr_().isDict("runReference")
        )
        {
            ITstream& is =
                blockConvergenceRefDictPtr_().lookup("runReference");
            is.format(IOstream::ASCII);
            const List<scalar> runRef(is);

            if (runRef.size() == N_CONVERGENCE_BLOCKS)
            {
                forAll(runRef, b)
                {
                    blockConvergenceRunRef_[b] =
                        max(blockConvergenceRunRef_[b], runRef[b]);
                }
            }
        }
        else if (blockConvergenceRefDictPtr_().found("runReference"))
        {
            const dictionary& runRefDict =
                blockConvergenceRefDictPtr_().subDict("runReference");

            for (label b = 0; b < N_CONVERGENCE_BLOCKS; ++b)
            {
                const word name(blockConvergenceNames[b]);

                if (runRefDict.found(name))
                {
                    blockConvergenceRunRef_[b] = max
                    (
                        blockConvergenceRunRef_[b],
                        readScalar(runRefDict.lookup(name))
                    );
                }
            }
        }

        // A run continued from a written time (its time index read from
        // uniform/time) without the stored references restarts them from
        // this step, so the floor of each block can differ from that of the
        // continuous run. A new run has no references to read
        const bool missingRefs =
            !blockConvergenceRefDictPtr_().found("runReference");
        if
        (
            runTime.startTimeIndex() > 0
         && returnReduce(missingRefs, orOp<bool>())
        )
        {
            WarningInFunction
                << "The run continues from time "
                << runTime.timeName(runTime.startTime().value())
                << ", but its "
                << fileName
                   (
                       runTime.timeName(runTime.startTime().value())
                      /fluidMesh().dbDir()/"uniform"
                      /"blockConvergenceReferences"
                   ).c_str()
                << " is missing"
                << (
                       Pstream::parRun()
                     ? " in at least one processor directory"
                     : ""
                   )
                << "." << nl
                << "    The run reference of each block of the per-block "
                << "Newton convergence test restarts from this step, so the "
                << "convergence decisions, and so the results, may differ "
                << "slightly from those of a continuous run." << endl;
        }

        // The same references on every process, so that every process
        // reaches the same convergence decision
        for (label b = 0; b < N_CONVERGENCE_BLOCKS; ++b)
        {
            reduce(blockConvergenceRunRef_[b], maxOp<scalar>());
        }

        // The run references are reported at full precision, as stored, so
        // that the values read on a restart can be compared with the file
        Info<< "Per-block Newton convergence test of the unscaled residual "
            << "blocks:";
        for (const label b : blockConvergenceTested())
        {
            OStringStream runRefStr;
            runRefStr.precision(std::numeric_limits<scalar>::max_digits10);
            runRefStr << blockConvergenceRunRef_[b];

            Info<< nl << "    " << blockConvergenceNames[b]
                << ": rtol " << blockConvergenceRtol_[b]
                << ", atol " << blockConvergenceAtol_[b]
                << ", floor " << blockConvergenceFloor_[b]
                << ", run reference " << runRefStr.str().c_str();
        }
        Info<< endl;

        // The per-block test replaces the default test of the SNES, so make
        // its tolerances that are no longer used visible
        PetscBool atolSet = PETSC_FALSE;
        PetscBool stolSet = PETSC_FALSE;
        PetscOptionsHasName(nullptr, nullptr, "-snes_atol", &atolSet);
        PetscOptionsHasName(nullptr, nullptr, "-snes_stol", &stolSet);
        if (atolSet)
        {
            WarningInFunction
                << "snes_atol is not used by the per-block Newton "
                << "convergence test; give s4f_block_convergence_<block>_atol "
                << "instead, or set s4f_block_convergence false" << endl;
        }
        if (stolSet && !blockConvergenceAcceptStol_ && snesStol > 0)
        {
            Info<< "    snes_stol " << snesStol << " is not used; set "
                << "s4f_block_convergence_accept_stol true to use it, or "
                << "s4f_block_convergence false" << endl;
        }
    }
}


void newtonQuasiMonolithicCouplingInterface::checkSnesConvergence
(
    SNES snes,
    const PetscInt it,
    const PetscReal xnorm,
    const PetscReal snorm,
    SNESConvergedReason& reason
)
{
    if (!blockConvergence_)
    {
        return;
    }

    // Keep the divergence reasons of the default test (NaN norm, line search
    // failure, ...), except the iteration and function-count limits, which
    // are checked below once the block test has been applied, so that a
    // solve whose blocks have converged is accepted at either limit
    if
    (
        reason < 0
     && reason != SNES_DIVERGED_MAX_IT
     && reason != SNES_DIVERGED_FUNCTION_COUNT
    )
    {
        return;
    }

    PetscInt maxIt = 0;
    PetscInt maxFuncs = 0;
    PetscInt nFuncs = 0;
    SNESGetTolerances(snes, nullptr, nullptr, nullptr, &maxIt, &maxFuncs);
    SNESGetNumberFunctionEvals(snes, &nFuncs);

    // Unscaled norms of the blocks of the current residual
    Vec F = nullptr;
    SNESGetFunction(snes, &F, nullptr, nullptr);

    auto blockNorm = [F](IS is)
    {
        PetscReal norm = 0;
        Vec sub = nullptr;
        VecGetSubVector(F, is, &sub);
        VecNorm(sub, NORM_2, &norm);
        VecRestoreSubVector(F, is, &sub);
        return norm;
    };

    blockScalarList norm(0.0);
    norm[MOMENTUM_BLOCK] =
        blockNorm(isFluidVelocity())/mag(fluidSystemScaleFactor_);
    norm[CONTINUITY_BLOCK] =
        blockNorm(isFluidPressure())/mag(fluidSystemScaleFactor_);
    norm[FLUID_BLOCK] =
        Foam::sqrt(sqr(norm[MOMENTUM_BLOCK]) + sqr(norm[CONTINUITY_BLOCK]));
    norm[SOLID_BLOCK] = blockNorm(isSolid())/mag(solidSystemScaleFactor_);

    // Step reference: the larger of the norms at the first two iterations
    // (the first only with initial_reference), so that a block whose residual
    // is zero at the start of a step, e.g. an unloaded solid, is converged
    // relative to the residual it acquires in the first Newton update. Later
    // iterations do not change it, so a diverging solve cannot loosen the
    // test
    if (it == 0)
    {
        blockConvergenceStepRef_ = norm;
    }
    else if (it == 1 && !blockConvergenceInitialReference_)
    {
        forAll(norm, b)
        {
            blockConvergenceStepRef_[b] =
                max(blockConvergenceStepRef_[b], norm[b]);
        }
    }

    // Run reference: the characteristic magnitude of the block's residual,
    // to which the floor is relative, so that near a steady state, where the
    // residual at the start of a step is already small, the test does not
    // chase the round-off of the matrix-free residual
    blockScalarList runRef(0.0);
    forAll(norm, b)
    {
        runRef[b] =
            max(blockConvergenceRunRef_[b], blockConvergenceStepRef_[b]);
    }

    // A block converges when its norm meets the absolute tolerance or the
    // floor or, after the first iteration, the relative tolerance
    bool allConverged = true;
    bool allAbsolute = true;
    Info<< "    Block convergence: iteration " << it;
    for (const label b : blockConvergenceTested())
    {
        const bool absolute =
            norm[b] <= blockConvergenceAtol_[b]
         || norm[b] <= blockConvergenceFloor_[b]*runRef[b];
        const bool converged =
            absolute
         || (
                it > 0
             && norm[b] <= blockConvergenceRtol_[b]*blockConvergenceStepRef_[b]
            );

        allConverged = allConverged && converged;
        allAbsolute = allAbsolute && absolute;

        Info<< ", " << blockConvergenceNames[b] << " " << norm[b]
            << " (" << norm[b]/max(blockConvergenceStepRef_[b], VSMALL)
            << " of step, " << norm[b]/max(runRef[b], VSMALL) << " of run"
            << (converged ? ", converged)" : ")");
    }
    Info<< endl;

    if (allConverged)
    {
        reason =
            allAbsolute
          ? SNES_CONVERGED_FNORM_ABS
          : SNES_CONVERGED_FNORM_RELATIVE;
    }
    else if
    (
        blockConvergenceAcceptStol_
     && it > 0
     && snorm < blockConvergenceStol_*xnorm
    )
    {
        // Optionally accept a small Newton step as convergence, e.g. where
        // a block residual stagnates at the round-off level of the
        // matrix-free Jacobian-vector products. Tested here, not taken from
        // the default test, which reports a residual criterion first
        reason = SNES_CONVERGED_SNORM_RELATIVE;
    }
    else if (maxFuncs >= 0 && nFuncs >= maxFuncs)
    {
        reason = SNES_DIVERGED_FUNCTION_COUNT;
    }
    else if (it >= maxIt)
    {
        reason = SNES_DIVERGED_MAX_IT;
    }
    else
    {
        reason = SNES_CONVERGED_ITERATING;
    }

    // Commit the run references of a converged solve; a failed solve stops
    // the run. With accept_stol, a solve that SNESNEWTONLS ends with
    // SNES_CONVERGED_SNORM_RELATIVE after a failed line search does not
    // reach this test and commits nothing, which keeps the floor at the
    // previous, smaller, references
    if (reason > 0)
    {
        blockConvergenceRunRef_ = runRef;

        dictionary runRefDict;
        for (label b = 0; b < N_CONVERGENCE_BLOCKS; ++b)
        {
            runRefDict.add
            (
                word(blockConvergenceNames[b]), blockConvergenceRunRef_[b]
            );
        }
        blockConvergenceRefDictPtr_().set("runReference", runRefDict);
    }
}


label newtonQuasiMonolithicCouplingInterface::formResidual
(
    Vec f,
    const Vec x
)
{
    const PetscBool reportBlockResiduals =
        petscOptionEnabled("-s4f_petsc_report_block_residuals");

    const bool twoD = fluid().twoD();

    const label fluidBlockSize = twoD ? 3 : 4;
    const label solidBlockSize = twoD ? 2 : 3;

    volVectorField& UFluid = fluid().U();
    volScalarField& p = fluid().p();
    volVectorField& USolid = solid().U();


    // Considerations on the order of updating the fluid, solid, and mesh motion
    // residuals
    //  - solid depends on the fluid interface traction
    //  - fluid depends on the solid interface velocity
    //
    // Approach
    // 1. Retrieve UFluid, p and USolid from the PETSc solution vector
    // 2. Map the fluid interface traction to the solid interface
    // 3. Update the solid residual, which now has the correct interface
    //    traction, as a function of the current solid velocity (we do not yet
    //    have displacement)
    // 4. Map the solid interface velocity to the fluid interface
    // 5. Update the fluid residual, which now has the correct interface
    //    velocity, using the current (linearised) mesh motion
    // 6. Apply scaling factors to solid and fluid equations to preserve the
    //    condition number of the monolithic system


    // 1. Retrieve UFluid, p and USolid from the PETSc solution vector
    retrieveSolution
    (
        x,
        UFluid, p, USolid,
        fluidBlockSize, solidBlockSize,
        twoD
    );

    // 1b. When passViscousStress is enabled, or the interface pressure
    //     gradient is set from the interface acceleration, update the fluid
    //     interface velocity from the current USolid BEFORE computing the
    //     traction. Without this, the traction uses the stale interface
    //     velocity from the previous SNES iteration, making the residual an
    //     inconsistent function of x.
    const bool mapInterfaceBeforeTraction =
        passViscousStress_
     || fluid().p().boundaryField()
        [
            fluidSolidInterface::fluidPatchIndices()[0]
        ].type() == fixedGradientFvPatchScalarField::typeName
     || fluid().p().boundaryField()
        [
            fluidSolidInterface::fluidPatchIndices()[0]
        ].type() == "fixedGradientCorrected";

    if (mapInterfaceBeforeTraction)
    {
        mapInterfaceSolidToMeshMotion();
        mapInterfaceMotionUToFluidU();
        setInterfacePressureGradient();
    }

    // 2. Map the fluid interface traction to the solid interface

    // Fluid interface traction
    const label fluidPatchID =
        fluidSolidInterface::fluidPatchIndices()[0];

    // Fluid interface unit normals
    const vectorField fluidNf
    (
        fluidMesh().boundary()[fluidPatchID].nf()
    );

    // Fluid interface traction
    vectorField fluidTraction
    (
      - fluid().patchPressureForce(fluidPatchID)*fluidNf
    );

    if (passViscousStress_)
    {
        fluidTraction +=
            fluid().patchViscousForce(fluidPatchID);
    }

    // Lookup the interface map from the fluid faces to the solid faces
    const interfaceToInterfaceMapping& interfaceMap =
        interfaceToInterfaceList()[0];

    // Global patch for parallel face data transfer
    const globalPolyPatch& fluidGlobalPatch = interfaceMap.globalPatchA();
    const globalPolyPatch& solidGlobalPatch = interfaceMap.globalPatchB();

    // Calculate the solid interface traction
    // Flip the sign as the solid normals point in the opposite direction to
    // the fluid normals
    const label solidPatchID =
        fluidSolidInterface::solidPatchIndices()[0];

    const vectorField negFluidTraction(-fluidTraction);
    vectorField solidTraction;

    if (conservativeTractionTransfer_)
    {
        // Distribute the fluid face forces to the solid faces with the
        // transpose of the solid-to-fluid velocity transfer, which conserves
        // the total force and the interface power, and divide by the
        // undeformed solid face areas, on which the solid applies them
        const vectorField fluidForce
        (
            negFluidTraction*fluidMesh().boundary()[fluidPatchID].magSf()
        );
        const vectorField zoneSolidForce
        (
            fluidZoneToSolidZoneTranspose
            (
                fluidGlobalPatch.patchFaceToGlobal(fluidForce)()
            )
        );

        solidTraction =
            solidGlobalPatch.globalFaceToPatch(zoneSolidForce)
           /solidMesh().boundary()[solidPatchID].magSf();
    }
    else
    {
        // Broadcast local fluid traction to zone level
        const vectorField zoneFluidTraction
        (
            fluidGlobalPatch.patchFaceToGlobal(negFluidTraction)
        );

        // Transfer from fluid zone faces to solid zone faces at zone level
        const vectorField zoneSolidTraction
        (
            fluidZoneToSolidZone(zoneFluidTraction)
        );

        // Extract local solid traction from zone level
        solidTraction = solidGlobalPatch.globalFaceToPatch(zoneSolidTraction);
    }

    // Lookup the displacement interface traction patch and set the traction
    fvPatchVectorField& solidPatchD =
        boundaryFieldRef(solid().D())[solidPatchID];
    checkSolidInterfaceTraction(solidPatchD);

    solidTractionFvPatchVectorField& solidTractionPatch =
        refCast<solidTractionFvPatchVectorField>(solidPatchD);

    solidTractionPatch.traction() = solidTraction;


    // 3. Update the solid residual, which now has the correct interface
    //    traction, as a function of the current solid velocity (we do not yet
    //    have displacement)

    // We create a temporary no-copy xSolid and fSolid Vec pointers, which are a
    // "view" of the solid equations in the full solution vectors x and f
    {
        Vec xSolid = nullptr;
        Vec fSolid = nullptr;
        VecGetSubVector(x, isSolid(), &xSolid);
        VecGetSubVector(f, isSolid(), &fSolid);
        VecSetBlockSize(xSolid, solidBlockSize);
        VecSetBlockSize(fSolid, solidBlockSize);
        refCast<foamPetscSnesHelper>(solid()).formResidual
        (
            fSolid, xSolid
        );
        VecRestoreSubVector(x, isSolid(), &xSolid);
        VecRestoreSubVector(f, isSolid(), &fSolid);
    }


    // 4. Map the solid interface velocity to the fluid interface
    //    This was already done in step 1b, from the same solution, if
    //    mapInterfaceBeforeTraction
    if (!mapInterfaceBeforeTraction)
    {
        mapInterfaceSolidToMeshMotion();
        mapInterfaceMotionUToFluidU();
    }

    // 5. Update the fluid residual, which now has the correct interface
    //    velocity, using the current (linearised) mesh motion

    // We create a temporary no-copy xFluid and fFluid Vec pointers, which are a
    // "view" of the fluid equations in the full solution vectors x and f
    {
        Vec xFluid = nullptr;
        Vec fFluid = nullptr;
        VecGetSubVector(x, isFluid(), &xFluid);
        VecGetSubVector(f, isFluid(), &fFluid);
        VecSetBlockSize(xFluid, fluidBlockSize);
        VecSetBlockSize(fFluid, fluidBlockSize);
        refCast<fluidModels::newtonIcoFluid>(fluid()).formResidual
        (
            fFluid, xFluid
        );
        VecRestoreSubVector(x, isFluid(), &xFluid);
        VecRestoreSubVector(f, isFluid(), &fFluid);
    }


    // 6. Apply scaling factors to solid and fluid equations to preserve the
    //    condition number of the monolithic system
    {
        Vec fFluid = nullptr;
        VecGetSubVector(f, isFluid(), &fFluid);
        VecScale(fFluid, fluidSystemScaleFactor_);
        VecRestoreSubVector(f, isFluid(), &fFluid);

        Vec fSolid = nullptr;
        VecGetSubVector(f, isSolid(), &fSolid);
        VecScale(fSolid, solidSystemScaleFactor_);
        VecRestoreSubVector(f, isSolid(), &fSolid);
    }

    // 7. Report per-block residual norms (diagnostic)
    if (reportBlockResiduals)
    {
        PetscReal fluidNormScaled = 0;
        PetscReal solidNormScaled = 0;

        Vec fFluid = nullptr;
        VecGetSubVector(f, isFluid(), &fFluid);
        VecNorm(fFluid, NORM_2, &fluidNormScaled);
        VecRestoreSubVector(f, isFluid(), &fFluid);

        Vec fSolid = nullptr;
        VecGetSubVector(f, isSolid(), &fSolid);
        VecNorm(fSolid, NORM_2, &solidNormScaled);
        VecRestoreSubVector(f, isSolid(), &fSolid);

        const PetscReal fluidNorm =
            fluidNormScaled/mag(fluidSystemScaleFactor_);
        const PetscReal solidNorm =
            solidNormScaled/mag(solidSystemScaleFactor_);

        Info<< "    Per-block residual norms:"
            << " fluid(scaled)=" << fluidNormScaled
            << " solid(scaled)=" << solidNormScaled
            << " fluid(unscaled)=" << fluidNorm
            << " solid(unscaled)=" << solidNorm
            << endl;
    }

    return 0;
}



void newtonQuasiMonolithicCouplingInterface::selectSolidJacobian()
{
    ++solidJacobianStep_;

    if (solidJacobian_ != "automatic")
    {
        return;
    }

    solidFdBuildTimeStepStart_ =
        solidFdJacobianPtr_.valid() ? solidFdJacobianPtr_->buildTime() : 0;

    // Paired trial: the compact block at step solidJacobianNextTrial_, the
    // finite-difference block at the next step; otherwise keep the current
    // selection. The first step uses the compact block (start-up)
    bool useFd = solidJacobianSelection_;
    if
    (
        solidJacobianStep_ == 1
     || solidJacobianStep_ == solidJacobianNextTrial_
    )
    {
        useFd = false;
    }
    else if (solidJacobianStep_ == solidJacobianNextTrial_ + 1)
    {
        useFd = true;
    }

    if (useFd != useFdSolidJacobian_)
    {
        useFdSolidJacobian_ = useFd;

        // The Krylov reference of the adaptive rebuild belongs to the block
        // used before
        solidFdKrylovRef_ = -1;

        // A finite-difference block kept from an earlier selection may be
        // stale: rebuild it, so that the trial and the adaptive reference
        // reflect the current state
        if (useFd)
        {
            solidFdRebuildRequest_ = true;
        }

        // The preconditioning matrix changes its sparsity: rebuild the
        // solver state, so that the Jacobian and the preconditioner are
        // rebuilt at the first Newton iteration of this step
        solver().resetSnes();
    }
}


void newtonQuasiMonolithicCouplingInterface::recordSolidJacobianSolveTime
(
    const scalar solveTime
)
{
    if (solidJacobian_ != "automatic")
    {
        return;
    }

    // The one-off build of the finite-difference block is not charged to the
    // trial: with deltaTChange it is not repeated
    const scalar buildTime =
        solidFdJacobianPtr_.valid()
      ? solidFdJacobianPtr_->buildTime() - solidFdBuildTimeStepStart_
      : 0;

    const scalar t =
        returnReduce(max(solveTime - buildTime, scalar(0)), maxOp<scalar>());

    if (solidJacobianStep_ == solidJacobianNextTrial_)
    {
        solidJacobianTrialTime_[0] = t;
    }
    else if (solidJacobianStep_ == solidJacobianNextTrial_ + 1)
    {
        solidJacobianTrialTime_[1] = t;

        const scalar tCompact = solidJacobianTrialTime_[0];
        const scalar tFd = solidJacobianTrialTime_[1];
        const bool previous = solidJacobianSelection_;

        // Hysteresis: change only if the other block is faster by the margin
        bool select = previous;
        if (tFd < (1 - solidJacobianSwitchMargin_)*tCompact)
        {
            select = true;
        }
        else if (tCompact < (1 - solidJacobianSwitchMargin_)*tFd)
        {
            select = false;
        }

        // Back off while the selection does not change
        if (select == previous)
        {
            solidJacobianInterval_ =
                min(2*solidJacobianInterval_, 32*solidJacobianTrialInterval_);
        }
        else
        {
            solidJacobianInterval_ = solidJacobianTrialInterval_;
        }

        solidJacobianSelection_ = select;
        solidJacobianNextTrial_ = solidJacobianStep_ + solidJacobianInterval_;

        Info<< "    Solid block trial: compact " << tCompact
            << " s, colouredFiniteDifference " << tFd << " s: selected "
            << (select ? "colouredFiniteDifference" : "compact")
            << "; next trial at step " << solidJacobianNextTrial_ << endl;
    }
}


void newtonQuasiMonolithicCouplingInterface::checkSolidJacobianQuality()
{
    if
    (
        solidJacobianRebuild_ != "adaptive"
     || !useFdSolidJacobian_
     || !solidFdJacobianPtr_.valid()
     || !solidFdJacobianPtr_->built()
    )
    {
        return;
    }

    PetscInt newtonIts = 0;
    PetscInt linearIts = 0;
    AssertPETSc(SNESGetIterationNumber(solver().snes(), &newtonIts));
    AssertPETSc(SNESGetLinearSolveIterations(solver().snes(), &linearIts));
    if (newtonIts < 1)
    {
        return;
    }
    const scalar krylovPerNewton = scalar(linearIts)/scalar(newtonIts);

    // The first step solved after a build sets the reference; a later step
    // that needs solidJacobianRebuildKrylovRatio times as many Krylov
    // iterations per Newton iteration requests a rebuild (e.g. after a large
    // change of configuration)
    if (solidFdKrylovRef_ < 0)
    {
        solidFdKrylovRef_ = krylovPerNewton;
    }
    else if
    (
        krylovPerNewton > solidJacobianRebuildKrylovRatio_*solidFdKrylovRef_
    )
    {
        solidFdRebuildRequest_ = true;

        Info<< "    solidJacobian: " << krylovPerNewton
            << " Krylov iterations per Newton iteration against "
            << solidFdKrylovRef_ << " after the last build: rebuild requested"
            << endl;
    }
}

label newtonQuasiMonolithicCouplingInterface::formJacobian
(
    Mat jac,
    const Vec x
)
{
    // Our monolithic system matrix will take the form:
    //
    //     *-----------*
    //     | Aff | Afs |
    //     |-----------|
    //     | Asf | Ass |
    //     *-----------*
    //

    // We will assembly the four sub-matrices:

    // Diagonal submatrices:
    //  - Aff: fluid equations (momentum and pressure)
    //  - Ass: solid equations (momentum)
    //
    // Off-diagonal submatrices:
    //  - Afs: solid motion terms in the fluid equations: solid velocity at the
    //         interface
    //  - Asf: fluid terms (pressure on interface) in solid equations

    const bool twoD = fluid().twoD();

    const label fluidBlockSize = twoD ? 3 : 4;
    const label solidBlockSize = twoD ? 2 : 3;

    // The assembly matrix is always the MatNest held by the solver; jac may
    // be the converted AIJ preconditioning matrix, Pmat_
    Mat assemblyMat = solver().jacobian();

    // Get access to the sub-matrices from the MatNest
    PetscInt nr, nc;
    Mat **subMats;
    CHKERRQ(MatNestGetSubMats(assemblyMat, &nr, &nc, &subMats));

    if (nr != 2 || nc != 2)
    {
        FatalErrorInFunction
            << "The matrix has the wrong number of sub matrices: "
            << "nr = " << nr << ", nc = " << nc << abort(FatalError);
    }

    // Zero the entries of the MatNest
    MatZeroEntries(assemblyMat);

    // Form diagonal submatrices
    //  - Aff: fluid equations (momentum and pressure)
    //  - Ass: solid equations (momentum)

    // Aff
    {
        Vec xFluid = nullptr;
        VecGetSubVector(x, isFluid(), &xFluid);
        VecSetBlockSize(xFluid, fluidBlockSize);
        refCast<fluidModels::newtonIcoFluid>(fluid()).formJacobian
        (
            subMats[0][0], xFluid
        );
        VecRestoreSubVector(x, isFluid(), &xFluid);
    }

    // Ass
    {
        Vec xSolid = nullptr;
        VecGetSubVector(x, isSolid(), &xSolid);
        VecSetBlockSize(xSolid, solidBlockSize);
        refCast<foamPetscSnesHelper>(solid()).formJacobian
        (
            subMats[1][1], xSolid
        );

        if (useFdSolidJacobian_)
        {
            // Replace the compact solid block by the Jacobian of the solid
            // residual, with the interface traction held at its current
            // value. The compact block misrepresents bending of slender
            // solids (it omits the coupling between the displacement
            // components); the Jacobian is computed by coloured forward
            // differences of the solid residual and, by default, reused
            // until the time step changes
            if (!solidFdJacobianPtr_.valid())
            {
                solidFdJacobianPtr_.reset
                (
                    new colouredFiniteDifferenceJacobian
                    (
                        "solidJacobian",
                        refCast<foamPetscSnesHelper>(solid())
                    )
                );
            }

            const Time& runTime = physicsModel::runTime();
            const scalar deltaT = runTime.deltaTValue();
            const scalar deltaT0 = runTime.deltaT0Value();
            const label timeIndex = runTime.timeIndex();
            const scalar tol = solidJacobianRebuildTolerance_*deltaT;

            // Rebuild: always; on the first use; at the second step of a run
            // if built in the first (whose time scheme may differ); when the
            // time step or the previous time step has changed
            const bool rebuild =
                solidJacobianRebuild_ == "always"
             || !solidFdJacobianPtr_->built()
             || (
                    solidFdJacobianTimeIndex_ == runTime.startTimeIndex() + 1
                 && timeIndex > solidFdJacobianTimeIndex_
                )
             || mag(deltaT - solidFdJacobianDeltaT_) > tol
             || mag(deltaT0 - solidFdJacobianDeltaT0_) > tol
             || solidFdRebuildRequest_;

            const bool firstBuild = !solidFdJacobianPtr_->built();

            solidFdJacobianPtr_->apply(subMats[1][1], xSolid, rebuild);

            if (rebuild)
            {
                solidFdJacobianDeltaT_ = deltaT;
                solidFdJacobianDeltaT0_ = deltaT0;
                solidFdJacobianTimeIndex_ = timeIndex;
                solidFdRebuildRequest_ = false;
                solidFdKrylovRef_ = -1;

                // The pattern assumes that the solid residual of a cell
                // depends on the cells within two layers only; a wider
                // dependence (or a residual that is not differentiable)
                // would give a wrong block without any error, so the block is
                // checked against a directional derivative of the residual
                // after its first build
                if (firstBuild || solidJacobianCheck_)
                {
                    const scalar relErr = solidFdJacobianPtr_->check(xSolid);

                    const bool checkPasses =
                        colouredFiniteDifferenceJacobian::directionalCheckPasses
                        (
                            relErr, solidJacobianCheckTolerance_
                        );

                    if (firstBuild && !checkPasses)
                    {
                        // directionalCheckError returns GREAT when the check
                        // cannot be evaluated (the cause is in its warning)
                        if (relErr == GREAT)
                        {
                            FatalErrorInFunction
                                << "The directional check of the coloured "
                                << "finite-difference solid block could not "
                                << "be evaluated (see the warning above): a "
                                << "norm is not finite, or the solid residual "
                                << "does not change along the check "
                                << "direction. Use solidJacobian compact"
                                << exit(FatalError);
                        }

                        FatalErrorInFunction
                            << "The coloured finite-difference solid block "
                            << "differs from a directional derivative of the "
                            << "solid residual by " << relErr << " (> "
                            << "solidJacobianCheckTolerance "
                            << solidJacobianCheckTolerance_ << "): the solid "
                            << "residual depends on cells beyond two layers, "
                            << "or is not differentiable. Use "
                            << "solidJacobian compact" << exit(FatalError);
                    }
                }
            }
        }

        VecRestoreSubVector(x, isSolid(), &xSolid);
    }

    // Form off-diagonal submatrices:
    //  - Afs: solid terms in the fluid equations
    //  - Asf: fluid terms (pressure on interface) in solid equations

    // Afs
    formAfs(subMats[0][1], fluidBlockSize, solidBlockSize, twoD);

    // Asf
    formAsf(subMats[1][0], fluidBlockSize, solidBlockSize, twoD);


    // Scale the su-matrices to preserve the condition number of the
    // monolithic system

    // Explicitly assemble each sub-matrix before assembling the nest.
    // This ensures off-process entries (from parallel coupling blocks)
    // are properly flushed.
    CHKERRQ(MatAssemblyBegin(subMats[0][0], MAT_FINAL_ASSEMBLY));
    CHKERRQ(MatAssemblyEnd(subMats[0][0], MAT_FINAL_ASSEMBLY));
    CHKERRQ(MatAssemblyBegin(subMats[0][1], MAT_FINAL_ASSEMBLY));
    CHKERRQ(MatAssemblyEnd(subMats[0][1], MAT_FINAL_ASSEMBLY));
    CHKERRQ(MatAssemblyBegin(subMats[1][0], MAT_FINAL_ASSEMBLY));
    CHKERRQ(MatAssemblyEnd(subMats[1][0], MAT_FINAL_ASSEMBLY));
    CHKERRQ(MatAssemblyBegin(subMats[1][1], MAT_FINAL_ASSEMBLY));
    CHKERRQ(MatAssemblyEnd(subMats[1][1], MAT_FINAL_ASSEMBLY));

    // Complete nest matrix assembly
    CHKERRQ(MatAssemblyBegin(assemblyMat, MAT_FINAL_ASSEMBLY));
    CHKERRQ(MatAssemblyEnd(assemblyMat, MAT_FINAL_ASSEMBLY));

    // Scale the sub-matrices
    MatScale(subMats[0][0], fluidSystemScaleFactor_);
    MatScale(subMats[0][1], fluidSystemScaleFactor_);
    MatScale(subMats[1][0], solidSystemScaleFactor_);
    MatScale(subMats[1][1], solidSystemScaleFactor_);

    // Convert the assembled MatNest to monolithic AIJ for preconditioning.
    // This allows standard PCs (LU, ILU, ASM, bjacobi, etc.) to work with the
    // block-structured system. Required in both serial and parallel because
    // MatNest does not support operations like MatIncreaseOverlap (ASM).
    const bool firstMatConvert = (Pmat_ == nullptr);
    {
        if (Pmat_ == nullptr)
        {
            // First call: create the MPIAIJ by conversion
            CHKERRQ
            (
                MatConvert(assemblyMat, MATAIJ, MAT_INITIAL_MATRIX, &Pmat_)
            );

            // Update the SNES to use Pmat_ for preconditioning
            Mat currentJac;
#if PETSC_VERSION_GE(3, 21, 0)
            SNESJacobianFn *jacFunc;
#else
            // PETSc 3.20 and older have no SNESJacobianFn type
            PetscErrorCode (*jacFunc)(SNES, Vec, Mat, Mat, void*);
#endif
            void *jacCtx;
            CHKERRQ
            (
                SNESGetJacobian
                (
                    solver().snes(), &currentJac, nullptr, &jacFunc, &jacCtx
                )
            );
            CHKERRQ
            (
                SNESSetJacobian
                (
                    solver().snes(), currentJac, Pmat_, jacFunc, jacCtx
                )
            );
        }
        else
        {
            // Subsequent calls: reuse the existing AIJ structure
            CHKERRQ
            (
                MatConvert(assemblyMat, MATAIJ, MAT_REUSE_MATRIX, &Pmat_)
            );
        }
    }

    // Configure field split index sets when the top-level PC is fieldsplit.
    // Two-level split:
    //   Level 1: fluid vs solid (top-level PC)
    //   Level 2: velocity vs pressure within fluid (nested PC, optional)
    if (!configuredNestedFluidSplit_)
    {
        KSP ksp;
        PC pc;
        const char* pct = nullptr;

        SNESGetKSP(solver().snes(), &ksp);
        KSPGetPC(ksp, &pc);
        PCGetType(pc, &pct);

        // Only proceed if the top-level PC is a field split
        if (pct && std::strcmp(pct, PCFIELDSPLIT) == 0)
        {
            configuredNestedFluidSplit_ = true;

            // Set top-level IS for fluid/solid split
            Info<< "    Setting fluid/solid field split index sets" << endl;
            PCFieldSplitSetIS(pc, "fluid", isFluid());
            PCFieldSplitSetIS(pc, "solid", isSolid());

            // The KSP operators need not be set here: when this function
            // returns, the SNES sets them to its Jacobian and the
            // preconditioning matrix Pmat_, in serial and in parallel

            // Note: nested velocity/pressure split within the fluid
            // sub-block is configured via PETSc command-line options
            // using block_size (e.g. -fieldsplit_fluid_pc_fieldsplit_
            // block_size 3 for 2D, 4 for 3D).
        }
    }

    // One-time check: in parallel, a direct solver (LU/Cholesky) on the
    // solid sub-block crashes with SIGBUS because the fieldsplit sub-matrix
    // is distributed.  Use "redundant" to gather the small solid block to
    // one rank instead.
    if (firstMatConvert && Pstream::parRun())
    {
        KSP ksp;
        PC pc;
        const char* pct = nullptr;

        SNESGetKSP(solver().snes(), &ksp);
        KSPGetPC(ksp, &pc);
        PCGetType(pc, &pct);

        if (pct && std::strcmp(pct, PCFIELDSPLIT) == 0)
        {
            KSPSetOperators(ksp, assemblyMat, Pmat_);
            PCSetUp(pc);

            PetscInt nSub = 0;
            KSP* subKSPs = nullptr;
            PCFieldSplitGetSubKSP(pc, &nSub, &subKSPs);

            // Solid is the last split (index nSub - 1)
            if (nSub >= 2)
            {
                PC solidPC;
                KSPGetPC(subKSPs[nSub - 1], &solidPC);

                const char* solidPCType = nullptr;
                PCGetType(solidPC, &solidPCType);

                if
                (
                    solidPCType
                 && (
                        !std::strcmp(solidPCType, PCLU)
                     || !std::strcmp(solidPCType, PCCHOLESKY)
                    )
                )
                {
                    FatalErrorInFunction
                        << "The solid sub-block uses direct solver '"
                        << solidPCType
                        << "' in parallel, which causes bus errors." << nl
                        << "Use 'redundant' to gather the solid block"
                        << " to one rank:" << nl << nl
                        << "    fieldsplit_solid_pc_type redundant;" << nl
                        << "    fieldsplit_solid_redundant_pc_type lu;"
                        << nl << nl
                        << exit(FatalError);
                }
            }

            PetscFree(subKSPs);
        }
    }

    return 0;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fluidSolidInterfaces

} // End namespace Foam

#endif // OPENFOAM_COM

#endif // ifdef USE_PETSC

// ************************************************************************* //
