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

#include "newtonIcoFluid.H"
#include "addToRunTimeSelectionTable.H"
#include "fvc.H"
#include "fvm.H"
#include "findRefCell.H"
#include "fixedValueFvPatchFields.H"
#include "fixedGradientFvPatchFields.H"
#include "wallFvPatch.H"
#include "compatibilityFunctions.H"
#include "wedgePolyPatch.H"
#include "gaussGrad.H"
#include "hofvc.H"
#include "emptyFvPatchFields.H"
#include "OStringStream.H"
#include "wallNormalMomentum.H"
#include <cstring>


namespace
{

// Stop with an error if a boundary condition of the velocity or the pressure
// needs a flux that a pressure equation has corrected. The flux of
// newtonIcoFluid is that of the velocity, including its boundary values, so a
// velocity taken from the flux would keep its first value for the whole run,
// and a correction of the flux would be lost
void checkFluxConditions
(
    const Foam::volVectorField& U,
    const Foam::volScalarField& p
)
{
    using namespace Foam;

    wordHashSet unsupported;
    unsupported.insert("fluxCorrectedVelocity");
    unsupported.insert("pressureInletVelocity");
    unsupported.insert("pressureNormalInletOutletVelocity");
    unsupported.insert("pressureDirectedInletVelocity");
    unsupported.insert("pressureDirectedInletOutletVelocity");
    unsupported.insert("pressurePIDControlInletVelocity");
    unsupported.insert("flowRateOutletPressure");

    forAll(U.boundaryField(), patchI)
    {
        const word UType(U.boundaryField()[patchI].type());
        const word pType(p.boundaryField()[patchI].type());
        const bool UUnsupported = unsupported.found(UType);

        if (UUnsupported || unsupported.found(pType))
        {
            FatalErrorInFunction
                << "The " << (UUnsupported ? UType : pType)
                << " condition of "
                << (UUnsupported ? U.name() : p.name()) << " on patch "
                << U.mesh().boundary()[patchI].name()
                << " is not supported by newtonIcoFluid: it needs a flux that "
                << "a pressure equation corrects, while the flux of "
                << "newtonIcoFluid is that of the velocity." << nl
                << "    Use e.g. a zeroGradient velocity on a patch with a "
                << "prescribed pressure" << exit(FatalError);
        }
    }
}


// Stop with an error if the turbulence or laminar model has a stress that is
// not that of an effective viscosity, which the residual would leave out
template<class TurbulenceModel>
void checkViscousStress
(
    const TurbulenceModel& turbulence,
    const Foam::fvMesh& mesh
)
{
    using namespace Foam;

    const word type(turbulence.type());

    if
    (
        type == "Maxwell"
     || type == "Giesekus"
     || type == "PTT"
     || mesh.foundObject<volSymmTensorField>("nonlinearStress")
     || (
            type != "laminar"
         && type != "Stokes"
         && mesh.foundObject<volSymmTensorField>("R")
        )
    )
    {
        FatalErrorInFunction
            << "newtonIcoFluid does not support the " << type
            << " model: the residual contains the viscous stress of an "
            << "effective viscosity only, so the additional stress of this "
            << "model would be left out" << exit(FatalError);
    }
}


#ifdef OPENFOAM_COM
// Stop with an error if an active fvOption acts on the velocity by a
// constraint or a correction, which the residual does not contain
void checkFvOptions(const Foam::fv::optionList& options, const Foam::word& UName)
{
    using namespace Foam;

    wordHashSet unsupported;
    unsupported.insert("meanVelocityForce");
    unsupported.insert("patchMeanVelocityForce");
    unsupported.insert("directionalPressureGradientExplicitSource");
    unsupported.insert("velocityDampingConstraint");
    unsupported.insert("limitVelocity");
    unsupported.insert("vectorFixedValueConstraint");
    unsupported.insert("vectorMapFieldConstraint");

    forAll(options, optionI)
    {
        // Not const: isActive and applyToField are not const functions
        fv::option& option = const_cast<fv::option&>(options[optionI]);

        if
        (
            unsupported.found(option.type())
         && option.active()
         && option.applyToField(UName) != -1
        )
        {
            FatalErrorInFunction
                << "newtonIcoFluid does not support the fvOption "
                << option.name() << " of type " << option.type()
                << ": it constrains or corrects the velocity, while the "
                << "residual contains the momentum sources of fvOptions only"
                << exit(FatalError);
        }
    }
}
#endif


void scaleFvScalarMatrix(Foam::fvScalarMatrix& matrix, const Foam::scalar scale)
{
    matrix.diag() *= scale;

    if (matrix.hasUpper())
    {
        matrix.upper() *= scale;
    }

    if (matrix.hasLower())
    {
        matrix.lower() *= scale;
    }

    forAll(matrix.psi().mesh().boundary(), patchI)
    {
        Foam::SubField<Foam::scalar> internalCoeffs
        (
            Foam::patchInternalCoeffs(matrix, patchI)
        );
        Foam::SubField<Foam::scalar> boundaryCoeffs
        (
            Foam::patchBoundaryCoeffs(matrix, patchI)
        );

        forAll(internalCoeffs, faceI)
        {
            internalCoeffs[faceI] *= scale;
            boundaryCoeffs[faceI] *= scale;
        }
    }
}



const Foam::dictionary& solverControls
(
    const Foam::fvMesh& mesh,
    const Foam::word& fieldName
)
{
#ifdef OPENFOAM_NOT_EXTEND
    return mesh.solverDict(fieldName);
#else
    return mesh.solutionDict().solver(fieldName);
#endif
}


// True if the two lists have the same size and bitwise identical values. The
// operator!= of the vector types compares with a tolerance, and Field's
// operator== is a forced assignment, not a comparison
template<class Type>
bool sameValues(const Foam::UList<Type>& a, const Foam::UList<Type>& b)
{
    if (a.size() != b.size())
    {
        return false;
    }

    return
        a.size() == 0
     || std::memcmp(&a[0], &b[0], a.size()*sizeof(Type)) == 0;
}


// The gradient scheme selected for the field fieldName
Foam::word gradSchemeType(const Foam::fvMesh& mesh, const Foam::word& fieldName)
{
    const Foam::word gradName("grad(" + fieldName + ')');
    return Foam::word
    (
#ifdef OPENFOAM_NOT_EXTEND
        mesh.gradScheme(gradName)
#else
        mesh.schemesDict().gradScheme(gradName)
#endif
    );
}


class retryTimeStateBuilder
:
    public Foam::TimeState
{
public:

    static Foam::TimeState rollbackState(const Foam::Time& runTime)
    {
        retryTimeStateBuilder state;

        static_cast<Foam::TimeState&>(state) =
            static_cast<const Foam::TimeState&>(runTime);

        // Restore the previous successful time-step length as the "saved"
        // value so the retry does not treat the failed step as the last
        // accepted one when operator++() updates deltaT0.
        state.deltaTSave_ = runTime.deltaT0Value();
#ifdef OPENFOAM_NOT_EXTEND
        // A failed step that reached a write time raised writeTimeIndex_
        // (by one: a step does not span a write interval); lower it again,
        // or the retried step does not write and adjustableRunTime aims at
        // the following write time
        if (state.writeTime_)
        {
            --state.writeTimeIndex_;
        }
        state.writeTime_ = false;
#endif

        return state;
    }
};

}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace fluidModels
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(newtonIcoFluid, 0);
addToRunTimeSelectionTable(fluidModel, newtonIcoFluid, dictionary);

// * * * * * * * * * * * * * * * Private Members * * * * * * * * * * * * * * //


void newtonIcoFluid::makeRAUf() const
{
    if (rAUfPtr_.valid())
    {
        FatalErrorInFunction
            << "Pointer already set!" << abort(FatalError);
    }

    rAUfPtr_.set
    (
        new surfaceScalarField
        (
            IOobject
            (
                "rAUf",
                runTime().timeName(),
                mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh(),
            dimensionedScalar("0", dimTime, 0.0)
        )
    );
}


const surfaceScalarField& newtonIcoFluid::rAUf() const
{
    if (rAUfPtr_.empty())
    {
        makeRAUf();
    }

    return autoPtrRef(rAUfPtr_);
}


surfaceScalarField& newtonIcoFluid::rAUf()
{
    if (rAUfPtr_.empty())
    {
        makeRAUf();
    }

    return autoPtrRef(rAUfPtr_);
}


template<class Type>
boolList newtonIcoFluid::fixedValuePatchMask
(
    const GeometricField<Type, fvPatchField, volMesh>& field
)
{
    // As in solidModel, the patches that fix the value are in the stencils
    boolList includePatchInStencils(field.boundaryField().size(), false);

    forAll(includePatchInStencils, patchI)
    {
        includePatchInStencils[patchI] =
            field.boundaryField()[patchI].fixesValue();
    }

    return includePatchInStencils;
}


const dictionary& newtonIcoFluid::highOrderCoeffs(const word& fieldRole) const
{
    if
    (
        !fluidProperties().found("highOrderCoeffs")
     || !fluidProperties().subDict("highOrderCoeffs").found(fieldRole)
    )
    {
        FatalErrorInFunction
            << "Expected 'highOrderCoeffs." << fieldRole << "' to be defined."
            << abort(FatalError);
    }

    return fluidProperties().subDict("highOrderCoeffs").subDict(fieldRole);
}


void newtonIcoFluid::highOrderFaceFluxes
(
    const volVectorField& U,
    const volScalarField& p,
    surfaceVectorField& traction,
    surfaceScalarField& flux
) const
{
    const fvMesh& mesh = U.mesh();
    const leastSquaresScheme& ULs = velocityLeastSquares();
    const leastSquaresScheme& pLs = pressureLeastSquares();

    // Quadrature points and weights are indexed by global face labels
    auto& faceQuadPoints =
        compactListListCRef(ULs.quadrature().faceQuadPoints());
    auto& faceQuadWeights =
        compactListListCRef(ULs.quadrature().faceQuadWeights());

    // Velocity gradient at the face quadrature points
    CompactListList<tensor> gradUQuad(faceQuadPoints.sizes());
    hofvc::fGrad(ULs, U, gradUQuad);

    // Kinematic viscosity at the faces
    const surfaceScalarField nuEfff(fvc::interpolate(turbulence_->nuEff()));

    // Kinematic momentum flux tensor at the face quadrature points, which is
    // the stress less the convective flux U*U when convection is on. The
    // convective flux uses the face velocity of the volume flux, which on
    // internal faces is the average of the two sides (central)
    CompactListList<symmTensor> sigmaQuad(faceQuadPoints.sizes());

    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();

    // Face area vectors of all faces, internal and boundary
    const vectorField& faceAreas = mesh.faceAreas();

    flux = dimensionedScalar("0", flux.dimensions(), 0.0);

    // Internal faces: the value is the average of the reconstructions from
    // the two sides of the face
    for (label faceI = 0; faceI < mesh.nInternalFaces(); ++faceI)
    {
        const vector n(faceAreas[faceI]/mag(faceAreas[faceI]));

        forAll(faceQuadPoints[faceI], qI)
        {
            const point& x = faceQuadPoints[faceI][qI];

            const scalar pq =
                0.5
               *(
                    pLs.valueAtPoint(p, own[faceI], x)
                  + pLs.valueAtPoint(p, nei[faceI], x)
                );

            const vector Uq =
                0.5
               *(
                    ULs.valueAtPoint(U, own[faceI], x)
                  + ULs.valueAtPoint(U, nei[faceI], x)
                );

            sigmaQuad[faceI][qI] =
                nuEfff[faceI]*twoSymm(gradUQuad[faceI][qI])
              - pq*symmTensor::I;

            if (convection_)
            {
                sigmaQuad[faceI][qI] -= sqr(Uq);
            }

            flux[faceI] += faceQuadWeights[faceI][qI]*(Uq & n);
        }
    }

    // Boundary faces: the velocity and the pressure are the boundary
    // condition values on patches that fix them, and the owner reconstruction
    // elsewhere
    forAll(mesh.boundary(), patchI)
    {
        const fvPatch& patch = mesh.boundary()[patchI];

        if (patch.coupled())
        {
            FatalErrorInFunction
                << "Coupled patch " << patch.name() << " is not supported by "
                << "the high-order residual" << exit(FatalError);
        }

        autoPtr<CompactListList<vector>> patchUQuad;
        autoPtr<CompactListList<scalar>> patchPQuad;

        if (U.boundaryField()[patchI].fixesValue())
        {
            patchUQuad = ULs.patchFaceQuadValues(U, patchI);
        }

        if (p.boundaryField()[patchI].fixesValue())
        {
            patchPQuad = pLs.patchFaceQuadValues(p, patchI);
        }

        const labelUList& faceCells = patch.faceCells();
        scalarField& patchFlux = boundaryFieldRef(flux)[patchI];

        forAll(faceCells, i)
        {
            const label faceI = patch.patch().start() + i;
            const vector n(faceAreas[faceI]/mag(faceAreas[faceI]));

            forAll(faceQuadPoints[faceI], qI)
            {
                const point& x = faceQuadPoints[faceI][qI];

                const scalar pq =
                    patchPQuad.valid()
                  ? patchPQuad()[i][qI]
                  : pLs.valueAtPoint(p, faceCells[i], x);

                const vector Uq =
                    patchUQuad.valid()
                  ? patchUQuad()[i][qI]
                  : ULs.valueAtPoint(U, faceCells[i], x);

                sigmaQuad[faceI][qI] =
                    nuEfff.boundaryField()[patchI][i]
                   *twoSymm(gradUQuad[faceI][qI])
                  - pq*symmTensor::I;

                if (convection_)
                {
                    sigmaQuad[faceI][qI] -= sqr(Uq);
                }

                patchFlux[i] += faceQuadWeights[faceI][qI]*(Uq & n);
            }
        }
    }

    traction = hofvc::surfaceIntegrate(ULs, sigmaQuad, mesh, p.dimensions());
}


void newtonIcoFluid::restoreOldTimeState
(
    const pointField& oldPoints,
    const bool meshMoved
)
{
    dynamicFvMesh& mesh = this->mesh();
    volVectorField& U = this->U();
    volScalarField& p = this->p();
    surfaceScalarField& phi = this->phi();

    U = U.oldTime();
    U.correctBoundaryConditions();

    p = p.oldTime();
    p.correctBoundaryConditions();

    if (meshMoved)
    {
        mesh.movePoints(oldPoints);
    }

    phi = fvc::interpolate(U) & mesh.Sf();

    if (meshMoved)
    {
        fvc::makeRelative(phi, U);
    }

    invalidateViscousCache();
}


bool newtonIcoFluid::fitGeometryCurrent() const
{
    return wallFits_.size() && sameValues(fitPoints_, mesh().points());
}


bool newtonIcoFluid::unkeyedInputsCurrent() const
{
    const volVectorField& U = this->U();
    const surfaceScalarField& phi = this->phi();

    if
    (
        cachedUSnGrad_.size() != U.boundaryField().size()
     || cachedPhiBoundary_.size() != phi.boundaryField().size()
    )
    {
        return false;
    }

    bool current = sameValues(cachedPhiInternal_, Foam::primitiveField(phi));

    forAll(phi.boundaryField(), patchI)
    {
        current =
            sameValues(cachedPhiBoundary_[patchI], phi.boundaryField()[patchI])
         && current;
    }

    // Every condition is evaluated on every processor, whatever the result
    forAll(U.boundaryField(), patchI)
    {
        if (!U.boundaryField()[patchI].coupled())
        {
            current =
                sameValues
                (
                    cachedUSnGrad_[patchI],
                    U.boundaryField()[patchI].snGrad()()
                )
             && current;
        }
    }

    return current;
}


void newtonIcoFluid::updateWallVelocityFits() const
{
    const volVectorField& U = this->U();

    // Wedge planes (one-cell axisymmetric cases): the images of a wall face
    // across them supply the circumferential derivatives. The image of the
    // face centre, which lies on the centre plane, is its reflection across
    // the wedge plane (no assumption on the position of the axis); the image
    // of the velocity is its rotation by the wedge transformation
    DynamicList<tensor> wedgeT;
    DynamicList<vector> wedgeN;
    DynamicList<vector> wedgeC;
    forAll(mesh().boundaryMesh(), patchI)
    {
        const polyPatch& pp = mesh().boundaryMesh()[patchI];

        if (isA<wedgePolyPatch>(pp) && pp.size())
        {
            wedgeT.append(refCast<const wedgePolyPatch>(pp).cellT());
            wedgeN.append(pp.faceNormals()[0]);
            wedgeC.append(pp.faceCentres()[0]);
        }
    }
    wedgeT_ = wedgeT;

    // Neighbour faces across a sharp edge of the wall patch (normals more
    // than 45 degrees apart) are not used in the fit
    const scalar minNbrCos = 0.7;

    // A tangential fit direction with less than this fraction of the largest
    // eigenvalue of the distance tensor is not resolved: its derivative is
    // set to zero rather than extrapolated (the empty direction of a 2-D
    // case, nearly collinear neighbours)
    const scalar eigTol = 1e-6;

    wallFits_.clear();
    wallFits_.setSize(mesh().boundary().size());

    if (wallGlobalPatches_.size() != mesh().boundary().size())
    {
        wallGlobalPatches_.clear();
        wallGlobalPatches_.setSize(mesh().boundary().size());
    }

    forAll(mesh().boundary(), patchI)
    {
        const fvPatch& fp = mesh().boundary()[patchI];

        // Every boundary with a prescribed velocity: no-slip walls, the FSI
        // interface (whatever its patch type) and inlets
        if (!isA<fixedValueFvPatchVectorField>(U.boundaryField()[patchI]))
        {
            continue;
        }

        // Processors holding faces of the patch (collective: all processors
        // take the same decision below, as the global patch communicates)
        const label nProcsWithFaces =
            returnReduce(label(fp.size() > 0), sumOp<label>());

        if (nProcsWithFaces == 0)
        {
            continue;
        }

        wallFits_.set(patchI, new wallVelocityFit());
        wallVelocityFit& fit = wallFits_[patchI];

        const vectorField nf(fp.nf());
        const vectorField& Cf = fp.Cf();

        // The whole patch as seen by this processor: on a patch with faces
        // on more than one processor, the global patch, whose faces are
        // connected across the processor boundaries, with the face centres
        // and normals of all its faces gathered; otherwise the local patch.
        // In serial and on a patch held by one processor the local patch is
        // the whole patch, so the fit is the same for every decomposition
        fit.split = nProcsWithFaces > 1;

        vectorField gatheredCf;
        vectorField gatheredNf;

        if (fit.split)
        {
            if (!wallGlobalPatches_.set(patchI))
            {
                wallGlobalPatches_.set
                (
                    patchI,
                    new globalPolyPatch(fp.name(), mesh())
                );
            }

            const globalPolyPatch& gpp = wallGlobalPatches_[patchI];

            fit.toGlobal = gpp.faceToGlobalAddr();
            gatheredCf = gpp.patchFaceToGlobal(Cf);
            gatheredNf = gpp.patchFaceToGlobal(nf);
        }

        const labelListList& faceFaces =
            fit.split
          ? wallGlobalPatches_[patchI].globalPatch().faceFaces()
          : fp.patch().faceFaces();
        const vectorField& allCf = fit.split ? gatheredCf : Cf;
        const vectorField& allNf = fit.split ? gatheredNf : nf;

        fit.nbrs.setSize(fp.size());
        fit.d.setSize(fp.size());
        fit.w.setSize(fp.size());
        fit.n = nf;
        fit.invDdReg.setSize(fp.size(), tensor::zero);

        forAll(nf, faceI)
        {
            const vector& n = nf[faceI];

            // Tangential projector
            const tensor P(I - sqr(n));

            // Least-squares surface gradient G_s (G_s_ij = d_i U_j) from
            // the neighbouring wall faces (and the wedge images), with
            // tangential distance vectors and inverse-square-distance
            // weights; exact for a linear velocity on any face spacing and
            // zero for a rigid translation. The distance tensor dd, the
            // distance vectors d and the weights w depend on the mesh only
            symmTensor dd(symmTensor::zero);

            const labelList& allNbrs =
                faceFaces[fit.split ? fit.toGlobal[faceI] : faceI];
            DynamicList<label> nbrs(allNbrs.size());
            DynamicList<vector> d(allNbrs.size() + wedgeT.size());
            DynamicList<scalar> w(allNbrs.size() + wedgeT.size());

            forAll(allNbrs, i)
            {
                if ((allNf[allNbrs[i]] & n) < minNbrCos)
                {
                    continue;
                }

                const vector di(P & (allCf[allNbrs[i]] - Cf[faceI]));
                const scalar wi = 1.0/max(magSqr(di), VSMALL);
                dd += wi*sqr(di);
                nbrs.append(allNbrs[i]);
                d.append(di);
                w.append(wi);
            }

            forAll(wedgeT, i)
            {
                const vector CfImage
                (
                    Cf[faceI]
                  - 2.0*((Cf[faceI] - wedgeC[i]) & wedgeN[i])*wedgeN[i]
                );
                const vector di(P & (CfImage - Cf[faceI]));
                const scalar wi = 1.0/max(magSqr(di), VSMALL);
                dd += wi*sqr(di);
                d.append(di);
                w.append(wi);
            }

            fit.nbrs[faceI] = nbrs;
            fit.d[faceI] = d;
            fit.w[faceI] = w;

            // Resolved directions: the 2x2 eigen-analysis of dd in the
            // tangent plane (t1, t2), done analytically so that it is safe
            // for repeated or zero eigenvalues
            const vector absN(cmptMag(n));
            vector t1(vector::zero);
            if (absN.x() <= absN.y() && absN.x() <= absN.z())
            {
                t1.x() = 1;
            }
            else if (absN.y() <= absN.z())
            {
                t1.y() = 1;
            }
            else
            {
                t1.z() = 1;
            }
            t1 -= (t1 & n)*n;
            t1 /= mag(t1);
            const vector t2(n ^ t1);

            const scalar a11 = t1 & dd & t1;
            const scalar a12 = t1 & dd & t2;
            const scalar a22 = t2 & dd & t2;
            const scalar m = 0.5*(a11 + a22);
            const scalar r = Foam::sqrt(sqr(0.5*(a11 - a22)) + sqr(a12));
            const scalar lambdaMax = m + r;
            const scalar lambdaMin = m - r;

            if (lambdaMax > VSMALL)
            {
                // The normal direction carries no distance component
                symmTensor ddReg(dd + lambdaMax*sqr(n));

                if (lambdaMin < eigTol*lambdaMax)
                {
                    // Unresolved tangential direction (an empty direction
                    // of a 2-D case, or nearly collinear neighbours): zero
                    // derivative along it instead of an extrapolation
                    vector e
                    (
                        mag(a12) > SMALL*lambdaMax
                      ? a12*t1 + (lambdaMin - a11)*t2
                      : (a11 <= a22 ? t1 : t2)
                    );
                    e /= mag(e);
                    ddReg += lambdaMax*sqr(e);
                }

                fit.invDdReg[faceI] = inv(ddReg);
            }

            // Otherwise no direction is resolved: inv(ddReg) stays zero and
            // so does the wall value
        }
    }

    fitPoints_ = mesh().points();
}


void newtonIcoFluid::setWallViscousStressTranspose
(
    volTensorField& nuDevGradUT,
    const volScalarField& nuEff
) const
{
    // On a boundary with a prescribed velocity (a no-slip wall, the FSI
    // interface, an inlet), for an incompressible flow
    // n & grad(U)^T = grad(U & n) at fixed n, whose tangential part follows
    // from the surface gradient of the wall velocity and whose normal part
    // is, by continuity, minus the surface divergence of the wall velocity;
    // the trace vanishes. These depend on the wall velocity only. Taken from
    // the boundary value of grad(U), the tangential derivatives are those of
    // the adjacent cell values and do not cancel, which gives a first-order
    // force on a stationary wall (blobInTreacle). The wall value is
    // therefore set to n*q with
    //     q = nuEff*((I - n n) & (G_s & n) - n*tr(G_s))
    // where G_s is the surface gradient of the wall velocity vector, so that
    // the momentum residual's wall flux and the traction, which only use
    // n & (boundary value), both get q. (The trace of n*q is not zero; the
    // tensor is only constructed for this normal flux.)
    // All processors must take the same decision: the fits are rebuilt with
    // collective operations, and the points may change on some processors
    // only (#653)
    if (returnReduce(!fitGeometryCurrent(), orOp<bool>()))
    {
        updateWallVelocityFits();
    }

    const volVectorField& U = this->U();

    forAll(wallFits_, patchI)
    {
        if (!wallFits_.set(patchI))
        {
            continue;
        }

        const wallVelocityFit& fit = wallFits_[patchI];
        const vectorField& Ub = U.boundaryField()[patchI];
        const scalarField& nuEffb = nuEff.boundaryField()[patchI];

        // Velocity of the neighbour faces: on a patch with faces on more
        // than one processor, the wall velocity of the whole patch,
        // gathered (collective: one global sum of the patch velocity per
        // evaluation); otherwise the local patch velocity
        vectorField gatheredUb;

        if (fit.split)
        {
            gatheredUb = wallGlobalPatches_[patchI].patchFaceToGlobal(Ub);
        }

        const vectorField& allUb = fit.split ? gatheredUb : Ub;

        fvPatchTensorField& bfPatch = boundaryFieldRef(nuDevGradUT)[patchI];

        forAll(Ub, faceI)
        {
            const vector& n = fit.n[faceI];
            const labelList& nbrs = fit.nbrs[faceI];
            const vectorField& d = fit.d[faceI];
            const scalarField& w = fit.w[faceI];

            // Weighted velocity differences to the neighbours and the wedge
            // images, in the order of the distance vectors
            tensor dU(tensor::zero);

            forAll(nbrs, i)
            {
                dU += w[i]*(d[i]*(allUb[nbrs[i]] - Ub[faceI]));
            }

            forAll(wedgeT_, i)
            {
                const label j = nbrs.size() + i;
                dU += w[j]*(d[j]*((wedgeT_[i] & Ub[faceI]) - Ub[faceI]));
            }

            const tensor Gs(fit.invDdReg[faceI] & dU);

            // Tangential projector
            const tensor P(I - sqr(n));

            const vector q(nuEffb[faceI]*((P & (Gs & n)) - n*tr(Gs)));

            bfPatch[faceI] = n*q;
        }
    }
}


tmp<volTensorField> newtonIcoFluid::viscousStressTranspose
(
    const volTensorField& gradU
) const
{
    // Named intermediate: a reused tmp would alias an input of dev2
    const volTensorField gradUT(T(gradU));

    const volScalarField nuEff(turbulence_->nuEff());

    tmp<volTensorField> tnuDevGradUT
    (
        new volTensorField
        (
            "nuEff*dev2(T(grad(U)))",
            nuEff*dev2(gradUT)
        )
    );

    setWallViscousStressTranspose(tmpRef(tnuDevGradUT), nuEff);

    return tnuDevGradUT;
}


void newtonIcoFluid::updateViscousCache() const
{
    const fvMesh& mesh = this->mesh();
    const volVectorField& U = this->U();

    // The cache is valid if nothing the cached fields depend on changed: the
    // velocity (internal and boundary values, as the coupler maps the solid
    // velocity onto the interface without going through unpackSolution), the
    // mesh points, the time index and the time step (the time derivative).
    // The effective viscosity is not checked; invalidateViscousCache is
    // called when it is corrected
    label valid =
        viscousCacheValid_
     && cachedNuDevGradUTPtr_.valid()
     && cachedTimeIndex_ == mesh.time().timeIndex()
     && cachedDeltaT_ == mesh.time().deltaTValue()
     && fitGeometryCurrent()
     && sameValues(cachedUInternal_, Foam::primitiveField(U))
     && cachedUBoundary_.size() == U.boundaryField().size();

    if (valid)
    {
        forAll(U.boundaryField(), patchI)
        {
            if
            (
                !sameValues(cachedUBoundary_[patchI], U.boundaryField()[patchI])
            )
            {
                valid = 0;
                break;
            }
        }
    }

    // All processors must take the same decision: the evaluation below
    // exchanges values across processor boundaries, and the interface
    // velocity changes only on the processors that hold the interface
    reduce(valid, minOp<label>());

    // For the first use after unpackSolution, the cached fields must also be
    // those an evaluation would give now, so the inputs that the key does
    // not hold are compared too. The gradient schemes set the boundary normal
    // gradient from the snGrad of the velocity conditions, which a condition
    // may evaluate with the registered gradU() (a non-orthogonal or
    // continuity correction) that the last evaluation replaced, and a scheme
    // may interpolate with the flux, which the residual sets after the
    // evaluation. Later uses for the same state share the fields of that
    // evaluation. Checked on all processors together, after the decision
    // above, in case a condition communicates in its snGrad
    if (valid && viscousCacheUnpacked_)
    {
        valid = unkeyedInputsCurrent();
        reduce(valid, minOp<label>());
    }

    viscousCacheUnpacked_ = false;

    if (valid)
    {
        return;
    }

    // The velocity gradient goes into the registered gradU() of the fluid
    // model first: boundary conditions may look up grad(U) when the fields
    // below are evaluated (the non-orthogonal correction of the wall snGrad
    // that the viscous Laplacian uses), and must see the gradient of the
    // current velocity, not of the previous iterate. The gradient cache of
    // the mesh, if enabled, updates the registered field in place and
    // returns it; it is then not assigned to itself
    volTensorField& gradU = const_cast<newtonIcoFluid&>(*this).gradU();
    {
        // The inputs outside the key: the flux, and the boundary snGrad the
        // gradient scheme takes, with the gradU() of before this evaluation
        const surfaceScalarField& phi = this->phi();
        cachedPhiInternal_ = Foam::primitiveField(phi);
        cachedPhiBoundary_.setSize(phi.boundaryField().size());
        forAll(phi.boundaryField(), patchI)
        {
            cachedPhiBoundary_[patchI] = phi.boundaryField()[patchI];
        }

        cachedUSnGrad_.setSize(U.boundaryField().size());
        forAll(U.boundaryField(), patchI)
        {
            if (U.boundaryField()[patchI].coupled())
            {
                cachedUSnGrad_[patchI].clear();
            }
            else
            {
                cachedUSnGrad_[patchI] = U.boundaryField()[patchI].snGrad();
            }
        }

        const tmp<volTensorField> tgradU(fvc::grad(U));

        if (&tgradU() != &gradU)
        {
            gradU = tgradU();
        }

        // On non-coupled boundaries the normal derivative is the boundary
        // snGrad, as the OpenFOAM gradient schemes set it; leastSquaresS4f
        // leaves the value of the adjacent cell there
        if (gradSchemeType(mesh, U.name()) == "leastSquaresS4f")
        {
            fv::gaussGrad<vector>::correctBoundaryConditions(U, gradU);
        }
    }

    // Evaluated as in the momentum residual: the same schemes and the same
    // effective viscosity, with the wall values of the transpose stress from
    // the wall velocity
    cachedNuDevGradUTPtr_.reset
    (
        new volTensorField
        (
            "newtonIcoFluid:nuDevGradUT",
            viscousStressTranspose(gradU)
        )
    );

    cachedDivNuDevGradUTPtr_.reset
    (
        new volVectorField
        (
            "newtonIcoFluid:divNuDevGradUT",
            fvc::div(cachedNuDevGradUTPtr_(), "div((nuEff*dev2(T(grad(U)))))")
        )
    );

    cachedLaplacianUPtr_.reset
    (
        new volVectorField
        (
            "newtonIcoFluid:laplacianU",
            fvc::laplacian(turbulence_->nuEff(), U)
        )
    );

    cachedDdtUPtr_.reset
    (
        new volVectorField("newtonIcoFluid:ddtU", fvc::ddt(U))
    );

    // The state the fields were evaluated for
    cachedUInternal_ = Foam::primitiveField(U);
    cachedUBoundary_.setSize(U.boundaryField().size());
    forAll(U.boundaryField(), patchI)
    {
        cachedUBoundary_[patchI] = U.boundaryField()[patchI];
    }
    cachedTimeIndex_ = mesh.time().timeIndex();
    cachedDeltaT_ = mesh.time().deltaTValue();
    viscousCacheValid_ = true;
}


const volTensorField& newtonIcoFluid::cachedViscousStressTranspose() const
{
    updateViscousCache();

    return cachedNuDevGradUTPtr_();
}


const volVectorField& newtonIcoFluid::cachedDivViscousStressTranspose() const
{
    updateViscousCache();

    return cachedDivNuDevGradUTPtr_();
}


const volVectorField& newtonIcoFluid::cachedLaplacianU() const
{
    updateViscousCache();

    return cachedLaplacianUPtr_();
}


const volVectorField& newtonIcoFluid::cachedDdtU() const
{
    updateViscousCache();

    return cachedDdtUPtr_();
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

newtonIcoFluid::newtonIcoFluid
(
    Time& runTime,
    const word& region
)
:
    fluidModel(typeName, runTime, region),
    foamPetscSnesHelper
    (
        "Up",
        fileName
        (
            fluidProperties().lookupOrDefault<fileName>
            (
                "optionsFile", "petscOptions"
            )
        ),
        mesh(),
        solutionLocation::CELLS,
        fluidProperties().lookupOrDefault<Switch>("stopOnPetscError", true),
        true
    ),
    Uf_(),
    rAUfPtr_(),
    rhieChowWPtr_(),
    rhieChowW0Ptr_(),
    rhieChowW00Ptr_(),
    rhieChowShiftTimeIndex_(-1),
    pRefCell_(-1),
    pRefValue_(0.0),
    laminarTransport_(U(), phi()),
    turbulence_
    (
#ifdef OPENFOAM_ORG
        incompressible::momentumTransportModel::New
#else
        incompressible::turbulenceModel::New
#endif
        (
            U(), phi(), laminarTransport_
        )
    ),
    rho_(laminarTransport_.lookup("rho")),
    momentumStabilisationPtr_(),
    pressureStabilisationPtr_(),
    pressureScaleFactor_
    (
        fluidProperties().lookupOrDefault<scalar>("pressureScaleFactor", 1.0)
    ),
    momentumBalanceWallPressure_
    (
        fluidProperties().lookupOrDefault<Switch>
        (
            "momentumBalanceWallPressure", false
        )
    ),
    scaleMixedPetScFields_
    (
        fluidProperties().lookupOrDefault<Switch>
        (
            "scaleMixedPetScFields", false
        )
    ),
    pressureUnknownScaleType_
    (
        fluidProperties().lookupOrDefault<word>
        (
            "pressureUnknownScale", "none"
        )
    ),
    pressureUnknownScale_(1.0),
    pressureEqnScale_(pressureScaleFactor_),
    blockSize_(fluidModel::twoD() ? 3 : 4),
    convection_(fluidProperties().lookupOrDefault<Switch>("convection", true)),
    highOrderResidual_(false),
    tsLogPtr_(),
    wallFits_(),
    wallGlobalPatches_(),
    wedgeT_(),
    fitPoints_(),
    cachedNuDevGradUTPtr_(),
    cachedDivNuDevGradUTPtr_(),
    cachedLaplacianUPtr_(),
    cachedDdtUPtr_(),
    cachedUInternal_(),
    cachedUBoundary_(),
    cachedTimeIndex_(-1),
    cachedDeltaT_(0),
    cachedUSnGrad_(),
    cachedPhiInternal_(),
    cachedPhiBoundary_(),
    viscousCacheValid_(false),
    viscousCacheUnpacked_(false),
    viscousCacheGradUReplaced_(false)
{
    // The transpose part of the viscous stress is always included; the
    // former switch is ignored
    if (fluidProperties().found("viscousStressTranspose"))
    {
        WarningInFunction
            << "viscousStressTranspose is no longer an option and is "
            << "ignored: the transpose part of the viscous stress is always "
            << "included in the momentum residual, the wall pressure "
            << "gradient and the interface traction" << endl;
    }

    // The convecting flux is always that of the current velocity; the former
    // flux options are ignored
    if
    (
        fluidProperties().found("forceImplicitFlux")
     || fluidProperties().found("fluidFluxExtrapolationAlgorithm1")
    )
    {
        WarningInFunction
            << "forceImplicitFlux and fluidFluxExtrapolationAlgorithm1 are no "
            << "longer used and are ignored: the convecting flux of the "
            << "residual and the Jacobian is always the flux of the current "
            << "velocity" << endl;
    }

    setRefCell(p(), fluidProperties(), pRefCell_, pRefValue_);
    //mesh().setFluxRequired(p().name());

    dictionary defaultMomentumStabSubDict;
    defaultMomentumStabSubDict.add("type", "diffStencilLaplacian");
    defaultMomentumStabSubDict.add("scaleFactor", 0.0);

    dictionary defaultPressureStabSubDict;
    defaultPressureStabSubDict.add("type", "RhieChow");
    defaultPressureStabSubDict.add("scaleFactor", 1.0);

    if (!fluidProperties().found("stabilisation"))
    {
        dictionary stabDict;
        stabDict.add("momentum", defaultMomentumStabSubDict);
        stabDict.add("pressure", defaultPressureStabSubDict);
        fluidProperties().add("stabilisation", stabDict);
    }

    dictionary& stabDict = fluidProperties().subDict("stabilisation");

    if
    (
        (stabDict.found("type") || stabDict.found("scaleFactor"))
     && !stabDict.found("pressure")
    )
    {
        Info<< "Using legacy fluid stabilisation format as pressure "
            << "stabilisation" << endl;

        dictionary legacyPressureStabSubDict;

        if (stabDict.found("type"))
        {
            legacyPressureStabSubDict.add
            (
                "type",
                word(stabDict.lookup("type"))
            );
        }
        else
        {
            legacyPressureStabSubDict.add("type", word("RhieChow"));
        }

        if (stabDict.found("scaleFactor"))
        {
            legacyPressureStabSubDict.add
            (
                "scaleFactor",
                readScalar(stabDict.lookup("scaleFactor"))
            );
        }
        else
        {
            legacyPressureStabSubDict.add("scaleFactor", 1.0);
        }

        if (stabDict.found("omega"))
        {
            legacyPressureStabSubDict.add
            (
                "omega",
                dimensionedScalar(stabDict.lookup("omega"))
            );
        }

        if (stabDict.found("innerScaleFactor"))
        {
            legacyPressureStabSubDict.add
            (
                "innerScaleFactor",
                dimensionedScalar(stabDict.lookup("innerScaleFactor"))
            );
        }

        if (stabDict.found("outerScaleFactor"))
        {
            legacyPressureStabSubDict.add
            (
                "outerScaleFactor",
                dimensionedScalar(stabDict.lookup("outerScaleFactor"))
            );
        }

        stabDict.add("pressure", legacyPressureStabSubDict);
    }

    if (!stabDict.found("momentum"))
    {
        stabDict.add("momentum", defaultMomentumStabSubDict);
    }

    if (!stabDict.found("pressure"))
    {
        stabDict.add("pressure", defaultPressureStabSubDict);
    }

    momentumStabilisationPtr_ =
        stabilisationModel::New
        (
            mesh(),
            stabDict.subDict("momentum"),
            dimVelocity/dimLength
        );

    pressureStabilisationPtr_ =
        stabilisationModel::New
        (
            mesh(),
            stabDict.subDict("pressure"),
            p().dimensions()/dimLength
        );

    if (fluidProperties().found("highOrderCoeffs"))
    {
        highOrderResidual_ =
            fluidProperties().subDict("highOrderCoeffs").lookupOrDefault<Switch>
            (
                "highOrderResidual", false
            );
    }

    if (!convection_)
    {
        Info<< "    The convection term is not included: solving the "
            << "unsteady Stokes equations" << endl;
    }

    if (highOrderResidual_)
    {
        if (Pstream::parRun())
        {
            FatalErrorInFunction
                << "The high-order residual is only implemented in serial"
                << exit(FatalError);
        }

        if (!pressureStabilisation().supportsHighOrderResidual())
        {
            FatalErrorInFunction
                << "The high-order residual needs a pressure stabilisation "
                << "that supports it, e.g. alpha, but "
                << pressureStabilisation().type() << " was selected"
                << exit(FatalError);
        }

        // The momentum residual is the high-order one only
        if
        (
            momentumStabilisation().scaleFactor() != 0
         || fluidProperties().lookupOrDefault<Switch>
            (
                "addDivPhiUDamping", false
            )
        )
        {
            FatalErrorInFunction
                << "The high-order residual does not include the momentum "
                << "stabilisation or addDivPhiUDamping: set the momentum "
                << "stabilisation scaleFactor to 0 and addDivPhiUDamping to no"
                << exit(FatalError);
        }

        leastSquaresScheme::checkMeshSupported(mesh());

        // Construct the schemes now, so that their settings are checked
        // before the first time step
        const leastSquaresScheme& ULs = velocityLeastSquares();
        const leastSquaresScheme& pLs = pressureLeastSquares();

        // The boundary fluxes take the pressure quadrature values at the
        // velocity quadrature points
        if (ULs.quadrature().faceOrder() != pLs.quadrature().faceOrder())
        {
            FatalErrorInFunction
                << "The velocity and pressure schemes must use the same face "
                << "quadrature, i.e. the same polynomialOrder, but have "
                << "polynomialOrder " << ULs.polynomialOrder() << " and "
                << pLs.polynomialOrder() << exit(FatalError);
        }

        // Where the velocity is not fixed, the boundary fluxes take the
        // velocity and its gradient from the owner reconstruction, so the
        // condition, e.g. a zero gradient or the normal constraint of a
        // symmetry, wedge or slip condition, would not be applied
        forAll(U().boundaryField(), patchI)
        {
            const fvPatchVectorField& pU = U().boundaryField()[patchI];

            if (!pU.fixesValue() && !isA<emptyFvPatchVectorField>(pU))
            {
                FatalErrorInFunction
                    << "The high-order residual needs a velocity condition "
                    << "that fixes the value, but patch " << pU.patch().name()
                    << " has " << pU.type() << exit(FatalError);
            }
        }

        Info<< "    Using the high-order residual" << endl;

        // The convective flux follows the div(phi,U) scheme, of which only
        // Gauss linear, the central flux, is implemented
        if (convection_)
        {
            const ITstream& divPhiU =
#ifdef OPENFOAM_NOT_EXTEND
                mesh().divScheme("div(phi,U)");
#else
                mesh().schemesDict().divScheme("div(phi,U)");
#endif

            if
            (
                divPhiU.size() != 2
             || !divPhiU[0].isWord()
             || divPhiU[0].wordToken() != "Gauss"
             || !divPhiU[1].isWord()
             || divPhiU[1].wordToken() != "linear"
            )
            {
                OStringStream scheme;
                forAll(divPhiU, tokenI)
                {
                    if (tokenI)
                    {
                        scheme<< ' ';
                    }
                    scheme<< divPhiU[tokenI];
                }

                FatalErrorInFunction
                    << "The high-order residual supports only the Gauss "
                    << "linear scheme for div(phi,U), but fvSchemes gives "
                    << scheme.str() << exit(FatalError);
            }

            Info<< "    The high-order convective flux is div(phi,U) Gauss "
                << "linear" << endl;
        }
    }

#ifdef OPENFOAM_NOT_EXTEND
    turbulence_->validate();
#endif

    U().oldTime().oldTime();

    // Read (on a restart) or create the Rhie-Chow history at the start time
    if (rhieChowTimeHistory())
    {
        Info<< "Rhie-Chow pressure stabilisation with the time history of "
            << "its face-flux correction (RhieChowTimeHistory)" << endl;
        makeRhieChowHistory();
    }

    // Store the old-time pressure from the start, so that a retry of the
    // first time-step restores it (restoreOldTimeState); created lazily, it
    // would be a copy of the failed iterate
    p().oldTime();

    // fixedGradientCorrected walls add k & grad(p) of the wall cell to the
    // boundary value, the pressure at the face centre, and grad(p) is set
    // from the current pressure before that value is evaluated
    // (updatePressureGradientBoundary). This needs a gradient scheme that
    // does not read this boundary value: leastSquaresS4f, which uses the
    // values of fixed-value patches only. Another scheme (e.g. leastSquares,
    // which reads it at the projected point C + (n & d) n on OpenFOAM.com)
    // makes the wall-cell momentum inconsistent and the residual depend on
    // the previous iterate
    forAll(mesh().boundary(), patchI)
    {
        if
        (
            momentumBalanceWallPressure_
         && p().boundaryField()[patchI].type() == "fixedGradientCorrected"
         && isA<fixedValueFvPatchVectorField>(U().boundaryField()[patchI])
        )
        {
            const word gradpName("grad(" + p().name() + ')');
            const word gradpScheme(gradSchemeType(mesh(), p().name()));

            if (gradpScheme != "leastSquaresS4f")
            {
                FatalErrorInFunction
                    << "Patch " << mesh().boundary()[patchI].name()
                    << ": a fixedGradientCorrected pressure on a wall with "
                    << "fixed velocity needs leastSquaresS4f for "
                    << gradpName << ", not " << gradpScheme << nl
                    << "Set it per field in gradSchemes: " << gradpName
                    << " leastSquaresS4f;" << abort(FatalError);
            }
        }
    }

#ifndef OPENFOAM_COM
    // The momentum-balance wall pressure has been verified on OpenFOAM.com only
    if (momentumBalanceWallPressure_)
    {
        FatalErrorInFunction
            << "momentumBalanceWallPressure is only supported on OpenFOAM.com,"
            << " where it has been verified" << exit(FatalError);
    }
#endif

    // With momentumBalanceWallPressure, a plain fixedGradient pressure on a
    // wall with a fixedValue velocity is not a prescribed gradient: it is set
    // from the wall-normal momentum equation (updatePressureGradientBoundary)
    forAll(mesh().boundary(), patchI)
    {
        if
        (
            momentumBalanceWallPressure_
         && isA<wallFvPatch>(mesh().boundary()[patchI])
         && (
                p().boundaryField()[patchI].type()
             == fixedGradientFvPatchScalarField::typeName
             || p().boundaryField()[patchI].type()
             == "fixedGradientCorrected"
            )
         && isA<fixedValueFvPatchVectorField>(U().boundaryField()[patchI])
        )
        {
            Info<< "Patch " << mesh().boundary()[patchI].name()
                << ": the fixedGradient pressure gradient is set from the "
                << "wall-normal momentum equation at the wall faces, "
                << "dp/dn = n.(div(nuEff*(grad(U) + T(grad(U)))) - ddt(U)); "
                << "use uniformFixedGradient for a prescribed gradient"
                << endl;
        }
    }

    // if (mesh().dynamic())
    // {
    //     Info<< "Constructing face velocity Uf\n" << endl;

        // Uf_.reset
        // (
        //     new surfaceVectorField
        //     (
        //         IOobject
        //         (
        //             "Uf",
        //             runTime.timeName(),
        //             mesh(),
        //             IOobject::READ_IF_PRESENT,
        //             IOobject::AUTO_WRITE
        //         ),
        //         fvc::interpolate(U())
        //     )
        // );

        // Uf_().oldTime();

        // if
        // (
        //     word(mesh().ddtScheme("ddt(" + U().name() +')'))
        //  == fv::backwardDdtScheme<vector>::typeName
        // )
        // {
        //     Uf_().oldTime().oldTime();
        // }
    // }

    // Stop if a model or condition is given that the residual does not contain
    checkFluxConditions(U(), p());
    checkViscousStress(turbulence_(), this->mesh());
#ifdef OPENFOAM_COM
    checkFvOptions(options(), U().name());
#endif

    const fvMesh& mesh = this->mesh();
    const surfaceScalarField& phi = this->phi();
    #include "CourantNo.H"

    if (mag(pressureScaleFactor_ - 1.0) > SMALL)
    {
        Info<< "pressureScaleFactor = " << pressureScaleFactor_ << endl;
    }

    // Resolve the PETSc pressure unknown scale.
    // Default ("none") leaves pressureUnknownScale_ = 1, which is a
    // no-op everywhere pack/unpackSolution is used
    pressureUnknownScale_ = 1.0;
    if (scaleMixedPetScFields_)
    {
        if (pressureUnknownScaleType_ == "none")
        {
            pressureUnknownScale_ = 1.0;
        }
        else if
        (
            pressureUnknownScaleType_ == "user"
         || pressureUnknownScaleType_ == "scalar"
        )
        {
            pressureUnknownScale_ =
                readScalar
                (
                    fluidProperties().lookup("pressureUnknownScaleValue")
                );
        }
        else if (pressureUnknownScaleType_ == "dynamicHead")
        {
            // 0.5*max(|U|)^2 evaluated over the initial U field. This is
            // the natural magnitude of kinematic pressure (p/rho) in
            // regions of significant pressure gradient for an
            // incompressible flow. It is fixed at construction so that
            // MFFD perturbations within a Newton solve see a stable
            // scale
            scalar Umax2 = 0;
            forAll(U(), cellI)
            {
                Umax2 = max(Umax2, magSqr(U()[cellI]));
            }
            reduce(Umax2, maxOp<scalar>());

            if (Umax2 <= VSMALL)
            {
                WarningInFunction
                    << "pressureUnknownScale = dynamicHead requested but "
                    << "the initial U field is zero everywhere. Falling "
                    << "back to pressureUnknownScale_ = 1. Set "
                    << "pressureUnknownScale to 'user' with an explicit "
                    << "pressureUnknownScaleValue if the case starts "
                    << "from rest."
                    << endl;
                pressureUnknownScale_ = 1.0;
            }
            else
            {
                pressureUnknownScale_ = 0.5*Umax2;
            }
        }
        else
        {
            FatalErrorInFunction
                << "Unknown pressureUnknownScale "
                << pressureUnknownScaleType_ << nl
                << "Valid options are user, scalar, dynamicHead, none"
                << abort(FatalError);
        }

        if (pressureUnknownScale_ <= VSMALL)
        {
            FatalErrorInFunction
                << "pressureUnknownScale must be positive, found "
                << pressureUnknownScale_ << abort(FatalError);
        }
    }

    if (mag(pressureUnknownScale_ - 1.0) > SMALL)
    {
        Info<< "PETSc pressure unknown scale = " << pressureUnknownScale_
            << " (scaleMixedPetScFields = " << scaleMixedPetScFields_
            << ", pressureUnknownScale = " << pressureUnknownScaleType_
            << ")" << endl;
    }
}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

const leastSquaresScheme& newtonIcoFluid::velocityLeastSquares() const
{
    return leastSquaresReconstruction::New(mesh()).scheme
    (
        "velocity",
        fixedValuePatchMask(U()),
        highOrderCoeffs("velocity")
    );
}


const leastSquaresScheme& newtonIcoFluid::pressureLeastSquares() const
{
    return leastSquaresReconstruction::New(mesh()).scheme
    (
        "pressure",
        fixedValuePatchMask(p()),
        highOrderCoeffs("pressure")
    );
}


tmp<vectorField> newtonIcoFluid::patchViscousForce(const label patchID) const
{
    tmp<vectorField> tvF
    (
        new vectorField(mesh().boundary()[patchID].size(), vector::zero)
    );

    // The viscous force is the boundary flux of the momentum residual's
    // viscous terms, so that the force on the solid is the momentum the
    // fluid loses: nuEff*snGrad(U) from laplacian(nuEff, U), plus
    // n & nuEff*dev2(T(grad(U))) from the explicit transpose term. Together
    // these are n & (-devReff), as in pimpleFluid. The transpose part,
    // nuEff*grad(U & n) at the wall, vanishes on a stationary no-slip wall
    // but not on a deforming one, where it is part of the physical traction.
    // The transpose stress of the current velocity: the cache re-evaluates
    // it if the velocity changed since the last residual, and sets the
    // registered gradU(), which the snGrad of a boundary condition with a
    // non-orthogonal correction looks up, so it is taken first
    const volTensorField& nuDevGradUT = cachedViscousStressTranspose();

    const scalarField nuEff(turbulence_->nuEff()().boundaryField()[patchID]);
    const vectorField snGradU(U().boundaryField()[patchID].snGrad());

    tmpRef(tvF) = rho_.value()*nuEff*snGradU;

    // Named operands: see pimpleFluid::patchViscousForce
    const vectorField nf(mesh().boundary()[patchID].nf());
    const tensorField& nuDevGradUTb = nuDevGradUT.boundaryField()[patchID];
    const vectorField transposeForce(nf & nuDevGradUTb);

    tmpRef(tvF) += rho_.value()*transposeForce;

    return tvF;
}


tmp<scalarField> newtonIcoFluid::patchPressureForce(const label patchID) const
{
    tmp<scalarField> tpF
    (
        new scalarField(mesh().boundary()[patchID].size(), 0)
    );

    tmpRef(tpF) = rho_.value()*p().boundaryField()[patchID];

    return tpF;
}


tmp<vectorField> newtonIcoFluid::patchViscousForce
(
    const label patchID, const solidModel& motion
) const
{
    tmp<vectorField> tvF
    (
        new vectorField(mesh().boundary()[patchID].size(), vector::zero)
    );

    const tensorField Fm(I + motion.gradD().T());
    const scalarField Jm(det(Fm));
    const tensorField invFm(inv(Fm));
    const scalarField nuEff(turbulence_->nuEff()().boundaryField()[patchID]);
    const vectorField& Sf = mesh().boundary()[patchID].Sf();
    const vectorField deformedSf(Jm*invFm.T() & Sf);
    const vectorField deformedNf(deformedSf/mag(deformedSf));
    const tensorField& gradU = this->gradU().boundaryField()[patchID];

    // Named intermediates: a reused tmp would alias an input of the inner
    // products (see pimpleFluid::patchViscousForce)
    const tensorField nuInvFmT(nuEff*invFm.T());
    const tensorField stress(nuInvFmT & gradU);
    const vectorField rhoNf(rho_.value()*deformedNf);
    tmpRef(tvF) = rhoNf & stress;

    // Deformed mesh
    // tmpRef(tvF) = rho_.value()
    //    *(
    //         mesh().boundary()[patchID].nf()
    //       & (-turbulence_->devReff()().boundaryField()[patchID])
    //     );

    return tvF;
}


void newtonIcoFluid::setDeltaT(Time& runTime)
{
#ifdef USE_PETSC
    if
    (
        runTime.controlDict().lookupOrDefault("adjustTimeStep", false)
     && foamPetscSnesHelper::snesHasRun()
    )
    {
        const scalar maxDeltaT =
            readScalar(runTime.controlDict().lookup("maxDeltaT"));
        const scalar minDeltaT =
            readScalar(runTime.controlDict().lookup("minDeltaT"));

        const int minTargetNIter =
            runTime.controlDict().lookupOrDefault<int>("minTargetNIter", 3);
        const int maxTargetNIter =
            runTime.controlDict().lookupOrDefault<int>("maxTargetNIter", 6);

        const Switch enableTimeStepLog =
            runTime.controlDict().lookupOrDefault
            (
                "logTimeStepAdjustments",
                true
            );

        PetscInt numIter;
        SNESGetIterationNumber(foamPetscSnesHelper::snes(), &numIter);

        SNESConvergedReason reason;
        SNESGetConvergedReason(foamPetscSnesHelper::snes(), &reason);

        const scalar currentDeltaT = runTime.deltaTValue();
        scalar newDeltaT = currentDeltaT;

        // With tolerateSnesNonConvergence, a solve that stopped at the
        // iteration limit or in the line search was accepted (see evolve),
        // so its time step is adjusted from the iteration count, as for a
        // converged solve, rather than cut as for a failed one
        const bool tolerated =
            fluidProperties().lookupOrDefault<Switch>
            (
                "tolerateSnesNonConvergence", false
            )
         && (
                reason == SNES_DIVERGED_MAX_IT
             || reason == SNES_DIVERGED_LINE_SEARCH
            );

        if (reason < 0 && !tolerated)
        {
            // SNES failed to converge
            newDeltaT = max(0.25*currentDeltaT, minDeltaT);
            Info<< nl << "SNES failed to converge: "
                << "reducing timestep to " << newDeltaT << endl;
        }
        else
        {
            // Guard against zero
            if (numIter <= 0)
            {
                numIter = 1;
            }

            scalar factor = 1.0;

            if (numIter > maxTargetNIter)
            {
                factor = max(0.5, 0.9*scalar(maxTargetNIter)/numIter);
            }
            else if (numIter < minTargetNIter)
            {
                factor = min(1.5, 1.1*scalar(maxTargetNIter)/numIter);
            }

            newDeltaT = min(max(factor*currentDeltaT, minDeltaT), maxDeltaT);
        }

        Info<< "Nonlinear iterations = " << numIter << nl
            << "Old time step        = " << currentDeltaT << nl
            << "New time step        = " << newDeltaT << nl << endl;

        runTime.setDeltaT(newDeltaT);

        if (enableTimeStepLog && Pstream::master())
        {
            if (tsLogPtr_.empty())
            {
                const fileName timeStepLogFile =
                    runTime.controlDict().lookupOrDefault<fileName>
                    (
                        "timeStepLogFile", "timeStepLog.dat"
                    );

                tsLogPtr_.set(new OFstream(timeStepLogFile));

                tsLogPtr_()
                    << "Time currentDeltaT newDeltaT numIter reason" << endl;
            }

            tsLogPtr_()
                << runTime.timeName() << " "
                << currentDeltaT << " "
                << newDeltaT << " "
                << numIter << " "
                << reason << endl;
        }
    }
#else
    if (runTime.controlDict().lookupOrDefault("adjustTimeStep", false))
    {
        static bool warned = false;

        if (!warned)
        {
            WarningInFunction
                << "Ignoring adjustTimeStep because PETSc support is not "
                << "enabled" << endl;

            warned = true;
        }
    }
#endif
}


bool newtonIcoFluid::evolve()
{
#ifdef USE_PETSC
    Info<< "Evolving fluid model: " << this->type() << endl;

    // Take references
    // const Time& runTime = fluidModel::runTime();
    Time& time = physicsModel::runTime();
    dynamicFvMesh& mesh = this->mesh();
    volVectorField& U = this->U();
    surfaceScalarField& phi = this->phi();
    // autoPtr<surfaceVectorField>& Uf = Uf_;
    //scalar& cumulativeContErr = cumulativeContErr_;
    //const bool correctPhi = correctPhi_;
    //const bool checkMeshCourantNo = checkMeshCourantNo_;
    //const bool moveMeshOuterCorrectors = moveMeshOuterCorrectors_;

    // Solution predictor
    const Switch predictor
    (
        fluidProperties().lookupOrDefault<Switch>("predictor", false)
    );

    const Switch adjustTimeStep
    (
        time.controlDict().lookupOrDefault("adjustTimeStep", false)
    );

    const label maxTimeStepRetries
    (
        fluidProperties().lookupOrDefault<label>("maxTimeStepRetries", 10)
    );

    // When enabled, SNES outcomes that hit the iteration cap or the line
    // search limit are accepted as usable iterates and time is advanced.
    // Intended for Picard-style runs that do a small fixed number of
    // sweeps per step. Genuine numerical failures (NaN, function domain,
    // KSP divergence, dtol) are still treated as failures.
    const Switch tolerateSnesNonConvergence
    (
        fluidProperties().lookupOrDefault<Switch>
        (
            "tolerateSnesNonConvergence", false
        )
    );

    label timeStepRetry = 0;

    // Is the fluid coupled to a solid by a fluid-solid interface (two-way or
    // one-way, whichever way it moves the fluid mesh)? A retry rolls back
    // and changes the time step of the shared Time, which the solid model
    // and the coupling are not told about, so it is only done for a
    // standalone fluid
    const bool fsiCoupled = fluidModel::fsiCoupled();

    while (true)
    {
        // Update U boundary conditions
        U.correctBoundaryConditions();

        // Pressure conditions with their own time integration, e.g.
        // windkesselPressure, store the old-time pressure and flow rate when
        // they are first evaluated in a time-step: evaluate them with the
        // accepted solution, before the predictor and the mesh motion
        this->p().correctBoundaryConditions();

        {
            const Time& runTime = mesh.time();
            #include "CourantNo.H"
        }

        const scalar failedTimeValue = time.value();
        const scalar failedDeltaT = time.deltaTValue();
        const label oldTimeIndex = time.timeIndex() - 1;
        const scalar oldTimeValue = failedTimeValue - failedDeltaT;
        const pointField oldPoints(mesh.points());
        const TimeState retryTimeState =
            retryTimeStateBuilder::rollbackState(time);

        if (predictor && time.timeIndex() > 1) // && newTimeStep())
        {
            Info<< "Applying a linear predictor to velocity" << endl;
            U = 2.0*U.oldTime() - U.oldTime().oldTime();
            Info<< "Applying a linear predictor to velocity: done" << endl;
        }

        // Seed the PETSc Vec from the current U and p fields on every
        // timestep, including the first one. Otherwise the very first
        // formResidual reads an unset (zero) PETSc Vec, overwrites the
        // user-supplied initial U and p, and SNES starts from an
        // internal-vs-boundary-inconsistent state. This is especially
        // damaging when a fixedValue pressure boundary differs from
        // zero, because grad(p) then sees a huge boundary step that
        // produces a spurious momentum residual on the first iteration
        packSolution(foamPetscSnesHelper::solution());

        // Update the mesh, unless the FSI interface already moved it.
        if (fluidModel::fsiMeshUpdate())
        {
            fluidModel::fsiMeshUpdateChanged();
        }
        else
        {
#ifdef OPENFOAM_COM
            mesh.controlledUpdate();
#else
            mesh.update();
#endif
        }

        const bool meshMoved = mesh.changing();

        // Update the flux
        phi = fvc::interpolate(U) & mesh.Sf();

        // If the mesh moved, update the flux and make it relative to the mesh
        // motion
        if (meshMoved)
        {
            // Stop if the backward meshPhi would be inconsistent
            fluidModel::checkBackwardMeshPhi();

            // Make the flux relative to the mesh motion
            fvc::makeRelative(phi, U);
        }

        // Keep the pre-solve state so a failed SNES solve can be retried.
        foamPetscSnesHelper::storeSolutionBackup();

        // Solve the nonlinear system and check the convergence
        Info<< "Solving the fluid for U and p" << endl;
        const int solveStatus = foamPetscSnesHelper::solve(true);

        // Without time-step adaptation, `stopOnPetscError false` keeps its
        // meaning: the iterate is accepted and time advances
        const bool acceptable =
            (solveStatus >= 0)
         || (!adjustTimeStep && !foamPetscSnesHelper::stopOnPetscError())
         || (
                tolerateSnesNonConvergence
             && (
                    solveStatus == SNES_DIVERGED_MAX_IT
                 || solveStatus == SNES_DIVERGED_LINE_SEARCH
                )
            );

        if (acceptable)
        {
            break;
        }

        VecCopy
        (
            foamPetscSnesHelper::solutionBackup(),
            foamPetscSnesHelper::solution()
        );

        restoreOldTimeState(oldPoints, meshMoved);

        static_cast<TimeState&>(time) = retryTimeState;
        time.setTime(oldTimeValue, oldTimeIndex);

        if (!adjustTimeStep)
        {
            FatalErrorInFunction
                << "PETSc SNES failed to converge and the previous time-step "
                << "state has been restored, but `adjustTimeStep` is "
                << "disabled."
                << nl << "Enable `adjustTimeStep` to retry the failed time "
                << "step with a reduced deltaT."
                << abort(FatalError);
        }

        if (fsiCoupled)
        {
            FatalErrorInFunction
                << "PETSc SNES failed to converge. A retry with a smaller "
                << "time step is only available for a standalone fluid, not "
                << "within a fluid-solid coupling"
                << abort(FatalError);
        }

        ++timeStepRetry;

        if (timeStepRetry > maxTimeStepRetries)
        {
            FatalErrorInFunction
                << "Exceeded the maximum number of failed PETSc retries ("
                << maxTimeStepRetries << ") at time " << failedTimeValue
                << " with deltaT = " << failedDeltaT << nl
                << "Set a larger `maxTimeStepRetries` if you would like more "
                << "recovery attempts."
                << abort(FatalError);
        }

        setDeltaT(time);

        if (time.deltaTValue() >= failedDeltaT*(1.0 - SMALL))
        {
            FatalErrorInFunction
                << "PETSc SNES failed to converge at the minimum allowed time "
                << "step. The old-time state has been restored, but deltaT "
                << "could not be reduced below " << failedDeltaT
                << " for a retry."
                << abort(FatalError);
        }

        foamPetscSnesHelper::resetSnesSolverState();

        ++time;

        Info<< "Retrying the failed PETSc time step with deltaT = "
            << time.deltaTValue() << " at Time = "
            << time.timeName() << nl << endl;
    }

    // Retrieve the solution: map the PETSc Vec back into the U field
    // and the p field. Pressure unknown scaling (pHat -> p) and the
    // boundary-condition corrections are applied by unpackSolution
    unpackSolution(foamPetscSnesHelper::solution());

    // The momentum-balance wall pressure gradient of the accepted solution
    // (the last residual evaluation may have been a trial state); a no-op
    // unless momentumBalanceWallPressure is on
    updatePressureGradientBoundaries();

    // Store the converged Rhie-Chow correction of this time-step
    if (rhieChowTimeHistory())
    {
        storeRhieChowHistory();
    }

    // Correct Uf if the mesh is moving
    //fvc::correctUf(Uf, U, phi);

    // Update the flux
    //phi = mesh.Sf() & Uf();
    phi = mesh.Sf() & fvc::interpolate(U);

    if (mesh.changing())
    {
        // Enable: needed for inlet/outlet?
        // #include "correctPhi.esi.H"

        // Make the flux relative to the mesh motion
        fvc::makeRelative(phi, U);
    }


    // Correct transport and turbulence models once per call to evolve
    correctViscosity();

#else

    FatalErrorInFunction
        << "To use PETSc with solids4foam, set the PETSC_DIR to point to your "
        << "PETSC installation directory and re-build solids4foam"
        << exit(FatalError);

#endif

    return true;
}


bool newtonIcoFluid::rhieChowTimeHistory() const
{
    return
        fluidProperties().lookupOrDefault<Switch>
        (
            "RhieChowTimeHistory", false
        );
}


#ifdef USE_PETSC

tmp<surfaceScalarField> newtonIcoFluid::setResidualFlux()
{
    const fvMesh& mesh = this->mesh();
    const volVectorField& U = this->U();
    surfaceScalarField& phi = this->phi();

    phi = fvc::interpolate(U) & mesh.Sf();

    // Absolute flux
    tmp<surfaceScalarField> tphiAbs(new surfaceScalarField("phiAbs", phi));

    if (mesh.changing())
    {
        fvc::makeRelative(phi, U);

        forAll(U.boundaryField(), patchI)
        {
            if (mesh.boundaryMesh()[patchI].type() == "wall")
            {
                boundaryFieldRef(phi)[patchI] = 0.0;
            }
        }
    }

    return tphiAbs;
}


#endif


#if defined(USE_PETSC) && defined(OPENFOAM_COM)

void newtonIcoFluid::makeRhieChowHistory() const
{
    if (rhieChowWPtr_.valid())
    {
        return;
    }

    // The history is derived for the Rhie-Chow correction (and its
    // identical diffStencilLaplacian implementation)
    if
    (
        pressureStabilisation().type() != "RhieChow"
     && pressureStabilisation().type() != "diffStencilLaplacian"
    )
    {
        FatalErrorInFunction
            << "RhieChowTimeHistory needs the RhieChow (or "
            << "diffStencilLaplacian) pressure stabilisation, not "
            << pressureStabilisation().type() << exit(FatalError);
    }

    const fvMesh& mesh = this->mesh();
    const word names[3] = {"rhieChowW", "rhieChowW0", "rhieChowW00"};
    autoPtr<surfaceScalarField>* ptrs[3] =
        {&rhieChowWPtr_, &rhieChowW0Ptr_, &rhieChowW00Ptr_};

    label nRead = 0;
    for (label i = 0; i < 3; ++i)
    {
        IOobject io
        (
            names[i],
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        );

        if (io.typeHeaderOk<surfaceScalarField>(true))
        {
            ++nRead;
        }

        ptrs[i]->reset
        (
            new surfaceScalarField
            (
                io,
                mesh,
                dimensionedScalar("zero", dimVelocity, 0.0)
            )
        );

        // A face-normal velocity: oriented, as a flux
        (*ptrs[i])().setOriented(true);
    }

    // The time-step that continues from this time first shifts the history:
    // rhieChowW (this time) -> rhieChowW0 -> rhieChowW00
    rhieChowShiftTimeIndex_ = mesh.time().timeIndex();

    if (nRead > 0 && nRead < 3)
    {
        WarningInFunction
            << "Only " << nRead << " of the 3 Rhie-Chow history fields "
            << "rhieChowW, rhieChowW0 and rhieChowW00 were read at time "
            << mesh.time().timeName() << ": the missing ones are zero"
            << endl;
    }
    else if (nRead == 0 && mesh.time().timeIndex() > 0)
    {
        WarningInFunction
            << "No Rhie-Chow history fields at time "
            << mesh.time().timeName() << ": the history starts from zero, "
            << "so this run does not continue the earlier one exactly"
            << endl;
    }
}


void newtonIcoFluid::rhieChowTimeCoeffs
(
    scalar& coefft,
    scalar& coefft0,
    scalar& coefft00
) const
{
    const fvMesh& mesh = this->mesh();

    coefft = 1;
    coefft0 = 1;
    coefft00 = 0;

    ITstream& is = mesh.ddtScheme("ddt(" + U().name() + ")");
    is.rewind();
    token t(is);
    is.rewind();

    if (!t.isWord())
    {
        FatalErrorInFunction
            << "Cannot read the ddt scheme of " << U().name()
            << exit(FatalError);
    }

    const word scheme(t.wordToken());

    // BDF 1 has Euler's weights in every step, so it is accepted as Euler.
    // Higher BDF orders are not supported: the history would need q levels
    // of w (also written and read on restart), the order-q weights and the
    // scheme's own start-up ramp, which are private to bdfDdtScheme. BDF 2
    // has backward's weights, but its start-up and restart time-step
    // handling are the scheme's own, so backward is required instead.
    if (scheme == "BDF")
    {
        token schemeToken(is);
        token orderToken(is);
        is.rewind();

        if (!orderToken.isLabel() || orderToken.labelToken() != 1)
        {
            FatalErrorInFunction
                << "RhieChowTimeHistory does not support the BDF ";

            if (orderToken.isLabel())
            {
                FatalError<< orderToken.labelToken();
            }
            else
            {
                FatalError<< orderToken.info();
            }

            FatalError
                << " ddt scheme of " << U().name() << "." << nl
                << "    The time-history correction uses the weights of"
                << " backward (BDF 2) or Euler (BDF 1) with two levels of"
                << " history; BDF 2 to 6 would need the BDF scheme's own"
                << " order-q weights, start-up ramp and q history levels,"
                << " which are not implemented. Use backward or Euler for "
                << U().name() << ", or switch RhieChowTimeHistory off."
                << exit(FatalError);
        }

        return;
    }

    if (scheme == "backward")
    {
        // As backwardDdtScheme::deltaT0_(vf): Euler for the first time-step
        if (mesh.time().timeIndex() >= 2)
        {
            const scalar deltaT = mesh.time().deltaTValue();
            const scalar deltaT0 = mesh.time().deltaT0Value();
            coefft = 1 + deltaT/(deltaT + deltaT0);
            coefft00 = deltaT*deltaT/(deltaT0*(deltaT + deltaT0));
            coefft0 = coefft + coefft00;
        }
    }
    else if (scheme != "Euler")
    {
        FatalErrorInFunction
            << "RhieChowTimeHistory supports the backward, Euler and BDF 1 "
            << "ddt schemes of " << U().name() << ", not " << scheme
            << exit(FatalError);
    }
}


tmp<surfaceScalarField> newtonIcoFluid::rhieChowGamma
(
    const surfaceScalarField& phiStab
) const
{
    const volVectorField& U = this->U();

    scalar coefft, coefft0, coefft00;
    rhieChowTimeCoeffs(coefft, coefft0, coefft00);

    // Spatial diagonal per unit volume, positive: a_P = -A of the viscous
    // and upwind convection terms
    fvVectorMatrix spatialEqn(fvm::laplacian(turbulence_->nuEff(), U));

    if (convection_)
    {
        spatialEqn -= fvm::div(phiStab, U, "jacobian-div(phi,U)");
    }
    const volScalarField aP("aP", -spatialEqn.A());

    // The spatial diagonal is positive with an upwind jacobian-div(phi,U)
    // scheme and a positive viscosity
    if (gMin(Foam::primitiveField(aP)) < 0)
    {
        WarningInFunction
            << "Negative spatial momentum diagonal (min "
            << gMin(Foam::primitiveField(aP)) << "): check that "
            << "jacobian-div(phi,U) is an upwind scheme" << endl;
    }

    // gamma = 1/(a_f + coefft/deltaT): the steady correction w = -B/a_f
    // does not depend on the time-step (with gamma = interpolate(1/A) it
    // would, since interpolation and inversion do not commute)
    return tmp<surfaceScalarField>
    (
        new surfaceScalarField
        (
            "rhieChowGamma",
            1.0
           /(
                fvc::interpolate(aP)
              + dimensionedScalar
                (
                    "rDeltaT",
                    dimless/dimTime,
                    coefft/mesh().time().deltaTValue()
                )
            )
        )
    );
}


tmp<surfaceScalarField> newtonIcoFluid::rhieChowHistoryFlux
(
    const surfaceScalarField& gamma
) const
{
    const fvMesh& mesh = this->mesh();

    makeRhieChowHistory();

    // Shift the history at the first evaluation of a new time-step: the
    // correction accepted in the previous time-step becomes w^n
    if (mesh.time().timeIndex() != rhieChowShiftTimeIndex_)
    {
        rhieChowW00Ptr_() == rhieChowW0Ptr_();
        rhieChowW0Ptr_() == rhieChowWPtr_();
        rhieChowShiftTimeIndex_ = mesh.time().timeIndex();
    }

    scalar coefft, coefft0, coefft00;
    rhieChowTimeCoeffs(coefft, coefft0, coefft00);

    const dimensionedScalar rDeltaT
    (
        "rDeltaT", dimless/dimTime, 1.0/mesh.time().deltaTValue()
    );

    // The history as a velocity correction times the current face area, so
    // that the correction is a velocity history on a moving mesh
    tmp<surfaceScalarField> thist
    (
        new surfaceScalarField
        (
            "rhieChowHistoryFlux",
            gamma*mesh.magSf()*rDeltaT
           *(coefft0*rhieChowW0Ptr_() - coefft00*rhieChowW00Ptr_())
        )
    );

    // The history is kept on internal and coupled (processor, cyclic)
    // faces only. On physical boundaries the Rhie-Chow correction B vanishes
    // for gradient schemes that impose n & grad(p) = snGrad(p) on the
    // boundary (Gauss, leastSquares); with others (e.g. leastSquaresS4f) the
    // instantaneous correction there is kept, but without its history
    surfaceScalarField::Boundary& histBf = boundaryFieldRef(tmpRef(thist));
    forAll(histBf, patchI)
    {
        if (!mesh.boundary()[patchI].coupled())
        {
            histBf[patchI] = 0.0;
        }
    }

    return thist;
}


void newtonIcoFluid::storeRhieChowHistory()
{
    const fvMesh& mesh = this->mesh();
    const volScalarField& p = this->p();

    // The state of the residual at the accepted solution: its flux, the
    // wall pressure gradients and the pressure gradient, set as in the
    // residual (including the leastSquaresS4f boundary normal correction)
    setResidualFlux();
    updatePressureGradientBoundaries();
    updatePressureGradient();

    const surfaceScalarField gamma(rhieChowGamma(this->phi()));
    pressureStabilisation().updateScalar(p, &gradp());
    const surfaceScalarField& B = pressureStabilisation().faceScalar();

    // w = (-gamma*|Sf|*B + history)/|Sf|
    rhieChowWPtr_() ==
        rhieChowHistoryFlux(gamma)/mesh.magSf() - gamma*B;

    surfaceScalarField::Boundary& wBf = boundaryFieldRef(rhieChowWPtr_());
    forAll(wBf, patchI)
    {
        if (!mesh.boundary()[patchI].coupled())
        {
            wBf[patchI] = 0.0;
        }
    }
}


#else

void newtonIcoFluid::makeRhieChowHistory() const
{
    FatalErrorInFunction
        << "RhieChowTimeHistory needs OpenFOAM.com and PETSc"
        << exit(FatalError);
}


void newtonIcoFluid::rhieChowTimeCoeffs
(
    scalar& coefft,
    scalar& coefft0,
    scalar& coefft00
) const
{
    makeRhieChowHistory();
}


tmp<surfaceScalarField> newtonIcoFluid::rhieChowGamma
(
    const surfaceScalarField& phiStab
) const
{
    makeRhieChowHistory();
    return tmp<surfaceScalarField>(nullptr);
}


tmp<surfaceScalarField> newtonIcoFluid::rhieChowHistoryFlux
(
    const surfaceScalarField& gamma
) const
{
    makeRhieChowHistory();
    return tmp<surfaceScalarField>(nullptr);
}


void newtonIcoFluid::storeRhieChowHistory()
{
    makeRhieChowHistory();
}

#endif


void newtonIcoFluid::clearRAUf()
{
    rAUfPtr_.clear();
}


void newtonIcoFluid::invalidateViscousCache() const
{
    viscousCacheValid_ = false;
}


#ifdef USE_PETSC

void newtonIcoFluid::correctViscosity()
{
    Info<< nl << "Correcting the transport model" << endl;
    laminarTransport_.correct();

    Info<< nl << "Correcting the turbulence model" << nl << endl;
    turbulence_->correct();
    Info<< endl;

    // The effective viscosity may have changed
    invalidateViscousCache();
}


void newtonIcoFluid::unpackSolution(const Vec x)
{
    volVectorField& U = const_cast<volVectorField&>(this->U());
    volScalarField& p = const_cast<volScalarField&>(this->p());

    // Copy x into the U field
    vectorField& UI = U;
    foamPetscSnesHelper::ExtractFieldComponents<vector>
    (
        x,
        UI,
        0, // Location of U
        fluidModel::twoD()
      ? makeList<label>({0,1})
      : makeList<label>({0,1,2})
    );
    U.correctBoundaryConditions();

    // The viscous cache is not invalidated here: its key (the velocity's
    // internal and boundary values, compared exactly, the mesh points, the
    // time index and the time step, and at the next use the boundary snGrad
    // of the velocity and the flux) detects a changed state itself, and
    // keeping it lets the evaluation that the quasi-monolithic coupling
    // triggers for the same state just before this residual (the interface
    // pressure gradient) be reused instead of repeated
    viscousCacheUnpacked_ = true;

    // The high-order residual replaced gradU() after the last evaluation
    if (viscousCacheGradUReplaced_)
    {
        invalidateViscousCache();
        viscousCacheGradUReplaced_ = false;
    }

    // Pressure conditions that depend on the outlet flow rate, e.g.
    // windkesselPressure, read phi: set it from the velocity of x before they
    // are evaluated, so that the residual is a function of x alone
    setResidualFlux();

    // Copy the scaled pressure unknown pHat from x into the physical
    // p field via p = pressureUnknownScale_ * pHat. When the scale is
    // 1 (default) this reduces to a direct extract
    scalarField& pI = p;
    if (mag(pressureUnknownScale_ - 1.0) > SMALL)
    {
        scalarField pHat(pI.size(), 0.0);
        foamPetscSnesHelper::ExtractFieldComponents<scalar>
        (
            x, pHat, blockSize_ - 1
        );
        pI = pressureUnknownScale_*pHat;
    }
    else
    {
        foamPetscSnesHelper::ExtractFieldComponents<scalar>
        (
            x, pI, blockSize_ - 1
        );
    }
    p.correctBoundaryConditions();
}


void newtonIcoFluid::packSolution(Vec x)
{
    foamPetscSnesHelper::InsertFieldComponents<vector>
    (
        U(),
        x,
        0, // Location of U
        fluidModel::twoD()
      ? makeList<label>({0,1})
      : makeList<label>({0,1,2})
    );

    // Insert the scaled pressure unknown pHat = p/pressureUnknownScale_.
    // When the scale is 1 (default) this reduces to a direct insert
    if (mag(pressureUnknownScale_ - 1.0) > SMALL)
    {
        scalarField pHat(p());
        pHat /= pressureUnknownScale_;
        foamPetscSnesHelper::InsertFieldComponents<scalar>
        (
            pHat, x, blockSize_ - 1
        );
    }
    else
    {
        foamPetscSnesHelper::InsertFieldComponents<scalar>
        (
            p(), x, blockSize_ - 1
        );
    }
}


void newtonIcoFluid::relaxVelocityEqn(fvVectorMatrix& UEqn) const
{
#ifdef FOAMEXTEND
    const Foam::solution& sol = mesh().solutionDict();
#else
    const Foam::solution& sol = mesh();
#endif

    if (!sol.relaxEquation("U"))
    {
        return;
    }

    const scalar alpha = sol.equationRelaxationFactor("U");

    if (alpha <= 0.0 || alpha >= 1.0 - SMALL)
    {
        return;
    }

    UEqn += (1.0/alpha - 1.0)*fvm::Sp(UEqn.A(), U());
}


label newtonIcoFluid::initialiseJacobian(Mat& jac)
{
    // Initialise based on compact stencil fvMesh
    // The pressure stabilisation reaches the neighbours of the neighbours
    return foamPetscSnesHelper::initialiseJacobian
    (
        jac, mesh(), blockSize_, true, true
    );
}


label newtonIcoFluid::initialiseSolution(Vec& x)
{
    // Initialise based on mesh.nCells()
    return foamPetscSnesHelper::initialiseSolution(x, mesh(), blockSize_);
}


#ifdef OPENFOAM_COM
tmp<volVectorField> newtonIcoFluid::fvOptionsMomentumSource()
{
    // "M & U" evaluates the fvOptions matrix (Su + Sp*U) per unit volume
    volVectorField& U = const_cast<volVectorField&>(this->U());
    const tmp<fvVectorMatrix> tM(options()(U));

    return tmp<volVectorField>
    (
        new volVectorField("fvOptionsMomentumSource", tM() & U)
    );
}
#endif


void newtonIcoFluid::updatePressureGradientBoundary
(
    const label patchI,
    const bool updateGradp
)
{
    // Off by default: the given gradient is kept
    if (!momentumBalanceWallPressure_)
    {
        return;
    }

    volScalarField& p = this->p();
    const volVectorField& U = this->U();

    // A plain fixedGradient pressure or fixedGradientCorrected, whose value
    // adds the non-orthogonal correction k & grad(p) of the wall cell; other
    // conditions derived from fixedGradient keep the gradient they are given
    const word& pType = p.boundaryField()[patchI].type();
    if
    (
        (
            pType != fixedGradientFvPatchScalarField::typeName
         && pType != "fixedGradientCorrected"
        )
     || !isA<fixedValueFvPatchVectorField>(U.boundaryField()[patchI])
    )
    {
        return;
    }

    // Acceleration of the boundary faces, with the ddt scheme of U
    const vectorField acceleration
    (
        cachedDdtU().boundaryField()[patchI]
    );

    // Normal viscous term at the boundary faces (see wallNormalMomentum),
    // from the current wall and wall-cell velocities: the viscous Laplacian
    // of a wall cell has an O(1) truncation error in its normal component,
    // which would make the wall pressure and the interface traction only
    // first-order accurate
    const scalarField viscousNormal
    (
        wallNormalMomentum::faceViscousNormal
        (
            mesh().boundary()[patchI], U, turbulence_->nuEff()()
        )
    );

    // Unit normals pointing out of the fluid
    const vectorField n(mesh().boundary()[patchI].nf());

    fvPatchScalarField& pPatch = boundaryFieldRef(p)[patchI];

    // Body force (fvOptions) in the cells next to the boundary: it is part
    // of the normal momentum balance at the wall
    vectorField bodyForce(n.size(), vector::zero);
#ifdef OPENFOAM_COM
    if (options().optionList::size())
    {
        bodyForce =
            fvOptionsMomentumSource()().boundaryField()[patchI]
           .patchInternalField();
    }
#endif

    const vectorField sourceAcceleration(bodyForce - acceleration);

    refCast<fixedGradientFvPatchScalarField>(pPatch).gradient() =
        viscousNormal + (n & sourceAcceleration);

    // The value of fixedGradientCorrected reads the registered grad(p): set
    // it from the current pressure first, so that the boundary value, and the
    // traction it gives, depend on the current iterate only. With a gradient
    // scheme that does not read this patch's value (leastSquaresS4f, which
    // uses the values of fixed-value patches only), this is not circular
    if (pType == "fixedGradientCorrected" && updateGradp)
    {
        updatePressureGradient();
    }

    pPatch.evaluate();
}


void newtonIcoFluid::updatePressureGradient()
{
    gradp() = fvc::grad(p());

    // On non-coupled boundaries the normal derivative of the pressure must be
    // the boundary snGrad, as the OpenFOAM gradient schemes set it, so that
    // the Rhie-Chow flux, snGrad(p) - (n & grad(p)_b), vanishes on walls;
    // leastSquaresS4f leaves the value of the adjacent cell there
    if (gradSchemeType(mesh(), p().name()) == "leastSquaresS4f")
    {
        fv::gaussGrad<scalar>::correctBoundaryConditions(p(), gradp());
    }
}


void newtonIcoFluid::updatePressureGradientBoundaries()
{
    if (!momentumBalanceWallPressure_)
    {
        return;
    }

    // The grad(p) read by fixedGradientCorrected walls, once for all of them
    // (leastSquaresS4f does not read their values, so it does not change
    // as they are evaluated)
    bool correctedWalls = false;
    forAll(mesh().boundary(), patchI)
    {
        if
        (
            isA<wallFvPatch>(mesh().boundary()[patchI])
         && p().boundaryField()[patchI].type() == "fixedGradientCorrected"
        )
        {
            correctedWalls = true;
        }
    }

    if (correctedWalls)
    {
        updatePressureGradient();
    }

    forAll(mesh().boundary(), patchI)
    {
        if (isA<wallFvPatch>(mesh().boundary()[patchI]))
        {
            updatePressureGradientBoundary(patchI, false);
        }
    }
}


label newtonIcoFluid::formResidual
(
    Vec f,         // Residual
    const Vec x    // Solution
)
{
    if (debug)
    {
        InfoInFunction
            << "start" << endl;
    }

    // Take references
    dynamicFvMesh& mesh = this->mesh();

    // phi is relative to the mesh motion, so dropping div(phi, U) on a moving
    // mesh would also drop the mesh motion flux
    if (!convection_ && mesh.moving())
    {
        FatalErrorInFunction
            << "'convection no' is only implemented for static meshes"
            << exit(FatalError);
    }

    // Copy x into the U and p fields (pHat -> p when scale != 1).
    // unpackSolution also corrects the boundary conditions on both
    // fields, so the rest of this routine can use them directly
    unpackSolution(x);

    // Set the pressure gradient on the fixedGradient walls from the current
    // velocity
    updatePressureGradientBoundaries();

    volVectorField& U = const_cast<volVectorField&>(this->U());
    volScalarField& p = const_cast<volScalarField&>(this->p());
    surfaceScalarField& phi = const_cast<surfaceScalarField&>(this->phi());

    // Evaluate the cached viscous fields for the current velocity, if the
    // wall pressure gradients above did not; this sets the registered
    // velocity gradient gradU()
    updateViscousCache();

    // The flux of the residual (also used by storeRhieChowHistory), and the
    // absolute flux
    const surfaceScalarField phiAbs(setResidualFlux());

    // Pressure has already been unpacked from x (and BCs corrected)
    // by unpackSolution() above
    updatePressureGradient();

    // The residual vector
    vectorField residual(mesh.nCells(), vector::zero);

    // Face volume flux of the continuity equation of the high-order residual
    surfaceScalarField continuityFlux
    (
        IOobject
        (
            "continuityFlux",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("0", phi.dimensions(), 0.0)
    );

    if (highOrderResidual_)
    {
        if (mesh.moving())
        {
            FatalErrorInFunction
                << "The high-order residual is only implemented for static "
                << "meshes" << exit(FatalError);
        }

        // Replace the gradients by the least-squares gradients
        gradp() = pressureLeastSquares().grad(p);
        gradU() = velocityLeastSquares().grad(U);

        // Face traction from the momentum flux tensor at the face quadrature
        // points. It includes the transpose part of the viscous stress and,
        // with convection, the convective flux
        surfaceVectorField traction
        (
            IOobject
            (
                "traction",
                mesh.time().timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh,
            dimensionedVector("0", p.dimensions(), vector::zero)
        );

        highOrderFaceFluxes(U, p, traction, continuityFlux);

        residual =
            Foam::primitiveField
            (
                (fvc::div(mesh.magSf()*traction) - cachedDdtU())()
            );

        // gradU() now holds the least-squares gradient, not the gradient the
        // cached fields were evaluated with, which the cache otherwise leaves
        // in gradU() for the boundary conditions. Users of the cache before
        // the next unpackSolution keep this gradU(); unpackSolution then
        // invalidates the cache, so the next residual re-evaluates it
        viscousCacheGradUReplaced_ = true;
    }
    else
    {
        // Interpolated effective viscosity for momentum stabilisation
        const surfaceScalarField nuEfff
        (
            fvc::interpolate(turbulence_->nuEff())
        );

        // Update momentum stabilisation
        momentumStabilisation().updateVector(U, &gradU());

        // The viscous Laplacian and the time derivative are the cached
        // fields, evaluated once for this velocity
        if (convection_)
        {
            residual = vectorField
            (
                cachedLaplacianU()
              - gradp()
              - cachedDdtU()
              - fvc::div(phi, U)
              + momentumStabilisation().cellVector(&nuEfff, true)
            );
        }
        else
        {
            residual = vectorField
            (
                cachedLaplacianU()
              - gradp()
              - cachedDdtU()
              + momentumStabilisation().cellVector(&nuEfff, true)
            );
        }

        if
        (
            fluidProperties().lookupOrDefault<Switch>
            (
                "addDivPhiUDamping", false
            )
        )
        {
            residual -= 0.5*fvc::div(phiAbs)*U;
        }

        // Transpose part of the viscous stress, explicit as in pimpleFluid's
        // divDevReff. It is zero in the interior of an incompressible flow
        // but its wall flux is part of the traction on a deforming wall
        // (patchViscousForce). The Jacobian omits it
        residual += Foam::primitiveField(cachedDivViscousStressTranspose());
    }

#ifdef OPENFOAM_COM
    // Optional fvOptions momentum source, e.g. a body force or a
    // manufactured-solution source, per unit mass (the pressure is
    // kinematic). It enters with the same sign as in pimpleFluid
    // (UEqn == fvOptions(U)). The assembled Jacobian omits it; with
    // -snes_mf_operator the matrix-free Jacobian action includes it
    if (options().optionList::size())
    {
        residual += Foam::primitiveField(fvOptionsMomentumSource()());
    }
#endif

    residual *= mesh.V();

    foamPetscSnesHelper::InsertFieldComponents<vector>
    (
        residual,
        f,
        0,
        fluidModel::twoD()
      ? makeList<label>({0,1})
      : makeList<label>({0,1,2})
    );

    // Pressure residual: the divergence of the face flux of the current
    // velocity, interpolated with the same interpolate(U) scheme as the
    // flux that convects momentum. Using fvc::div(U) instead, which
    // interpolates with its own div(U) scheme, makes the convecting flux
    // non-solenoidal whenever the two schemes differ (e.g. skewCorrected
    // linear for interpolate(U)), and that inconsistency damps transient
    // flows such as vortex shedding. The high-order residual takes the
    // high-order volume flux
    scalarField pressureResidual(mesh.nCells(), 0.0);

    if (highOrderResidual_)
    {
        pressureResidual = -Foam::primitiveField(fvc::div(continuityFlux)());
    }
    else
    {
        pressureResidual =
            -Foam::primitiveField
            (
                fvc::div(fvc::interpolate(U) & mesh.Sf())()
            );
    }

    // Approximate momentum operator used only to derive the rAUf
    // coefficient field. Use the same first-order upwind named scheme
    // as the assembled Jacobian's div term ("jacobian-div(phi,U)" in
    // fvSchemes) so that A.A() has a predictable sign structure: the
    // upwind div diagonal is the sum of outflow fluxes (>= 0), so
    // pressureStabUEqn.A() = laplacian.A() - V/dt - upwind_div.A()
    // stays consistently negative in the ddt/advection-dominated
    // regime regardless of how non-physical a Newton or MFFD trial U
    // is. This is what keeps rAUf = -1/A from flipping sign under
    // Newton/MFFD perturbations and tripping the RhieChow check.
    // The actual momentum residual (above) still uses the user-chosen
    // div scheme, so physical accuracy is unchanged
    if (rhieChowTimeHistory())
    {
        // gamma = 1/(a_f + coefft/deltaT), with the spatial diagonal
        // interpolated, as the time history needs
        rAUf() = rhieChowGamma(phi);
    }
    else
    {
        fvVectorMatrix pressureStabUEqn
        (
            fvm::laplacian(turbulence_->nuEff(), U)
          - fvm::ddt(U)
        );

        if (convection_)
        {
            pressureStabUEqn -= fvm::div(phi, U, "jacobian-div(phi,U)");
        }

        rAUf() = -fvc::interpolate(1.0/pressureStabUEqn.A());
    }
    const surfaceScalarField& pStabGamma = rAUf();

    if (highOrderResidual_)
    {
        pressureStabilisation().updateScalarHighOrder
        (
            p, pressureLeastSquares()
        );
    }
    else
    {
        pressureStabilisation().updateScalar(p, &gradp());
    }

    pressureResidual += pressureStabilisation().cellScalar(&pStabGamma, true);

    // Time history of the Rhie-Chow correction (opt-in): the face flux is
    // interpolate(U) & Sf - gamma*|Sf|*B + gamma*|Sf|*(c0*w^n -
    // c00*w^(n-1))/deltaT, so that a converged steady solution does not
    // depend on the time-step. The assembled Jacobian omits the history term
    // (it depends on the unknowns only through gamma); the matrix-free
    // Jacobian action includes it
    if (rhieChowTimeHistory())
    {
        pressureResidual -=
            Foam::primitiveField(fvc::div(rhieChowHistoryFlux(pStabGamma))());
    }

    pressureResidual *= mesh.V();

    if (pRefCell_ != -1)
    {
        pressureResidual[pRefCell_] = pRefValue_ - p[pRefCell_];
    }

    // Row-scale the pressure residual.
    // pressureEqnScale_ == pressureScaleFactor_ today; the symbol is
    // used here so that any future twoMu-style augmentation lives in
    // one place
    if (mag(pressureEqnScale_ - 1.0) > SMALL)
    {
        pressureResidual *= pressureEqnScale_;
    }

    foamPetscSnesHelper::InsertFieldComponents<scalar>
    (
        pressureResidual, f, blockSize_ - 1
    );

    return 0;
}


void newtonIcoFluid::customiseSolver(SNES snes)
{
    foamPetscSnesHelper::customiseSolver(snes);

    if (!highOrderResidual_)
    {
        return;
    }

    // The assembled Jacobian is the second-order one, so with the
    // high-order residual it is only consistent as the preconditioner of a
    // matrix-free operator
    PetscBool mfOperator = PETSC_FALSE;
    PetscBool mf = PETSC_FALSE;
    SNESGetUseMatrixFree(snes, &mfOperator, &mf);

    if (!mfOperator && !mf)
    {
        FatalErrorInFunction
            << "The high-order residual needs snes_mf_operator (or snes_mf) "
            << "in the PETSc options, because the assembled Jacobian is "
            << "second order" << exit(FatalError);
    }
}


label newtonIcoFluid::formJacobian
(
    Mat jac,
    const Vec x
)
{
    if (debug)
    {
        InfoInFunction
            << "start" << endl;
    }

    const fvMesh& mesh = this->mesh();

    // Copy x into the U and p fields (pHat -> p when scale != 1).
    // unpackSolution also corrects the boundary conditions on both
    // fields, so the rest of this routine can use them directly
    unpackSolution(x);

    volVectorField& U = const_cast<volVectorField&>(this->U());

    // The flux of the residual, and the absolute flux
    const surfaceScalarField phiAbs(setResidualFlux());
    const surfaceScalarField& phi = this->phi();

    // Pressure has already been unpacked from x (and BCs corrected)
    // by unpackSolution() above
    volScalarField& p = const_cast<volScalarField&>(this->p());

    // laminarTransport_.correct();
    // turbulence_->correct();

    fvVectorMatrix UEqn
    (
        fvm::laplacian(turbulence_->nuEff(), U)
      - fvm::ddt(U)
    );

    if (convection_)
    {
        UEqn -= fvm::div(phi, U, "jacobian-div(phi,U)");
    }

    // Record the reciprocal of the central coefficient before adding
    // diagonal damping terms that are not part of the upwind pressure
    // stabilisation operator and may not preserve the sign of UEqn.A().
    if (rhieChowTimeHistory())
    {
        // As in the residual
        rAUf() = rhieChowGamma(phi);
    }
    else
    {
        rAUf() = -fvc::interpolate(1.0/UEqn.A());
    }
    const surfaceScalarField& pStabGamma = rAUf();

    if
    (
        fluidProperties().lookupOrDefault<Switch>("addDivPhiUDamping", false)
    )
    {
        UEqn -= 0.5*fvm::SuSp(fvc::div(phiAbs), U);
    }

    // The Newton tensor terms are the derivative of div(phi,U) with respect
    // to the flux, so they are only added with the convection term
    const Switch addNewtonDivPhiU
    (
        fluidProperties().lookupOrDefault<Switch>("addNewtonDivPhiU", false)
    );

    if (convection_ && addNewtonDivPhiU)
    {
        // Add the tensor part of the Newton linearisation of div(phi,U).
        // The segregated fvm::div(phi,U) contribution is already in UEqn
        // above so that its diagonal is included in equation relaxation
        // and pressure-stabilisation rAUf.
        foamPetscSnesHelper::InsertFvmDivPhiUIntoPETScMatrix
        (
            U,
            phi,
            jac,
            0,
            0,
            fluidModel::twoD() ? 2 : 3
        );
    }

    relaxVelocityEqn(UEqn);

    foamPetscSnesHelper::InsertFvMatrixIntoPETScMatrix
    (
        UEqn, jac, 0, 0, fluidModel::twoD() ? 2 : 3
    );

    fvScalarMatrix pEqn
    (
        pressureStabilisation().scalarJacobian(p, &pStabGamma, true)
    );

    const word pressureStabType(pressureStabilisation().type());
    const bool diffStencilPressureStab =
    (
        pressureStabType == "RhieChow"
     || pressureStabType == "diffStencilLaplacian"
    );

    // The face flux of these stabilisations, snGrad(p) - (n & grad(p)_f),
    // vanishes on non-coupled boundaries, where the normal component of the
    // boundary grad(p) is the boundary snGrad (see updatePressureGradient).
    // Their Jacobian on those faces is therefore zero: the Laplacian's
    // boundary coefficients (non-zero on fixed-value patches) are removed
    // here, and InsertFvcDivGradInterpolateIntoPETScMatrix below inserts
    // nothing there
    if (diffStencilPressureStab)
    {
        forAll(mesh.boundary(), patchI)
        {
            if (!mesh.boundary()[patchI].coupled())
            {
                SubField<scalar> internalCoeffs
                (
                    patchInternalCoeffs(pEqn, patchI)
                );
                SubField<scalar> boundaryCoeffs
                (
                    patchBoundaryCoeffs(pEqn, patchI)
                );

                forAll(internalCoeffs, faceI)
                {
                    internalCoeffs[faceI] = 0.0;
                    boundaryCoeffs[faceI] = 0.0;
                }
            }
        }
    }

    if (pRefCell_ != -1)
    {
#ifdef OPENFOAM_COM
        pEqn.setValues(labelList(1, pRefCell_), 0.0);
#else
        pEqn.setValues(labelList(1, pRefCell_), scalarField(1, 0.0));
#endif
        pEqn.diag()[pRefCell_] = -1.0;
    }

    // J_pp block: row is the pressure equation (row-scaled by
    // pressureEqnScale_) AND column is the pressure unknown pHat
    // (column-scaled by pressureUnknownScale_). Both factors apply
    const scalar ppScale = pressureEqnScale_*pressureUnknownScale_;
    if (mag(ppScale - 1.0) > SMALL)
    {
        scaleFvScalarMatrix(pEqn, ppScale);
    }

    foamPetscSnesHelper::InsertFvMatrixIntoPETScMatrix<scalar>
    (
        pEqn, jac, blockSize_ - 1, blockSize_ - 1, 1
    );

    if (diffStencilPressureStab)
    {
        // Same J_pp block: row-scale by pressureEqnScale_ and
        // column-scale by pressureUnknownScale_
        foamPetscSnesHelper::InsertFvcDivGradInterpolateIntoPETScMatrix
        (
            p,
            pStabGamma,
            jac,
            blockSize_ - 1,
            blockSize_ - 1,
           -ppScale*pressureStabilisation().scaleFactorJacobian()
        );
    }

    // J_pU block: pressure row, U column. Only row-scaling applies
    foamPetscSnesHelper::InsertFvmDivUIntoPETScMatrix
    (
        p,
        U,
        jac,
        blockSize_ - 1,
        0,
        fluidModel::twoD() ? 2 : 3,
        pressureEqnScale_
    );

    // J_Up block: U row, pressure (pHat) column. Only column-scaling
    // applies. Helper defaults to scale = -1.0 (inserts -V*grad(p));
    // multiply by pressureUnknownScale_ for the pHat column
    foamPetscSnesHelper::InsertFvmGradIntoPETScMatrix
    (
        p,
        jac,
        0,
        blockSize_ - 1,
        fluidModel::twoD() ? 2 : 3,
        -pressureUnknownScale_
    );

    // The assembly of the pressure matrix marks the pressure conditions as
    // updated, so the next residual would keep their values for this x:
    // evaluate them again, which clears the mark
    p.correctBoundaryConditions();

    if (debug)
    {
        Info<< "End" << endl;
    }

    return 0;
}


label newtonIcoFluid::precondition
(
    Vec y,
    const Vec x
)
{
    if (debug)
    {
        InfoInFunction
            << "start" << endl;
    }

    const fvMesh& mesh = this->mesh();
    const volVectorField& U = this->U();
    const volScalarField& p = this->p();
    const surfaceScalarField& phi = this->phi();

    // Build safe BC types for the correction fields.  Using
    // U.boundaryField().types() directly would propagate codedFixedValue
    // entries, which require a codeDict file that only exists inside the
    // original field specification.  For the correction fields, Dirichlet
    // boundaries are simply fixedValue (zero) and Neumann boundaries are
    // zeroGradient.
    wordList dUBCTypes(U.boundaryField().size());
    forAll(dUBCTypes, patchI)
    {
        if (U.boundaryField()[patchI].fixesValue())
        {
            dUBCTypes[patchI] = fixedValueFvPatchVectorField::typeName;
        }
        else
        {
            dUBCTypes[patchI] = U.boundaryField().types()[patchI];
        }
    }

    wordList dpBCTypes(p.boundaryField().size());
    forAll(dpBCTypes, patchI)
    {
        if (p.boundaryField()[patchI].fixesValue())
        {
            dpBCTypes[patchI] = fixedValueFvPatchScalarField::typeName;
        }
        else
        {
            dpBCTypes[patchI] = p.boundaryField().types()[patchI];
        }
    }

    volVectorField dU
    (
        IOobject
        (
            "dU",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedVector("zero", dimVelocity, vector::zero),
        dUBCTypes
    );

    volScalarField dp
    (
        IOobject
        (
            "dp",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", p.dimensions(), 0.0),
        dpBCTypes
    );

    vectorField momentumRhs(Foam::primitiveFieldRef(dU).size(), vector::zero);
    foamPetscSnesHelper::ExtractFieldComponents<vector>
    (
        x,
        momentumRhs,
        0,
        fluidModel::twoD()
      ? makeList<label>({0,1})
      : makeList<label>({0,1,2})
    );

    scalarField pressureRhs(Foam::primitiveFieldRef(dp).size(), 0.0);
    foamPetscSnesHelper::ExtractFieldComponents<scalar>
    (
        x, pressureRhs, blockSize_ - 1
    );

    // Use the same approximate momentum block as the assembled Jacobian's
    // segregated part.  The extra Newton tensor terms are left to
    // the assembled PETSc matrix path; this preconditioner stays deliberately
    // cheap and local.
    fvVectorMatrix UEqn
    (
        fvm::laplacian(turbulence_->nuEff(), dU)
      - fvm::ddt(dU)
    );

    if (convection_)
    {
        UEqn -= fvm::div(phi, dU, "jacobian-div(phi,U)");
    }
    else
    {
        // Without the convection term the matrix is symmetric. Allocate the
        // lower triangle, so that the linear solver of dU is an asymmetric
        // one whether the convection term is included or not
        UEqn.lower();
    }

    if
    (
        fluidProperties().lookupOrDefault<Switch>("addDivPhiUDamping", false)
    )
    {
        surfaceScalarField phiAbs("phiAbs", phi);

        if (mesh.changing())
        {
            fvc::makeAbsolute(phiAbs, U);
        }

        UEqn -= 0.5*fvm::SuSp(fvc::div(phiAbs), dU);
    }

    UEqn.source() = momentumRhs;
    Foam::primitiveFieldRef(dU) = vector::zero;
    dU.correctBoundaryConditions();

#ifdef OPENFOAM_NOT_EXTEND
    const int oldVectorSolverDebug = SolverPerformance<vector>::debug;
    const int oldScalarSolverDebug = SolverPerformance<scalar>::debug;
    SolverPerformance<vector>::debug = 0;
    SolverPerformance<scalar>::debug = 0;
#else
    const int oldBlockLduDebug = blockLduMatrix::debug();
    blockLduMatrix::debug = 0;
#endif

    UEqn.solve(solverControls(mesh, "dU"));

    volScalarField rAU("rAU", 1.0/UEqn.A());

    // Match the pressure-block sign convention in formJacobian().
    rAUf() = -fvc::interpolate(rAU);
    const surfaceScalarField& pStabGamma = rAUf();

    surfaceScalarField phiHbyA
    (
        "phiHbyA",
        fvc::interpolate(dU, "interpolate(U)") & mesh.Sf()
    );

    fvScalarMatrix pEqn
    (
        pressureStabilisation().scalarJacobian(dp, &pStabGamma, true)
    );

#ifdef OPENFOAM_NOT_EXTEND
    const scalarField divPhiHbyAV
    (
        fvc::div(phiHbyA)().primitiveField()*mesh.V()
    );
#else
    const scalarField divPhiHbyAV
    (
        fvc::div(phiHbyA)().internalField()*mesh.V()
    );
#endif

    // Both pressureRhs and divPhiHbyAV are mapped onto the same
    // row-scaled space the assembled pEqn lives in. pressureEqnScale_
    // is used here so the rename stays symmetric with formJacobian.
    // No pressureUnknownScale_ here: we deliberately solve for the
    // physical pressure correction dp and convert dp -> dpHat at the
    // end (see the dp /= pressureUnknownScale_ step below)
    scalarField pSource
    (
        pressureRhs
      + pressureEqnScale_*divPhiHbyAV
    );

    if (pRefCell_ != -1)
    {
#ifdef OPENFOAM_COM
        pEqn.setValues(labelList(1, pRefCell_), 0.0);
#else
        pEqn.setValues(labelList(1, pRefCell_), scalarField(1, 0.0));
#endif
        pEqn.diag()[pRefCell_] = -1.0;
        pSource[pRefCell_] = pressureRhs[pRefCell_];
    }

    if (mag(pressureEqnScale_ - 1.0) > SMALL)
    {
        scaleFvScalarMatrix(pEqn, pressureEqnScale_);
    }

    pEqn.source() = pSource;
    Foam::primitiveFieldRef(dp) = 0.0;
    dp.correctBoundaryConditions();

    pEqn.solve(solverControls(mesh, "dp"));

    dU += rAU*fvc::grad(dp);
    dU.correctBoundaryConditions();

#ifdef OPENFOAM_NOT_EXTEND
    SolverPerformance<vector>::debug = oldVectorSolverDebug;
    SolverPerformance<scalar>::debug = oldScalarSolverDebug;
#else
    blockLduMatrix::debug = oldBlockLduDebug;
#endif

    foamPetscSnesHelper::InsertFieldComponents<vector>
    (
        Foam::primitiveFieldRef(dU),
        y,
        0,
        fluidModel::twoD()
      ? makeList<label>({0,1})
      : makeList<label>({0,1,2})
    );

    // Convert the physical pressure correction dp produced by the
    // SIMPLE solve into the scaled correction dpHat = dp /
    // pressureUnknownScale_ before writing it into the output vector,
    // because PETSc consumes y in (U, pHat) coordinates
    if (mag(pressureUnknownScale_ - 1.0) > SMALL)
    {
        scalarField dpHat(Foam::primitiveFieldRef(dp));
        dpHat /= pressureUnknownScale_;
        foamPetscSnesHelper::InsertFieldComponents<scalar>
        (
            dpHat, y, blockSize_ - 1
        );
    }
    else
    {
        foamPetscSnesHelper::InsertFieldComponents<scalar>
        (
            Foam::primitiveFieldRef(dp), y, blockSize_ - 1
        );
    }

    if (debug)
    {
        Info<< "End" << endl;
    }

    return 0;
}

#endif // USE_PETSC


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fluidModels
} // End namespace Foam

// ************************************************************************* //
