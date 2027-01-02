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

#include "solidSpringDashpotFvPatchVectorField.H"
#include "addToRunTimeSelectionTable.H"
#include "transformField.H"
#include "volFields.H"
#include "lookupSolidModel.H"
#include "linGeomTotalDispSolid.H"
#include "nonLinGeomTotalLagTotalDispSolid.H"
#include "linGeomVelocitySolid.H"
#include "compatibilityFunctions.H"
#include "IStringStream.H"
#include "patchCorrectionVectors.H"
#include "fvcGrad.H"
#include "leastSquaresScheme.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * Local Functions  * * * * * * * * * * * * * //

namespace
{

// Dictionary for the base class, which requires refValue, refGradient and
// valueFraction; they are set in updateCoeffs here
dictionary baseDict(const dictionary& dict)
{
    dictionary d
    (
        IStringStream
        (
            "refValue uniform (0 0 0);"
            "refGradient uniform (0 0 0);"
            "valueFraction uniform (0 0 0 0 0 0);"
        )()
    );
    d.merge(dict);

    return d;
}

} // End anonymous namespace


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

solidSpringDashpotFvPatchVectorField::solidSpringDashpotFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF
)
:
    solidDirectionMixedFvPatchVectorField(p, iF),
    kNormal_(p.size(), 0.0),
    kTangential_(p.size(), 0.0),
    cNormal_(p.size(), 0.0),
    cTangential_(p.size(), 0.0),
    traction_(p.size(), vector::zero),
    pressure_(p.size(), 0.0),
    DoldExtrap_(),
    DoldExtrapTimeIndex_(-1),
    DoldQuadPtr_(),
    DoldQuadTimeIndex_(-1)
{}


solidSpringDashpotFvPatchVectorField::solidSpringDashpotFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const dictionary& dict
)
:
    solidDirectionMixedFvPatchVectorField(p, iF, baseDict(dict)),
    kNormal_("kNormal", dict, p.size()),
    kTangential_(p.size(), 0.0),
    cNormal_(p.size(), 0.0),
    cTangential_(p.size(), 0.0),
    traction_(p.size(), vector::zero),
    pressure_(p.size(), 0.0),
    DoldExtrap_(),
    DoldExtrapTimeIndex_(-1),
    DoldQuadPtr_(),
    DoldQuadTimeIndex_(-1)
{
    Info<< "Creating " << type() << " boundary condition" << endl;

    // valueFraction below assumes the first-order boundary value
    if (dict.lookupOrDefault<Switch>("secondOrder", false))
    {
        FatalIOErrorIn
        (
            "solidSpringDashpotFvPatchVectorField::"
            "solidSpringDashpotFvPatchVectorField(...)",
            dict
        )   << "secondOrder is not supported on patch " << patch().name()
            << exit(FatalIOError);
    }

    if (dict.found("kTangential"))
    {
        kTangential_ = scalarField("kTangential", dict, p.size());
    }

    if (dict.found("cNormal"))
    {
        cNormal_ = scalarField("cNormal", dict, p.size());
    }

    if (dict.found("cTangential"))
    {
        cTangential_ = scalarField("cTangential", dict, p.size());
    }

    if (dict.found("traction"))
    {
        traction_ = vectorField("traction", dict, p.size());
    }

    if (dict.found("pressure"))
    {
        pressure_ = scalarField("pressure", dict, p.size());
    }

    if (dict.found("weightField"))
    {
        const fvMesh& mesh = patch().boundaryMesh().mesh();

        const volScalarField weight
        (
            IOobject
            (
                word(dict.lookup("weightField")),
                mesh.time().timeName(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            ),
            mesh
        );

        Info<< "    coefficients weighted by " << weight.name() << endl;

        const scalarField& w = weight.boundaryField()[patch().index()];

        kNormal_ *= w;
        kTangential_ *= w;
        cNormal_ *= w;
        cTangential_ *= w;
    }

    if
    (
        gMin(kNormal_) < 0 || gMin(kTangential_) < 0
     || gMin(cNormal_) < 0 || gMin(cTangential_) < 0
    )
    {
        FatalErrorIn
        (
            "solidSpringDashpotFvPatchVectorField::"
            "solidSpringDashpotFvPatchVectorField(...)"
        )   << "Spring and dashpot coefficients must be non-negative on patch "
            << patch().name() << exit(FatalError);
    }

    // The dashpot velocity is (D - D.oldTime())/deltaT, so deltaT must be a
    // physical time step
    const word d2dt2Scheme
    (
        d2dt2SchemeCompat
        (
            patch().boundaryMesh().mesh(),
            "d2dt2(" + internalFieldName(*this) + ")"
        )
    );

    if
    (
        (gMax(cNormal_) > 0 || gMax(cTangential_) > 0)
     && d2dt2Scheme == "steadyState"
    )
    {
        WarningIn
        (
            "solidSpringDashpotFvPatchVectorField::"
            "solidSpringDashpotFvPatchVectorField(...)"
        )   << "Patch " << patch().name() << ": the dashpot uses "
            << "(D - D.oldTime())/deltaT, which is a physical velocity only "
            << "if deltaT is a physical time step. Set cNormal and "
            << "cTangential to 0 for pseudo-time load stepping." << endl;
    }

    refValue() = vector::zero;
    refGrad() = vector::zero;
    valueFraction() = symmTensor::zero;

    if (dict.found("value"))
    {
        Field<vector>::operator=(vectorField("value", dict, p.size()));
    }
    else
    {
        Field<vector>::operator=(patchInternalField());
    }
}


solidSpringDashpotFvPatchVectorField::solidSpringDashpotFvPatchVectorField
(
    const solidSpringDashpotFvPatchVectorField& pvf,
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    solidDirectionMixedFvPatchVectorField(pvf, p, iF, mapper),
#ifdef OPENFOAM_ORG
    kNormal_(mapper(pvf.kNormal_)),
    kTangential_(mapper(pvf.kTangential_)),
    cNormal_(mapper(pvf.cNormal_)),
    cTangential_(mapper(pvf.cTangential_)),
    traction_(mapper(pvf.traction_)),
    pressure_(mapper(pvf.pressure_)),
    DoldExtrap_(),
    DoldExtrapTimeIndex_(-1),
    DoldQuadPtr_(),
    DoldQuadTimeIndex_(-1)
#else
    kNormal_(pvf.kNormal_, mapper),
    kTangential_(pvf.kTangential_, mapper),
    cNormal_(pvf.cNormal_, mapper),
    cTangential_(pvf.cTangential_, mapper),
    traction_(pvf.traction_, mapper),
    pressure_(pvf.pressure_, mapper),
    DoldExtrap_(),
    DoldExtrapTimeIndex_(-1),
    DoldQuadPtr_(),
    DoldQuadTimeIndex_(-1)
#endif
{}


solidSpringDashpotFvPatchVectorField::solidSpringDashpotFvPatchVectorField
(
    const solidSpringDashpotFvPatchVectorField& pvf,
    const DimensionedField<vector, volMesh>& iF
)
:
    solidDirectionMixedFvPatchVectorField(pvf, iF),
    kNormal_(pvf.kNormal_),
    kTangential_(pvf.kTangential_),
    cNormal_(pvf.cNormal_),
    cTangential_(pvf.cTangential_),
    traction_(pvf.traction_),
    pressure_(pvf.pressure_),
    DoldExtrap_(),
    DoldExtrapTimeIndex_(-1),
    DoldQuadPtr_(),
    DoldQuadTimeIndex_(-1)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

tmp<vectorField> solidSpringDashpotFvPatchVectorField::springDashpotTraction
(
    const vectorField& nPressure,
    const scalarField& areaRatio
) const
{
    return springDashpotTraction
    (
        patchInternalField()(), nPressure, areaRatio
    );
}


tmp<vectorField> solidSpringDashpotFvPatchVectorField::springDashpotTraction
(
    const vectorField& DCell,
    const vectorField& nPressure,
    const scalarField& areaRatio
) const
{
    const vectorField n(patch().nf());
    const scalar rDeltaT = 1.0/db().time().deltaTValue();

    // Boundary displacement extrapolated from the adjacent cell with the
    // gradient, as for solidTraction with extrapolateValue, so the imposed
    // traction is a function of the cell unknowns only. The patch value comes
    // from the Robin closure, which uses the stress of the previous
    // evaluation; in a PETSc SNES residual that lag makes the matrix-free
    // Jacobian inconsistent. The old-time value is extrapolated in the same
    // way below, so the dashpot velocity compares like with like
    const solidModel& solMod = lookupSolidModel(patch().boundaryMesh().mesh());
    const label patchID = patch().index();
    const vectorField k(patchCorrectionVectors(patch()));
    const scalarField& deltaCoeffs = patch().deltaCoeffs();

    const tensorField gradDP
    (
        solMod.gradD().boundaryField()[patchID].patchInternalField()
    );
    const vectorField DP
    (
        DCell + (k & gradDP) + (n & gradDP)/deltaCoeffs
    );

    // The old-time gradient is reconstructed here, once per time step, rather
    // than taken from gradD().oldTime(), which holds zero on the first step
    // unless the solid model read or reconstructed grad(D) at the start
    if (DoldExtrapTimeIndex_ != db().time().timeIndex())
    {
        const volVectorField& Dold =
            db().lookupObject<volVectorField>
            (
                internalFieldName(*this)
            ).oldTime();

        // Unregistered copy under the current-time name, as leastSquaresS4f
        // selects its boundary faces by field name
        const volVectorField DoldCopy
        (
            IOobject
            (
                internalFieldName(*this),
                db().time().timeName(),
                patch().boundaryMesh().mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            ),
            Dold
        );

        const volTensorField gradDold(fvc::grad(DoldCopy));
        const tensorField gradDoldP
        (
            gradDold.boundaryField()[patchID].patchInternalField()
        );

        DoldExtrap_ =
            Dold.boundaryField()[patchID].patchInternalField()
          + (k & gradDoldP) + (n & gradDoldP)/deltaCoeffs;

        DoldExtrapTimeIndex_ = db().time().timeIndex();
    }

    const vectorField& DoldP = DoldExtrap_;

    tmp<vectorField> tTraction(new vectorField(n.size()));
    vectorField& result = tmpRef(tTraction);

    forAll(result, facei)
    {
        const vector& normal = n[facei];
        const vector& displacement = DP[facei];
        const vector velocity = rDeltaT*(displacement - DoldP[facei]);

        const vector normalD = (normal & displacement)*normal;
        const vector normalU = (normal & velocity)*normal;
        const vector spring =
            kNormal_[facei]*normalD
          + kTangential_[facei]*(displacement - normalD);
        const vector dashpot =
            cNormal_[facei]*normalU
          + cTangential_[facei]*(velocity - normalU);

        result[facei] =
            traction_[facei] - pressure_[facei]*nPressure[facei]
          - areaRatio[facei]*(spring + dashpot);
    }

    return tTraction;
}


autoPtr<CompactListList<vector>>
solidSpringDashpotFvPatchVectorField::springDashpotTractionQuadrature() const
{
    return springDashpotTractionQuadrature
    (
        db().lookupObject<volVectorField>(internalFieldName(*this))
    );
}


autoPtr<CompactListList<vector>>
solidSpringDashpotFvPatchVectorField::springDashpotTractionQuadrature
(
    const volVectorField& D
) const
{
    const solidModel& solMod = lookupSolidModel(patch().boundaryMesh().mesh());
    const leastSquaresScheme& scheme = solMod.displacementLeastSquares();
    const label patchID = patch().index();

    // Both time levels are evaluated from the cell polynomials, so the
    // traction is a function of the cell unknowns only and the dashpot
    // velocity compares like with like, as in springDashpotTraction
    autoPtr<CompactListList<vector>> DQuadPtr
    (
        scheme.extrapolatedPatchFaceQuadValues(D, patchID)
    );

    // The pointer is also checked, as copying an autoPtr takes the values from
    // the original: a cloned patch field would leave this one without them
    if
    (
        !DoldQuadPtr_.valid()
     || DoldQuadTimeIndex_ != db().time().timeIndex()
    )
    {
        DoldQuadPtr_ =
            scheme.extrapolatedPatchFaceQuadValues
            (
                db().lookupObject<volVectorField>
                (
                    internalFieldName(*this)
                ).oldTime(),
                patchID
            );
        DoldQuadTimeIndex_ = db().time().timeIndex();
    }

    auto& DoldQuad = compactListListCRef(DoldQuadPtr_());

    // Overwrite the displacements with the traction
    CompactListList<vector>& result = DQuadPtr();

    // Reference unit normal (mesh is not moved)
    const vectorField n(patch().nf());
    const scalar rDeltaT = 1.0/db().time().deltaTValue();

    forAll(n, faceI)
    {
        const vector& normal = n[faceI];

        forAll(DoldQuad[faceI], pointI)
        {
            const vector displacement = result[faceI][pointI];
            const vector velocity =
                rDeltaT*(displacement - DoldQuad[faceI][pointI]);

            const vector normalD = (normal & displacement)*normal;
            const vector normalU = (normal & velocity)*normal;
            const vector spring =
                kNormal_[faceI]*normalD
              + kTangential_[faceI]*(displacement - normalD);
            const vector dashpot =
                cNormal_[faceI]*normalU
              + cTangential_[faceI]*(velocity - normalU);

            result[faceI][pointI] = -(spring + dashpot);
        }
    }

    return DQuadPtr;
}


void solidSpringDashpotFvPatchVectorField::autoMap
(
    const fvPatchFieldMapper& m
)
{
    solidDirectionMixedFvPatchVectorField::autoMap(m);

#ifdef OPENFOAM_ORG
    m(kNormal_, kNormal_);
    m(kTangential_, kTangential_);
    m(cNormal_, cNormal_);
    m(cTangential_, cTangential_);
    m(traction_, traction_);
    m(pressure_, pressure_);
#else
    kNormal_.autoMap(m);
    kTangential_.autoMap(m);
    cNormal_.autoMap(m);
    cTangential_.autoMap(m);
    traction_.autoMap(m);
    pressure_.autoMap(m);
#endif

    DoldExtrapTimeIndex_ = -1;
    DoldQuadPtr_.clear();
    DoldQuadTimeIndex_ = -1;
}


void solidSpringDashpotFvPatchVectorField::rmap
(
    const fvPatchField<vector>& pvf,
    const labelList& addr
)
{
    solidDirectionMixedFvPatchVectorField::rmap(pvf, addr);

    const solidSpringDashpotFvPatchVectorField& rpvf =
        refCast<const solidSpringDashpotFvPatchVectorField>(pvf);

    kNormal_.rmap(rpvf.kNormal_, addr);
    kTangential_.rmap(rpvf.kTangential_, addr);
    cNormal_.rmap(rpvf.cNormal_, addr);
    cTangential_.rmap(rpvf.cTangential_, addr);
    traction_.rmap(rpvf.traction_, addr);
    pressure_.rmap(rpvf.pressure_, addr);

    DoldExtrapTimeIndex_ = -1;
    DoldQuadPtr_.clear();
    DoldQuadTimeIndex_ = -1;
}


void solidSpringDashpotFvPatchVectorField::updateCoeffs()
{
    if (this->updated())
    {
        return;
    }

    const solidModel& solMod = lookupSolidModel(patch().boundaryMesh().mesh());

    // Only these solid models impose the spring-dashpot traction on the
    // boundary faces (enforceTractionBoundaries); in other models the
    // condition would be silently ignored or act on the wrong field
    if
    (
        !isA<solidModels::linGeomTotalDispSolid>(solMod)
     && !isA<solidModels::nonLinGeomTotalLagTotalDispSolid>(solMod)
     && !isA<solidModels::nonLinGeomTotalLagVelocitySolid>(solMod)
    )
    {
        FatalErrorIn("solidSpringDashpotFvPatchVectorField::updateCoeffs()")
            << "solidSpringDashpot is supported only by the "
            << solidModels::linGeomTotalDispSolid::typeName << ", "
            << solidModels::nonLinGeomTotalLagTotalDispSolid::typeName << ", "
            << solidModels::nonLinGeomTotalLagVelocitySolid::typeName << " and "
            << solidModels::linGeomVelocitySolid::typeName
            << " solid models, not by " << solMod.type() << " (patch "
            << patch().name() << ")" << exit(FatalError);
    }

    // The high-order Jacobian assembles this condition as a fixed-value patch
    // (directionMixed::fixesValue() is true)
    if (solMod.highOrderJacobian())
    {
        FatalErrorIn("solidSpringDashpotFvPatchVectorField::updateCoeffs()")
            << "solidSpringDashpot does not support the high-order Jacobian "
            << "of the PETSc SNES algorithm (patch "
            << patch().name() << ")" << exit(FatalError);
    }

    // Only the total Lagrangian models integrate the traction at the face
    // quadrature points (springDashpotTractionQuadrature). The linear velocity
    // model, which derives from the total Lagrangian one, refuses the
    // high-order residual itself
    if
    (
        solMod.highOrderResidual()
     && !isA<solidModels::nonLinGeomTotalLagTotalDispSolid>(solMod)
     && !isA<solidModels::nonLinGeomTotalLagVelocitySolid>(solMod)
    )
    {
        FatalErrorIn("solidSpringDashpotFvPatchVectorField::updateCoeffs()")
            << "solidSpringDashpot supports the high-order residual of the "
            << "PETSc SNES algorithm only with the "
            << solidModels::nonLinGeomTotalLagTotalDispSolid::typeName
            << " and "
            << solidModels::nonLinGeomTotalLagVelocitySolid::typeName
            << " solid models, not with " << solMod.type() << " (patch "
            << patch().name() << ")" << exit(FatalError);
    }

    // Reference unit normal (mesh is not moved)
    const vectorField n(patch().nf());
    const symmTensorField nn(sqr(n));

    // Reference-to-current area ratio, as K and C act per reference area
    scalarField areaRatio(patch().size(), 1.0);

    if (solMod.nonLinGeom() == nonLinearGeometry::TOTAL_LAGRANGIAN)
    {
        const tensorField& Finv =
            patch().lookupPatchField<volTensorField, tensor>("Finv");
        const scalarField& J =
            patch().lookupPatchField<volScalarField, scalar>("J");

        areaRatio = patch().magSf()/mag(J*Finv.T() & patch().Sf());
    }

    const scalar rDeltaT = 1.0/db().time().deltaTValue();

    // Old-time patch displacement
    const volVectorField& Dold =
        db().lookupObject<volVectorField>(internalFieldName(*this)).oldTime();
    vectorField DoldP(Dold.boundaryField()[patch().index()]);

    // Use the old-time displacement of the imposed traction, once it has been
    // calculated for this time step, so that this boundary value agrees with
    // that traction. The old-time patch value differs from it if it was set
    // under a load that the cells had not yet responded to, such as a traction
    // applied at the start
    if
    (
        solMod.highOrderResidual()
     && DoldQuadPtr_.valid()
     && DoldQuadTimeIndex_ == db().time().timeIndex()
    )
    {
        // Face averages of the values that springDashpotTractionQuadrature uses
        auto& DoldQuad = compactListListCRef(DoldQuadPtr_());
        auto& weights = compactListListCRef
        (
            solMod.displacementLeastSquares().quadrature().faceQuadWeights()
        );
        const label start = patch().patch().start();

        forAll(DoldP, faceI)
        {
            vector sum = vector::zero;
            scalar sumWeights = 0;

            forAll(DoldQuad[faceI], pointI)
            {
                const scalar weight = weights[start + faceI][pointI];

                sum += weight*DoldQuad[faceI][pointI];
                sumWeights += weight;
            }

            DoldP[faceI] = sum/sumWeights;
        }
    }
    else if (DoldExtrapTimeIndex_ == db().time().timeIndex())
    {
        // The value that springDashpotTraction uses
        DoldP = DoldExtrap_;
    }

    // Explicit part of the dashpot traction, with dD/dt = (D - Dold)/dt
    const vectorField tractionExp
    (
        traction_
      + rDeltaT*areaRatio*((cNormal_*nn + cTangential_*(I - nn)) & DoldP)
    );

    const scalarField kEffNormal
    (
        areaRatio*(kNormal_ + rDeltaT*cNormal_)
    );
    const scalarField kEffTangential
    (
        areaRatio*(kTangential_ + rDeltaT*cTangential_)
    );

    // Gradient for the explicit traction
    refGrad() =
        solMod.tractionBoundarySnGrad(tractionExp, pressure_, patch());

    // 1/impK, as tractionBoundarySnGrad is affine in the traction
    const scalarField rImpK
    (
        n
      & (
            solMod.tractionBoundarySnGrad(tractionExp + n, pressure_, patch())
          - refGrad()
        )
    );

    // Implicit spring-dashpot: valueFraction = Keff/(Keff + impK*deltaCoeffs)
    const scalarField& deltaCoeffs = patch().deltaCoeffs();

    valueFraction() =
        kEffNormal*rImpK/(kEffNormal*rImpK + deltaCoeffs)*nn
      + kEffTangential*rImpK/(kEffTangential*rImpK + deltaCoeffs)*(I - nn);

    refValue() = vector::zero;

    solidDirectionMixedFvPatchVectorField::updateCoeffs();
}


tmp<Field<vector> >
solidSpringDashpotFvPatchVectorField::snGradTransformDiag() const
{
    const symmTensorField& f = valueFraction();

    vectorField diag(f.size());
    diag.replace(vector::X, f.component(symmTensor::XX));
    diag.replace(vector::Y, f.component(symmTensor::YY));
    diag.replace(vector::Z, f.component(symmTensor::ZZ));

    return tmp<Field<vector> >(new vectorField(diag));
}


void solidSpringDashpotFvPatchVectorField::write(Ostream& os) const
{
#ifdef OPENFOAM_ORG
    writeEntry(os, "kNormal", kNormal_);
    writeEntry(os, "kTangential", kTangential_);
    writeEntry(os, "cNormal", cNormal_);
    writeEntry(os, "cTangential", cTangential_);
    writeEntry(os, "traction", traction_);
    writeEntry(os, "pressure", pressure_);
#else
    kNormal_.writeEntry("kNormal", os);
    kTangential_.writeEntry("kTangential", os);
    cNormal_.writeEntry("cNormal", os);
    cTangential_.writeEntry("cTangential", os);
    traction_.writeEntry("traction", os);
    pressure_.writeEntry("pressure", os);
#endif

    solidDirectionMixedFvPatchVectorField::write(os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField(fvPatchVectorField, solidSpringDashpotFvPatchVectorField);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
