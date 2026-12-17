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

#include "correctedGaussGrad.H"
#include "gaussGrad.H"
#include "volFields.H"
#include "ITstream.H"
#include "extrapolatedCalculatedFvPatchFields.H"
#include "mixedFvPatchFields.H"
#include "directionMixedFvPatchFields.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Type>
Foam::fv::correctedGaussGrad<Type>::correctedGaussGrad
(
    const fvMesh& mesh,
    Istream& schemeData
)
:
    gradScheme<Type>(mesh),
    nCorr_(readLabel(schemeData)),
    relax_(readScalar(schemeData)),
    tolerance_(0),
    tensorNormalisation_(true),
    lagged_(true)
{
    if (nCorr_ < 0 || relax_ <= 0 || relax_ > 1)
    {
        FatalIOErrorInFunction(schemeData)
            << "correctedGauss needs nCorr >= 0 and 0 < relax <= 1, not "
            << nCorr_ << ' ' << relax_ << exit(FatalIOError);
    }

    // Keyword-value pairs, up to the first token that is not a word, which
    // is left for a wrapping scheme (e.g. the coefficient of cellLimited).
    // An ITstream from a dictionary must not be read past its end
    const ITstream* its = dynamic_cast<const ITstream*>(&schemeData);
    auto more = [&]()
    {
        return its ? its->tokenIndex() < its->size() : !schemeData.eof();
    };

    while (more())
    {
        token t(schemeData);
        if (!t.good())
        {
            break;
        }
        if (!t.isWord())
        {
            schemeData.putBack(t);
            break;
        }

        const word key(t.wordToken());
        if (!more())
        {
            FatalIOErrorInFunction(schemeData)
                << "correctedGauss: no value for " << key
                << exit(FatalIOError);
        }

        if (key == "tolerance")
        {
            tolerance_ = readScalar(schemeData);
            if (tolerance_ < 0)
            {
                FatalIOErrorInFunction(schemeData)
                    << "correctedGauss: tolerance must be >= 0, not "
                    << tolerance_ << exit(FatalIOError);
            }
            continue;
        }

        const word value(schemeData);

        auto bad = [&]()
        {
            FatalIOErrorInFunction(schemeData)
                << "correctedGauss: unknown " << key << ' ' << value
                << "; use tolerance <scalar>, normalisation tensor|volume,"
                << " start lagged|gauss" << exit(FatalIOError);
        };

        if (key == "normalisation")
        {
            if (value == "tensor")
            {
                tensorNormalisation_ = true;
            }
            else if (value == "volume")
            {
                tensorNormalisation_ = false;
            }
            else
            {
                bad();
            }
        }
        else if (key == "start")
        {
            if (value == "lagged")
            {
                lagged_ = true;
            }
            else if (value == "gauss")
            {
                lagged_ = false;
            }
            else
            {
                bad();
            }
        }
        else
        {
            bad();
        }
    }

    // With no correction, the lagged start would return the stored gradient
    // unchanged on every call
    if (nCorr_ == 0 && lagged_)
    {
        FatalIOErrorInFunction(schemeData)
            << "correctedGauss: nCorr 0 needs start gauss (it is then the"
            << " uncorrected Gauss gradient)" << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
Foam::tmp
<
    Foam::GeometricField
    <
        typename Foam::outerProduct<Foam::vector, Type>::type,
        Foam::fvPatchField,
        Foam::volMesh
    >
>
Foam::fv::correctedGaussGrad<Type>::calcGrad
(
    const GeometricField<Type, fvPatchField, volMesh>& vsf,
    const word& name
) const
{
    typedef typename outerProduct<vector, Type>::type GradType;
    typedef GeometricField<GradType, fvPatchField, volMesh> GradFieldType;

    const fvMesh& mesh = vsf.mesh();
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const vectorField& C = mesh.C().primitiveField();
    const vectorField& Cf = mesh.Cf().primitiveField();
    const vectorField& Sf = mesh.Sf().primitiveField();
    const scalarField& w = mesh.weights().primitiveField();
    const Field<Type>& q = vsf.primitiveField();

    // Normalisation: inverse of T_P = sum_f S_f (c_f - c_P), or 1/V_P
    tensorField Tinv;
    if (tensorNormalisation_)
    {
        tensorField T(mesh.nCells(), Zero);
        forAll(own, facei)
        {
            T[own[facei]] += Sf[facei]*(Cf[facei] - C[own[facei]]);
            T[nei[facei]] -= Sf[facei]*(Cf[facei] - C[nei[facei]]);
        }
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& p = mesh.boundary()[patchi];
            const labelUList& fc = p.faceCells();
            const vectorField& pSf = p.Sf();
            const vectorField& pCf = p.Cf();
            forAll(fc, i)
            {
                T[fc[i]] += pSf[i]*(pCf[i] - C[fc[i]]);
            }
        }

        // Empty directions of a 2-D mesh have no faces: make T invertible
        // there, which leaves the gradient zero in those directions
        const Vector<label>& geomD = mesh.geometricD();
        for (direction cmpt = 0; cmpt < vector::nComponents; ++cmpt)
        {
            if (geomD[cmpt] == -1)
            {
                vector e(Zero);
                e[cmpt] = 1;
                T += sqr(e);
            }
        }

        Tinv = inv(T);
    }

    // Internal-face offsets c_f - c_f'
    vectorField delta(own.size());
    forAll(own, facei)
    {
        delta[facei] =
            Cf[facei] - (w[facei]*C[own[facei]] + (1 - w[facei])*C[nei[facei]]);
    }

    // Working gradient, with coupled patches to exchange neighbour values
    tmp<GradFieldType> tGrad
    (
        new GradFieldType
        (
            IOobject
            (
                name,
                vsf.instance(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            ),
            mesh,
            dimensioned<GradType>
            (
                "zero",
                vsf.dimensions()/dimLength,
                pTraits<GradType>::zero
            ),
            extrapolatedCalculatedFvPatchField<GradType>::typeName
        )
    );
    GradFieldType& g = tGrad.ref();

    // One evaluation of the face-value Gauss sum from the gradient g
    auto gaussSum = [&](const bool correct) -> tmp<Field<GradType>>
    {
        Field<GradType> acc(mesh.nCells(), Zero);
        const Field<GradType>& gI = g.primitiveField();

        forAll(own, facei)
        {
            const label P = own[facei];
            const label N = nei[facei];
            Type qf = w[facei]*q[P] + (1 - w[facei])*q[N];
            if (correct)
            {
                qf +=
                    delta[facei]
                  & (w[facei]*gI[P] + (1 - w[facei])*gI[N]);
            }
            acc[P] += Sf[facei]*(qf - q[P]);
            acc[N] -= Sf[facei]*(qf - q[N]);
        }

        forAll(vsf.boundaryField(), patchi)
        {
            const fvPatchField<Type>& pq = vsf.boundaryField()[patchi];
            const fvPatch& p = pq.patch();
            if (p.size() == 0)
            {
                continue;
            }
            const labelUList& fc = p.faceCells();
            const vectorField& pSf = p.Sf();
            const vectorField& pCf = p.Cf();
            const Field<Type> qP(pq.patchInternalField());

            Field<Type> qb;
            if (pq.coupled())
            {
                const scalarField& pw =
                    mesh.weights().boundaryField()[patchi];
                qb = pw*qP + (1 - pw)*pq.patchNeighbourField();
                if (correct)
                {
                    const fvPatchField<GradType>& pg =
                        g.boundaryField()[patchi];
                    const vectorField Cn(p.Cn());
                    const vectorField pDelta(p.delta());
                    const vectorField dc(pCf - (Cn + (1 - pw)*pDelta));
                    const Field<GradType> gf
                    (
                        pw*pg.patchInternalField()
                      + (1 - pw)*pg.patchNeighbourField()
                    );
                    qb += dc & gf;
                }
            }
            else if (!correct)
            {
                qb = pq;
            }
            else
            {
                // The value at the face centre that the patch condition
                // implies, where its value is not that: the normal gradient
                // along n and the cell gradient tangentially. A mixed
                // condition weights this by 1 - valueFraction
                const vectorField Cn(p.Cn());
                const vectorField d(pCf - Cn);
                const vectorField n(p.nf());
                const scalarField dn(n & d);
                const vectorField dt(d - n*dn);
                const Field<GradType> gP(g.primitiveField(), fc);
                const Field<Type> qt(qP + (dt & gP));

                if (isA<mixedFvPatchField<Type>>(pq))
                {
                    const mixedFvPatchField<Type>& mpq =
                        refCast<const mixedFvPatchField<Type>>(pq);
                    const scalarField& vf = mpq.valueFraction();
                    const scalarField gradFraction(1 - vf);
                    const Field<Type> qg(qt + dn*mpq.refGrad());
                    qb = vf*mpq.refValue() + gradFraction*qg;
                }
                else if (isA<directionMixedFvPatchField<Type>>(pq))
                {
                    const directionMixedFvPatchField<Type>& dpq =
                        refCast<const directionMixedFvPatchField<Type>>(pq);
                    const symmTensorField& vf = dpq.valueFraction();
                    const symmTensorField gradFraction(I - vf);
                    const Field<Type> qg(qt + dn*dpq.refGrad());
                    qb =
                        transform(vf, dpq.refValue())
                      + transform(gradFraction, qg);
                }
                else if (pq.fixesValue())
                {
                    qb = pq;
                }
                else
                {
                    const Field<Type> sng(pq.snGrad());
                    qb = qt + dn*sng;
                }
            }

            forAll(fc, i)
            {
                acc[fc[i]] += pSf[i]*(qb[i] - qP[i]);
            }
        }

        if (tensorNormalisation_)
        {
            return tmp<Field<GradType>>(new Field<GradType>(Tinv & acc));
        }
        return tmp<Field<GradType>>
        (
            new Field<GradType>(acc/mesh.V().field())
        );
    };

    // Start: the stored gradient of the same name, or uncorrected Gauss
    bool started = false;
    if (lagged_)
    {
        if (mesh.foundObject<GradFieldType>(name))
        {
            const GradFieldType& stored =
                mesh.lookupObject<GradFieldType>(name);

            // A zero stored gradient (not yet computed) would make the
            // first corrections start from zero rather than from Gauss
            const scalar storedMax = gMax(mag(stored.primitiveField())());
            if (stored.size() == mesh.nCells() && storedMax > 0)
            {
                g.primitiveFieldRef() = stored.primitiveField();
                started = true;
            }
        }
    }
    if (!started)
    {
        g.primitiveFieldRef() = gaussSum(false);
    }
    g.correctBoundaryConditions();

    label corr = 0;
    scalar change = 0;
    for (corr = 0; corr < nCorr_; ++corr)
    {
        const Field<GradType> gNew
        (
            relax_*gaussSum(true)() + (1 - relax_)*g.primitiveField()
        );
        change =
            gMax(mag(gNew - g.primitiveField())())
           /max(gMax(mag(gNew)()), VSMALL);
        g.primitiveFieldRef() = gNew;
        g.correctBoundaryConditions();

        if (tolerance_ > 0 && change < tolerance_)
        {
            ++corr;
            break;
        }
    }

    if (debug)
    {
        Info<< "correctedGauss " << name << ": " << corr
            << " corrections, relative change " << change
            << (started ? " (lagged start)" : " (Gauss start)") << endl;
    }

    gaussGrad<Type>::correctBoundaryConditions(vsf, g);

    return tGrad;
}


// ************************************************************************* //
