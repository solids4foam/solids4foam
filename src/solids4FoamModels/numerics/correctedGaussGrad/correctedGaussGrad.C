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

    // Optional tolerance, then keyword-value pairs. An ITstream from a
    // dictionary must not be read past its end
    const ITstream* its = dynamic_cast<const ITstream*>(&schemeData);
    auto more = [&]()
    {
        return its ? its->tokenIndex() < its->size() : !schemeData.eof();
    };

    while (more())
    {
        token t(schemeData);
        if (!t.good() || t.isPunctuation())
        {
            break;
        }
        if (t.isNumber())
        {
            tolerance_ = t.number();
            continue;
        }
        if (!t.isWord() || !more())
        {
            FatalIOErrorInFunction(schemeData)
                << "correctedGauss: expected keyword-value pairs, found "
                << t << exit(FatalIOError);
        }
        const word key(t.wordToken());
        const word value(schemeData);

        auto bad = [&]()
        {
            FatalIOErrorInFunction(schemeData)
                << "correctedGauss: unknown " << key << ' ' << value
                << "; use normalisation tensor|volume, start lagged|gauss"
                << exit(FatalIOError);
        };

        if (key == "normalisation")
        {
            if (value == "tensor") tensorNormalisation_ = true;
            else if (value == "volume") tensorNormalisation_ = false;
            else bad();
        }
        else if (key == "start")
        {
            if (value == "lagged") lagged_ = true;
            else if (value == "gauss") lagged_ = false;
            else bad();
        }
        else
        {
            bad();
        }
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
                const scalarField& pw = mesh.weights().boundaryField()[patchi];
                qb = pw*qP + (1 - pw)*pq.patchNeighbourField();
                if (correct)
                {
                    const fvPatchField<GradType>& pg = g.boundaryField()[patchi];
                    const vectorField Cn(p.Cn());
                    const vectorField cPrime(Cn + (1 - pw)*p.delta());
                    qb +=
                        (pCf - cPrime)
                      & (
                            pw*pg.patchInternalField()
                          + (1 - pw)*pg.patchNeighbourField()
                        );
                }
            }
            else if (pq.fixesValue() || !correct)
            {
                qb = pq;
            }
            else
            {
                // Value at the face centre implied by the patch condition:
                // its normal gradient along n, the cell gradient tangentially
                const vectorField d(pCf - p.Cn());
                const vectorField n(p.nf());
                const scalarField dn(n & d);
                const Field<GradType> gP(g.primitiveField(), fc);
                qb = qP + dn*pq.snGrad() + ((d - n*dn) & gP);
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
            if (stored.size() == mesh.nCells())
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
