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

Description
    Implementation of the BDF ddt scheme: the coefficients of each order, for
    a constant or a variable time step, the start-up handling, the fvm::ddt
    and fvc::ddt members and the ddtCorr flux corrections.

Author
    David Kelly, UCD.

\*---------------------------------------------------------------------------*/

#include "bdfDdtScheme.H"
#include "bdfDdtTimeSteps.H"
#include "surfaceInterpolate.H"
#include "fvcDiv.H"
#include "fvMatrices.H"
#include "token.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace fv
{

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Type>
label bdfDdtScheme<Type>::readOrder(Istream& is)
{
    // Check for the end of the stream before reading: an ITstream reports
    // eof as soon as its last token has been read
    if (is.eof())
    {
        FatalIOErrorInFunction(is)
            << "The BDF ddt scheme requires an order (1 to 6): "
            << "e.g. \"BDF 2;\" in ddtSchemes"
            << exit(FatalIOError);
    }

    token t(is);

    if (!t.isLabel())
    {
        FatalIOErrorInFunction(is)
            << "The BDF ddt scheme requires an integer order (1 to 6), "
            << "but found: " << t.info()
            << exit(FatalIOError);
    }

    const label order = t.labelToken();

    if (order < 1 || order > 6)
    {
        FatalIOErrorInFunction(is)
            << "The order of the BDF ddt scheme must be 1 to 6, "
            << "but it is " << order << exit(FatalIOError);
    }

    return order;
}


template<class Type>
bdfDdtScheme<Type>::bdfDdtScheme(const fvMesh& mesh, Istream& is)
:
    ddtScheme<Type>(mesh, is),
    order_(readOrder(is))
{
    if (is.good() && !is.eof())
    {
        is >> this->ddtPhiCoeff_;
    }

    if (order_ >= 3 && !bdfDdtSchemeWarned)
    {
        bdfDdtSchemeWarned = true;

        WarningInFunction
            << "The " << type() << " " << order_ << " ddt scheme is not "
            << "A-stable, only A(alpha)-stable, and its stability region is "
            << "smaller for higher orders. It suits diffusion-dominated, "
            << "stiff problems; in strongly convection-dominated flow at "
            << "large Courant numbers it can be less robust than backward, "
            << "and BDF 5 and 6 are not recommended for it"
            << endl;
    }
}


// * * * * * * * * * * * * * * * Private Functions * * * * * * * * * * * * * //

template<class Type>
template<class GeoField>
const GeoField& bdfDdtScheme<Type>::level(const GeoField& vf, const label k)
{
    const GeoField* f = &vf;

    for (label i = 0; i < k; ++i)
    {
        f = &f->oldTime();
    }

    return *f;
}


template<class Type>
template<class GeoField>
void bdfDdtScheme<Type>::touch(const GeoField& vf) const
{
    level(vf, order_);

    // On a restart OpenFOAM (v2412, for example) reads the old levels
    // recursively and constructs each level below the first more than once.
    // The copy it keeps cannot register under the name an earlier copy still
    // holds, so it would not be written again, and a restart from a later
    // write time would lose that level. Register such levels again.
    for (label k = 1; k <= order_; ++k)
    {
        const GeoField& f = level(vf, k);

        if (f.registerObject() && !f.registered())
        {
            const_cast<GeoField&>(f).checkIn();
        }
    }
}


template<class Type>
template<class GeoField>
label bdfDdtScheme<Type>::levels(const GeoField& vf) const
{
    // Create the whole chain first. Accessing level 1 also shifts the old
    // times when this is a new time step, so the indices compared below are
    // those of the step being solved.
    touch(vf);

    label q = 1;

    while
    (
        q < order_
     && level(vf, q + 1).timeIndex() != level(vf, q).timeIndex()
    )
    {
        ++q;
    }

    return q;
}


template<class Type>
template<class GeoField>
label bdfDdtScheme<Type>::order(const GeoField& vf) const
{
    const label q = levels(vf);

    if (mesh().moving())
    {
        // The volumes may have fewer genuine old levels than the field, if
        // the mesh started moving after the field's history was built
        label qMoving = min(q, levels(cellVolumes()));

        // meshPhi is limited by the genuine old mesh fluxes; limit the ddt
        // terms in the same way, so that they and meshPhi share one order
        // and the conservation law holds. The mesh flux is read only once
        // it has been set on this step, when fvMesh::phi() has no side
        // effect.
        if (meshMoved())
        {
            qMoving = min(qMoving, meshFluxLevels() + 1);
        }

        return qMoving;
    }

    return q;
}


template<class Type>
const volScalarField& bdfDdtScheme<Type>::cellVolumes() const
{
    const word name("bdfDdt:V");

    volScalarField* ptr =
        mesh().thisDb().template getObjectPtr<volScalarField>(name);

    if (!ptr)
    {
        // Start the field from the volumes the previous step ended with,
        // stamped with the previous step, so that its history is one level
        // deeper than a field created now would be, like the fields', whose
        // old levels were copied before this step's update. Once the mesh
        // has moved on this step they are fvMesh's V0; before that (a ddt
        // term evaluated before the mesh update) they are the current
        // volumes, and V0 is older.
        ptr = new volScalarField
        (
            IOobject
            (
                name,
                mesh().time().timeName(),
                mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                IOobject::REGISTER
            ),
            mesh(),
            dimensionedScalar(dimVolume, Zero)
        );
        if (meshMoved())
        {
            ptr->primitiveFieldRef() = mesh().V0();
        }
        else
        {
            ptr->primitiveFieldRef() = mesh().V();
        }
        ptr->timeIndex() = mesh().time().timeIndex() - 1;
        regIOobject::store(ptr);
    }

    // Shift the old levels if this is a new step, and record the current
    // volumes: the mesh may have moved again since the last call within
    // this step
    touch(*ptr);
    ptr->primitiveFieldRef() = mesh().V();

    // After the shift, level 1 holds the volumes of the last call of the
    // previous step, which are not those that step ended with if the mesh
    // moved after that call (e.g. a final mesh correction after the FSI
    // loop). Once the mesh has moved on this step, fvMesh's V0 holds them.
    if (meshMoved())
    {
        ptr->oldTime().primitiveFieldRef() = mesh().V0();

        // Start the history of the mesh flux with that of the volumes, so
        // that meshPhi finds the old mesh fluxes it needs even if it is
        // first called on a later step. fvMesh shifts the levels once they
        // exist. The flux has been set on this step, so fvMesh::phi() has
        // no side effect here.
        touch(mesh().phi());
    }

    return *ptr;
}


template<class Type>
bool bdfDdtScheme<Type>::meshMoved() const
{
    // fvMesh::phi() would zero the mesh flux and shift its old levels if it
    // has not been set on this step, so its time index is read through
    // setPhi(), which has no side effect
    const refPtr<surfaceScalarField> tmeshPhi
    (
        const_cast<fvMesh&>(mesh()).setPhi()
    );

    return
        tmeshPhi.get()
     && tmeshPhi.get()->timeIndex() == mesh().time().timeIndex();
}


template<class Type>
label bdfDdtScheme<Type>::meshFluxLevels() const
{
    const surfaceScalarField& phi = mesh().phi();

    const label n = levels(phi);

    return level(phi, 1).timeIndex() == phi.timeIndex() ? 0 : n;
}


template<class Type>
template<class GeoField1, class GeoField2>
label bdfDdtScheme<Type>::order(const GeoField1& f1, const GeoField2& f2) const
{
    return min(order(f1), order(f2));
}


template<class Type>
template<class GeoField1, class GeoField2, class GeoField3>
label bdfDdtScheme<Type>::order
(
    const GeoField1& f1,
    const GeoField2& f2,
    const GeoField3& f3
) const
{
    return min(order(f1, f2), order(f3));
}


template<class Type>
scalarList bdfDdtScheme<Type>::variableStepWeights(const scalarList& h)
{
    const label q = h.size();

    // The positions of the time levels relative to t^(n+1), in units of the
    // current step: tau_0 = 0, tau_k = -(h_0 + ... + h_(k-1))/h_0
    scalarList tau(q + 1, Zero);

    for (label k = 1; k <= q; ++k)
    {
        tau[k] = tau[k - 1] - h[k - 1]/h[0];
    }

    // a_k = h_0 l_k'(t^(n+1)), with l_k the Lagrange basis polynomial of
    // level k; a_0 is set so that the weights sum to zero, as the
    // derivative of a constant must
    scalarList a(q + 1, Zero);

    for (label k = 1; k <= q; ++k)
    {
        scalar ak = 1/tau[k];

        for (label m = 1; m <= q; ++m)
        {
            if (m != k)
            {
                ak *= tau[m]/(tau[m] - tau[k]);
            }
        }

        a[k] = ak;
        a[0] -= ak;
    }

    return a;
}


template<class Type>
void bdfDdtScheme<Type>::warnStepRatios(const scalarList& h) const
{
    if (bdfDdtSchemeRatioWarned)
    {
        return;
    }

    // The largest step ratio h_k/h_(k+1) for which BDF q is zero-stable when
    // the ratio is kept constant, for q = 3 to 6, rounded down
    static const scalarList maxRatio({1.618, 1.280, 1.127, 1.044});

    const label q = h.size();
    const scalar limit = maxRatio[q - 3];

    for (label k = 0; k < q - 1; ++k)
    {
        const scalar ratio = h[k]/h[k + 1];

        if (ratio > limit)
        {
            bdfDdtSchemeRatioWarned = true;

            WarningInFunction
                << "At time " << mesh().time().timeName() << " a time step"
                << " of the BDF " << q << " ddt formula is " << ratio
                << " times the one before it. BDF " << q << " is zero-stable"
                << " for a constant step ratio up to " << limit << " only:"
                << " if the step keeps growing faster, the scheme becomes"
                << " unstable. Limit the growth of the time step, or use a"
                << " lower order. This warning is not repeated." << endl;

            return;
        }
    }
}


template<class Type>
scalarList bdfDdtScheme<Type>::weights(const label q) const
{
    // The step is recorded on every use, also of order 1, as on the first
    // step of a run, so that the record has no gaps
    const bdfDdtTimeSteps& timeSteps = bdfDdtTimeSteps::New(mesh().time());

    if (q == 1)
    {
        return scalarList({1, -1});
    }

    // The sizes of the q steps the formula spans, newest first
    const scalarList h(timeSteps.steps(q));

    if (q == 2)
    {
        // Variable-step BDF2, which needs only deltaT and deltaT0. These are
        // backward's coefficients, and are exactly 3/2, -2, 1/2 for a
        // constant step.
        const scalar omega = h[0]/h[1];

        return scalarList
        (
            {
                (1 + 2*omega)/(1 + omega),
                -(1 + omega),
                sqr(omega)/(1 + omega)
            }
        );
    }

    bool uniform = true;

    for (label k = 1; k < q; ++k)
    {
        if (h[k] != h[0])
        {
            uniform = false;
        }
    }

    if (!uniform)
    {
        warnStepRatios(h);

        return variableStepWeights(h);
    }

    // A constant step keeps the table, so that its results do not depend on
    // the round-off of the variable-step weights
    switch (q)
    {
        case 3:
            return scalarList({11.0/6.0, -3, 3.0/2.0, -1.0/3.0});

        case 4:
            return scalarList({25.0/12.0, -4, 3, -4.0/3.0, 1.0/4.0});

        case 5:
            return scalarList
            (
                {137.0/60.0, -5, 5, -10.0/3.0, 5.0/4.0, -1.0/5.0}
            );

        case 6:
            return scalarList
            (
                {
                    49.0/20.0, -6, 15.0/2.0, -20.0/3.0, 15.0/4.0, -6.0/5.0,
                    1.0/6.0
                }
            );

        default:
            FatalErrorInFunction
                << "No BDF coefficients for order " << q
                << exit(FatalError);
    }

    return scalarList();
}


template<class Type>
template<class GeoField>
tmp<GeoField> bdfDdtScheme<Type>::history
(
    const GeoField& vf,
    const scalarList& a,
    const bool weighted
) const
{
    touch(vf);

    tmp<GeoField> tsum(-a[1]*level(vf, 1));
    GeoField& sum = tsum.ref();

    if (!weighted)
    {
        for (label k = 2; k < a.size(); ++k)
        {
            sum -= a[k]*level(vf, k);
        }

        return tsum;
    }

    // The internal field is weighted level by level, the boundary values
    // are summed unweighted
    const volScalarField& V = cellVolumes();
    const scalarField& Vn = mesh().V();
    auto& bsum = sum.boundaryFieldRef();

    sum.primitiveFieldRef() *= level(V, 1).primitiveField()/Vn;

    for (label k = 2; k < a.size(); ++k)
    {
        sum.primitiveFieldRef() -=
            a[k]*(level(V, k).primitiveField()/Vn)
           *level(vf, k).primitiveField();

        forAll(bsum, patchi)
        {
            bsum[patchi] -= a[k]*level(vf, k).boundaryField()[patchi];
        }
    }

    return tsum;
}


template<class Type>
tmp<GeometricField<Type, fvPatchField, volMesh>> bdfDdtScheme<Type>::history
(
    const volScalarField& rho,
    const GeometricField<Type, fvPatchField, volMesh>& vf,
    const scalarList& a,
    const bool weighted
) const
{
    touch(rho);
    touch(vf);

    tmp<GeometricField<Type, fvPatchField, volMesh>> tsum
    (
        -a[1]*level(rho, 1)*level(vf, 1)
    );
    GeometricField<Type, fvPatchField, volMesh>& sum = tsum.ref();

    if (!weighted)
    {
        for (label k = 2; k < a.size(); ++k)
        {
            sum -= a[k]*level(rho, k)*level(vf, k);
        }

        return tsum;
    }

    const volScalarField& V = cellVolumes();
    const scalarField& Vn = mesh().V();
    auto& bsum = sum.boundaryFieldRef();

    sum.primitiveFieldRef() *= level(V, 1).primitiveField()/Vn;

    for (label k = 2; k < a.size(); ++k)
    {
        sum.primitiveFieldRef() -=
            a[k]*(level(V, k).primitiveField()/Vn)
           *level(rho, k).primitiveField()*level(vf, k).primitiveField();

        forAll(bsum, patchi)
        {
            bsum[patchi] -=
                a[k]*level(rho, k).boundaryField()[patchi]
               *level(vf, k).boundaryField()[patchi];
        }
    }

    return tsum;
}


template<class Type>
tmp<GeometricField<Type, fvPatchField, volMesh>> bdfDdtScheme<Type>::history
(
    const volScalarField& alpha,
    const volScalarField& rho,
    const GeometricField<Type, fvPatchField, volMesh>& vf,
    const scalarList& a,
    const bool weighted
) const
{
    touch(alpha);
    touch(rho);
    touch(vf);

    tmp<GeometricField<Type, fvPatchField, volMesh>> tsum
    (
        -a[1]*level(alpha, 1)*level(rho, 1)*level(vf, 1)
    );
    GeometricField<Type, fvPatchField, volMesh>& sum = tsum.ref();

    if (!weighted)
    {
        for (label k = 2; k < a.size(); ++k)
        {
            sum -= a[k]*level(alpha, k)*level(rho, k)*level(vf, k);
        }

        return tsum;
    }

    const volScalarField& V = cellVolumes();
    const scalarField& Vn = mesh().V();
    auto& bsum = sum.boundaryFieldRef();

    sum.primitiveFieldRef() *= level(V, 1).primitiveField()/Vn;

    for (label k = 2; k < a.size(); ++k)
    {
        sum.primitiveFieldRef() -=
            a[k]*(level(V, k).primitiveField()/Vn)
           *level(alpha, k).primitiveField()*level(rho, k).primitiveField()
           *level(vf, k).primitiveField();

        forAll(bsum, patchi)
        {
            bsum[patchi] -=
                a[k]*level(alpha, k).boundaryField()[patchi]
               *level(rho, k).boundaryField()[patchi]
               *level(vf, k).boundaryField()[patchi];
        }
    }

    return tsum;
}


template<class Type>
template<class GeoField, class Reconstruct>
tmp<GeoField> bdfDdtScheme<Type>::fluxHistory
(
    const GeoField& flux,
    const scalarList& a,
    const Reconstruct& reconstruct
) const
{
    // Levels 1 to stored are genuine; older ones are copies of the level
    // above, made because the flux was not stored that far back
    const label stored = order(flux);

    tmp<GeoField> tsum(-a[1]*level(flux, 1));

    for (label k = 2; k < a.size(); ++k)
    {
        if (k <= stored)
        {
            tsum.ref() -= a[k]*level(flux, k);
        }
        else
        {
            tsum.ref() -= a[k]*reconstruct(k);
        }
    }

    return tsum;
}


template<class Type>
IOobject bdfDdtScheme<Type>::ddtIOobject(const word& name) const
{
    return IOobject
    (
        "ddt(" + name + ')',
        mesh().time().timeName(),
        mesh()
    );
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
scalarList bdfDdtScheme<Type>::fieldWeights
(
    const GeometricField<Type, fvPatchField, volMesh>& vf
) const
{
    return weights(order(vf));
}


template<class Type>
tmp<GeometricField<Type, fvPatchField, volMesh>>
bdfDdtScheme<Type>::fvcDdt
(
    const dimensioned<Type>& dt
)
{
    tmp<GeometricField<Type, fvPatchField, volMesh>> tdtdt
    (
        tmp<GeometricField<Type, fvPatchField, volMesh>>::New
        (
            ddtIOobject(dt.name()),
            mesh(),
            dimensioned<Type>(dt.dimensions()/dimTime, Zero),
            calculatedFvPatchField<Type>::typeName
        )
    );

    if (mesh().moving())
    {
        // The rate of change of the cell integral of a constant:
        // sum_k a_k V^(n+1-k) / (dt V^(n+1))
        const volScalarField& V = cellVolumes();
        const scalarList a(weights(order(V)));
        const scalar rDeltaT = 1.0/mesh().time().deltaTValue();

        scalarField c(a[0]*mesh().V());

        for (label k = 1; k < a.size(); ++k)
        {
            c += a[k]*level(V, k).primitiveField();
        }

        tdtdt.ref().primitiveFieldRef() = (rDeltaT*dt.value())*c/mesh().V();
    }

    return tdtdt;
}


template<class Type>
tmp<GeometricField<Type, fvPatchField, volMesh>>
bdfDdtScheme<Type>::fvcDdt
(
    const GeometricField<Type, fvPatchField, volMesh>& vf
)
{
    const dimensionedScalar rDeltaT = 1.0/mesh().time().deltaT();
    const scalarList a(weights(order(vf)));

    return tmp<GeometricField<Type, fvPatchField, volMesh>>
    (
        new GeometricField<Type, fvPatchField, volMesh>
        (
            ddtIOobject(vf.name()),
            rDeltaT*(a[0]*vf - history(vf, a, mesh().moving()))
        )
    );
}


template<class Type>
tmp<GeometricField<Type, fvPatchField, volMesh>>
bdfDdtScheme<Type>::fvcDdt
(
    const dimensionedScalar& rho,
    const GeometricField<Type, fvPatchField, volMesh>& vf
)
{
    const dimensionedScalar rDeltaT = 1.0/mesh().time().deltaT();
    const scalarList a(weights(order(vf)));

    return tmp<GeometricField<Type, fvPatchField, volMesh>>
    (
        new GeometricField<Type, fvPatchField, volMesh>
        (
            ddtIOobject(rho.name() + ',' + vf.name()),
            rDeltaT*rho*(a[0]*vf - history(vf, a, mesh().moving()))
        )
    );
}


template<class Type>
tmp<GeometricField<Type, fvPatchField, volMesh>>
bdfDdtScheme<Type>::fvcDdt
(
    const volScalarField& rho,
    const GeometricField<Type, fvPatchField, volMesh>& vf
)
{
    const dimensionedScalar rDeltaT = 1.0/mesh().time().deltaT();
    const scalarList a(weights(order(rho, vf)));

    return tmp<GeometricField<Type, fvPatchField, volMesh>>
    (
        new GeometricField<Type, fvPatchField, volMesh>
        (
            ddtIOobject(rho.name() + ',' + vf.name()),
            rDeltaT*(a[0]*rho*vf - history(rho, vf, a, mesh().moving()))
        )
    );
}


template<class Type>
tmp<GeometricField<Type, fvPatchField, volMesh>>
bdfDdtScheme<Type>::fvcDdt
(
    const volScalarField& alpha,
    const volScalarField& rho,
    const GeometricField<Type, fvPatchField, volMesh>& vf
)
{
    const dimensionedScalar rDeltaT = 1.0/mesh().time().deltaT();
    const scalarList a(weights(order(alpha, rho, vf)));

    return tmp<GeometricField<Type, fvPatchField, volMesh>>
    (
        new GeometricField<Type, fvPatchField, volMesh>
        (
            ddtIOobject(alpha.name() + ',' + rho.name() + ',' + vf.name()),
            rDeltaT
           *(a[0]*alpha*rho*vf - history(alpha, rho, vf, a, mesh().moving()))
        )
    );
}


template<class Type>
tmp<fvMatrix<Type>>
bdfDdtScheme<Type>::fvmDdt
(
    const GeometricField<Type, fvPatchField, volMesh>& vf
)
{
    tmp<fvMatrix<Type>> tfvm
    (
        new fvMatrix<Type>
        (
            vf,
            vf.dimensions()*dimVol/dimTime
        )
    );

    fvMatrix<Type>& fvm = tfvm.ref();

    const scalar rDeltaT = 1.0/mesh().time().deltaTValue();
    const scalarList a(weights(order(vf)));

    fvm.diag() = (a[0]*rDeltaT)*mesh().V();

    // On a moving mesh the weighted history gives
    // sum_k (-a_k) V^(n+1-k) vf^(n+1-k)
    fvm.source() =
        rDeltaT*mesh().V()*history(vf, a, mesh().moving())().primitiveField();

    return tfvm;
}


template<class Type>
tmp<fvMatrix<Type>>
bdfDdtScheme<Type>::fvmDdt
(
    const dimensionedScalar& rho,
    const GeometricField<Type, fvPatchField, volMesh>& vf
)
{
    tmp<fvMatrix<Type>> tfvm
    (
        new fvMatrix<Type>
        (
            vf,
            rho.dimensions()*vf.dimensions()*dimVol/dimTime
        )
    );

    fvMatrix<Type>& fvm = tfvm.ref();

    const scalar rDeltaT = 1.0/mesh().time().deltaTValue();
    const scalarList a(weights(order(vf)));

    fvm.diag() = (a[0]*rDeltaT*rho.value())*mesh().V();

    fvm.source() =
        rDeltaT*rho.value()*mesh().V()
       *history(vf, a, mesh().moving())().primitiveField();

    return tfvm;
}


template<class Type>
tmp<fvMatrix<Type>>
bdfDdtScheme<Type>::fvmDdt
(
    const volScalarField& rho,
    const GeometricField<Type, fvPatchField, volMesh>& vf
)
{
    tmp<fvMatrix<Type>> tfvm
    (
        new fvMatrix<Type>
        (
            vf,
            rho.dimensions()*vf.dimensions()*dimVol/dimTime
        )
    );

    fvMatrix<Type>& fvm = tfvm.ref();

    const scalar rDeltaT = 1.0/mesh().time().deltaTValue();
    const scalarList a(weights(order(rho, vf)));

    fvm.diag() = (a[0]*rDeltaT)*rho.primitiveField()*mesh().V();

    fvm.source() =
        rDeltaT*mesh().V()
       *history(rho, vf, a, mesh().moving())().primitiveField();

    return tfvm;
}


template<class Type>
tmp<fvMatrix<Type>>
bdfDdtScheme<Type>::fvmDdt
(
    const volScalarField& alpha,
    const volScalarField& rho,
    const GeometricField<Type, fvPatchField, volMesh>& vf
)
{
    tmp<fvMatrix<Type>> tfvm
    (
        new fvMatrix<Type>
        (
            vf,
            alpha.dimensions()*rho.dimensions()*vf.dimensions()*dimVol/dimTime
        )
    );

    fvMatrix<Type>& fvm = tfvm.ref();

    const scalar rDeltaT = 1.0/mesh().time().deltaTValue();
    const scalarList a(weights(order(alpha, rho, vf)));

    fvm.diag() =
        (a[0]*rDeltaT)*alpha.primitiveField()*rho.primitiveField()*mesh().V();

    fvm.source() =
        rDeltaT*mesh().V()
       *history(alpha, rho, vf, a, mesh().moving())().primitiveField();

    return tfvm;
}


template<class Type>
tmp<typename bdfDdtScheme<Type>::fluxFieldType>
bdfDdtScheme<Type>::fvcDdtUfCorr
(
    const GeometricField<Type, fvPatchField, volMesh>& U,
    const GeometricField<Type, fvsPatchField, surfaceMesh>& Uf
)
{
    const dimensionedScalar rDeltaT = 1.0/mesh().time().deltaT();
    const scalarList a(weights(order(U)));

    return tmp<fluxFieldType>
    (
        new fluxFieldType
        (
            IOobject
            (
                "ddtCorr(" + U.name() + ',' + Uf.name() + ')',
                mesh().time().timeName(),
                mesh()
            ),
            this->fvcDdtPhiCoeff(U.oldTime(), (mesh().Sf() & Uf.oldTime()))
           *rDeltaT
           *(
                mesh().Sf()
              & (
                    fluxHistory
                    (
                        Uf,
                        a,
                        [&](const label k)
                        {
                            return fvc::interpolate(level(U, k));
                        }
                    )
                  - fvc::interpolate(history(U, a))
                )
            )
        )
    );
}


template<class Type>
tmp<typename bdfDdtScheme<Type>::fluxFieldType>
bdfDdtScheme<Type>::fvcDdtPhiCorr
(
    const GeometricField<Type, fvPatchField, volMesh>& U,
    const fluxFieldType& phi
)
{
    const dimensionedScalar rDeltaT = 1.0/mesh().time().deltaT();
    const scalarList a(weights(order(U)));

    return tmp<fluxFieldType>
    (
        new fluxFieldType
        (
            IOobject
            (
                "ddtCorr(" + U.name() + ',' + phi.name() + ')',
                mesh().time().timeName(),
                mesh()
            ),
            this->fvcDdtPhiCoeff(U.oldTime(), phi.oldTime())
           *rDeltaT
           *(
                fluxHistory
                (
                    phi,
                    a,
                    [&](const label k)
                    {
                        return fvc::dotInterpolate(mesh().Sf(), level(U, k));
                    }
                )
              - fvc::dotInterpolate(mesh().Sf(), history(U, a))
            )
        )
    );
}


template<class Type>
tmp<typename bdfDdtScheme<Type>::fluxFieldType>
bdfDdtScheme<Type>::fvcDdtUfCorr
(
    const volScalarField& rho,
    const GeometricField<Type, fvPatchField, volMesh>& U,
    const GeometricField<Type, fvsPatchField, surfaceMesh>& Uf
)
{
    const dimensionedScalar rDeltaT = 1.0/mesh().time().deltaT();
    const scalarList a(weights(order(rho, U)));

    const word name
    (
        "ddtCorr(" + rho.name() + ',' + U.name() + ',' + Uf.name() + ')'
    );

    if
    (
        U.dimensions() == dimVelocity
     && Uf.dimensions() == rho.dimensions()*dimVelocity
    )
    {
        // U is a velocity and Uf a momentum: form the old momenta rho*U
        const GeometricField<Type, fvPatchField, volMesh> rhoU0
        (
            rho.oldTime()*U.oldTime()
        );

        return tmp<fluxFieldType>
        (
            new fluxFieldType
            (
                IOobject(name, mesh().time().timeName(), mesh()),
                this->fvcDdtPhiCoeff
                (
                    rhoU0,
                    mesh().Sf() & Uf.oldTime(),
                    rho.oldTime()
                )
               *rDeltaT
               *(
                    mesh().Sf()
                  & (
                        fluxHistory
                        (
                            Uf,
                            a,
                            [&](const label k)
                            {
                                return fvc::interpolate
                                (
                                    level(rho, k)*level(U, k)
                                );
                            }
                        )
                      - fvc::interpolate(history(rho, U, a))
                    )
                )
            )
        );
    }
    else if
    (
        U.dimensions() == rho.dimensions()*dimVelocity
     && Uf.dimensions() == rho.dimensions()*dimVelocity
    )
    {
        return tmp<fluxFieldType>
        (
            new fluxFieldType
            (
                IOobject(name, mesh().time().timeName(), mesh()),
                this->fvcDdtPhiCoeff
                (
                    U.oldTime(),
                    mesh().Sf() & Uf.oldTime(),
                    rho.oldTime()
                )
               *rDeltaT
               *(
                    mesh().Sf()
                  & (
                        fluxHistory
                        (
                            Uf,
                            a,
                            [&](const label k)
                            {
                                return fvc::interpolate(level(U, k));
                            }
                        )
                      - fvc::interpolate(history(U, a))
                    )
                )
            )
        );
    }

    FatalErrorInFunction
        << "dimensions of Uf are not correct"
        << abort(FatalError);

    return fluxFieldType::null();
}


template<class Type>
tmp<typename bdfDdtScheme<Type>::fluxFieldType>
bdfDdtScheme<Type>::fvcDdtPhiCorr
(
    const volScalarField& rho,
    const GeometricField<Type, fvPatchField, volMesh>& U,
    const fluxFieldType& phi
)
{
    const dimensionedScalar rDeltaT = 1.0/mesh().time().deltaT();
    const scalarList a(weights(order(rho, U)));

    const word name
    (
        "ddtCorr(" + rho.name() + ',' + U.name() + ',' + phi.name() + ')'
    );

    if
    (
        U.dimensions() == dimVelocity
     && phi.dimensions() == rho.dimensions()*dimVelocity*dimArea
    )
    {
        // U is a velocity and phi a mass flux: form the old momenta rho*U
        const GeometricField<Type, fvPatchField, volMesh> rhoU0
        (
            rho.oldTime()*U.oldTime()
        );

        return tmp<fluxFieldType>
        (
            new fluxFieldType
            (
                IOobject(name, mesh().time().timeName(), mesh()),
                this->fvcDdtPhiCoeff(rhoU0, phi.oldTime(), rho.oldTime())
               *rDeltaT
               *(
                    fluxHistory
                    (
                        phi,
                        a,
                        [&](const label k)
                        {
                            return fvc::dotInterpolate
                            (
                                mesh().Sf(),
                                level(rho, k)*level(U, k)
                            );
                        }
                    )
                  - fvc::dotInterpolate(mesh().Sf(), history(rho, U, a))
                )
            )
        );
    }
    else if
    (
        U.dimensions() == rho.dimensions()*dimVelocity
     && phi.dimensions() == rho.dimensions()*dimVelocity*dimArea
    )
    {
        return tmp<fluxFieldType>
        (
            new fluxFieldType
            (
                IOobject(name, mesh().time().timeName(), mesh()),
                this->fvcDdtPhiCoeff(U.oldTime(), phi.oldTime(), rho.oldTime())
               *rDeltaT
               *(
                    fluxHistory
                    (
                        phi,
                        a,
                        [&](const label k)
                        {
                            return fvc::dotInterpolate
                            (
                                mesh().Sf(),
                                level(U, k)
                            );
                        }
                    )
                  - fvc::dotInterpolate(mesh().Sf(), history(U, a))
                )
            )
        );
    }

    FatalErrorInFunction
        << "dimensions of phi are not correct"
        << abort(FatalError);

    return fluxFieldType::null();
}


template<class Type>
tmp<surfaceScalarField> bdfDdtScheme<Type>::meshPhi
(
    const GeometricField<Type, fvPatchField, volMesh>& vf
)
{
    if (!mesh().moving())
    {
        // The name is given literally, as mesh().phi() is fatal on a static
        // mesh
        return surfaceScalarField::New
        (
            "meshPhi",
            IOobject::NO_REGISTER,
            mesh(),
            dimensionedScalar(dimVolume/dimTime, Zero)
        );
    }

    // The mesh flux whose divergence is the formula applied to the volumes:
    // sum_k a_k V^(n+1-k) = sum_j b_j (V^(n+1-j) - V^(n-j)),
    // b_j = a_0 + .. + a_j,
    // and the mesh flux of step n+1-j integrates to that step's change of
    // volume over its own dt, so meshPhi = sum_j b_j (dt_j/dt) meshPhi^(n+1-j)
    // over the q steps used.
    //
    // Order q uses the mesh fluxes of q - 1 old steps, so the order is also
    // limited by the genuine old levels of the mesh flux: a copied level
    // must not be weighted as an older flux. The history of the mesh flux
    // starts with that of the volumes (see cellVolumes), so this limit only
    // acts if the mesh flux has fewer levels, e.g. if no ddt term saw the
    // moved mesh before meshPhi was first called. order() applies the same
    // limit to the ddt terms once the mesh flux has been set on the step.
    const label q = order(vf);
    const surfaceScalarField& phi = mesh().phi();
    const scalarList a(weights(min(q, meshFluxLevels() + 1)));
    const scalarList h
    (
        bdfDdtTimeSteps::New(mesh().time()).steps(a.size() - 1)
    );

    scalar b = a[0];

    tmp<surfaceScalarField> tmeshPhi
    (
        new surfaceScalarField
        (
            IOobject
            (
                phi.name(),
                mesh().time().timeName(),
                mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            ),
            b*phi
        )
    );

    for (label j = 1; j < a.size() - 1; ++j)
    {
        b += a[j];

        tmeshPhi.ref() += (b*(h[j]/h[0]))*level(phi, j);
    }

    return tmeshPhi;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
