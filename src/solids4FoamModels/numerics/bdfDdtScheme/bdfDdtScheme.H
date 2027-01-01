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
    Foam::fv::bdfDdtScheme

Description
    Implicit backward differentiation formula (BDF) ddt of order 1 to 6, for a
    constant or a variable time step.

    Usage in system/fvSchemes, where the order is 1 to 6:

        ddtSchemes
        {
            default BDF 3;
        }

    BDF 1 is the Euler scheme and BDF 2 is the backward scheme, for a constant
    or a variable time-step. This is a ddt scheme, for fvm::ddt and
    fvc::ddt; for the second time derivative, see bdfD2dt2Scheme.

    \verbatim
        ddt(phi)^(n+1) = (1/dt) sum_{k=0..q} a_k phi^(n+1-k)
    \endverbatim

    with, for a constant time step, the coefficients of each order q:

    \table
        q | a_0    | a_1 | a_2  | a_3   | a_4  | a_5  | a_6
        1 | 1      | -1  |      |       |      |      |
        2 | 3/2    | -2  | 1/2  |       |      |      |
        3 | 11/6   | -3  | 3/2  | -1/3  |      |      |
        4 | 25/12  | -4  | 3    | -4/3  | 1/4  |      |
        5 | 137/60 | -5  | 5    | -10/3 | 5/4  | -1/5 |
        6 | 49/20  | -6  | 15/2 | -20/3 | 15/4 | -6/5 | 1/6
    \endtable

    Warning: BDF 3 to BDF 6 are not A-stable, only A(alpha)-stable: their
    stability regions contain the sector |arg(-z)| < alpha but leave out a
    region around the imaginary axis, which widens with the order:

    \table
        q     | 3     | 4     | 5     | 6
        alpha | 86.0° | 73.4° | 51.8° | 17.8°
    \endtable

    BDF 7 and above are zero-unstable, hence the cap at 6. BDF 3 and 4 are
    standard for diffusion-dominated, stiff problems. In strongly
    convection-dominated flow at large Courant numbers they can be less robust
    than backward, and BDF 5 and 6 are not recommended for it. A warning is
    printed when an order of 3 or above is selected.

    Start-up. A q-th order formula needs q old time levels. Each level's time
    index records the step that filled it; a level created on demand is a copy
    of the one above and shares its index. The order used on a step is
    therefore one more than the number of consecutive distinct pairs of old
    levels, up to the maximum, so a fresh start ramps Euler, BDF2, BDF3, ...
    up to the selected order over its first steps, exactly as OpenFOAM's
    backward scheme falls back to Euler on its first step. Those start-up
    steps carry lower-order local errors, so to see the full order in a
    convergence study either supply the history - write the old-time fields
    (U_0, U_0_0, ...) into the start time, which OpenFOAM reads back with
    distinct time indices - or start from a solution whose low derivatives
    vanish at t = 0. On a static mesh a restart finds the old-time fields
    the previous run wrote and resumes at full order, also when that run was
    itself restarted; on a moving mesh it does not (see Moving meshes).
    OpenFOAM does not register again the old levels below the first that it
    reads back. They would then not be written again or, on OpenFOAM v2312,
    be written with the values they were read with, so the scheme registers
    them. Only levels of a field that is itself registered are registered
    again: the mesh flux and its old levels, which fvMesh does not register,
    are left as they are.

    Fields without stored history. A field may have fewer stored old levels
    than U, e.g. a rho derived rather than read on restart. Its copied levels
    must not be weighted as genuine older values:

    - rho and alpha, in ddt(rho, U) and ddt(alpha, rho, U) and in the flux
      corrections: the order is the lowest available across all of them, so
      it drops and ramps up again as their levels fill.
    - The old fluxes phi or Uf of the flux corrections: the order stays that
      of U, matching the momentum equation, and each flux level older than
      the stored history is reconstructed from the same level of U (or
      rho*U), so that it contributes nothing to the correction.

    Either way the first step a field exists on uses a copy of its current
    value as its previous one, as no older value is known.

    Every old level up to the maximum is created on the first step, whatever
    order that step uses, so that each is filled as the run advances. Creating
    a level only when the order first needs it would fill it with a copy of
    the level above instead of the genuine older value.

    Cost. Each field the scheme is applied to, and the fluxes of the flux
    corrections, therefore keep q old levels in memory from the first step,
    q + 1 copies of the field in all. At each write time q - 1 of them are
    written as well, which is all a restart needs: BDF 3 writes U_0 and
    U_0_0, and BDF 6 writes U_0 to U_0_0_0_0_0. On a moving mesh the cell
    volumes and the mesh flux meshPhi keep q old levels as well. Neither
    history is written: fvMesh writes meshPhi but not its old levels (see
    Restart on a moving mesh). The sizes of the last six time steps are
    written to uniform/bdfDdtTimeSteps (see Time step).

    Time step. Every order supports a variable time step, including
    adjustTimeStep yes and a change of deltaT on restart. BDF 2 uses the
    variable-step coefficients

    \verbatim
        a_0 = (1 + 2 w)/(1 + w),  a_1 = -(1 + w),  a_2 = w^2/(1 + w)
    \endverbatim

    with w = deltaT/deltaT0, which are exactly those of OpenFOAM's backward
    scheme, so BDF 2 is a drop-in replacement for backward on a static mesh.
    BDF 3 to BDF 6 use the coefficients of the time levels themselves,

    \verbatim
        a_k = dt l_k'(t^(n+1)),  k = 0..q
    \endverbatim

    with l_k the Lagrange basis polynomial of level k on the times t^(n+1),
    t^n, ..., t^(n+1-q), which are those of the table for a constant step.
    The table is used when the q steps are equal, so that the results of a
    constant step do not depend on the round-off of the general formula.

    These weights need the sizes of the last q steps, but Time records only
    the current and the previous one. The scheme therefore keeps its own
    record of the last six (bdfDdtTimeSteps), shared by all fields and mesh
    regions, and writes it at each write time to
    <time>/uniform/bdfDdtTimeSteps, with full precision, so that a restart
    continues with the exact steps. Steps older than the record, on the
    first steps of a run started from supplied old-time fields (U_0,
    U_0_0, ...) or restarted from a time written without the record, are
    taken equal to the oldest step known, i.e. constant.

    Step ratio. With a variable step, BDF 3 to BDF 6 are only zero-stable if
    the step does not grow too fast. For a step ratio w = dt^(n+1)/dt^n kept
    constant, the roots of the characteristic polynomial of the formula
    stay in the unit circle up to

    \table
        q     | 2     | 3     | 4     | 5     | 6
        w max | 2.414 | 1.618 | 1.280 | 1.127 | 1.044
    \endtable

    A step that shrinks is stable at every order. A warning is printed, at
    most once per write interval, when a ratio of two steps of a formula of
    order 3 or above exceeds the limit of that order. The limit is necessary,
    not sufficient: for an arbitrary sequence of ratios the proven bounds are
    lower, e.g. 1.476 for BDF 3 (Calvo, Grande and Grigorieff, Numer. Math.
    57, 1990). It is a warning, not an error, as the limits are for a ratio
    kept over many steps: a single larger ratio, e.g. on the step after one
    shortened to reach a write time with adjustableRunTime, does not by itself
    make the run unstable.

    With adjustTimeStep yes, the Courant-number control of OpenFOAM's solvers
    and of the solids4foam fluid models lets the step grow by a hard-coded
    factor of up to 1.2 per step. This is within the limits of BDF 3 and
    BDF 4 but beyond those of BDF 5 (1.127) and BDF 6 (1.044), so BDF 3 or
    BDF 4 is the better choice with adjustTimeStep yes.

    Restart with a changed deltaT. With adjustTimeStep no, Time takes deltaT
    from controlDict on restart and sets deltaT0 to it on the first step, so
    the step the old levels were stored with is lost. The scheme takes it
    from its record of the steps, or, if the start time has no record, from
    <startTime>/uniform/time, and every order then uses its variable-step
    weights. A change is detected to a relative tolerance of 1e-5, as
    uniform/time holds deltaT to writePrecision digits only.

    Moving meshes. On a moving mesh the formula is applied to the cell
    integral, as backward applies it with V0 and V00:

    \verbatim
        ddt(phi)^(n+1) = (1/(dt V^(n+1))) sum_{k=0..q} a_k V^(n+1-k) phi^(n+1-k)
    \endverbatim

    fvMesh keeps only two old volumes, so the scheme keeps its own: a
    registered field of cell volumes ("bdfDdt:V") that is set to the current
    volumes at every call and whose old-time levels are shifted with the
    fields'. Once the mesh has moved on a step, level 1 is set from fvMesh's
    V0, so the levels hold the volumes the previous steps ended with,
    however many times the mesh moves within a step and whether or not it
    moves again after the last ddt call of a step (as the FSI interfaces'
    additionalMeshCorrection does). A ddt term evaluated before the mesh
    has moved on a step uses the volumes of the previous step as the
    current ones; the levels are corrected once the mesh moves. Whether the
    mesh has moved is read from the time index of the mesh flux, which
    fvMesh::phi() also sets, so a ddt term evaluated after meshPhi is read
    but before the move takes level 1 from fvMesh's V0, which is then
    older; the first call after the move corrects it. As for backward,
    whose V0 is set by the move, the mesh must move on every step: on a
    step without a move, level 1 is wrong once meshPhi has been read. The
    order on a moving mesh is also limited by the number of volume levels
    available. The mesh flux of order q, returned by meshPhi, is the
    combination of the stored mesh fluxes whose divergence is the same
    formula applied to the volumes themselves,

    \verbatim
        meshPhi^(n+1) = sum_j b_j (dt^(n+1-j)/dt^(n+1)) meshPhi^(n+1-j),
        b_j = sum_{i=0..j} a_i,  j = 0..q-1
    \endverbatim

    which satisfies the geometric conservation law exactly, as the mesh flux
    of each step integrates to that step's change of volume, and is
    backward's 3/2 meshPhi - 1/2 meshPhi^0 at order 2 (its variable-step
    form too). The old levels of the mesh flux are created with the volume
    history, on the first ddt call after the mesh has moved, so meshPhi has
    them even if it is first called on a later step. Its order, and that of
    the ddt terms once the mesh flux has been set on the step, is also
    limited by the genuine old mesh fluxes, so a copied level is never
    weighted as an older flux and fvm::ddt and meshPhi share one order. The
    test application Test-bdfDdtMovingMesh
    checks the orders, the conservation law and the implicit form on a
    prescribed mesh motion, also with the mesh moved again after the last
    ddt call of each step, with ddt terms evaluated before the mesh moves
    on each step and with meshPhi first called late in the run.

    fvc::ddt of a constant has no history of its own, so it takes its order
    from the volume levels alone. While a field's own history is shorter
    than the volumes' (its first steps, if it is created after the mesh
    starts moving), that order can be above the field's. The conservation
    law a solver relies on holds between fvm::ddt(vf) and meshPhi(vf),
    which share the field's order.

    Topology changes. On a static mesh that changes topology (e.g.
    dynamicRefineFvMesh, which does not move the points) the scheme uses no
    volume history and, like backward, works on the old levels of the
    fields as OpenFOAM maps them. On a moving mesh that also changes
    topology, bdfDdt:V and its old levels are mapped like any registered
    field, so the volumes of split or merged cells are not their true old
    volumes, and the order and the conservation law are not guaranteed on
    the steps after a change (backward has the same issue with fvMesh's
    V0 and V00, which are mapped by cell label). This combination has not
    been tested.

    The flux corrections used by the pressure-velocity coupling (ddtCorr) are
    the same q-th order combination applied to the old fluxes and the old
    interpolated velocities, the direct generalisation of backward's. On a
    moving mesh the Uf form projects the old face velocities on the current
    face areas and uses the default ddtCouplingCoeff, as backward does.
    Whether this term limits the order of the pressure on a moving mesh has
    not been checked in a flow.

    Restart on a moving mesh. The volume history is not written, and of the
    mesh flux, only the current level is (OpenFOAM v2312 to v2612), so after
    a restart the order on a moving mesh ramps up from Euler again over the
    first steps, as on a fresh start, although the old levels of the fields
    and of the fluxes (U_0, Uf_0, ...) are read back and used as the order
    ramps up.

    FSI. Parts of the fluid models and FSI boundary conditions choose their
    form by the name of the ddt scheme, "Euler" or "backward": the Robin
    interface updates of pimpleFluid, fluidModel and interFluid,
    elasticWallVelocity, elasticSlipWallVelocity and the Robin coefficient of
    elasticWallPressure. With BDF they would take their Euler form or skip
    the update, so they stop with a fatal error instead (bdfFsiCheck.H) and
    BDF cannot yet be used for the fluid of an FSI case. They can take the
    weights of the scheme from fieldWeights, which would make BDF usable
    there. Fluid-only cases, on static or moving meshes, do not reach them.
    newMovingWallVelocity takes its wall velocity and acceleration from the
    weights of fieldWeights, so it can be used with BDF, as can OpenFOAM's
    movingWallVelocity, whose normal wall velocity comes from meshPhi.

    Solid models on a moving mesh (the updated-Lagrangian models) can use
    BDF for their ddt terms, which then take the same moving-mesh form as
    backward's. The BDF d2dt2 scheme is still for static meshes only and
    stops on a moving mesh, so such a model cannot use BDF for its
    acceleration.

Author
    David Kelly, UCD.

SourceFiles
    bdfDdtScheme.C
    bdfDdtSchemes.C

Partly based on
    src/finiteVolume/finiteVolume/ddtSchemes/CrankNicolsonDdtScheme/
        CrankNicolsonDdtScheme.H
    of OpenFOAM-v2012, whose header says:
        Copyright (C) 2011-2017 OpenFOAM Foundation
        Copyright (C) 2020 OpenCFD Ltd.
    It is distributed under the GNU General Public License, version 3 or
    (at your option) any later version.

\*---------------------------------------------------------------------------*/

#ifndef bdfDdtScheme_H
#define bdfDdtScheme_H

#include "ddtScheme.H"
#include "scalarList.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace fv
{

//- Whether the order 3 and above warning has been printed. It is shared by
//  every instantiation, so the warning is printed once per run, not once per
//  field type.
extern bool bdfDdtSchemeWarned;


/*---------------------------------------------------------------------------*\
                        Class bdfDdtScheme Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class bdfDdtScheme
:
    public fv::ddtScheme<Type>
{
    // Private Data

        //- Order used once enough old time levels are available
        const label order_;


    // Private Member Functions

        //- Old time level k of vf; k = 0 is vf itself. Levels are created on
        //  demand, and accessing level 1 stores the old times when the time
        //  index has moved on.
        template<class GeoField>
        static const GeoField& level(const GeoField& vf, const label k);

        //- Create every old level of vf up to order_
        template<class GeoField>
        void touch(const GeoField& vf) const;

        //- Number of consecutive old levels of vf holding distinct time
        //  indices, up to order_
        template<class GeoField>
        label levels(const GeoField& vf) const;

        //- Order usable on this step for vf: one more than the number of
        //  consecutive old levels holding distinct time indices and, on a
        //  moving mesh, than the volume levels available
        template<class GeoField>
        label order(const GeoField& vf) const;

        //- The registered field of cell volumes, set to the current volumes,
        //  with its old levels: V^(n+1-k) is level(cellVolumes(), k). Level
        //  1 is set from fvMesh's V0 once the mesh has moved on this step,
        //  and the old levels of the mesh flux are created then as well.
        const volScalarField& cellVolumes() const;

        //- Whether the mesh has moved on this time step, i.e. the mesh flux
        //  has been set on it. Checked without the side effects of
        //  fvMesh::phi().
        bool meshMoved() const;

        //- Number of genuine old levels of the mesh flux, up to order_. On
        //  the step the mesh flux is created on, its level 1 is a copy of
        //  the current flux, not the previous step's, so there are none.
        label meshFluxLevels() const;

        //- Order usable on this step for a formula involving two fields:
        //  the lower of their orders
        template<class GeoField1, class GeoField2>
        label order(const GeoField1& f1, const GeoField2& f2) const;

        //- Order usable on this step for a formula involving three fields:
        //  the lowest of their orders
        template<class GeoField1, class GeoField2, class GeoField3>
        label order
        (
            const GeoField1& f1,
            const GeoField2& f2,
            const GeoField3& f3
        ) const;

        //- Variable-step weights a_0..a_q, q = h.size(), for the step sizes
        //  h_0..h_(q-1) of the formula, newest first
        static scalarList variableStepWeights(const scalarList& h);

        //- Difference weights a_0..a_q for order q, for the sizes of the q
        //  steps the formula spans: the table for a constant step, the
        //  variable-step weights otherwise
        scalarList weights(const label q) const;

        //- The old-time part of the formula, sum_{k=1..q} (-a_k) vf^(n+1-k).
        //  With weighted (a moving mesh, vf a volume field) each level of
        //  the internal field is multiplied by V^(n+1-k)/V^(n+1); the
        //  boundary values are never weighted, as for backward.
        template<class GeoField>
        tmp<GeoField> history
        (
            const GeoField& vf,
            const scalarList& a,
            const bool weighted = false
        ) const;

        //- As history(vf), for the product rho*vf
        tmp<GeometricField<Type, fvPatchField, volMesh>> history
        (
            const volScalarField& rho,
            const GeometricField<Type, fvPatchField, volMesh>& vf,
            const scalarList& a,
            const bool weighted = false
        ) const;

        //- As history(vf), for the product alpha*rho*vf
        tmp<GeometricField<Type, fvPatchField, volMesh>> history
        (
            const volScalarField& alpha,
            const volScalarField& rho,
            const GeometricField<Type, fvPatchField, volMesh>& vf,
            const scalarList& a,
            const bool weighted = false
        ) const;

        //- As history(flux), for the old fluxes phi or Uf of the flux
        //  corrections, but each level older than the stored flux history
        //  is replaced by reconstruct(k), the flux interpolated from level
        //  k of the cell field, which contributes nothing to the correction
        template<class GeoField, class Reconstruct>
        tmp<GeoField> fluxHistory
        (
            const GeoField& flux,
            const scalarList& a,
            const Reconstruct& reconstruct
        ) const;

        //- IOobject for a returned ddt field
        IOobject ddtIOobject(const word& name) const;

        //- Read and validate the BDF order from an Istream, raising a
        //  fatal error if it is missing or not 1 to 6
        static label readOrder(Istream& is);

        //- No copy construct
        bdfDdtScheme(const bdfDdtScheme&) = delete;

        //- No copy assignment
        void operator=(const bdfDdtScheme&) = delete;


public:

    //- Runtime type information
    TypeName("BDF");


    // Constructors

        //- Construct from mesh and Istream. The order follows the scheme
        //  name, e.g. "BDF 3"; an optional ddtPhiCoeff may follow the order,
        //  as for backward.
        bdfDdtScheme(const fvMesh& mesh, Istream& is);


    // Member Functions

        //- Return mesh reference
        const fvMesh& mesh() const
        {
            return fv::ddtScheme<Type>::mesh();
        }

        //- Order selected in the scheme entry, used once enough old time
        //  levels are available
        label maxOrder() const
        {
            return order_;
        }

        //- The difference weights a_0..a_q that fvm::ddt(vf) and
        //  fvc::ddt(vf) apply on this step, for code that must use the same
        //  weights as the scheme, e.g. a time history of a flux correction.
        //  The order q is that of the step: it ramps up during start-up and
        //  is limited by the old levels of vf and, on a moving mesh, by the
        //  volume levels. On a moving mesh level k of the internal field is
        //  also weighted by V^(n+1-k)/V^(n+1), which is not included. Like
        //  the ddt terms, it creates the old levels of vf up to the order
        //  of the scheme.
        scalarList fieldWeights
        (
            const GeometricField<Type, fvPatchField, volMesh>& vf
        ) const;

        tmp<GeometricField<Type, fvPatchField, volMesh>> fvcDdt
        (
            const dimensioned<Type>&
        );

        tmp<GeometricField<Type, fvPatchField, volMesh>> fvcDdt
        (
            const GeometricField<Type, fvPatchField, volMesh>&
        );

        tmp<GeometricField<Type, fvPatchField, volMesh>> fvcDdt
        (
            const dimensionedScalar&,
            const GeometricField<Type, fvPatchField, volMesh>&
        );

        tmp<GeometricField<Type, fvPatchField, volMesh>> fvcDdt
        (
            const volScalarField&,
            const GeometricField<Type, fvPatchField, volMesh>&
        );

        tmp<GeometricField<Type, fvPatchField, volMesh>> fvcDdt
        (
            const volScalarField& alpha,
            const volScalarField& rho,
            const GeometricField<Type, fvPatchField, volMesh>& psi
        );

        tmp<fvMatrix<Type>> fvmDdt
        (
            const GeometricField<Type, fvPatchField, volMesh>&
        );

        tmp<fvMatrix<Type>> fvmDdt
        (
            const dimensionedScalar&,
            const GeometricField<Type, fvPatchField, volMesh>&
        );

        tmp<fvMatrix<Type>> fvmDdt
        (
            const volScalarField&,
            const GeometricField<Type, fvPatchField, volMesh>&
        );

        tmp<fvMatrix<Type>> fvmDdt
        (
            const volScalarField& alpha,
            const volScalarField& rho,
            const GeometricField<Type, fvPatchField, volMesh>& psi
        );

        typedef typename ddtScheme<Type>::fluxFieldType fluxFieldType;

        tmp<fluxFieldType> fvcDdtUfCorr
        (
            const GeometricField<Type, fvPatchField, volMesh>& U,
            const GeometricField<Type, fvsPatchField, surfaceMesh>& Uf
        );

        tmp<fluxFieldType> fvcDdtPhiCorr
        (
            const GeometricField<Type, fvPatchField, volMesh>& U,
            const fluxFieldType& phi
        );

        tmp<fluxFieldType> fvcDdtUfCorr
        (
            const volScalarField& rho,
            const GeometricField<Type, fvPatchField, volMesh>& U,
            const GeometricField<Type, fvsPatchField, surfaceMesh>& Uf
        );

        tmp<fluxFieldType> fvcDdtPhiCorr
        (
            const volScalarField& rho,
            const GeometricField<Type, fvPatchField, volMesh>& U,
            const fluxFieldType& phi
        );

        tmp<surfaceScalarField> meshPhi
        (
            const GeometricField<Type, fvPatchField, volMesh>&
        );
};


// The flux corrections have no meaning for a scalar "velocity"; these are
// specialised to fail, as they are for every OpenFOAM ddt scheme.

template<>
tmp<surfaceScalarField> bdfDdtScheme<scalar>::fvcDdtUfCorr
(
    const volScalarField& U,
    const surfaceScalarField& Uf
);

template<>
tmp<surfaceScalarField> bdfDdtScheme<scalar>::fvcDdtPhiCorr
(
    const volScalarField& U,
    const surfaceScalarField& phi
);

template<>
tmp<surfaceScalarField> bdfDdtScheme<scalar>::fvcDdtUfCorr
(
    const volScalarField& rho,
    const volScalarField& U,
    const surfaceScalarField& Uf
);

template<>
tmp<surfaceScalarField> bdfDdtScheme<scalar>::fvcDdtPhiCorr
(
    const volScalarField& rho,
    const volScalarField& U,
    const surfaceScalarField& phi
);


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "bdfDdtScheme.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
