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
    Foam::backflowStabilisedOutletPressureFvPatchScalarField

Description
    Outlet pressure condition with the normal part of the backflow-stabilised
    traction of Esmaily Moghadam et al. (2011), applied through the pressure:
    the pressure counterpart of backflowStabilisedOutletVelocity. It is to be
    used with an outlet velocity condition that makes the velocity normal on
    backflow faces, e.g. pressureInletOutletVelocity.

    The area-weighted mean of the patch pressure is the given p0, and each
    face gets

        p = p0 + c - mean(c),  c = -beta*min(u_n, 0)^2

    where p is the kinematic pressure and u_n = phi/|Sf| is the normal
    velocity of the face, positive leaving the domain. On outflow faces c is
    zero; on backflow faces the pressure is lowered by beta*u_n^2, so a face
    drawing fluid in faster is pushed less. With beta = 0.5, the default,
    the total pressure p + 0.5*u_n^2, not the static pressure, is uniform
    over the backflow faces, as at the exit of a reservoir; this is the
    inflowTotalPressure option of circulationPressure, where the mean is the
    pressure of a circulation network instead of p0. Where the flow through
    the patch is uniform, c - mean(c) is zero and the condition is a fixed
    pressure p0.

    Keeping the mean at p0 keeps the pressure level that drives the flow, so
    the patch is no longer at a uniform pressure. The power the fluid
    delivers through the patch then exceeds p0*Q, Q the net flux, by
    D = sum((c - mean(c))*u_n*|Sf|) (times rho), which is never negative,
    because c does not decrease with u_n: the condition only removes energy.
    With the velocity normal on the backflow faces, D is at least the
    fraction 2*beta of the kinetic energy carried in through them,
    0.5*sum(|u_n|^3*|Sf|), when the net flow leaves the domain, and at least
    the fraction 2*beta*(1 - A_in/A) of it when the net flow enters, A_in
    being the backflow part of the patch area A.

    Unlike backflowStabilisedOutletVelocity, the traction is imposed through
    the pressure, not through the viscous term, so it does not depend on the
    viscosity or on the size of the boundary cells, and the velocity
    condition, and its treatment of the outlet flux, are unchanged. c and its
    derivative are continuous where a face changes between outflow and
    backflow, so no smoothing is needed.

    Choosing a condition: without the mean, p = p0 + c, and with beta = 0.5
    this is the standard totalPressure condition, p = p0 - 0.5*|U|^2 on
    backflow faces, apart from its use of the full velocity instead of u_n.
    - totalPressure: the traction of Esmaily Moghadam et al. with beta = 0.5.
      It also stabilises backflow that is uniform over the whole outlet, by
      lowering the patch pressure, and so the mean pressure, below p0.
    - backflowStabilisedOutletPressure: where the mean outlet pressure must
      stay at p0. The correction only redistributes the pressure over the
      patch, so it gives no stabilisation where the backflow is uniform
      over the whole outlet.
    - circulationPressure with inflowTotalPressure: an opening coupled to a
      circulation network, whose pressure is then the mean.

    phi is the flux as the solver holds it when the condition is evaluated,
    that of the latest pressure correction, so within a time step c lags by
    one corrector. On a moving mesh pimpleFoam and pimpleFluid hold it
    relative to the mesh motion, so u_n is the velocity of the fluid across
    the face. The energy statements above hold for the flux c is computed
    from, so they hold for a converged time step; with unconverged outer
    correctors, e.g. a single one, the work done with the final flux can
    differ, and the condition can then add energy.

    Before phi is registered, at start-up, the condition is a fixed pressure
    p0; a flux still missing after the first time step, e.g. a misspelt phi
    name, is reported by a warning. A kinematic pressure, [m2/s2], and a
    volumetric flux are required; other dimensions stop with an error.

    newtonIcoFluid treats a pressure condition that fixes the value as fixed
    in its Jacobian, so the dependence of the face pressures on the flux is
    left out there: an approximate Jacobian, by design. The residual
    evaluates the condition in full, so a converged solution is unchanged,
    but the Newton iterations can converge more slowly under strong backflow.

    Reference:
        M. Esmaily Moghadam, Y. Bazilevs, T.-Y. Hsia, I. E. Vignon-Clementel,
        A. L. Marsden (2011). A comparison of outlet boundary treatments for
        prevention of backflow divergence with relevance to blood flow
        simulations. Comput. Mech. 48:277-291.

    Example of the boundary condition specification:
    \verbatim
    outlet
    {
        type            backflowStabilisedOutletPressure;

        // Mean kinematic pressure over the patch
        p0              0;

        // Stabilisation coefficient (default 0.5): a fraction 2*beta of the
        // backflow energy influx is cancelled; 0 gives a fixed pressure p0
        beta            0.5;

        // Optional: name of the volumetric flux (default phi)
        // phi             phi;

        value           uniform 0;
    }
    \endverbatim

SourceFiles
    backflowStabilisedOutletPressureFvPatchScalarField.C

Author
    David Kelly, UCD.

\*---------------------------------------------------------------------------*/

#ifndef backflowStabilisedOutletPressureFvPatchScalarField_H
#define backflowStabilisedOutletPressureFvPatchScalarField_H

#include "fvPatchFields.H"
#include "fixedValueFvPatchFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
       Class backflowStabilisedOutletPressureFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class backflowStabilisedOutletPressureFvPatchScalarField
:
    public fixedValueFvPatchScalarField
{
    // Private data

        //- Name of the volumetric flux
        word phiName_;

        //- Mean kinematic pressure over the patch
        scalar p0_;

        //- Stabilisation coefficient: a fraction 2*beta of the backflow
        //  kinetic energy influx is cancelled
        scalar beta_;

        //- Whether the missing flux has been reported
        bool phiWarned_;


public:

    //- Runtime type information
    TypeName("backflowStabilisedOutletPressure");


    // Constructors

        //- Construct from patch and internal field
        backflowStabilisedOutletPressureFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        backflowStabilisedOutletPressureFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given
        //  backflowStabilisedOutletPressureFvPatchScalarField onto a new
        //  patch
        backflowStabilisedOutletPressureFvPatchScalarField
        (
            const backflowStabilisedOutletPressureFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy
        backflowStabilisedOutletPressureFvPatchScalarField
        (
            const backflowStabilisedOutletPressureFvPatchScalarField&
#ifdef OPENFOAM_ORG
        ) = delete;
#else
        );

        //- Construct and return a clone
        virtual tmp<fvPatchScalarField> clone() const
        {
            return tmp<fvPatchScalarField>
            (
                new backflowStabilisedOutletPressureFvPatchScalarField(*this)
            );
        }
#endif

        //- Construct as copy setting internal field reference
        backflowStabilisedOutletPressureFvPatchScalarField
        (
            const backflowStabilisedOutletPressureFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct and return a clone setting internal field reference
        virtual tmp<fvPatchScalarField> clone
        (
            const DimensionedField<scalar, volMesh>& iF
        ) const
        {
            return tmp<fvPatchScalarField>
            (
                new backflowStabilisedOutletPressureFvPatchScalarField
                (
                    *this, iF
                )
            );
        }


    // Member functions

        // Evaluation functions

            //- Update the coefficients associated with the patch field:
            //  the face pressures from the current flux
            virtual void updateCoeffs();

        //- Write
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
