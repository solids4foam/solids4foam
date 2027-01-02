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
    Foam::circulationPressureFvPatchScalarField

Description
    Pressure on a patch coupled to a lumped circulation
    network. The one boundary condition for every coupling algorithm: whether
    the exchange is explicit or implicit, and of what order, is chosen in the
    "coupling" block of constant/circulationProperties, not by the BC type.

        outlet
        {
            type    circulationPressure;
            value   uniform 0;
            // network circulationProperties;   // optional: which description
            // phi     phi;                     // optional: the volumetric flux
            // inflowTotalPressure no;          // optional: see below
        }

    The patch is bound to its port by the port's "patch" entry in the network
    description. Each time the boundary is evaluated the coupler is asked to
    sample the flux and, on a new exchange, advance the network; the pressure
    returned is the one the network wants imposed there. The network works in
    Pa: the pressure is divided by the coupling rho for a kinematic p
    [m2/s2], used directly for p in Pa, and any other dimensions are an error.

    Backflow stabilisation: with "inflowTotalPressure yes" the network
    pressure P is the area-weighted mean over the patch instead of the value
    on every face, and each face gets

        p = P + rho*(c - mean(c)),  c = -0.5*min(u_n, 0)^2

    (divided by rho for a kinematic p), where u_n = phi/|Sf| is the normal
    velocity of the face, positive leaving the domain. Where fluid enters,
    the total pressure p + 0.5*rho*u_n^2, not the static pressure, is then
    the same on every face, as at the exit of a reservoir: a face drawing
    fluid in faster is pushed less. This is the normal part of the
    backflow-stabilised traction of Esmaily Moghadam et al. (2011) with
    beta = 0.5, applied through the pressure, so the velocity condition,
    e.g. pressureInletOutletVelocity, is unchanged; it is the correction of
    the backflowStabilisedOutletPressure condition, with the network
    pressure as the mean instead of a fixed p0. Where the flow through
    the patch is uniform, c - mean(c) is zero. c and its derivative are
    continuous where a face changes between inflow and outflow, so no
    smoothing parameter is needed.

    The network, and the flux it is given, are the same as without the
    option, but the patch is no longer at a uniform pressure. The power the
    fluid delivers through the patch exceeds the power P*Q the network
    receives by D = rho*sum((c - mean(c))*u_n*|Sf|) >= 0, because c does
    not decrease with u_n: the option only removes energy. With the velocity
    normal on entering faces, as pressureInletOutletVelocity gives, D is at
    least the kinetic energy carried in through them when the net flow
    leaves the domain, and at least the fraction 1 - A_in/A of it when the
    net flow enters, A_in being the entering part of the patch area A.

    phi is the flux of the latest pressure correction, the one the coupler
    samples, so within a time step c lags by one corrector; it is consistent
    once the outer iteration has converged, and so are the energy statements
    above, which hold for the flux c is computed from. With unconverged
    outer correctors, e.g. a single one, the work done with the final flux
    can differ, and the option can then add energy. On a moving mesh
    pimpleFoam and pimpleFluid hold phi relative to the mesh motion, so u_n
    is the velocity of the fluid across the face. newtonIcoFluid treats the
    patch pressure as fixed in its Jacobian, so with the option the
    dependence of the face pressures on the flux is left out there (an
    approximate Jacobian); its residual evaluates the condition in full.

    Reference:
        Esmaily Moghadam, M., Bazilevs, Y., Hsia, T.-Y., Vignon-Clementel,
        I. E., Marsden, A. L. (2011). A comparison of outlet boundary
        treatments for prevention of backflow divergence with relevance to
        blood flow simulations. Computational Mechanics 48, 277-291.

Author
    David Kelly, UCD.

\*---------------------------------------------------------------------------*/

#ifndef circulationPressureFvPatchScalarField_H
#define circulationPressureFvPatchScalarField_H

#include "fixedValueFvPatchFields.H"
#include "Switch.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
            Class circulationPressureFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class circulationPressureFvPatchScalarField
:
    public fixedValueFvPatchScalarField
{
    // Private Data

        //- Name of the network description dictionary in constant/
        //  (default: circulationProperties)
        word propertiesName_;

        //- Name of the volumetric flux the coupler samples
        word phiName_;

        //- Impose the network pressure as the patch mean, with the total
        //  pressure uniform over the faces where fluid enters (default: no)
        Switch inflowTotalPressure_;


public:

    //- Runtime type information
    TypeName("circulationPressure");


    // Constructors

        //- Construct from patch and internal field
        circulationPressureFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        circulationPressureFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given circulationPressureFvPatchScalarField
        //  onto a new patch
        circulationPressureFvPatchScalarField
        (
            const circulationPressureFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy
        circulationPressureFvPatchScalarField
        (
            const circulationPressureFvPatchScalarField&
        );

        //- Construct as copy setting internal field reference
        circulationPressureFvPatchScalarField
        (
            const circulationPressureFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct and return a clone
        virtual tmp<fvPatchScalarField> clone() const
        {
            return tmp<fvPatchScalarField>
            (
                new circulationPressureFvPatchScalarField(*this)
            );
        }

        //- Construct and return a clone setting internal field reference
        virtual tmp<fvPatchScalarField> clone
        (
            const DimensionedField<scalar, volMesh>& iF
        ) const
        {
            return tmp<fvPatchScalarField>
            (
                new circulationPressureFvPatchScalarField(*this, iF)
            );
        }


    // Member Functions

        // Evaluation functions

            //- Update the coefficients associated with the patch field:
            //  sample the flux through the coupler, advancing the network
            //  on a new exchange, and impose the port pressure (divided by
            //  the coupling rho for a kinematic pressure), as the patch mean
            //  with inflowTotalPressure
            virtual void updateCoeffs();

        //- Write
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
