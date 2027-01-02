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

Based on
    applications/solvers/multiphase/interFoam/UEqn.H
    of OpenFOAM-9. It has no header; that of interFoam.C says:
        Copyright (C) 2011-2021 OpenFOAM Foundation
    It is distributed under the GNU General Public License, version 3 or
    (at your option) any later version.
    It was modified for solids4foam.

\*---------------------------------------------------------------------------*/

    // MRF.correctBoundaryVelocity(U);

    fvVectorMatrix UEqn
    (
        fvm::ddt(rho, U) + fvm::div(rhoPhi, U)
      // + MRF.DDt(rho, U)
      + turbulence->divDevTau(rho, U)
     ==
       phaseChange.SU(rho, rhoPhi, U)
     // + fvModels.source(rho, U)
    );

    UEqn.relax();

    // fvConstraints.constrain(UEqn);

    if (pimple.momentumPredictor())
    {
        solve
        (
            UEqn
         ==
            fvc::reconstruct
            (
                (
                    mixture.surfaceTensionForce()
                  - ghf*fvc::snGrad(rho)
                  - fvc::snGrad(p_rgh)
                ) * mesh.magSf()
            )
        );

        // fvConstraints.constrain(U);
    }
