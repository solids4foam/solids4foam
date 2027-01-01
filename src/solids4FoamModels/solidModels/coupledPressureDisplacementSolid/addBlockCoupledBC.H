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
    applications/solvers/coupled/MRFPorousFoam/addBlockCoupledBC.H
    of foam-extend-4.1. It has no header; that of MRFPorousFoam.C says:
        For copyright notice see file Copyright
    It is distributed under the GNU General Public License, version 3 or
    (at your option) any later version.
    It was modified for solids4foam.

\*---------------------------------------------------------------------------*/

// Hack block-coupled boundary conditions: due for rewrite
// const volScalarField nuEff = turbulence->nuEff();

forAll(DD().boundaryField(), patchI)
{
    if (DD().boundaryField()[patchI].blockCoupled())
    {
        // Insert correcting fully implicit coupling coefficient

        const labelList fc = mesh().boundary()[patchI].faceCells();

        const fvPatchVectorField& Dp = DD().boundaryField()[patchI];

        // WARNING: hacked for nuEff in viscosity
        const scalarField impKfMagSf =
            impKf_.boundaryField()[patchI]*
            mesh().magSf().boundaryField()[patchI];

        // Get boundary condition contribution to matrix diagonal
        tensorField patchDiag =
           -Dp.blockGradientInternalCoeffs()().asSquare()*impKfMagSf;

        // Get matrix diagonal
        CoeffField<vector4>::squareTypeField& blockDiag =
            DDDpEqn.diag().asSquare();

        forAll(fc, faceI)
        {
            blockDiag[fc[faceI]](0, 0) += patchDiag[faceI].xx();
            blockDiag[fc[faceI]](0, 1) += patchDiag[faceI].xy();
            blockDiag[fc[faceI]](0, 2) += patchDiag[faceI].xz();

            blockDiag[fc[faceI]](1, 0) += patchDiag[faceI].yx();
            blockDiag[fc[faceI]](1, 1) += patchDiag[faceI].yy();
            blockDiag[fc[faceI]](1, 2) += patchDiag[faceI].yz();

            blockDiag[fc[faceI]](2, 0) += patchDiag[faceI].zx();
            blockDiag[fc[faceI]](2, 1) += patchDiag[faceI].zy();
            blockDiag[fc[faceI]](2, 2) += patchDiag[faceI].zz();
        }

        // Get boundary condition contribution to matrix source
        vectorField patchSource =
            -Dp.blockGradientBoundaryCoeffs()*impKfMagSf;

        // Get matrix source
        Field<vector4>& blockSource = DDDpEqn.source();

        forAll(fc, faceI)
        {
            blockSource[fc[faceI]](0) -= patchSource[faceI](0);
            blockSource[fc[faceI]](1) -= patchSource[faceI](1);
            blockSource[fc[faceI]](2) -= patchSource[faceI](2);
        }
    }
}
