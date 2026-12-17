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
    Foam::fv::correctedGaussGrad

Description
    Gauss gradient with skewness-corrected face values, iterated towards the
    consistent (converged) gradient, after Syrakos et al. (2017),
    doi:10.1016/j.compfluid.2017.09.005.

    The Gauss gradient (1/V) sum_f S_f q_f with linearly interpolated face
    values is inconsistent (zeroth order) on skewed meshes, where the face
    centre c_f is not on the line between the cell centres. Correcting the
    face value with the interpolated gradient,

        q_f = q_f' + (c_f - c_f').(w grad(q)_P + (1 - w) grad(q)_N),

    c_f' the point of the face plane on the line P-N, makes the gradient an
    implicit function of itself. The fixed point is consistent (first-order
    gradient, second-order operators built on it); a finite number of
    iterations from the uncorrected Gauss gradient is not.

    Three choices make the fixed point consistent on general meshes:
    - normalisation: by the tensor T_P = sum_f S_f (c_f - c_P), which is exact
      for linear fields with exact face values, rather than by the volume;
      the two agree where the faces are planar (tensor, the default) or by
      V_P (volume)
    - boundary values: a value patch (fixesValue) gives its face-centre
      value; any other non-coupled patch, whose patch value is not the field
      value at the face centre, gives the value its condition implies there,
      q_P + snGrad (n.d) + grad(q)_P.(d - n (n.d)) with d = c_f - c_P. A
      mixed condition gives f refValue + (1 - f) q_g, and a directionMixed
      one f.refValue + (I - f).q_g, with f the value fraction and q_g that
      value with refGrad as the normal gradient. Pure extrapolation
      q_P + grad(q)_P.d is not offered: a cell with fewer interior faces
      than dimensions then has no unique fixed point
    - start: the stored gradient of the same name, when there is one and it
      is not zero (lagged, the default), so that one correction per call in
      an outer iteration converges with the outer iteration (Syrakos et al.,
      eq. 22); or the uncorrected Gauss gradient (gauss)

    Coupled patches (processor, cyclic) are corrected as internal faces. On
    a 2-D mesh the gradient is zero in the empty direction.

    The lagged start makes the result depend on the stored gradient as well
    as on the field, and each call advances the correction only when its
    result is assigned to the stored gradient (gradD = fvc::grad(D)). It is
    meant for segregated solvers, whose outer iterations converge the
    gradient with the solution, and needs those to converge. Where the
    gradient must be a function of the field alone, as in a Newton (PETSc
    SNES) residual, its finite-difference Jacobian, a single pass per time
    step or a function object, use start gauss with enough corrections and
    a tolerance.

Usage
    \verbatim
    gradSchemes
    {
        // nCorr relax [keyword value ...]
        grad(q)     correctedGauss 1 0.5;
        grad(T)     correctedGauss 50 0.5 tolerance 1e-8 start gauss;
        grad(U)     correctedGauss 2 0.5 normalisation volume start gauss;
        grad(V)     cellLimited correctedGauss 1 0.5 1;
    }
    \endverbatim

    nCorr corrections per call, each under-relaxed by relax (0.5 is robust;
    1 can diverge on tetrahedra), stopping early when the relative change
    max|g_new - g|/max|g_new| falls below tolerance (default 0: never).
    nCorr 0 is the uncorrected Gauss gradient, and needs start gauss. The
    keywords end at the first token that is not a word, which is left for a
    wrapping scheme such as cellLimited.

SourceFiles
    correctedGaussGrad.C
    correctedGaussGrads.C
\*---------------------------------------------------------------------------*/

#ifndef correctedGaussGrad_H
#define correctedGaussGrad_H

#include "gradScheme.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace fv
{

/*---------------------------------------------------------------------------*\
                     Class correctedGaussGrad Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class correctedGaussGrad
:
    public fv::gradScheme<Type>
{
    // Private Data

        //- Corrections per call
        label nCorr_;

        //- Under-relaxation of each correction
        scalar relax_;

        //- Relative-change tolerance (0: run nCorr corrections)
        scalar tolerance_;

        //- Normalise by sum_f S_f (c_f - c_P) (true) or by the volume
        bool tensorNormalisation_;

        //- Start from the stored gradient of the same name when found
        bool lagged_;


    // Private Member Functions

        //- No copy construct
        correctedGaussGrad(const correctedGaussGrad&) = delete;

        //- No copy assignment
        void operator=(const correctedGaussGrad&) = delete;


public:

    //- Runtime type information
    TypeName("correctedGauss");


    // Constructors

        //- Construct from mesh and Istream
        correctedGaussGrad(const fvMesh& mesh, Istream& schemeData);


    // Member Functions

        //- Return the gradient of the given field to the gradScheme::grad
        //- for optional caching
        virtual tmp
        <
            GeometricField
            <typename outerProduct<vector, Type>::type, fvPatchField, volMesh>
        > calcGrad
        (
            const GeometricField<Type, fvPatchField, volMesh>& vsf,
            const word& name
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "correctedGaussGrad.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
