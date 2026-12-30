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
    adaptiveStencil

Description
    Helper class for the adaptive enlargement of least-squares stencils.

    All stencils are first built with the size requested by the
    reconstruction scheme. The condition number of each least-squares system
    is then estimated and the stencils with an estimate larger than
    maxConditionNumber are enlarged. This is repeated for the enlarged
    stencils until the estimate is acceptable, the stencil has grown by
    maxExtraCells cells or there are no more cells to add. In each pass a
    stencil grows by half of the number of polynomial terms.

    An enlarged stencil keeps the cells of the stencil as first built, and
    the nearest further cells are added to them. Cells at the same distance
    as the last added cell are always added together, which keeps the
    stencils symmetric on regular meshes, so a stencil can exceed
    maxExtraCells by the remaining cells of that last group.

    The estimate does not always fall as a stencil grows. A stencil that is
    still above maxConditionNumber after maxExtraCells cells is therefore
    given the size with the lowest estimate of those tried, and a warning is
    issued.

    The condition number is estimated as the ratio of the largest and the
    smallest diagonal entry of R from the column-pivoted QR decomposition of
    the weighted least-squares matrix, with each polynomial term scaled to
    unit norm. This is a lower bound of the 2-norm condition number of the
    scaled matrix and it is much cheaper than the singular value
    decomposition. The scaling removes the contribution of the Taylor series
    scaling, so the estimate measures the quality of the stencil geometry. It
    is much smaller than the condition number of the unscaled matrix, which
    is the one written with calcConditionNumber.

    The scaling would also turn a polynomial term that holds only round-off
    of the cell centres into a direction that seems to be resolved, e.g. for
    a stencil with all cells on one line. A term is therefore taken as not
    seen by the stencil if its norm is negligible next to the norm that the
    extents of the stencil give it, and so is a direction that is negligible
    next to the largest one in the decomposition, where negligible is
    smaller by a factor of 3e-8, the square root of the round-off level.
    Such a stencil is singular or close to singular and cannot determine the
    polynomial accurately: its estimate is GREAT, it is enlarged, and the
    run stops if this holds at all of the sizes tried.

    The enlargement is decided once. The reconstruction scheme keeps the
    number of extra cells requested for each stencil and applies it again
    when the stencils are rebuilt after mesh motion, without estimating
    again. The stencils of a rigidly moved mesh are then those of the
    initial mesh. The extra cells are not written to disk, so a restarted
    run decides them again on the mesh it restarts from.

    The class is activated by the optional adaptiveStencilCoeffs dictionary:

    \verbatim
        adaptiveStencilCoeffs
        {
            // Stencils with a larger estimate are enlarged
            maxConditionNumber  100;

            // Stencils stop growing after this many cells are added
            // Default: three times the number of polynomial terms
            maxExtraCells       30;
        }
    \endverbatim

SourceFiles
    adaptiveStencil.C
    adaptiveStencilTemplates.C

Author
    Ivan Batistic, UCD.
    Philip Cardiff, UCD.

\*---------------------------------------------------------------------------*/

#ifndef adaptiveStencil_H
#define adaptiveStencil_H

#include "dictionary.H"
#include "boolList.H"
#include "labelList.H"
#include "scalarField.H"
#include "vectorField.H"
#include "FixedList.H"
#include "point.H"
#include "word.H"
#include <Eigen/Dense>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward Declarations
class fvMesh;

/*---------------------------------------------------------------------------*\
                      Class adaptiveStencil Declaration
\*---------------------------------------------------------------------------*/

class adaptiveStencil
{
    // Private data

        //- Is the adaptive enlargement active
        bool active_;

        //- Stencils with a larger condition number estimate are enlarged
        scalar maxConditionNumber_;

        //- Number of cells added to a stencil in one pass
        label extraCellsPerPass_;

        //- Stencils stop growing after this many cells are added
        label maxExtraCells_;

public:

    // Public data types

        //- Request for condition number estimates, passed to the function
        //  that assembles the least-squares systems. Estimates are
        //  calculated for the active stencils only.
        struct conditioning
        {
            //- Stencils for which the estimate is required
            const boolList& active;

            //- Condition number estimates
            scalarField& estimate;

            //- Construct from components
            conditioning(const boolList& a, scalarField& e)
            :
                active(a),
                estimate(e)
            {}
        };


    // Constructors

        //- Construct from the reconstruction scheme dictionary and the number
        //  of polynomial terms
        adaptiveStencil(const dictionary& schemeDict, const label nTerms);


    // Member Functions

        //- Is the adaptive enlargement active
        bool active() const
        {
            return active_;
        }

        //- Stencils with a larger condition number estimate are enlarged
        scalar maxConditionNumber() const
        {
            return maxConditionNumber_;
        }

        //- Estimate the condition number of the weighted least-squares
        //  matrix. Polynomial terms are stored in the rows of Q, with the
        //  given exponents, and stencil points in the columns. GREAT is
        //  returned if the stencil cannot determine the polynomial
        scalar conditionEstimate
        (
            const Eigen::MatrixXd& Q,
            const Eigen::DiagonalMatrix<double, Eigen::Dynamic>& W,
            const UList<FixedList<label, 3>>& exponents,
            const bool twoD
        ) const;

        //- Whether the square least-squares matrix R, with one polynomial
        //  term in each column, has lost rank. The terms are scaled to unit
        //  norm first, so that their scaling, e.g. by very thin cells, is
        //  not taken for a loss of rank
        static bool rankDeficient(const Eigen::MatrixXd& R);

        //- Enlarge the stencils with a poor condition number estimate.
        //  Collective: every processor must call it.
        //    calcEstimate(conditioning&) calculates the estimates of the
        //        active stencils
        //    stencilSize(label) returns the current size of a stencil
        //    setSizes(const labelUList&, const labelUList&) rebuilds the
        //        given stencils, from the stencils as first built, with the
        //        given requested sizes
        //    synchronise(labelList&) gives the stencils shared by two
        //        processors the same value on both
        //  On return extraCells holds the number of extra cells requested
        //  for each stencil and estimate the estimates of the final stencils
        template
        <
            class CalcEstimate,
            class StencilSize,
            class SetSizes,
            class Synchronise
        >
        void adapt
        (
            const word& stencilType,
            const label nStencils,
            const CalcEstimate& calcEstimate,
            const StencilSize& stencilSize,
            const SetSizes& setSizes,
            const Synchronise& synchronise,
            labelList& extraCells,
            scalarField& estimate
        ) const;

        //- Enlarge the stencils by the extra cells that adapt requested
        //  for them, after the stencils have been rebuilt. Collective:
        //  every processor must call it
        template<class StencilSize, class SetSizes>
        void reapply
        (
            const labelUList& extraCells,
            const StencilSize& stencilSize,
            const SetSizes& setSizes
        ) const;

        //- Stop because least-squares systems are singular or close to
        //  singular although the stencils are adapted: the mesh cannot
        //  support the polynomial
        void singularSystemsError
        (
            const word& stencilType,
            const label nSingular,
            const point& location,
            const label polynomialOrder
        ) const;

        //- Stop if any of the estimates that adapt returned is GREAT: the
        //  stencil cannot determine the polynomial at any of the sizes tried
        void checkEstimates
        (
            const word& stencilType,
            const scalarField& estimate,
            const vectorField& locations,
            const label polynomialOrder
        ) const;

        //- Write a field defined on cells
        static void writeCellField
        (
            const fvMesh& mesh,
            const word& name,
            const scalarField& values
        );

        //- Write a field defined on all mesh faces
        static void writeFaceField
        (
            const fvMesh& mesh,
            const word& name,
            const scalarField& values
        );
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "adaptiveStencilTemplates.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
