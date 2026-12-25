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
    Foam::highOrderPatchRemap

Description
    High-order conservative remap of face-average fields between two
    non-matching surface patches, e.g. the fluid and solid sides of a
    fluid-solid interface.

    The value on a face of the "from" patch is read as the face average of a
    smooth field. On every "from" face a polynomial of degree k is fitted by
    weighted least squares to the averages of nearby faces, under the exact
    constraint that it reproduces the average of the face itself. The value on
    a face of the "to" patch is the integral of these polynomials over its
    intersections with the "from" faces (the common refinement), divided by
    its area. Hence:

    - polynomials of degree k are transferred exactly;
    - for a smooth field the transferred face averages have an error of order
      h^(k+1), at interior faces and at the ends of an open interface;
    - the integral is conserved exactly when every "from" face is fully
      covered by the "to" patch;
    - the transfer is linear, so it is returned as addressing and weights.

    The fit is made in local tangent coordinates of each "from" face. For a
    two-dimensional case (one cell thick, faces extruded along an empty
    direction) the polynomial depends on the in-plane tangent only.

    The patches must be planar or nearly planar on the scale of a stencil:
    the faces are intersected after projection onto the plane of the "to"
    face, and the integrals are taken over the "to" face. Polynomial
    reproduction and conservation are exact for coplanar faces; between faces
    whose normals differ by an angle theta they hold to a relative error of
    order 1 - cos(theta). Curved interfaces need the true-surface geometry of
    the curved-boundary infrastructure and are not treated here. Neighbours
    whose normal differs by more than normalTolerance from that of a face
    (faces across a corner of the interface) are excluded from its stencil.

    Policy: a face of the "to" patch that is not fully covered, a pair of
    intersecting faces whose normals are not opposite or equal within the
    tolerance, or a normal gap between intersecting faces larger than
    gapTolerance times the face size, is a fatal error unless
    "incompleteCoverage warn" is set. The
    weights are never renormalised to hide missing coverage. A face whose
    stencil cannot support degree k uses the highest degree it supports; the
    number of such faces and their minimum degree are reported, with a
    warning.

    Dictionary entries (all optional):
    \verbatim
        order               3;      // polynomial degree k (0 = face-area AMI)
        emptyDirection      (0 0 0);// zero: detect a 2-D case automatically
        stencilFactor       2.0;    // stencil size / number of coefficients
        coverageTolerance   1e-8;   // relative uncovered area allowed
        normalTolerance     10;     // degrees
        gapTolerance        0.1;    // normal gap / face size
        incompleteCoverage  fatal;  // fatal | warn
    \endverbatim

SourceFiles
    highOrderPatchRemap.C
    highOrderPatchRemapTemplates.C

\*---------------------------------------------------------------------------*/

#ifdef OPENFOAM_COM

#ifndef highOrderPatchRemap_H
#define highOrderPatchRemap_H

#include "standAlonePatch.H"
#include "dictionary.H"
#include "labelList.H"
#include "scalarList.H"
#include "vectorList.H"
#include "Field.H"
#include "tmp.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class highOrderPatchRemap Declaration
\*---------------------------------------------------------------------------*/

class highOrderPatchRemap
{
public:

    //- Diagnostics of the construction
    struct diagnostics
    {
        label orderRequested;
        label minOrderUsed;
        label nReducedOrder;
        label maxStencil;
        scalar maxAbsWeight;
        scalar minCoverageTo;
        scalar maxCoverageTo;
        scalar minCoverageFrom;
        scalar uncoveredAreaTo;
        scalar uncoveredAreaFrom;
        scalar maxNormalAngle;
        scalar maxStencilNormalAngle;
        scalar maxGap;
        label nUncoveredTo;
        bool twoD;
    };


private:

    // Private data

        //- Patch the face averages are read from
        const standAlonePatch& from_;

        //- Patch the face averages are written to
        const standAlonePatch& to_;

        //- Requested polynomial degree
        const label order_;

        //- Empty direction of a two-dimensional case (zero if none)
        vector emptyDir_;

        //- Stencil size relative to the number of coefficients
        const scalar stencilFactor_;

        //- Relative uncovered area that is accepted
        const scalar coverageTol_;

        //- Normal tolerance (degrees)
        const scalar normalTol_;

        //- Largest normal gap between intersecting faces, relative to the
        //  size of the "to" face
        const scalar gapTol_;

        //- Report incomplete coverage as a warning instead of an error
        const bool warnOnly_;

        //- Face transfer: "to" face i takes sum_j weights_[i][j] times the
        //  value of "from" face addressing_[i][j]
        labelListList addressing_;
        scalarListList weights_;

        //- Degree used on each "from" face
        labelList orderUsed_;

        //- Construction diagnostics
        diagnostics diag_;


    // Private Member Functions

        //- Detect a two-dimensional (extruded) patch pair
        void detectTwoD();

        //- Build the reconstructions, the common refinement and the weights
        void calcWeights();

        //- Disallow default bitwise copy construct
        highOrderPatchRemap(const highOrderPatchRemap&);

        //- Disallow default bitwise assignment
        void operator=(const highOrderPatchRemap&);


public:

    // Constructors

        //- Construct from the two patches and the settings
        highOrderPatchRemap
        (
            const standAlonePatch& fromPatch,
            const standAlonePatch& toPatch,
            const dictionary& dict
        );


    //- Destructor
    ~highOrderPatchRemap() = default;


    // Member Functions

        //- Addressing of the face transfer ("from" faces of each "to" face)
        const labelListList& addressing() const
        {
            return addressing_;
        }

        //- Weights of the face transfer
        const scalarListList& weights() const
        {
            return weights_;
        }

        //- Polynomial degree used on each "from" face
        const labelList& orderUsed() const
        {
            return orderUsed_;
        }

        //- Construction diagnostics
        const diagnostics& diag() const
        {
            return diag_;
        }

        //- Write the diagnostics
        void writeDiagnostics(Ostream& os) const;

        //- Transfer a face-average field from the "from" to the "to" patch
        template<class Type>
        tmp<Field<Type>> transfer(const Field<Type>& fromField) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
#   include "highOrderPatchRemapTemplates.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

#endif // end of #ifdef OPENFOAM_COM

// ************************************************************************* //
