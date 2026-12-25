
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
    RBFMeshMotionSolver

Description
    Radial basis function mesh motion solver.

    By default, the interpolation error at the moving and fixed patch points
    is added to the points near these patches, so that thin cells next to
    them do not fold; "errorBlending no;" switches it off (see README.md).

Author
    David Blom, TU Delft. All rights reserved.
    NOTE: This file is distributed under the GNU General Public License (GPL).
    The phrase "All rights reserved" above is retained from the original
    source but does not limit the permissions granted by the GPL.

    Point motion of the moving patches: Željko Tuković, FSB Zagreb.

SourceFiles
    RBFMeshMotionSolver.C

\*---------------------------------------------------------------------------*/

#ifndef RBFMeshMotionSolver_H
#define RBFMeshMotionSolver_H

#include "motionSolver.H"
#include "polyMesh.H"
#include "addToRunTimeSelectionTable.H"
#include "RBFInterpolation.H"
#include "RBFCoarsening.H"
#include "TPSFunction.H"
#include "WendlandC0Function.H"
#include "WendlandC2Function.H"
#include "WendlandC4Function.H"
#include "WendlandC6Function.H"
#include "twoDPointCorrectorRBF.H"
#include <memory>
#include <assert.h>
// #include "TimeIntegrationScheme.H"

namespace Foam
{
    class RBFMeshMotionSolver : public motionSolver
    {
        protected:
            // Disallow default bitwise copy construct
            RBFMeshMotionSolver(const RBFMeshMotionSolver &);

            // Disallow default bitwise assignment
            void operator=(const RBFMeshMotionSolver &);

            //- Store motion as a field
            Field<vectorField> motionCenters;

            //- Point motion of every boundary patch, as given to setMotion
            Field<vectorField> pointMotion_;

            //- Store accumulated center motions as a volVectorField.
            //  This allows this mesh motion solver to be used
            //  in a similar way to standard motion solvers, i.e. we just access
            //  and set the cellMotion volVectorField
            volVectorField accumulatedMotionCentersField_;

            wordList staticPatches;
            labelList staticPatchIDs;
            wordList movingPatches;
            labelList movingPatchIDs;
            wordList fixedPatches;
            labelList fixedPatchIDs;

            pointField newPoints;

            std::shared_ptr<rbf::RBFCoarsening> rbf;

            labelList nbGlobalFaceCenters;
            labelList nbGlobalMovingFaceCenters;
            labelList nbGlobalStaticFaceCenters;
            labelList nbGlobalFixedFaceCenters;

            List<labelList> globalMovingPointsLabelList;

            // 2d corrector
            twoDPointCorrectorRBF twoDCorrector;
            int nbPoints;
            bool faceCellCenters;
            bool cpu;
            //- True when setMotion has supplied the current incremental motion
            bool motionCentersSet_;

            //- True once the warning about moving points held by fixed
            //  patches has been given
            mutable bool fixedMovingPointsWarned_;

            //- Return true if the patch is one of the moving patches
            bool isMovingPatch(const label patchI) const;

            //- Set the displacement of the moving patch points to the point
            //  motion given to setMotion, and of the fixed patch points to
            //  zero, consistently across processors
            void imposeMovingPatchMotion(vectorField& pointDisplacement) const;

            // Blending of the interpolation error at the boundary

                //- Blend the interpolation error at the moving and fixed
                //  patch points into the points near these patches
                bool blending_;

                //- True when errorBlending was switched on in the dictionary
                bool blendingExplicit_;

                //- Distance from the moving and fixed patches within which
                //  the error is removed completely; negative until set from
                //  the moving patch face size
                scalar blendingInnerDistance_;

                //- Distance from the moving and fixed patches beyond which
                //  the points are not corrected; negative until set from
                //  the moving patch face size
                scalar blendingOuterDistance_;

                //- Number of nearest moving and fixed patch points whose
                //  errors are averaged at each corrected point; at least two,
                //  as with one the correction jumps halfway between the
                //  patch points
                label blendingNeighbours_;

                //- True once the blending addressing has been built
                bool blendingReady_;

                //- True once the warning that the blending needs setMotion
                //  has been given
                bool blendingWarned_;

                //- Moving and fixed patch points of which this processor
                //  holds the global copy, in the order of the global list
                labelList blendingOwnedPoints_;

                //- Local points corrected by the blending
                labelList blendingPoints_;

                //- Blending factor of each corrected point: one within the
                //  inner distance, falling smoothly to zero at the outer
                //  distance
                scalarField blendingFactors_;

                //- Global moving and fixed patch points averaged at each
                //  corrected point
                labelListList blendingStencils_;

                //- Normalised inverse-distance weights of the stencil points
                List<scalarField> blendingWeights_;

            //- Mark the points of the moving patches (1) and of the fixed
            //  patches (2), and collect the prescribed motion of the moving
            //  patch points, consistently across processors
            void collectPatchPointMotion
            (
                labelList& pointType,
                vectorField& movingPointMotion
            ) const;

            //- Build the blending addressing from the current mesh
            void calcBlending();

            //- Add the interpolation error at the moving and fixed patch
            //  points, averaged with inverse-distance weights and scaled by
            //  the blending factor, to the points near these patches
            void blendBoundaryError(vectorField& pointDisplacement);

        public:
            // Runtime type information
            TypeName("RBFMeshMotionSolver");

            // Constructors

            // Construct from polyMesh
            RBFMeshMotionSolver
            (
                const polyMesh& mesh,
#if defined(OPENFOAM_ORG)
                const dictionary& msData
#elif defined(OPENFOAM_COM)
                const IOdictionary& msData
#else
                Istream& msData
#endif
            );


            // Destructor
            virtual ~RBFMeshMotionSolver();

            //- Set the motion of the boundary patches: one vectorField per
            //  patch, holding the motion of the patch points for the moving
            //  patches, whether or not faceCellCenters is set. The entries
            //  of the other patches are not used.
            void setMotion(const Field<vectorField>& pointMotion);

            // Return point location obtained from the current motion field
            virtual tmp<pointField> curPoints() const;

            // Solve for motion
            virtual void solve();

            // Update the mesh corresponding to given map
            virtual void updateMesh(const mapPolyMesh &);

            // std::shared_ptr<sdc::TimeIntegrationScheme>
            //     timeIntegrationScheme;

            bool corrector;
            int k;

            // movePoints needed for OpenFOAM
            virtual void movePoints(const pointField&)
            {}
    };
}

#endif
