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
    Foam::cellLeastSquares

Description
    Abstract base of the reconstruction schemes that construct one
    polynomial per cell, centred at the cell centre, and evaluate it at cell
    centres, face centres, face quadrature points and arbitrary points. It
    holds the implementation shared by kExactLeastSquares, whose stored cell
    values are cell averages, and pointLeastSquares, whose stored cell values
    are point values at the cell centres. The derived class states which
    through cellAverageUnknowns().

    For each cell a weighted least-squares system is solved for the
    polynomial derivatives at the cell centre from the differences between
    the stencil-cell values and the owner-cell value. With cell averages the
    basis monomials are volume-averaged and mean-free, which needs the second-
    and third-order central cell moments; with point values the monomials are
    evaluated at the cell centres and no moments are used. Everything after
    the derivative coefficients have been formed is common: evaluation of the
    polynomial, gradients at cell centres and face quadrature points, the
    treatment of prescribed-value and symmetry boundaries, and the processor
    communication.

    Reconstruction coefficients are precomputed and stored for reuse during
    the simulation. The class is not run-time selectable itself.

SourceFiles
    cellLeastSquares.C
    cellLeastSquaresTemplates.C

Author
    Ivan Batistic, UCD.
    Philip Cardiff, UCD.

\*---------------------------------------------------------------------------*/

#ifndef cellLeastSquares_H
#define cellLeastSquares_H

#include "leastSquaresScheme.H"
#include "processorFvPatch.H"
#include "symmetryPolyPatch.H"
#ifndef FOAMEXTEND
    #include "symmetryPlanePolyPatch.H"
#endif
#include "weightFunction.H"
#include "adaptiveStencil.H"
#include <Eigen/Dense>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                   Class cellLeastSquares Declaration
\*---------------------------------------------------------------------------*/

class cellLeastSquares
:
    public leastSquaresScheme
{
    // Private data

        //- Cell and face stencil pointer
        mutable autoPtr<leastSquaresStencil> stencilPtr_;

        //- Quadrature points and weights pointer
        mutable autoPtr<fvMeshQuadrature> quadraturePtr_;

        //- Weight function pointer
        mutable autoPtr<weightFunction> weightFuncPtr_;

        //- Polynomial order used for the local reconstruction
        const label polynomialOrder_;

        //- Additional cells in the cell stencil
        const label cellStencilExtraCells_;

        //- Halo depth scaling used when building the stencil
        const scalar haloDepthScale_;

        //- Scheme dictionary, from which the stencil reads its settings
        const dictionary dict_;

        //- Weight function coefficients dictionary
        const dictionary weightFunctionCoeffs_;

        //- Include patch values in the boundary reconstruction
        const boolList includePatchInStencils_;

        //- Calculate the condition number field for cells
        //  Very expensive but useful, use only for debugging purposes
        const Switch calcConditionNumber_;

        //- Adaptive enlargement of poorly conditioned stencils
        const adaptiveStencil adaptiveStencil_;

        //- Extra cells requested for each cell stencil by the adaptive
        //  enlargement. Set once the stencils have been adapted and kept
        //  when the stencils are cleared, so that the same enlargement is
        //  applied when they are built again
        mutable autoPtr<labelList> adaptedCellExtraCellsPtr_;

        //- Whether the stored face-gradient stencil includes internal faces.
        //  fGrad needs the boundary faces only; faceGradStencil() needs all
        mutable bool internalFaceGradStencil_;

        //- Whether the stored face-gradient coefficients include internal
        //  faces. fGrad needs the boundary faces only; faceGradCoeffs()
        //  needs all
        mutable bool internalFaceGradCoeffs_;

        //- Cell centre gradient coefficients
        mutable autoPtr<CompactListList<vector>> cellGradCoeffsPtr_;

        //- Cell centre second derivative tensor coefficients
        mutable autoPtr<CompactListList<symmTensor>> cellSecondGradCoeffsPtr_;

        //- Cell centre third derivative tensor coefficients
        mutable autoPtr
        <
            CompactListList<symmTensor3rdOrder>
        > cellThirdGradCoeffsPtr_;

        //- Addressing associated with face-gradient coefficients
        mutable autoPtr<CompactListList<label>> faceGradStencilPtr_;

        //- Face-gradient reconstruction coefficients
        mutable autoPtr<List<CompactListList<vector>>> faceGradCoeffsPtr_;

        //- Addressing for interfaceNeighbourFaceGradCoeffsPtr_: neighbour
        //  cell's stencil followed by the neighbour cell itself; empty for
        //  other faces
        mutable autoPtr<CompactListList<label>>
            interfaceNeighbourFaceGradStencilPtr_;

        //- Gradient coefficients at the face quadrature points of the
        //  neighbour side of the material interfaces: the neighbour cell's
        //  polynomial, over its cell stencil followed by the cell itself;
        //  empty for other faces
        mutable autoPtr<List<CompactListList<vector>>>
            interfaceNeighbourFaceGradCoeffsPtr_;

        //- Prescribed boundary quadrature-point addressing used by each face
        mutable autoPtr
        <
            List<List<FixedList<label, 2>>>
        > faceBoundaryDataStencilPtr_;

        //- Face-gradient coefficients multiplying prescribed boundary data
        mutable autoPtr
        <
            List<CompactListList<vector>>
        > faceBoundaryDataCoeffsPtr_;

        //- Cell condition number field of the least squares system
        mutable autoPtr<volScalarField> cellConditionNumberPtr_;

    // Helpers

        //- Resulting matrix from QR decomposition (Householder Method)
        struct QRSolution
        {
            Eigen::MatrixXd A;
            scalar cond = 0.0;

            //- The least-squares system has lost rank. Checked only if the
            //  stencils are adapted
            bool rankDeficient = false;
        };

        struct derivativeRows
        {
            label ixx, iyy, ixy, izz, ixz, iyz;
            label ixxx, ixxy, ixxz, ixyy, ixyz, ixzz, iyyy, iyyz, iyzz, izzz;

            derivativeRows()
            :
            ixx(-1),
            iyy(-1),
            ixy(-1),
            izz(-1),
            ixz(-1),
            iyz(-1),
            ixxx(-1),
            ixxy(-1),
            ixxz(-1),
            ixyy(-1),
            ixyz(-1),
            ixzz(-1),
            iyyy(-1),
            iyyz(-1),
            iyzz(-1),
            izzz(-1)
            {}
        };

    // Private Member Functions

        //- Return number of non-constant polynomial terms for polynomialOrder_
        label minNn() const;

        //- Calculate exponents for the non-constant Taylor expansion terms
        void generateExponents
        (
            const label N,
            DynamicList<FixedList<label, 3>>& exponents
        ) const;

        //- Return the row index for exponent (i,j,k) in the generated
        //  Taylor basis
        label rowOf
        (
            const List<FixedList<label, 3>>& exponents,
            label i,
            label j,
            label k
        ) const;

        derivativeRows calcDerivativeRows
        (
            const DynamicList<FixedList<label, 3>>& exponents,
            const bool twoD
        ) const;

        //- Return the cell condition number field
        volScalarField& cellConditionNumber() const;

        //- Make the cell condition number field
        void makeCellConditionNumber() const;

        //- Make the cell and face stencil pointer
        void makeStencils() const;

        //- Enlarge the cell stencils with a poor condition number
        void adaptStencils() const;

        //- Make the fvMeshQuadrature pointer
        void makeQuadrature() const;

        //- Make the weight function
        void makeWeightFunction() const;

        //- Calculate interpolation coefficients for the cell centres.
        //  If conditioning is requested, only the condition number estimates
        //  of the least-squares systems are calculated
        void calcCellCoeffs
        (
            adaptiveStencil::conditioning* conditioningPtr = nullptr
        ) const;

        //- Calculate the cell reconstruction gradient coefficients at a
        //  specified point, aligned with the cell stencil
        void cellGradCoeffsAtPoint
        (
            const label cellI,
            const point& x,
            UList<vector>& coeffs
        ) const;

        //- Calculate value coefficients for one cell at a specified point
        //  Stencil-cell coefficients are followed by the owner coefficient
        virtual void cellValueCoeffsAtPoint
        (
            const label cellI,
            const point& x,
            UList<scalar>& coeffs
        ) const;

        //- Make merged owner- and neighbour-cell stencils for internal faces
        //  (if internalFaces is true) and owner-cell stencils for
        //  non-coupled boundary faces
        void makeFaceGradStencil(const bool internalFaces) const;

        //- Calculate internal-face gradient coefficients at quadrature points
        //  by merging contribution from owner and neighbour side (if
        //  internalFaces is true), and one-sided coefficients for boundary
        //  faces
        void calcFaceGradCoeffs(const bool internalFaces) const;

        //- Return the face-gradient addressing used by fGrad. It is built for
        //  the boundary faces only, unless faceGradStencil() has already
        //  built it for all faces
        const CompactListList<label>& fGradStencil() const;

        //- Return the face-gradient coefficients used by fGrad. They are
        //  built for the boundary faces only, unless faceGradCoeffs() has
        //  already built them for all faces
        const List<CompactListList<vector>>& fGradCoeffs() const;

        //- Calculate the stencil and gradient coefficients at the face
        //  quadrature points of the neighbour side of the material interfaces
        void calcInterfaceNeighbourFaceGradCoeffs() const;

        //- Return prescribed boundary quadrature-point addressing
        const List<List<FixedList<label, 2>>>&
        faceBoundaryDataStencil() const;

        //- Return face-gradient coefficients for prescribed boundary data
        const List<CompactListList<vector>>&
        faceBoundaryDataCoeffs() const;

        //- Solve using QR decomposition (Householder Method)
        QRSolution QRSolve
        (
            const Eigen::MatrixXd& Q,
            const Eigen::DiagonalMatrix<double, Eigen::Dynamic>& W
        ) const;

        //- Return the cell centre gradient coefficients
        const CompactListList<vector>& cellGradCoeffs() const;

        //- Return the cell centre second derivative coefficients
        const CompactListList<symmTensor>& cellSecondGradCoeffs() const;

        //- Return the cell centre third derivative coefficients
        const CompactListList<symmTensor3rdOrder>& cellThirdGradCoeffs() const;

        //- For global index return field value. Index can refer either to local
        //  or remote field.
        template<class Type, class GlobalCells>
        inline Type fieldValue
        (
            const label globalCellID,
            const GlobalCells& globalCells,
            const Map<FixedList<label, 2>>& remoteLocation,
            const UList<Type>& localField,
            const List<Field<Type>>& remoteField
        ) const;

        //- Contract second-derivative and second-moment tensors
        static scalar secondDerivativeMomentContraction
        (
            const symmTensor& secondDerivative,
            const symmTensor& secondMoment
        );

        //- Contract third-derivative and third-moment tensors
        static scalar thirdDerivativeMomentContraction
        (
            const symmTensor3rdOrder& thirdDerivative,
            const symmTensor3rdOrder& thirdMoment
        );

        //- Evaluate a field using the reconstruction associated with one cell
        template<class Type>
        Type evaluateAtPoint
        (
            const GeometricField<Type, fvPatchField, volMesh>& vf,
            const label cellID,
            const point& x
        ) const;

        //- Calculate the first, second and third derivatives of a field at
        //  the local cell centres. The second and third derivatives are
        //  stored per field component, at index
        //  pTraits<Type>::nComponents*cellI + component, and are left empty
        //  when the polynomial order does not include them
        template<class Type>
        void cellDerivatives
        (
            const UList<Type>& vfI,
            const List<Field<Type>>& remoteField,
            Field<typename outerProduct<vector, Type>::type>& cellGrad,
            List<symmTensor>& cellSecondGrad,
            List<symmTensor3rdOrder>& cellThirdGrad
        ) const;

        //- Evaluate the gradient of the polynomial of a cell at a point from
        //  the derivatives at the cell centre (see cellDerivatives)
        template<class Type>
        inline typename outerProduct<vector, Type>::type gradAtPoint
        (
            const label cellI,
            const point& x,
            const Field<typename outerProduct<vector, Type>::type>& cellGrad,
            const List<symmTensor>& cellSecondGrad,
            const List<symmTensor3rdOrder>& cellThirdGrad
        ) const;

        //- Evaluate the field gradient at the face quadrature points. At
        //  internal and processor faces it is the average of the owner- and
        //  neighbour-cell polynomial gradients, evaluated from the
        //  derivatives at the cell centres; the other boundary faces use the
        //  stored face-gradient coefficients
        template<class Type>
        void fGrad
        (
            const GeometricField<Type, fvPatchField, volMesh>& vf,
            CompactListList
            <
                typename outerProduct<vector, Type>::type
            >& result
        ) const;

        //- Disallow default bitwise copy construct
        cellLeastSquares(const cellLeastSquares&);

        //- Disallow default bitwise assignment
        void operator=(const cellLeastSquares&);


protected:

    // Protected Constructors

        //- Construct from components
        cellLeastSquares
        (
            const fvMesh& mesh,
            const boolList& includePatchInStencils,
            const dictionary& dict
        );


public:

    //- Runtime type information
    TypeName("cellLeastSquares");


    //- Destructor
    virtual ~cellLeastSquares();


    // Member Functions

        //- Return polynomial order of the local reconstruction
        virtual label polynomialOrder() const
        {
            return polynomialOrder_;
        }

        //- Const access to the weight function
        const weightFunction& weightFunc() const
        {
            if (weightFuncPtr_.empty())
            {
                makeWeightFunction();
            }

            return autoPtrRef(weightFuncPtr_);
        }

        //- Return quadrature data
        virtual const fvMeshQuadrature& quadrature() const
        {
            if (quadraturePtr_.empty())
            {
                makeQuadrature();
            }

            return autoPtrRef(quadraturePtr_);
        }

        //- Return the cell and face stencil
        virtual const leastSquaresStencil& stencil() const;

        //- Return addressing associated with face-gradient coefficients, for
        //  all faces. If only the boundary faces have been built (by fGrad),
        //  the addressing is rebuilt and earlier references to it are invalid
        virtual const CompactListList<label>& faceGradStencil() const;

        //- Return face-gradient reconstruction coefficients, for all faces. If
        //  only the boundary faces have been built (by fGrad), the coefficients
        //  and the prescribed boundary data are rebuilt and earlier references
        //  to them are invalid
        virtual const List<CompactListList<vector>>& faceGradCoeffs() const;

        //- Neighbour-side interface face-gradient stencil, or nullptr with one
        //  material
        virtual const CompactListList<label>*
        interfaceNeighbourFaceGradStencilPtr() const;

        //- Neighbour-side interface face-gradient coefficients, or nullptr
        //  with one material
        virtual const List<CompactListList<vector>>*
        interfaceNeighbourFaceGradCoeffsPtr() const;

        //- Clear owned geometry-dependent data and coefficients
        virtual void clear() const;


    // Evaluation

        //- Evaluate a scalar field reconstructed from a cell at a point
        virtual scalar valueAtPoint
        (
            const volScalarField& vf,
            const label cellID,
            const point& x
        ) const;

        //- Evaluate a vector field reconstructed from a cell at a point
        virtual vector valueAtPoint
        (
            const volVectorField& vf,
            const label cellID,
            const point& x
        ) const;

        //- Cell centre gradient field
        template<class Type>
        tmp<GeometricField<
            typename outerProduct<vector, Type>::type,
            fvPatchField,
            volMesh
        >> grad
        (
            const GeometricField<Type, fvPatchField, volMesh>& vf
        ) const;

        //- Gradient of a scalar field at face quadrature points
        virtual void fGrad
        (
            const volScalarField& vf,
            CompactListList<vector>& result
        ) const;

        //- Gradient of a vector field at face quadrature points
        virtual void fGrad
        (
            const volVectorField& vf,
            CompactListList<tensor>& result
        ) const;

        //- Gradient of field at the face quadrature points of the neighbour
        //  side of the material interfaces. result has a row per face, sized
        //  as the face's quadrature points for a face between two materials
        //  and empty otherwise
        template<class Type>
        void fGradInterfaceNeighbour
        (
            const GeometricField<Type, fvPatchField, volMesh>& vf,
            CompactListList<typename outerProduct<vector, Type>::type>& result
        ) const;

        //- Gradient of vector field at the face quadrature points of the
        //  neighbour side of the material interfaces
        virtual void fGradInterfaceNeighbour
        (
            const volVectorField& vf,
            CompactListList<tensor>& result
        ) const;

        //- Scalar field values at patch face quadrature points
        virtual autoPtr<CompactListList<scalar>> patchFaceQuadValues
        (
            const volScalarField& vf,
            const label patchI
        ) const;

        //- Vector field values at patch face quadrature points
        virtual autoPtr<CompactListList<vector>> patchFaceQuadValues
        (
            const volVectorField& vf,
            const label patchI
        ) const;

        //- Cell-centre gradient of a scalar field
        virtual tmp<volVectorField> grad(const volScalarField& vf) const;

        //- Cell-centre gradient of a vector field
        virtual tmp<volTensorField> grad(const volVectorField& vf) const;

        //- Cell-centre second gradient of a scalar field
        virtual tmp<volSymmTensorField> secondGrad
        (
            const volScalarField& vf
        ) const;

        //- Cell-centre third gradient of a scalar field
        virtual autoPtr<List<symmTensor3rdOrder>> thirdGrad
        (
            const volScalarField& vf
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "cellLeastSquaresTemplates.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
