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
    Foam::leastSquaresScheme

Description
    Abstract interface for run-time selectable high-order least-squares
    reconstruction schemes.

SourceFiles
    leastSquaresScheme.C

Author
    Ivan Batistic, UCD.
    Philip Cardiff, UCD.

\*---------------------------------------------------------------------------*/

#ifndef leastSquaresScheme_H
#define leastSquaresScheme_H

#include "runTimeSelectionTables.H"
#include "fvMeshQuadrature.H"
#include "leastSquaresStencil.H"
#include "processorFvPatch.H"
#include "surfaceFields.H"
#include "symmTensor3rdOrder.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                    Class leastSquaresScheme Declaration
\*---------------------------------------------------------------------------*/

class leastSquaresScheme
{
protected:

    // Protected data

        //- Const reference to the mesh
        const fvMesh& mesh_;


    // Protected Member Functions

        //- Calculate value coefficients for one cell at a specified point
        //  Stencil-cell coefficients are followed by the owner coefficient
        virtual void cellValueCoeffsAtPoint
        (
            const label cellI,
            const point& x,
            UList<scalar>& coeffs
        ) const = 0;

        //- Clear cached value coefficients (face-centre and cell-average)
        void clearValueCoeffs() const;


private:

    // Private data

        //- Owner-side value coefficients at face centres
        mutable autoPtr<CompactListList<scalar>>
            ownerFaceCentreValueCoeffsPtr_;

        //- Neighbour-side value coefficients at internal-face centres
        mutable autoPtr<CompactListList<scalar>>
            neighbourFaceCentreValueCoeffsPtr_;

        //- Cell-average value coefficients: the cell average of the
        //  polynomial reconstructed from each cell, as weights of the cell
        //  values (stencil cells followed by the owner)
        mutable autoPtr<CompactListList<scalar>> cellAverageValueCoeffsPtr_;

    // Private Member Functions

        //- Calculate and cache face-centre value coefficients
        void makeFaceCentreValueCoeffs() const;

        //- Calculate and cache cell-average value coefficients
        void makeCellAverageValueCoeffs() const;

        //- For global index return a local or remote field value
        template<class Type, class GlobalCells>
        inline Type fieldValue
        (
            const label globalCellID,
            const GlobalCells& globalCells,
            const Map<FixedList<label, 2>>& remoteLocation,
            const UList<Type>& localField,
            const List<Field<Type>>& remoteField
        ) const;

        //- Apply one owner-last value-coefficient row
        template<class Type, class GlobalCells>
        Type evaluateCellValueCoeffs
        (
            const label cellI,
            const UList<scalar>& coeffs,
            const GlobalCells& globalCells,
            const Map<FixedList<label, 2>>& remoteLocation,
            const UList<Type>& localField,
            const List<Field<Type>>& remoteField
        ) const;

        //- Evaluate owner- and neighbour-side values at face centres
        template<class Type>
        void evaluateFaceCentreValues
        (
            const GeometricField<Type, fvPatchField, volMesh>& vf,
            GeometricField<Type, fvsPatchField, surfaceMesh>& ownerValues,
            GeometricField<Type, fvsPatchField, surfaceMesh>& neighbourValues
        ) const;

        //- Evaluate the cell averages of the reconstructed field
        template<class Type>
        tmp<GeometricField<Type, fvPatchField, volMesh>>
        evaluateCellAverageValues
        (
            const GeometricField<Type, fvPatchField, volMesh>& vf
        ) const;

        //- Disallow default bitwise copy construct
        leastSquaresScheme(const leastSquaresScheme&);

        //- Disallow default bitwise assignment
        void operator=(const leastSquaresScheme&);


public:

    //- Runtime type information
    TypeName("leastSquaresScheme");


    // Declare run-time constructor selection table

        declareRunTimeSelectionTable
        (
            autoPtr,
            leastSquaresScheme,
            dictionary,
            (
                const fvMesh& mesh,
                const boolList& includePatchInStencils,
                const dictionary& dict
            ),
            (mesh, includePatchInStencils, dict)
        );


    // Selectors

        //- Create a least-squares reconstruction scheme
        static autoPtr<leastSquaresScheme> New
        (
            const fvMesh& mesh,
            const boolList& includePatchInStencils,
            const dictionary& dict
        );


    // Static Member Functions

        //- Check that the mesh is supported by the high-order
        //  reconstruction: planar 2-D meshes with an empty z direction,
        //  and 3-D meshes. Axisymmetric (wedge) meshes are not supported.
        static void checkMeshSupported(const fvMesh& mesh);

        //- Fill xPow[n] with x to the power n, for n from 0 to
        //  xPow.size() - 1, by repeated multiplication
        static void integerPowers(const scalar x, UList<scalar>& xPow);

        //- Fill dPow[cmpt] with the integer powers of component cmpt of d
        static void componentPowers
        (
            const vector& d,
            FixedList<scalarList, 3>& dPow
        );


    // Constructors

        //- Construct from mesh
        explicit leastSquaresScheme(const fvMesh& mesh);


    //- Destructor
    virtual ~leastSquaresScheme();


    // Member Functions

        //- Return reference to mesh
        const fvMesh& mesh() const
        {
            return mesh_;
        }

        //- Return polynomial order of the reconstruction
        virtual label polynomialOrder() const = 0;

        //- True when the stored cell values are cell averages, false when
        //  they are point values at the cell centres
        virtual bool cellAverageUnknowns() const = 0;

        //- Return quadrature data
        virtual const fvMeshQuadrature& quadrature() const = 0;

        //- Return stencil data
        virtual const leastSquaresStencil& stencil() const = 0;

        //- Return addressing associated with face-gradient coefficients
        virtual const CompactListList<label>& faceGradStencil() const = 0;

        //- Return face-gradient reconstruction coefficients
        virtual const List<CompactListList<vector>>&
        faceGradCoeffs() const = 0;

        //- Addressing for interfaceNeighbourFaceGradCoeffsPtr(); nullptr where
        //  a scheme has none
        virtual const CompactListList<label>*
        interfaceNeighbourFaceGradStencilPtr() const
        {
            return nullptr;
        }

        //- Face-gradient coefficients of the neighbour side of the material
        //  interfaces (over interfaceNeighbourFaceGradStencilPtr()), for the
        //  high-order Jacobian; nullptr where a scheme has none
        virtual const List<CompactListList<vector>>*
        interfaceNeighbourFaceGradCoeffsPtr() const
        {
            return nullptr;
        }

        //- Return owner-side face-centre value coefficients
        const CompactListList<scalar>& ownerFaceCentreValueCoeffs() const;

        //- Return neighbour-side face-centre value coefficients
        const CompactListList<scalar>& neighbourFaceCentreValueCoeffs() const;

        //- Return cell-average value coefficients
        const CompactListList<scalar>& cellAverageValueCoeffs() const;

        //- Clear owned geometry-dependent data and coefficients
        virtual void clear() const = 0;


    // Evaluation

        //- Evaluate a scalar field reconstructed from a cell at a point
        virtual scalar valueAtPoint
        (
            const volScalarField& vf,
            const label cellID,
            const point& x
        ) const = 0;

        //- Evaluate a vector field reconstructed from a cell at a point
        virtual vector valueAtPoint
        (
            const volVectorField& vf,
            const label cellID,
            const point& x
        ) const = 0;

        //- Evaluate owner- and neighbour-side scalar values at face centres
        void faceCentreValues
        (
            const volScalarField& vf,
            surfaceScalarField& ownerValues,
            surfaceScalarField& neighbourValues
        ) const;

        //- Evaluate owner- and neighbour-side vector values at face centres
        void faceCentreValues
        (
            const volVectorField& vf,
            surfaceVectorField& ownerValues,
            surfaceVectorField& neighbourValues
        ) const;

        //- Cell averages of a scalar field reconstructed from each cell.
        //  With point values at the cell centres, the average of the cell
        //  polynomial over the cell quadrature is a fixed weighted sum of the
        //  stencil values (the weights are cached once). With cell-average
        //  unknowns, the field is returned unchanged
        tmp<volScalarField> cellAverageValues(const volScalarField& vf) const;

        //- Cell averages of a vector field reconstructed from each cell
        tmp<volVectorField> cellAverageValues(const volVectorField& vf) const;

        //- Gradient of a scalar field at face quadrature points
        virtual void fGrad
        (
            const volScalarField& vf,
            CompactListList<vector>& result
        ) const = 0;

        //- Gradient of a vector field at face quadrature points
        virtual void fGrad
        (
            const volVectorField& vf,
            CompactListList<tensor>& result
        ) const = 0;

        //- Gradient of a vector field at the face quadrature points of the
        //  neighbour side of the material interfaces: reconstructed from the
        //  neighbour's material, where fGrad() reconstructs a face between
        //  two materials from its owner's. result has a row per face, sized
        //  as the face's quadrature points for a face between two materials
        //  and empty otherwise; only those rows are written
        virtual void fGradInterfaceNeighbour
        (
            const volVectorField& vf,
            CompactListList<tensor>& result
        ) const = 0;

        //- Scalar field values at patch face quadrature points
        virtual autoPtr<CompactListList<scalar>> patchFaceQuadValues
        (
            const volScalarField& vf,
            const label patchI
        ) const = 0;

        //- Vector field values at patch face quadrature points
        virtual autoPtr<CompactListList<vector>> patchFaceQuadValues
        (
            const volVectorField& vf,
            const label patchI
        ) const = 0;

        //- Vector field values at the face quadrature points of a patch, from
        //  the polynomial of the cell next to each face. Unlike
        //  patchFaceQuadValues, which gives the values that the boundary
        //  condition prescribes, the result depends on the cell values only.
        //  Collective: every processor calls it for the same patch, whether
        //  or not it holds any of its faces
        autoPtr<CompactListList<vector>> extrapolatedPatchFaceQuadValues
        (
            const volVectorField& vf,
            const label patchI
        ) const;

        //- Cell-centre gradient of a scalar field
        virtual tmp<volVectorField> grad(const volScalarField& vf) const = 0;

        //- Cell-centre gradient of a vector field
        virtual tmp<volTensorField> grad(const volVectorField& vf) const = 0;

        //- Cell-centre second gradient of a scalar field
        virtual tmp<volSymmTensorField> secondGrad
        (
            const volScalarField& vf
        ) const = 0;

        //- Cell-centre third gradient of a scalar field
        virtual autoPtr<List<symmTensor3rdOrder>> thirdGrad
        (
            const volScalarField& vf
        ) const = 0;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
