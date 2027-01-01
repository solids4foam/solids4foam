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
    Foam::compatibilityFunctions

Description
      Collection of small helper functions that provide a uniform API across
      different OpenFOAM variants (foam-extend, OpenFOAM.org, OpenFOAM.com).

      These wrappers centralise differences in class and function interfaces,
      allowing the main codebase to remain free of scattered #ifdefs. Typical
      helpers include:

        - tmpRef()           : access the underlying object of a tmp<T>
        - autoPtrRef()       : access the underlying object of a autoPtr<T>
        - compactListListCRef(): access CompactListList rows for read-only use
        - toCompactListList(): pack a list of lists into a CompactListList
        - boundaryFieldRef() : obtain a modifiable boundary field reference
        - makeList<T>()      : construct a List<T> from an initializer_list
        - forAllIters()      : iterate a container without naming its type
        - forAllConstIters() : as above, with const access
        - fvcD2dt2Compat()   : fvc::d2dt2 using the d2dt2Schemes entry
        - patchInternalCoeffs(), patchBoundaryCoeffs(): the coefficients of
          an fvMatrix on one patch

      Usage example:
          #include "compatibilityFunctions.H"

          auto& phi = Foam::tmpRef(tphi);
          boundaryRef(dualTraction)[patchI] = vector::zero;
          labelList ids = Foam::makeList<label>({0,1,2});

Author
    Philip Cardiff, UCD.

Partly based on
    src/OpenFOAM/include/stdFoam.H
    of OpenFOAM-v2312, whose header says:
        Copyright (C) 2017-2023 OpenCFD Ltd.
    It is distributed under the GNU General Public License, version 3 or
    (at your option) any later version.

\*---------------------------------------------------------------------------*/

#ifndef compatibilityFunctions_H
#define compatibilityFunctions_H

#include "tmp.H"
#include "autoPtr.H"
#include "CompactListList.H"
#include "GeometricFields.H"
#include "fvm.H"
#include "SubField.H"
#include "d2dt2Scheme.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// OpenFOAM.com provides forAllIters()/forAllConstIters(), which deduce the
// container type, whereas foam-extend and OpenFOAM.org offer only the
// three-argument forAllIter()/forAllConstIter(), where the container type must
// be spelled out. Spelling it out is noisy for the nested template types used
// for state storage, e.g.
//
//     forAllConstIter(HashTable<autoPtr<Field<symmTensor>>>, table, iter)
//
// so the two-argument forms are defined here for the forks that lack them,
// giving one portable spelling across all of them
#ifndef OPENFOAM_COM

    #define forAllIters(container,iter)                                        \
        for                                                                    \
        (                                                                      \
            auto iter = (container).begin();                                   \
            iter != (container).end();                                         \
            ++iter                                                             \
        )

    #define forAllConstIters(container,iter)                                   \
        for                                                                    \
        (                                                                      \
            auto iter = (container).cbegin();                                  \
            iter != (container).cend();                                        \
            ++iter                                                             \
        )

#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

    // non-const
    template<class T>
    inline T& tmpRef(tmp<T>& t)
    {
#ifdef FOAMEXTEND
        return t();     // foam-extend
#else
        return t.ref(); // foundation/esi
#endif
    }

    // const
    template<class T>
    inline const T& tmpRef(const tmp<T>& t)
    {
#ifdef FOAMEXTEND
        return t();
#else
        return t.ref();
#endif
    }

    // non-const
    template<class T>
    inline T& autoPtrRef(autoPtr<T>& t)
    {
#ifdef OPENFOAM_COM
        return t.ref(); // com
#else
        return t();     // foam-extend/org
#endif
    }

    // const
    //
    // No fork split here, unlike the non-const overload above:
    // OpenFOAM.com's autoPtr::ref() is not const, so it cannot serve a const
    // autoPtr at all. operator()() is const on every supported fork - com
    // autoPtr.H:261, foam-extend autoPtr.H:118 - and foam-extend comments
    // operator* out, so this is the one spelling that works everywhere
    template<class T>
    inline const T& autoPtrRef(const autoPtr<T>& t)
    {
        return t();
    }

    //- Return a reference for read-only CompactListList traversal
    //
    //  OpenFOAM.org and OpenFOAM.com return a const reference, as indicated
    //  by the CRef suffix. foam-extend's const CompactListList::operator[]
    //  does not compile with modern Clang, although its non-const operator[]
    //  does. The foam-extend branch therefore casts away constness solely to
    //  select the working overload.
    //
    //  Always bind the result using auto&, so it remains const on variants
    //  that support const row access. Never modify the list through the
    //  returned reference: doing so may change cached data and is undefined
    //  behaviour when the original object is genuinely const.
    //
    //  Example:
    //      auto& rows = compactListListCRef(list);
    //      const label value = rows[rowI][columnI];
    template<class T>
#ifdef FOAMEXTEND
    inline CompactListList<T>& compactListListCRef
#else
    inline const CompactListList<T>& compactListListCRef
#endif
    (
        const CompactListList<T>& list
    )
    {
#ifdef FOAMEXTEND
        return const_cast<CompactListList<T>&>(list);
#else
        return list;
#endif
    }

    // Pack a list of lists into compact storage. An autoPtr is returned
    // because CompactListList cannot be copied in OpenFOAM.org
    template<class T>
    inline autoPtr<CompactListList<T>> toCompactListList
    (
        const List<List<T>>& lists
    )
    {
        labelList sizes(lists.size());
        forAll(lists, i)
        {
            sizes[i] = lists[i].size();
        }

        autoPtr<CompactListList<T>> resultPtr(new CompactListList<T>(sizes));
        CompactListList<T>& result = autoPtrRef(resultPtr);

        forAll(lists, i)
        {
            const List<T>& src = lists[i];
            UList<T> dst = result[i];

            forAll(src, j)
            {
                dst[j] = src[j];
            }
        }

        return resultPtr;
    }

    // Non-const field → modifiable primitiveField&
    template<class Type, template<class> class PatchField, class GeoMesh>
    inline Foam::Field<Type>& primitiveFieldRef
    (
        Foam::GeometricField<Type, PatchField, GeoMesh>& fld
    )
    {
#ifdef OPENFOAM_NOT_EXTEND
        return fld.primitiveFieldRef();
#else
        return fld.internalField();
#endif
    }

    // Const field → const primitiveField&
    template<class Type, template<class> class PatchField, class GeoMesh>
    inline const Foam::Field<Type>& primitiveField
    (
        const Foam::GeometricField<Type, PatchField, GeoMesh>& fld
    )
    {
#ifdef OPENFOAM_NOT_EXTEND
        return fld.primitiveField();
#else
        return fld.internalField();
#endif
    }

    // Non-const field → modifiable Boundary&
    template<class Type, template<class> class PatchField, class GeoMesh>
#ifdef FOAMEXTEND
    inline typename
    GeometricField<Type, PatchField, GeoMesh>::GeometricBoundaryField&
#else
    inline typename GeometricField<Type, PatchField, GeoMesh>::Boundary&
#endif
    boundaryFieldRef(GeometricField<Type, PatchField, GeoMesh>& fld)
    {
#ifdef OPENFOAM_NOT_EXTEND
        return fld.boundaryFieldRef();
#else
        return fld.boundaryField();
#endif
    }

    // Provides a helper function Foam::makeList<T>() for constructing
    // Foam::List<T> objects from an initializer_list.
    // This function enables code such as
    //     labelList ids = Foam::makeList<label>({0,1,2});
    // which is supported in modern OpenFOAM via public initializer_list
    // constructors, but not in foam-extend. Using makeList() centralises
    // the difference and provides a single, portable syntax across all
    // OpenFOAM variants.
    template<class T>
    inline List<T> makeList(std::initializer_list<T> il)
    {
        List<T> L(il.size());
        label i = 0;

        for (const T& v : il)
        {
            L[i++] = v;
        }

        return L; // NRVO/move on modern forks; fine for small lists regardless
    }

    // fvm::ddt(const volVectorField&) which is missing in foam-extend
    inline Foam::tmp<Foam::fvMatrix<Foam::vector>>
    fvmDdtVectorCompat(const Foam::volVectorField& D)
    {
    #ifdef FOAMEXTEND
        return Foam::fvm::ddt(const_cast<Foam::volVectorField&>(D));
    #else
        return Foam::fvm::ddt(D);
    #endif
    }

    // Return the d2dt2 scheme for the given name
    inline ITstream& d2dt2SchemeCompat(const fvMesh& mesh, const word& name)
    {
    #ifdef OPENFOAM_NOT_EXTEND
        return mesh.d2dt2Scheme(name);
    #else
        return mesh.schemesDict().d2dt2Scheme(name);
    #endif
    }

    // Explicit second time derivative using the d2dt2Schemes entry.
    // fvm::d2dt2 looks its scheme up in d2dt2Schemes, but fvc::d2dt2 uses
    // ddtSchemes, except in OpenFOAM.com v2612 and later; so this function is
    // used in place of fvc::d2dt2 for the inertia terms of the momentum
    // equation, keeping their explicit and implicit forms consistent (#502)
    template<class Type>
    inline tmp<GeometricField<Type, fvPatchField, volMesh>> fvcD2dt2Compat
    (
        const GeometricField<Type, fvPatchField, volMesh>& vf
    )
    {
        tmp<fv::d2dt2Scheme<Type>> tscheme
        (
            fv::d2dt2Scheme<Type>::New
            (
                vf.mesh(),
                d2dt2SchemeCompat(vf.mesh(), "d2dt2(" + vf.name() + ')')
            )
        );

        return tmpRef(tscheme).fvcD2dt2(vf);
    }

    // As above, for the (rho, vf) form
    template<class Type>
    inline tmp<GeometricField<Type, fvPatchField, volMesh>> fvcD2dt2Compat
    (
        const volScalarField& rho,
        const GeometricField<Type, fvPatchField, volMesh>& vf
    )
    {
        tmp<fv::d2dt2Scheme<Type>> tscheme
        (
            fv::d2dt2Scheme<Type>::New
            (
                vf.mesh(),
                d2dt2SchemeCompat
                (
                    vf.mesh(), "d2dt2(" + rho.name() + ',' + vf.name() + ')'
                )
            )
        );

        return tmpRef(tscheme).fvcD2dt2(rho, vf);
    }

    // The internal coefficients of fvm on patch patchI, as a view whose
    // elements can be modified.
    // From OpenFOAM.com v2612, an fvMatrix stores the coefficients of all
    // patches in one flat field: internalCoeffs()[patchI] is then the
    // coefficient of one face, which compiles in some contexts but is wrong.
    // The other variants store one field per patch
    template<class Type>
    inline SubField<Type> patchInternalCoeffs
    (
        fvMatrix<Type>& fvm,
        const label patchI
    )
    {
    #if defined(OPENFOAM_COM) && (OPENFOAM >= 2612)
        return fvm.internalCoeffs(patchI);
    #else
        return SubField<Type>(fvm.internalCoeffs()[patchI]);
    #endif
    }

    // The boundary coefficients of fvm on patch patchI: see
    // patchInternalCoeffs
    template<class Type>
    inline SubField<Type> patchBoundaryCoeffs
    (
        fvMatrix<Type>& fvm,
        const label patchI
    )
    {
    #if defined(OPENFOAM_COM) && (OPENFOAM >= 2612)
        return fvm.boundaryCoeffs(patchI);
    #else
        return SubField<Type>(fvm.boundaryCoeffs()[patchI]);
    #endif
    }

    // Provide OpenFOAM.com ends_with function
    inline bool endsWith(const word& w, const char* s)
    {
        const auto len = std::strlen(s);
        return
            w.size() >= len
         && !w.compare(w.size() - len, word::npos, s, len);
    }

    // Provide OpenFOAM.com ends_with function
    inline bool endsWith(const word& w, const word& s)
    {
        return
            w.size() >= s.size()
         && !w.compare(w.size() - s.size(), word::npos, s);
    }

    // Return the dimensionedInternalField/internalField name
    template<class T>
    inline word internalFieldName(const fvPatchField<T>& patch)
    {
    #ifdef OPENFOAM_NOT_EXTEND
        return patch.internalField().name();
    #else
        return patch.dimensionedInternalField().name();
    #endif
    }

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
