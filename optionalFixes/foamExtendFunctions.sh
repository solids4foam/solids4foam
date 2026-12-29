# Functions for the foam-extend checks. Allcheck and Allreplace source this file.
#------------------------------------------------------------------------------

# Return true if polyMesh::clearGeom() of the foam-extend installation deletes
# the mesh objects, so that every change of the mesh topology deletes them. This
# is so in the v4.1 release (October 2019), and not in the builds of
# foam-extend-4.1 from 20 March 2020 on. These have the same version number as
# the release, so the source itself is examined, which also works for a source
# tree without git. foam-extend-5.0 does not delete them there either.
clearGeomDeletesMeshObjects()
{
    awk '
        # Ignore comments
        { sub(/\/\/.*/, "") }

        /^void Foam::polyMesh::clearGeom\(\)/ { inFunction = 1 }
        inFunction && /meshObjectBase::allDelete/ { found = 1 }
        inFunction && /^}/ { exit }

        END { exit !found }
    ' "$FOAM_SRC/foam/meshes/polyMesh/polyMeshClear.C"
}
