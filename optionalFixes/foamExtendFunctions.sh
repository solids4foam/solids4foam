# Functions for the foam-extend checks of Allcheck and Allreplace
#------------------------------------------------------------------------------

# Return true if polyMesh::clearGeom() of the foam-extend installation deletes
# the mesh objects, so that every change of the mesh topology deletes them. This
# is so in the v4.1 release (October 2019), and not in the builds of
# foam-extend-4.1 from 20 March 2020 on. These have the same version number as
# the release, so the source itself is examined, which also works for a source
# tree without git. foam-extend-5.0 does not delete them there either.
# If the function is not found in the source, print a message and return false.
clearGeomDeletesMeshObjects()
{
    local sourceFile="$FOAM_SRC/foam/meshes/polyMesh/polyMeshClear.C"
    local answer=""

    if [ -r "$sourceFile" ]
    then
        answer=$(awk '
            # Ignore comments
            { sub(/\/\/.*/, "") }

            # Each member function lasts until the next one starts. Skip strings
            /^[^"]*polyMesh::~?[A-Za-z]+[ \t]*\(/ {
                if (answer) exit
                if (/polyMesh::clearGeom[ \t]*\(/) answer = "no"
            }
            answer && /meshObjectBase::allDelete/ { answer = "yes" }

            END { print answer }
        ' "$sourceFile")
    fi

    if [ -z "$answer" ]
    then
        echo
        echo "Cannot find the function polyMesh::clearGeom() in"
        echo "'$sourceFile',"
        echo "so meshObjectBase.H is not checked or replaced. Only the v4.1"
        echo "release of foam-extend needs it: see optionalFixes/README.md"
        echo
    fi

    [ "$answer" = "yes" ]
}
