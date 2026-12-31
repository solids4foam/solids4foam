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

\*----------------------------------------------------------------------------*/

#include "solidPointDisplacementAlongLine.H"
#include "initialMeshPoints.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "pointFields.H"
#include "OSspecific.H"
#ifdef OPENFOAM_NOT_EXTEND
    #include "volPointInterpolation.H"
#else
    #include "newLeastSquaresVolPointInterpolation.H"
#endif
#include "ListOps.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(solidPointDisplacementAlongLine, 0);

    addToRunTimeSelectionTable
    (
        functionObject,
        solidPointDisplacementAlongLine,
        dictionary
    );
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

bool Foam::solidPointDisplacementAlongLine::writeData()
{

    // Lookup the solid mesh
    const fvMesh& mesh = time_.lookupObject<fvMesh>(region_);

    if (mesh.foundObject<pointVectorField>("pointD"))
    {
        // Lookup the point displacement field
        const pointVectorField& pointD =
            mesh.lookupObject<pointVectorField>("pointD");

        // Collect pointD at the points on the line of each processor on the
        // master
        List<vectorField> procPointD(Pstream::nProcs());
        vectorField& localPointD = procPointD[Pstream::myProcNo()];
        localPointD.setSize(pointID_.size());

        forAll(pointID_, pI)
        {
            localPointD[pI] = pointD[pointID_[pI]];
        }

        Pstream::gatherList(procPointD);

        if (Pstream::master())
        {
            // A point shared by processors is set once by each of them, with
            // the same value
            vectorField lineD(nLinePoints_, vector::zero);

            forAll(procPointD, procI)
            {
                const labelList& index = procPointIndex_[procI];

                forAll(index, pI)
                {
                    lineD[index[pI]] = procPointD[procI][pI];
                }
            }

            historyFilePtr_() << time_.time().value();

            forAll(lineD, pI)
            {
                historyFilePtr_()
                    << " " << lineD[pI].x()
                    << " " << lineD[pI].y()
                    << " " << lineD[pI].z();
            }

            historyFilePtr_() << endl;
        }
    }
    else
    {
        InfoIn(this->name() + " function object constructor")
            << "pointVectorField pointD not found" << endl;
    }

    return true;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solidPointDisplacementAlongLine::solidPointDisplacementAlongLine
(
    const word& name,
    const Time& t,
    const dictionary& dict
)
:
    functionObject(name),
    name_(name),
    time_(t),
    region_(dict.lookupOrDefault<word>("region", "UNDEFINED")),
    pointID_(),
    nLinePoints_(0),
    procPointIndex_(),
    historyFilePtr_()
{
    Info<< "Creating " << this->name() << " function object" << endl;

    // Set region if it is undefined
    if (region_ == "UNDEFINED")
    {
        if (time_.foundObject<fvMesh>("solid"))
        {
            region_ = "solid";
        }
        else
        {
            region_ = fvMesh::defaultRegion;
        }
    }
    Info<< "    region = " << region_ << endl;

    // Lookup the start and end point of the line
    const vector pointA(dict.lookup("startPoint"));
    const vector pointB(dict.lookup("endPoint"));

    const scalar lineLength = mag(pointB - pointA);

    if (lineLength < SMALL)
    {
        FatalErrorIn
        (
            "solidPointDisplacementAlongLine::solidPointDisplacementAlongLine"
        )   << "startPoint and endPoint are the same point"
            << exit(FatalError);
    }

    const vector lineDir = (pointB - pointA)/lineLength;

    // Maximum distance from the line of the mesh points that are reported
    const scalar minDist(dict.lookupOrDefault<scalar>("minDist", 1e-6));
    Info<< "    minDist: " << minDist << endl;

    // Find the mesh points on the line on this processor, in the initial
    // configuration
    const fvMesh& mesh = time_.lookupObject<fvMesh>(region_);
    const tmp<pointField> tpoints(initialMeshPoints(mesh));
    const pointField& points = tpoints();

    DynamicList<label> pointID;

    forAll(points, pI)
    {
        // Distance of the point along the line from pointA
        const vector d = points[pI] - pointA;
        const scalar s = d & lineDir;

        if
        (
            s > -minDist
         && s < lineLength + minDist
         && mag(d - s*lineDir) < minDist
        )
        {
            pointID.append(pI);
        }
    }

    pointID_ = pointID;

    if (returnReduce(pointID_.size(), sumOp<label>()) == 0)
    {
        FatalErrorIn
        (
            "solidPointDisplacementAlongLine::solidPointDisplacementAlongLine"
        )   << "No mesh points found within minDist = " << minDist
            << " of the line from " << pointA << " to " << pointB
            << exit(FatalError);
    }

    // Collect the points on the line of each processor on the master
    List<pointField> procPoints(Pstream::nProcs());
    procPoints[Pstream::myProcNo()] = pointField(points, pointID_);
    Pstream::gatherList(procPoints);

    if (Pstream::master())
    {
        // Number the points on the line, counting a point shared by
        // processors once. Shared points have the same coordinates on each
        // processor: mergeTol only allows for round-off
        const scalar mergeTol = 1e-9*lineLength;

        DynamicList<point> linePoints;
        procPointIndex_.setSize(Pstream::nProcs());

        forAll(procPoints, procI)
        {
            const pointField& procPts = procPoints[procI];
            labelList& index = procPointIndex_[procI];
            index.setSize(procPts.size());

            forAll(procPts, pI)
            {
                index[pI] = -1;

                forAll(linePoints, lineI)
                {
                    if (mag(procPts[pI] - linePoints[lineI]) < mergeTol)
                    {
                        index[pI] = lineI;
                        break;
                    }
                }

                if (index[pI] == -1)
                {
                    index[pI] = linePoints.size();
                    linePoints.append(procPts[pI]);
                }
            }
        }

        nLinePoints_ = linePoints.size();

        // Sort the points by their distance from pointA
        scalarField lineDist(nLinePoints_);

        forAll(linePoints, lineI)
        {
            lineDist[lineI] = (linePoints[lineI] - pointA) & lineDir;
        }

        labelList order;
        sortedOrder(lineDist, order);

        labelList sortedIndex(nLinePoints_);

        forAll(order, i)
        {
            sortedIndex[order[i]] = i;
        }

        forAll(procPointIndex_, procI)
        {
            labelList& index = procPointIndex_[procI];

            forAll(index, pI)
            {
                index[pI] = sortedIndex[index[pI]];
            }
        }

        Info<< "    " << nLinePoints_ << " points on the line" << endl;

        // File update
        fileName historyDir;

        const word startTimeName =
            time_.timeName(mesh.time().startTime().value());

        if (Pstream::parRun())
        {
            // Put in undecomposed case (Note: gives problems for
            // distributed data running)
            historyDir = time_.path()/".."/"postProcessing"/startTimeName;
        }
        else
        {
            historyDir = time_.path()/"postProcessing"/startTimeName;
        }

        // Create directory if does not exist.
        mkDir(historyDir);

        // Open new file at start up
        historyFilePtr_.reset
        (
            new OFstream
            (
                historyDir/"solidPointDisplacementAlongLine_" + name
              + ".dat"
            )
        );

        // Add headers to output data: the points on the line, in the order
        // of the columns
        if (historyFilePtr_.valid())
        {
            historyFilePtr_()
                << "# Mesh points on the line from " << pointA << " to "
                << pointB << "," << nl
                << "# sorted by distance from the start point" << nl
                << "# Point x y z" << nl;

            forAll(order, i)
            {
                const point& p = linePoints[order[i]];

                historyFilePtr_()
                    << "# " << i << " " << p.x() << " " << p.y() << " "
                    << p.z() << nl;
            }

            historyFilePtr_()
                << "# Time, then Dx Dy Dz at each point in turn" << endl;
        }
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::solidPointDisplacementAlongLine::start()
{
    return false;
}

#if FOAMEXTEND
bool Foam::solidPointDisplacementAlongLine::execute(const bool forceWrite)
{
    return writeData();
}
#else
bool Foam::solidPointDisplacementAlongLine::execute()
{
    // The data is written by write(), so that writeControl and writeInterval
    // set how often it is written. Writing here would write every time-step:
    // the time control of OpenFOAM calls execute() before each write
    return true;
}
#endif


bool Foam::solidPointDisplacementAlongLine::read(const dictionary& dict)
{
    return true;
}


#ifdef OPENFOAM_NOT_EXTEND
bool Foam::solidPointDisplacementAlongLine::write()
{
    return writeData();
}
#endif

// ************************************************************************* //
