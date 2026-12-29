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

\*---------------------------------------------------------------------------*/

#include "DynamicList.H"
#include "cpuTime.H"
#include "PstreamReduceOps.H"

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template
<
    class CalcEstimate,
    class StencilSize,
    class SetSizes,
    class Synchronise
>
void Foam::adaptiveStencil::adapt
(
    const word& stencilType,
    const label nStencils,
    const CalcEstimate& calcEstimate,
    const StencilSize& stencilSize,
    const SetSizes& setSizes,
    const Synchronise& synchronise,
    labelList& extraCells,
    scalarField& estimate
) const
{
    cpuTime timer;

    // Stencil sizes requested by the reconstruction scheme
    labelList baseSize(nStencils);
    forAll(baseSize, i)
    {
        baseSize[i] = stencilSize(i);
    }

    // Size requested for the current stencils
    labelList requested(baseSize);

    // Requested size with the lowest estimate so far
    labelList bestRequested(baseSize);
    scalarField bestEstimate(nStencils, GREAT);

    // Stencils that have no more cells to grow with
    boolList exhausted(nStencils, false);

    // The estimate is calculated for all stencils in the first pass, and
    // only for the enlarged stencils afterwards
    boolList active(nStencils, true);
    estimate.setSize(nStencils);
    estimate = 0.0;
    conditioning request(active, estimate);

    label nPasses = 0;

    while (true)
    {
        // Parallel communication may be required here, so this is called on
        // all processors, also if there are no local active stencils
        calcEstimate(request);

        // Size requested next: larger for the stencils to be enlarged
        labelList next(requested);

        forAll(active, i)
        {
            if (!active[i])
            {
                continue;
            }

            if (estimate[i] < bestEstimate[i])
            {
                bestEstimate[i] = estimate[i];
                bestRequested[i] = requested[i];
            }

            const label maxSize = baseSize[i] + maxExtraCells_;

            if
            (
                estimate[i] > maxConditionNumber_
             && !exhausted[i]
             && requested[i] < maxSize
            )
            {
                next[i] = min(requested[i] + extraCellsPerPass_, maxSize);
            }
        }

        // Two processors that share a stencil must take the same decision,
        // which they may not if their estimates differ in the last digits
        synchronise(next);

        DynamicList<label> poor;

        forAll(next, i)
        {
            active[i] = (next[i] > requested[i]);

            if (active[i])
            {
                poor.append(i);
            }
        }

        if (returnReduce(label(poor.size()), sumOp<label>()) == 0)
        {
            break;
        }

        labelList poorNext(poor.size());

        forAll(poor, i)
        {
            poorNext[i] = next[poor[i]];
        }

        setSizes(poor, poorNext);

        forAll(poor, i)
        {
            requested[poor[i]] = poorNext[i];

            // A stencil smaller than requested has no more candidate cells.
            // One that did not grow may only hold all cells at the distance
            // of the last one added, which is more than was requested before
            if (stencilSize(poor[i]) < poorNext[i])
            {
                exhausted[poor[i]] = true;
            }
        }

        ++nPasses;
    }

    // A stencil that is still poor takes the size with the lowest estimate
    // of those tried, as the estimate does not always fall with the size
    {
        labelList finalSize(requested);

        forAll(finalSize, i)
        {
            if (estimate[i] > maxConditionNumber_)
            {
                finalSize[i] = bestRequested[i];
            }
        }

        synchronise(finalSize);

        DynamicList<label> reset;

        forAll(finalSize, i)
        {
            active[i] = (finalSize[i] != requested[i]);

            if (active[i])
            {
                reset.append(i);
            }
        }

        if (returnReduce(label(reset.size()), sumOp<label>()) > 0)
        {
            labelList resetSize(reset.size());

            forAll(reset, i)
            {
                resetSize[i] = finalSize[reset[i]];
                requested[reset[i]] = finalSize[reset[i]];
            }

            setSizes(reset, resetSize);

            // Estimates of the stencils that were reset
            calcEstimate(request);
        }
    }

    extraCells.setSize(nStencils);
    forAll(extraCells, i)
    {
        extraCells[i] = requested[i] - baseSize[i];
    }

    // Report
    label nUsed = 0;
    label nEnlarged = 0;
    label nPoor = 0;
    label maxSize = 0;
    scalar maxEstimate = 0.0;

    forAll(baseSize, i)
    {
        const label size = stencilSize(i);

        if (size > 0)
        {
            ++nUsed;
        }
        if (size > baseSize[i])
        {
            ++nEnlarged;
        }
        if (estimate[i] > maxConditionNumber_)
        {
            ++nPoor;
        }

        maxSize = max(maxSize, size);
        maxEstimate = max(maxEstimate, estimate[i]);
    }

    reduce(nUsed, sumOp<label>());
    reduce(nEnlarged, sumOp<label>());
    reduce(nPoor, sumOp<label>());
    reduce(maxSize, maxOp<label>());
    reduce(maxEstimate, maxOp<scalar>());

    // The numbers are sums over the processors, so a stencil that two
    // processors share is counted twice
    Info<< "Adaptive " << stencilType << " stencils: " << nEnlarged
        << " of " << nUsed << " enlarged in " << nPasses << " passes, "
        << timer.elapsedCpuTime() << " s" << nl
        << "    largest stencil: " << maxSize << " cells" << nl
        << "    largest condition number estimate: " << maxEstimate << nl
        << "    stencils above maxConditionNumber ("
        << maxConditionNumber_ << "): " << nPoor << endl;

    if (nPoor > 0)
    {
        WarningInFunction
            << nPoor << " " << stencilType << " stencils have a condition "
            << "number estimate above maxConditionNumber ("
            << maxConditionNumber_ << ") after they were enlarged by up to "
            << "maxExtraCells (" << maxExtraCells_ << ") cells; the largest "
            << "estimate is " << maxEstimate << "." << nl
            << "    They keep the size with the lowest estimate. Consider a "
            << "larger maxExtraCells or a finer mesh" << endl;
    }
}


template<class StencilSize, class SetSizes>
void Foam::adaptiveStencil::reapply
(
    const labelUList& extraCells,
    const StencilSize& stencilSize,
    const SetSizes& setSizes
) const
{
    DynamicList<label> enlarged;
    DynamicList<label> sizes;

    forAll(extraCells, i)
    {
        if (extraCells[i] > 0)
        {
            enlarged.append(i);
            sizes.append(stencilSize(i) + extraCells[i]);
        }
    }

    // Called on all processors, also if there are no local enlarged stencils,
    // unless no processor has any
    if (returnReduce(label(enlarged.size()), sumOp<label>()) > 0)
    {
        setSizes(enlarged, sizes);
    }
}


// ************************************************************************* //
