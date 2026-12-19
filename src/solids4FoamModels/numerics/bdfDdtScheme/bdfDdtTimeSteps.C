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

// The BDF ddt scheme is currently only implemented for OpenFOAM.com
#ifdef OPENFOAM_COM

#include "bdfDdtTimeSteps.H"
#include "Time.H"
#include "IOdictionary.H"
#include <limits>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{

namespace fv
{

defineTypeNameAndDebug(bdfDdtTimeSteps, 0);


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

bdfDdtTimeSteps::bdfDdtTimeSteps(const IOobject& io)
:
    regIOobject(io),
    timeIndex_(-1),
    deltaT_(),
    updated_(false),
    warned_(false),
    ratioWarned_(false)
{
    readHeaderOk(IOstreamOption::ASCII, typeName);
}


// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * //

const bdfDdtTimeSteps& bdfDdtTimeSteps::New(const Time& runTime)
{
    bdfDdtTimeSteps* ptr = runTime.getObjectPtr<bdfDdtTimeSteps>(typeName);

    if (!ptr)
    {
        // Read the history the previous run wrote at the start time, if any
        ptr = new bdfDdtTimeSteps
        (
            IOobject
            (
                typeName,
                runTime.timeName(runTime.startTime().value()),
                "uniform",
                runTime,
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE,
                IOobject::REGISTER
            )
        );
        regIOobject::store(ptr);
    }

    ptr->update();

    return *ptr;
}


// * * * * * * * * * * * * * * * Private Functions * * * * * * * * * * * * * //

scalar bdfDdtTimeSteps::deltaT0() const
{
    const Time& runTime = time();
    const scalar deltaT0 = runTime.deltaT0Value();

    // On the first step after a restart with adjustTimeStep no, Time has set
    // deltaT0 to the deltaT of controlDict, not the step the old levels were
    // stored with. That step is in <startTime>/uniform/time, which the
    // previous run wrote.
    if (runTime.timeIndex() == runTime.startTimeIndex() + 1)
    {
        const IOdictionary timeDict
        (
            IOobject
            (
                "time",
                runTime.timeName(runTime.startTime().value()),
                "uniform",
                runTime,
                IOobject::READ_IF_PRESENT,
                IOobject::NO_WRITE,
                IOobject::NO_REGISTER
            )
        );

        scalar storedDeltaT = deltaT0;

        // The stored value has only writePrecision digits: use it only if
        // it differs by more than that, so that an unchanged step keeps the
        // exact deltaT0 and a restart reproduces a continuous run
        if
        (
            timeDict.readIfPresent("deltaT", storedDeltaT)
         && mag(storedDeltaT - deltaT0) > deltaTTol*deltaT0
        )
        {
            return storedDeltaT;
        }
    }

    return deltaT0;
}


void bdfDdtTimeSteps::update()
{
    const Time& runTime = time();
    const label index = runTime.timeIndex();
    const scalar deltaT = runTime.deltaTValue();

    if (index == timeIndex_ && deltaT_.size())
    {
        // A later use on the same step. Before the first step of a run the
        // history read back is kept as it is.
        if (updated_)
        {
            deltaT_[0] = deltaT;
        }

        return;
    }

    const scalar deltaT0 = this->deltaT0();

    if (index == timeIndex_ + 1 && deltaT_.size())
    {
        // In a run, the recorded size of the previous step is replaced by
        // deltaT0 if they differ. The history read back on a restart is
        // kept: it has full precision, while deltaT0 then comes from
        // controlDict or from uniform/time, which has only writePrecision
        // digits.
        if (updated_ && mag(deltaT_[0] - deltaT0) > deltaTTol*deltaT0)
        {
            deltaT_[0] = deltaT0;
        }

        const scalarList older(deltaT_);

        deltaT_.setSize(min(older.size() + 1, label(maxSteps)));
        deltaT_[0] = deltaT;

        for (label k = 1; k < deltaT_.size(); ++k)
        {
            deltaT_[k] = older[k - 1];
        }
    }
    else
    {
        if (updated_ && index > timeIndex_ + 1 && !warned_)
        {
            warned_ = true;

            WarningInFunction
                << "The BDF ddt scheme was not used on the time steps between"
                << " time indices " << timeIndex_ << " and " << index
                << ", so the sizes of the steps before the previous one are"
                << " not known. They are taken equal to the previous step,"
                << " which is exact only if the time step was constant."
                << " This warning is not repeated." << endl;
        }

        deltaT_ = scalarList({deltaT, deltaT0});
    }

    timeIndex_ = index;
    updated_ = true;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

scalarList bdfDdtTimeSteps::steps(const label n) const
{
    if (n < 1 || n > maxSteps || deltaT_.empty())
    {
        FatalErrorInFunction
            << "Cannot return " << n << " step sizes from a history of "
            << deltaT_.size() << abort(FatalError);
    }

    scalarList h(n);

    // The current step is the one the ddt terms divide by
    h[0] = time().deltaTValue();

    for (label k = 1; k < n; ++k)
    {
        h[k] = deltaT_[min(k, deltaT_.size() - 1)];
    }

    return h;
}


void bdfDdtTimeSteps::checkStepRatios(const scalarList& h) const
{
    if (ratioWarned_)
    {
        return;
    }

    // The largest step ratio h_k/h_(k+1) for which BDF q is zero-stable when
    // the ratio is kept constant, for q = 3 to 6, rounded down
    static const scalarList maxRatio({1.618, 1.280, 1.127, 1.044});

    const label q = h.size();
    const scalar limit = maxRatio[q - 3];

    for (label k = 0; k < q - 1; ++k)
    {
        const scalar ratio = h[k]/h[k + 1];

        if (ratio > limit)
        {
            ratioWarned_ = true;

            // The Courant-number control lets the step grow by up to 1.2 per
            // step, which is beyond the limits of BDF 5 and 6 only
            const char* const adjustTimeStepNote =
            (
                q >= 5
              ? " With adjustTimeStep yes, the Courant-number control lets"
                " the step grow by up to 1.2 per step, beyond this limit:"
                " BDF 3 or BDF 4 is the better choice."
              : ""
            );

            WarningInFunction
                << "At time " << time().timeName() << " a time step"
                << " of the BDF " << q << " ddt formula is " << ratio
                << " times the one before it. BDF " << q << " is zero-stable"
                << " for a constant step ratio up to " << limit << " only:"
                << " if the step keeps growing faster, the scheme becomes"
                << " unstable. Limit the growth of the time step, or use a"
                << " lower order." << adjustTimeStepNote
                << " This warning is printed at most once per write"
                << " interval." << endl;

            return;
        }
    }
}


bool bdfDdtTimeSteps::readData(Istream& is)
{
    const dictionary dict(is);

    dict.readEntry("index", timeIndex_);
    dict.readEntry("deltaT", deltaT_);

    if (deltaT_.size() > maxSteps)
    {
        deltaT_.setSize(maxSteps);
    }

    forAll(deltaT_, k)
    {
        if (deltaT_[k] <= 0)
        {
            FatalIOErrorInFunction(dict)
                << "The step sizes must be positive, but deltaT is "
                << deltaT_ << exit(FatalIOError);
        }
    }

    return is.good();
}


bool bdfDdtTimeSteps::writeData(Ostream& os) const
{
    // Full precision, so that a restart uses the exact steps whatever the
    // writePrecision
    const int oldPrecision =
        os.precision(std::numeric_limits<scalar>::max_digits10);

    os.writeEntry("index", timeIndex_);
    os.writeEntry("deltaT", deltaT_);

    os.precision(oldPrecision);

    return os.good();
}


bool bdfDdtTimeSteps::writeObject
(
    IOstreamOption,
    const bool writeOnProc
) const
{
    ratioWarned_ = false;

    return regIOobject::writeObject
    (
        IOstreamOption(IOstreamOption::ASCII),
        writeOnProc
    );
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

} // End namespace Foam

#endif

// ************************************************************************* //
