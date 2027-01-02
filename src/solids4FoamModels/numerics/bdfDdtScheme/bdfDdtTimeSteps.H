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
    Foam::fv::bdfDdtTimeSteps

Description
    The sizes of the latest time steps, for the variable-step weights of the
    BDF ddt scheme: Time records only the current and the previous step, and
    BDF q needs the last q.

    One history is kept per Time and registered on it, so that the fields of
    every mesh region see the same steps. It is updated by each use of the
    scheme, and written at each write time to <time>/uniform/bdfDdtTimeSteps,
    in ASCII and with full precision whatever the writeFormat and
    writePrecision, so that a restart continues with the exact steps:

    \verbatim
        index   12;
        deltaT  3(0.001 0.0012 0.001);
    \endverbatim

    where deltaT[k] is the size of the step with time index index - k.

    In a run, the size of the previous step is checked against Time's
    deltaT0 at the start of each step and replaced by it if they differ,
    e.g. if the step was changed after the last use of the scheme on it. The
    history read back on a restart is kept as it was written, as it has full
    precision. Without it, the previous step on the first step after a
    restart is the deltaT stored in <startTime>/uniform/time, as for the
    BDF 2 weights, since Time's deltaT0 may then be the deltaT of
    controlDict.

    Steps older than the history are taken equal to the oldest step known.
    This is the case on the first steps of a run started from supplied
    old-time fields (U_0, U_0_0, ...), or restarted from a time written
    without the history: the scheme then assumes that the earlier steps were
    those of the step before the start. If the scheme is not used on a time
    step, the history restarts from the current and previous steps and a
    warning is printed.

    It also checks the ratios of the steps against the zero-stability limits
    of BDF 3 to BDF 6, and warns at most once per write interval.

Author
    David Kelly, UCD.

SourceFiles
    bdfDdtTimeSteps.C

\*---------------------------------------------------------------------------*/

#ifndef bdfDdtTimeSteps_H
#define bdfDdtTimeSteps_H

#include "regIOobject.H"
#include "scalarList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class Time;

namespace fv
{

/*---------------------------------------------------------------------------*\
                       Class bdfDdtTimeSteps Declaration
\*---------------------------------------------------------------------------*/

class bdfDdtTimeSteps
:
    public regIOobject
{
    // Private Data

        //- Time index of the step whose size is deltaT_[0]
        label timeIndex_;

        //- Sizes of the latest steps, newest first: deltaT_[k] is that of the
        //  step with time index timeIndex_ - k
        scalarList deltaT_;

        //- Whether the history has been updated in this run
        bool updated_;

        //- Whether the warning for a step without a use of the scheme has
        //  been printed
        bool warned_;

        //- Whether the step ratio warning has been printed since the
        //  history was last written
        mutable bool ratioWarned_;


    // Private Member Functions

        //- The previous time step. On the first step after a restart this is
        //  the deltaT stored in <startTime>/uniform/time, if it differs from
        //  Time's deltaT0, which is then the new deltaT of controlDict.
        scalar deltaT0() const;

        //- Record the current step
        void update();

        //- No copy construct
        bdfDdtTimeSteps(const bdfDdtTimeSteps&) = delete;

        //- No copy assignment
        void operator=(const bdfDdtTimeSteps&) = delete;


public:

    //- Runtime type information
    TypeName("bdfDdtTimeSteps");


    // Static Data

        //- Number of steps kept, for the highest order, BDF 6
        static constexpr label maxSteps = 6;

        //- Relative tolerance to which two step sizes agree. It allows for a
        //  deltaT read back from uniform/time, which has only writePrecision
        //  (default 6) digits.
        static constexpr scalar deltaTTol = 1e-5;


    // Constructors

        //- Construct from IOobject, reading the history if present
        explicit bdfDdtTimeSteps(const IOobject& io);


    // Selectors

        //- The history of runTime, updated to the current step. It is
        //  created on the first call of a run, from the history written at
        //  the start time if there is one.
        static const bdfDdtTimeSteps& New(const Time& runTime);


    //- Destructor
    virtual ~bdfDdtTimeSteps() = default;


    // Member Functions

        //- Time index of the newest recorded step
        label timeIndex() const
        {
            return timeIndex_;
        }

        //- The recorded step sizes, newest first
        const scalarList& deltaTs() const
        {
            return deltaT_;
        }

        //- The sizes h_0..h_(n-1) of the current step and of the n - 1
        //  steps before it, n = 1 to maxSteps. h_0 is Time's deltaT; steps
        //  older than the history are taken equal to the oldest one known.
        scalarList steps(const label n) const;

        //- Warn if a ratio h_k/h_(k+1) of the step sizes h of a BDF q
        //  formula, newest first, q = h.size() = 3 to 6, exceeds the
        //  zero-stability limit of order q. The warning is printed at most
        //  once per write interval.
        void checkStepRatios(const scalarList& h) const;

        //- Read the history
        virtual bool readData(Istream& is);

        //- Write the history with full precision
        virtual bool writeData(Ostream& os) const;

        //- Write in ASCII whatever the writeFormat, as Time writes
        //  uniform/time: in binary, the deltaT list could not be read back as
        //  a dictionary entry. The step ratio warning can then be printed
        //  again.
        virtual bool writeObject
        (
            IOstreamOption streamOpt,
            const bool writeOnProc
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
