/*---------------------------------------------------------------------------*\
  statisticalConvergence functionObject (COSAM)
  In-situ statistical-convergence / stationarity assessment of scalar signals
  (probe-cell values, patch averages or volume averages of a field component)
  for turbulent CFD.

  Per signal, at write time: MSER-m initial-transient detection, mean, rms,
  autocorrelation integral time scale (T0), effective sample size Neff,
  autocorrelation-corrected 95% CIs for mean AND rms and, with spectrum true,
  the dominant frequency of a Welch periodogram (direct transform, O(N^2)).

  Convergence decision (autoStop), selected by stopCriterion:
    plateau  : the two most-recent, consecutive, disjoint averaging windows of
               length compareWindow agree to within tolPlateau, relative to
               max(|mean|, refScale); this mirrors the averaging-range
               insensitivity check of Aydinbakar et al., Comput. Mech. (2021).
    interval : the 95% half-width of the mean is below tolInterval, relative to
               max(|mean|, refScale) (an error target on the reported interval).
    both     : both tests.
  With transientMargin > 0 a signal counts as converged only if the MSER
  minimum lies at least transientMargin batches inside its half-record search
  limit, and with minNeff > 0 only if its effective sample size reaches
  minNeff. refScale and minNeff may be set per signal. The decision must hold
  for all gated signals over stopConsecutive successive evaluations after
  assessAfter. With autoStop false the decision is still evaluated and logged,
  and the fields listed in writeFieldsAtCriterion (e.g. UMean, pMean) are
  written when the criterion is first met, while the run continues.

  Reference method: Oliver et al. Phys.Fluids 26:035101 (2014); White 1997 /
  Wang & Glynn ACM TOMACS (2016). Verified against the Python implementation
  tools/statConv.py.
\*---------------------------------------------------------------------------*/
#ifndef statisticalConvergence_H
#define statisticalConvergence_H

#include "fvMeshFunctionObject.H"
#include "DynamicList.H"
#include "point.H"
#include "statConvMath.H"

namespace Foam
{
namespace functionObjects
{

class statisticalConvergence
:
    public fvMeshFunctionObject
{
    // Per-signal data
    struct signalData
    {
        word   name;
        word   mode;                    // "point", "patchAverage" or "volAverage"
        bool   gate;                    // participate in the autoStop decision?
        point  location;                // point mode
        word   patch;                   // patchAverage mode
        label  patchID;                 // patchAverage mode (-1 if none)
        word   field;
        label  component;               // vector comp; <0 -> magnitude
        label  cell;                    // owning cell on this rank (-1 if none)
        scalar refScale;                // reference scale of the relative tests
        scalar minNeff;                 // minimum effective sample size (0 = off)
        bool   fieldChecked;            // existence of the field reported once
        DynamicList<scalar> series;
    };

    // Per-signal analysis outcome (statConvMath result + stopping tests)
    struct sigResult
    {
        statConvMath::Result r;
        scalar plateauRel;      // |mean(recent win) - mean(previous win)| / max(|mean|,refScale)
        scalar windowSpan;      // time spanned by the two comparison windows (2*compareWindow)
        scalar hwMean;          // 95% half-width of the mean (absolute)
        scalar intervalRel;     // hwMean / max(|mean|, refScale)
        label  limitGap;        // batches between the MSER minimum and the search limit
        bool   ready;           // enough stationary data for two comparison windows
        bool   converged;       // stopping test of the selected criterion passed
    };

    // Private data
    DynamicList<signalData> signals_;
    DynamicList<scalar>     times_;      // sample times (shared)
    label   sampleInterval_;
    label   stepCounter_;
    scalar  tolMean_;
    scalar  tolRms_;
    label   minSamples_;
    bool    spectrum_;          // evaluate the Welch dominant frequency (default false)

    // Auto-stop controls
    bool    autoStop_;
    word    stopCriterion_;    // plateau | interval | both
    scalar  compareWindow_;    // length (time units) of EACH of the two consecutive windows
    scalar  tolPlateau_;       // two-window mean-agreement tol (fraction of max(|mean|,refScale))
    scalar  tolInterval_;      // interval target (fraction of max(|mean|,refScale))
    label   transientMargin_;  // required batches between MSER minimum and search limit
    scalar  refScale_;         // default reference scale (e.g. bulk velocity)
    scalar  minNeff_;          // default minimum effective sample size (0 = off)
    wordList writeFieldsAtCriterion_; // written when the criterion is first met (autoStop false)
    bool    criterionMet_;     // criterion met at least once
    scalar  assessAfter_;      // only assess convergence / allow autoStop after this time
    label   stopConsecutive_;  // sustained consecutive converged checks
    label   consecCount_;

    // Private members
    scalar    sampleValue(const signalData&) const;
    sigResult analyse(const signalData&) const;   // statConvMath + stopping tests

public:

    TypeName("statisticalConvergence");

    statisticalConvergence
    (
        const word& name,
        const Time& runTime,
        const dictionary& dict
    );

    virtual ~statisticalConvergence() = default;

    virtual bool read(const dictionary&);
    virtual bool execute();
    virtual bool write();
};

} // End namespace functionObjects
} // End namespace Foam

#endif

// ************************************************************************* //
