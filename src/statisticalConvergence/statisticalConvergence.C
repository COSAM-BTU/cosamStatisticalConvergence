/*---------------------------------------------------------------------------*\
  statisticalConvergence functionObject (COSAM) -- implementation.
  Uses the kernel of statConvMath.H, verified against the Python implementation
  tools/statConv.py, and adds an optional stopping rule: a plateau test of the
  running mean (Aydinbakar et al. 2021), an error target on the 95% interval of
  the mean, or both, with an optional margin on the MSER search limit.
\*---------------------------------------------------------------------------*/
#include "statisticalConvergence.H"
#include "statConvMath.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
namespace functionObjects
{
    defineTypeNameAndDebug(statisticalConvergence, 0);
    addToRunTimeSelectionTable(functionObject, statisticalConvergence, dictionary);
}
}

// * * * * * * * * * * * * * * * * Constructor  * * * * * * * * * * * * * * * //

Foam::functionObjects::statisticalConvergence::statisticalConvergence
(
    const word& name,
    const Time& runTime,
    const dictionary& dict
)
:
    fvMeshFunctionObject(name, runTime, dict),
    signals_(),
    times_(),
    sampleInterval_(1),
    stepCounter_(0),
    tolMean_(0.01),
    tolRms_(0.05),
    minSamples_(100),
    spectrum_(false),
    autoStop_(false),
    stopCriterion_("plateau"),
    compareWindow_(10.0),
    tolPlateau_(0.05),
    tolInterval_(0.01),
    transientMargin_(0),
    refScale_(1.0),
    minNeff_(0.0),
    writeFieldsAtCriterion_(),
    criterionMet_(false),
    assessAfter_(0.0),
    stopConsecutive_(2),
    consecCount_(0)
{
    read(dict);
}

// * * * * * * * * * * * * * * * Member Functions * * * * * * * * * * * * * * //

bool Foam::functionObjects::statisticalConvergence::read(const dictionary& dict)
{
    fvMeshFunctionObject::read(dict);

    sampleInterval_ = dict.getOrDefault<label>("sampleInterval", 1);
    tolMean_        = dict.getOrDefault<scalar>("tolMean", 0.01);
    tolRms_         = dict.getOrDefault<scalar>("tolRms", 0.05);
    minSamples_     = dict.getOrDefault<label>("minSamples", 100);
    spectrum_       = dict.getOrDefault<bool>("spectrum", false);

    // Auto-stop controls
    autoStop_        = dict.getOrDefault<bool>("autoStop", false);
    stopCriterion_   = dict.getOrDefault<word>("stopCriterion", "plateau");
    compareWindow_   = dict.getOrDefault<scalar>("compareWindow", 10.0);
    tolPlateau_      = dict.getOrDefault<scalar>("tolPlateau", 0.05);
    tolInterval_     = dict.getOrDefault<scalar>("tolInterval", tolMean_);
    transientMargin_ = dict.getOrDefault<label>("transientMargin", 0);
    refScale_        = dict.getOrDefault<scalar>("refScale", 1.0);
    minNeff_         = dict.getOrDefault<scalar>("minNeff", 0);
    writeFieldsAtCriterion_ =
        dict.getOrDefault<wordList>("writeFieldsAtCriterion", wordList());
    criterionMet_    = false;
    assessAfter_     = dict.getOrDefault<scalar>("assessAfter", 0);
    stopConsecutive_ = dict.getOrDefault<label>("stopConsecutive", 2);
    consecCount_     = 0;

    if
    (
        stopCriterion_ != "plateau"
     && stopCriterion_ != "interval"
     && stopCriterion_ != "both"
    )
    {
        FatalIOErrorInFunction(dict)
            << "stopCriterion " << stopCriterion_
            << " is not one of plateau, interval, both." << exit(FatalIOError);
    }

    signals_.clear();
    times_.clear();         // histories restart together when the dictionary is re-read
    const dictionary& sigs = dict.subDict("signals");
    for (const entry& e : sigs)
    {
        if (!e.isDict()) continue;
        const dictionary& sd = e.dict();
        signalData s;
        s.name         = e.keyword();
        s.mode         = sd.getOrDefault<word>("mode", "point");
        s.field        = sd.get<word>("field");
        s.component    = sd.getOrDefault<label>("component", 0);
        s.gate         = sd.getOrDefault<bool>("autoStopGate", true);
        s.refScale     = sd.getOrDefault<scalar>("refScale", refScale_);
        s.minNeff      = sd.getOrDefault<scalar>("minNeff", minNeff_);
        s.location     = point::zero;
        s.patchID      = -1;
        s.cell         = -1;
        s.fieldChecked = false;

        if (s.mode == "volAverage")
        {
            // volume-weighted average over the whole domain
        }
        else if (s.mode == "patchAverage")
        {
            // area-weighted average over one boundary patch (e.g. an inlet)
            s.patch   = sd.get<word>("patch");
            s.patchID = mesh_.boundaryMesh().findPatchID(s.patch);
            if (s.patchID < 0)
            {
                FatalIOErrorInFunction(sd)
                    << "signal " << s.name << ": patch " << s.patch
                    << " not found." << exit(FatalIOError);
            }
        }
        else if (s.mode == "point")
        {
            s.location = sd.get<point>("location");
            s.cell     = mesh_.findCell(s.location);
            const label owners =
                returnReduce(label(s.cell >= 0 ? 1 : 0), sumOp<label>());
            if (owners == 0)
            {
                WarningInFunction
                    << "signal " << s.name << ": location " << s.location
                    << " not found in any cell." << endl;
            }
            else if (owners > 1)
            {
                WarningInFunction
                    << "signal " << s.name << ": location " << s.location
                    << " found on " << owners << " processes; move it off the"
                    << " processor boundary, otherwise its value is summed."
                    << endl;
            }
        }
        else
        {
            FatalIOErrorInFunction(sd)
                << "signal " << s.name << ": mode " << s.mode
                << " is not one of point, patchAverage, volAverage."
                << exit(FatalIOError);
        }
        signals_.append(s);
    }

    Info<< type() << " " << name() << ": monitoring " << signals_.size()
        << " signal(s), sampleInterval=" << sampleInterval_
        << ", spectrum=" << (spectrum_ ? "true" : "false")
        << ", autoStop=" << (autoStop_ ? "true" : "false")
        << ", stopCriterion=" << stopCriterion_
        << ", compareWindow=" << compareWindow_
        << ", tolPlateau=" << tolPlateau_
        << ", tolInterval=" << tolInterval_
        << ", transientMargin=" << transientMargin_
        << ", refScale=" << refScale_
        << ", minNeff=" << minNeff_
        << ", assessAfter=" << assessAfter_
        << ", stopConsecutive=" << stopConsecutive_ << endl;

    return true;
}


Foam::scalar Foam::functionObjects::statisticalConvergence::sampleValue
(
    const signalData& s
) const
{
    // ---- spatial (volume-weighted) average over the whole domain ----
    if (s.mode == "volAverage")
    {
        const scalarField& Vc = mesh_.V();
        scalar sumFV = 0, sumV = 0;
        if (mesh_.foundObject<volScalarField>(s.field))
        {
            const volScalarField& f = mesh_.lookupObject<volScalarField>(s.field);
            forAll(f, c) { sumFV += f[c]*Vc[c]; sumV += Vc[c]; }
        }
        else if (mesh_.foundObject<volVectorField>(s.field))
        {
            const volVectorField& f = mesh_.lookupObject<volVectorField>(s.field);
            if (s.component < 0)                 // magnitude
            {
                forAll(f, c) { sumFV += mag(f[c])*Vc[c]; sumV += Vc[c]; }
            }
            else
            {
                forAll(f, c) { sumFV += f[c][s.component]*Vc[c]; sumV += Vc[c]; }
            }
        }
        sumFV = returnReduce(sumFV, sumOp<scalar>());
        sumV  = returnReduce(sumV,  sumOp<scalar>());
        return (sumV > VSMALL ? sumFV/sumV : scalar(0));
    }

    // ---- area-weighted average over a boundary patch ----
    if (s.mode == "patchAverage")
    {
        scalar sumFA = 0, sumA = 0;
        const scalarField& magSf = mesh_.magSf().boundaryField()[s.patchID];
        if (mesh_.foundObject<volScalarField>(s.field))
        {
            const scalarField& pf =
                mesh_.lookupObject<volScalarField>(s.field).boundaryField()[s.patchID];
            forAll(pf, f) { sumFA += pf[f]*magSf[f]; sumA += magSf[f]; }
        }
        else if (mesh_.foundObject<volVectorField>(s.field))
        {
            const vectorField& pf =
                mesh_.lookupObject<volVectorField>(s.field).boundaryField()[s.patchID];
            if (s.component < 0)                 // magnitude
            {
                forAll(pf, f) { sumFA += mag(pf[f])*magSf[f]; sumA += magSf[f]; }
            }
            else
            {
                forAll(pf, f) { sumFA += pf[f][s.component]*magSf[f]; sumA += magSf[f]; }
            }
        }
        sumFA = returnReduce(sumFA, sumOp<scalar>());
        sumA  = returnReduce(sumA,  sumOp<scalar>());
        return (sumA > VSMALL ? sumFA/sumA : scalar(0));
    }

    // ---- point (single-cell probe) ----
    scalar local = 0;
    if (s.cell >= 0)
    {
        if (mesh_.foundObject<volScalarField>(s.field))
        {
            local = mesh_.lookupObject<volScalarField>(s.field)[s.cell];
        }
        else if (mesh_.foundObject<volVectorField>(s.field))
        {
            const vector& v = mesh_.lookupObject<volVectorField>(s.field)[s.cell];
            local = (s.component < 0 ? mag(v) : v[s.component]);
        }
    }
    // one rank owns the cell -> sum recovers the value on all ranks
    return returnReduce(local, sumOp<scalar>());
}


bool Foam::functionObjects::statisticalConvergence::execute()
{
    if ((stepCounter_++ % sampleInterval_) != 0)
    {
        return true;
    }
    times_.append(mesh_.time().value());
    forAll(signals_, i)
    {
        signalData& s = signals_[i];
        if (!s.fieldChecked)
        {
            if
            (
                !mesh_.foundObject<volScalarField>(s.field)
             && !mesh_.foundObject<volVectorField>(s.field)
            )
            {
                WarningInFunction
                    << "signal " << s.name << ": field " << s.field
                    << " not found; the signal is recorded as zero." << endl;
            }
            s.fieldChecked = true;
        }
        s.series.append(sampleValue(s));
    }
    return true;
}


Foam::functionObjects::statisticalConvergence::sigResult
Foam::functionObjects::statisticalConvergence::analyse
(
    const signalData& sig
) const
{
    sigResult out;
    out.plateauRel  = GREAT;
    out.windowSpan  = 0;
    out.hwMean      = GREAT;
    out.intervalRel = GREAT;
    out.limitGap    = -1;
    out.ready       = false;
    out.converged   = false;

    // default-initialise the embedded statConvMath::Result
    statConvMath::Result& r = out.r;
    r.nTotal = sig.series.size();
    r.transientEnd = 0; r.nStat = 0;
    r.mean = r.rms = r.T0 = r.integralTime = r.Neff = 0;
    r.ciMeanRel = r.ciRmsRel = r.ciRmsRelLo = r.ciRmsRelHi = r.dominantFreq = 0;
    r.stationary = false; r.samplingAdequate = false;

    if (sig.series.size() < minSamples_) return out;

    scalar dt = 1;
    if (times_.size() > 1)
    {
        dt = (times_[times_.size()-1] - times_[0])/(times_.size()-1);
    }

    // shared math (identical to standalone statConvCheck + validated vs statConv.py)
    r = statConvMath::analyse(sig.series, dt, tolMean_, tolRms_, spectrum_);
    if (r.nStat < 20) return out;

    const scalar denom = max(max(mag(r.mean), sig.refScale), SMALL);

    // ---- position of the MSER minimum relative to the half-record search limit
    //      (batches of m = 5 samples, search over d < nb/2) ----
    const label nb = r.nTotal/5;
    if (nb >= 8)
    {
        out.limitGap = (nb/2 - 1) - r.transientEnd/5;
    }
    const bool marginOk =
        (transientMargin_ <= 0) || (out.limitGap >= transientMargin_);

    // ---- minimum effective sample size of the retained record ----
    const bool neffOk = (sig.minNeff <= 0) || (r.Neff >= sig.minNeff);

    // ---- error target: 95% half-width of the mean (as in statConvMath) ----
    {
        const scalar nu = max(r.Neff - 1.0, scalar(0.5));
        out.hwMean =
            statConvMath::tQuantile(0.975, nu)*r.rms/Foam::sqrt(max(r.Neff, SMALL));
        out.intervalRel = out.hwMean/denom;
    }

    // ---- plateau / range-insensitivity: compare the mean of the two most-recent
    //      consecutive disjoint windows, each of length compareWindow (time).
    //      Mirrors Aydinbakar 2021 "(20T,30T) vs (30T,40T) not significant". ----
    const label n   = r.nStat;
    const label off = r.transientEnd;
    label Lwin = label(compareWindow_/max(dt, SMALL) + 0.5);
    if (Lwin < 1) Lwin = 1;

    if (n >= 2*Lwin)
    {
        const label base = off + n;            // one past the last stationary sample
        scalar mRecent = 0, mPrev = 0;
        for (label i = base - Lwin;   i < base;        ++i) mRecent += sig.series[i];
        for (label i = base - 2*Lwin; i < base - Lwin; ++i) mPrev   += sig.series[i];
        mRecent /= Lwin;
        mPrev   /= Lwin;

        out.plateauRel = mag(mRecent - mPrev)/denom;
        out.windowSpan = 2*Lwin*dt;
        out.ready      = true;
    }

    const bool plateauOk  = out.ready && (out.plateauRel < tolPlateau_);
    const bool intervalOk = (out.intervalRel < tolInterval_);
    if (stopCriterion_ == "interval")
    {
        out.converged = intervalOk && marginOk && neffOk;
    }
    else if (stopCriterion_ == "both")
    {
        out.converged = plateauOk && intervalOk && marginOk && neffOk;
    }
    else
    {
        out.converged = plateauOk && marginOk && neffOk;
    }

    const scalar tEnd =
        (r.transientEnd < times_.size() ? times_[r.transientEnd] : scalar(0));

    // The first fields are those of release 1.0; the fields after "converged"
    // were added in release 1.2 so that older parsers keep working.
    Info<< "  statConv[" << sig.name << "] t=" << mesh_.time().value()
        << " nStat=" << r.nStat << " transientEnd=" << tEnd
        << " mean=" << r.mean << " rms=" << r.rms
        << " Neff=" << r.Neff
        << " CImean=" << r.ciMeanRel*100 << "%"
        << " CIrms=[-" << r.ciRmsRelLo*100 << "%,+" << r.ciRmsRelHi*100 << "%]"
        << " period=" << (r.dominantFreq > 0 ? 1.0/r.dominantFreq : scalar(0))
        << " win=" << out.windowSpan
        << " plateauRel=" << out.plateauRel*100 << "%"
        << " converged=" << (out.converged ? "true" : "false")
        << " nTotal=" << r.nTotal
        << " limitGap=" << out.limitGap
        << " hwMean=" << out.hwMean
        << " intervalRel=" << out.intervalRel*100 << "%" << endl;

    return out;
}


bool Foam::functionObjects::statisticalConvergence::write()
{
    Info<< type() << " " << name() << " write:" << endl;

    label nSig = 0, nConv = 0;
    forAll(signals_, i)
    {
        const sigResult s = analyse(signals_[i]);   // report every signal
        if (!signals_[i].gate) continue;            // but gate only on flagged
        ++nSig;
        if (s.converged) ++nConv;
    }

    // convergence is only assessed (and autoStop allowed) after assessAfter_,
    // so a warm-start settling phase cannot trigger a premature stop.
    const bool assessing = (mesh_.time().value() >= assessAfter_);
    const bool allConverged = assessing && (nSig > 0 && nConv == nSig);
    if (allConverged) ++consecCount_; else consecCount_ = 0;
    const bool criterionMet = allConverged && consecCount_ >= stopConsecutive_;

    if (!assessing)
    {
        if (autoStop_)
        {
            Info<< "  statConv: settling phase (t < assessAfter=" << assessAfter_
                << "), convergence assessment not yet active." << endl;
        }
    }
    else if (criterionMet)
    {
        Info<< "  statConv: CONVERGED (" << stopCriterion_ << ") -- all "
            << nSig << " signal(s), " << consecCount_ << " consecutive checks";
        if (stopCriterion_ != "interval")
        {
            Info<< ", two consecutive " << compareWindow_
                << "-window means agree to < " << tolPlateau_*100
                << "% of max(|mean|, refScale)";
        }
        if (stopCriterion_ != "plateau")
        {
            Info<< ", 95% half-width of the mean < " << tolInterval_*100
                << "% of max(|mean|, refScale)";
        }
        if (transientMargin_ > 0)
        {
            Info<< ", MSER minimum at least " << transientMargin_
                << " batches inside the search limit";
        }
        if (minNeff_ > 0)
        {
            Info<< ", Neff >= " << minNeff_;
        }

        if (autoStop_)
        {
            Info<< ". autoStop -> writing fields and ending run at t="
                << mesh_.time().value() << endl;

            const_cast<Foam::Time&>(mesh_.time()).stopAt(Foam::Time::saWriteNow);
        }
        else
        {
            Info<< ". autoStop false -> the run continues";
            if (!criterionMet_)
            {
                Info<< "; criterion first met at t=" << mesh_.time().value();
            }
            Info<< "." << endl;

            if (!criterionMet_)
            {
                for (const word& fieldName : writeFieldsAtCriterion_)
                {
                    if (mesh_.foundObject<regIOobject>(fieldName))
                    {
                        mesh_.lookupObject<regIOobject>(fieldName).write();
                        Info<< "  statConv: wrote " << fieldName << " at t="
                            << mesh_.time().value() << endl;
                    }
                    else
                    {
                        WarningInFunction
                            << "field " << fieldName << " not found; not written."
                            << endl;
                    }
                }
            }
        }
        criterionMet_ = true;
    }
    else
    {
        Info<< "  statConv: not converged yet (converged signals "
            << nConv << "/" << nSig << ", consecutive "
            << consecCount_ << "/" << stopConsecutive_ << ")." << endl;
    }

    return true;
}

// ************************************************************************* //
