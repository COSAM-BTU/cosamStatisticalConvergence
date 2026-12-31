# cosamStatisticalConvergence

An OpenFOAM function object that assesses the **statistical convergence of time-averaged
quantities while the solver runs**, and can stop the run once a plateau or an error target on
the reported intervals has been reached.

Unsteady simulations are commonly stopped when residuals stagnate, when a preset number of
time steps has elapsed, or when the field stops changing to the eye. None of these measures
the sampling uncertainty of the averages that are actually reported. This component measures
it in situ: for every monitored signal it locates the end of the initial transient, estimates
how many statistically independent samples the record really contains, and reports confidence
intervals for the mean and for the root mean square at every write.

## Features

- **Initial-transient detection** by the batched marginal-standard-error rule (MSER-5).
- **Integral time scale** from the autocorrelation, truncated at the first non-positive lag,
  and the **effective sample size** `Neff` that follows from it.
- **Small-sample confidence intervals**: Student-*t* for the mean and the (asymmetric)
  chi-squared interval for the root mean square. At the `Neff = O(5)` typical of turbulent
  records the Student-*t* interval on the mean is about half as wide again as the normal one
  (the normal quantile understates it by about a third), so the correct quantiles matter.
- **Signals from the field**: the value of a component or of the magnitude in the cell that
  contains a probe location, its area-weighted average over a boundary patch (for example the
  pressure over an inlet, to monitor a pressure drop), or its volume-weighted average over the
  domain. The average of the velocity magnitude is nearly fixed by the flow rate, so gate on the
  quantities you report (see the notes on the stopping rule).
- **Optional auto-stop** through the solver time control, on a plateau test (two consecutive
  averaging windows agree), on an error target (the 95% half-width of the mean is below a
  tolerance) or on both, with an optional margin on the search limit of the transient rule and
  a reference scale per signal.
- **Cost linear in the record** for the transient search (running sums); an optional Welch
  periodogram (`spectrum true`) is available but costs O(N^2).
- **A standalone verifier**, `statConvCheck`, compiled from the *same* kernel header as the
  function object, so the code path that is verified is the code path the solver executes.

## Requirements

- OpenFOAM v2406 (ESI), double precision.
- Python 3 with NumPy and SciPy, for the reference implementation, the tools and the AR(1)
  tutorial; statsmodels in addition for `tools/verifyThirdParty.py`.

## Installation

```bash
git clone https://github.com/COSAM-BTU/cosamStatisticalConvergence.git
cd cosamStatisticalConvergence/src
./Allwmake
```

This builds `libcosamStatisticalConvergence.so` into `$FOAM_USER_LIBBIN` and `statConvCheck`
into `$FOAM_USER_APPBIN`.

## Usage

Add the function object to `system/controlDict`:

```
functions
{
    statisticalConvergence1
    {
        type            statisticalConvergence;
        libs            (cosamStatisticalConvergence);

        writeControl    runTime;
        writeInterval   1;

        sampleInterval  1;        // sample every N time steps
        minSamples      100;      // no assessment below this many samples
        tolMean         0.01;     // target 95% interval on the mean, relative to |mean|
        tolRms          0.05;     // target 95% interval on the rms, relative to rms

        // --- optional automatic stopping ---
        autoStop        true;
        stopCriterion   interval; // plateau | interval | both
        tolInterval     0.02;     // 95% half-width of the mean < 0.02 max(|mean|, refScale)
        transientMargin 20;       // MSER minimum at least 20 batches inside its search limit
        minNeff         25;       // and at least 25 effective samples (0 = off)
        compareWindow   8;        // plateau test: length of each averaging window (time)
        tolPlateau      0.01;     // plateau test: window-to-window agreement
        refScale        1;        // default reference scale; may be set per signal
        assessAfter     15;       // do not stop before this time
        stopConsecutive 2;        // successive evaluations that must pass

        signals
        {
            pInlet
            {
                mode        patchAverage; // area-weighted average over a patch
                patch       inlet;
                field       p;
                refScale    1e-3;         // judge the half-width relative to the mean
            }

            volUmag
            {
                mode        volAverage;   // volume-weighted average over the domain
                field       U;
                component   -1;           // -1 = magnitude
                autoStopGate false;       // reported, but excluded from the stop decision
            }

            probeUy
            {
                mode        point;        // value in the cell containing the location
                field       U;
                component   1;
                location    (0.3 0.3 0.5);
                refScale    1;            // absolute target: 2% of a bulk velocity of 1
            }
        }
    }
}
```

Each signal is reported at every evaluation with the time, the retained sample count, the
transient end, the mean, the rms, `Neff`, the two intervals, the quantities of the stopping tests,
the number of recorded samples, the distance of the transient estimate from its search limit and
the absolute half-width of the mean. `statConvCheck` additionally prints `T0`, the
integral time and the `samplingAdequate` flag. See `doc/interface.md` for every entry.

**Notes on the stopping rule.** The plateau test is an averaging-range insensitivity check and
does not use the intervals; the interval test is an error target on them.

- Gate on the quantities that will be reported, or on bulk quantities that respond to the flow
  features of interest, and use more than one gated signal. The volume average of `|U|` is
  nearly fixed by the flow rate, so its plateau says little about local statistics, and a
  single signal whose transient is misjudged can trigger an early stop.
- Scale `tolPlateau` to the variability of the gated signals. A tolerance far above their
  window-to-window scatter never fails, and the stop is then fixed by the transient detection.
- A stop issued while the minimum of the transient rule sits on its half-record search limit is
  not statistically supported; `transientMargin` requires it to lie inside the limit. Every
  decision can be replayed from the log with other settings, for example
  `python3 tools/replayGate.py log.pimpleFoam --criterion interval --tolInterval 2 --margin 20`.
  An interior minimum is necessary but not sufficient: with signals sampled every time step the
  statistical inefficiency can be hundreds of samples, far more than the batch size of five.
- `stopConsecutive` counts evaluations, and the evaluation interval follows the function
  object's `writeControl`. With `writeControl timeStep` the physical spacing, and hence the
  stopping time, depends on the time step; use `runTime` or `adjustableRunTime` to evaluate in
  simulated time.
- The tolerances are relative to `max(|mean|, refScale)`. For a signal whose mean is much smaller
  than `refScale` (for example a kinematic pressure with `refScale 1`) the test is effectively
  absolute and easily passed; set `refScale` for each gated signal in its own units.
- The intervals undercover when `Neff` is small (coverage of about 0.65 to 0.85 for a reported
  `Neff` below 25 on autoregressive test records), and a run started from a steady solution can
  show a false plateau of its initial state that passes an error target with an interior MSER
  minimum. `minNeff` withholds the stop until each gated signal has enough effective samples; a
  settling time `assessAfter` beyond the start-up of the flow is a second guard.
- With `autoStop false` the decision is still evaluated and logged, and
  `writeFieldsAtCriterion (UMean pMean);` writes the mean fields when the criterion is first met,
  so the stopped result can be compared with that of a longer run.
- The per-signal intervals continue to be reported after the gate has fired, so a run stopped on
  a bulk mean still documents where local statistics remain uncertain.

## Tutorials

| Case | What it shows | Runtime |
|---|---|---|
| `tutorials/arSignal` | Kernel verification on a synthetic AR(1) process with a known integral time scale | < 1 s |
| `tutorials/cavityProbe` | The function object attached to a small transient case, with point, patch-average and volume-average signals | a few seconds |

```bash
cd tutorials/arSignal && ./Allrun
```

`arSignal` generates a seeded AR(1) record (`phi = 0.9`, so the statistical inefficiency has
the closed form `T0 = (1+phi)/(1-phi) = 19`) with a ramp over the first 2000 samples, then
analyses it. The expected output is a transient index of `1460`, a mean of `5.0479`, an rms
of `2.3075`, `T0 = 21.1` and `Neff = 1826`. The difference from the theoretical `19` lies
within the scatter of the estimator at this record length: over 400 stationary realizations
`tools/coverage.py --T0 19 --ratios 2028.4 --reps 400 --seed 2` gives a ratio of estimated to
true `T0` of `1.027 +- 0.088`, that is `19.5 +- 1.7`.

```bash
cd tutorials/cavityProbe && ./Allrun
```

`cavityProbe` is the standard lid-driven cavity with the function object attached, monitoring a
volume average of `|U|`, a probe and a patch average of the pressure. It exists to show the dictionary and
the log output on a case that runs in seconds, not to demonstrate convergence of a turbulent
flow.

## Repository layout

```
src/statisticalConvergence/   the function object; statConvMath.H is the shared kernel
src/statConvCheck/            standalone verifier built from the same kernel
tutorials/                    the two cases above
tools/statConv.py             separate Python implementation of the kernel
tools/verifyThirdParty.py     check against statsmodels (autocorrelation) and scipy
tools/coverage.py             coverage of the intervals on synthetic records (AR(1), calibration
                              by reported Neff, two time scales, transient, paired differences)
tools/replayGate.py           replay and audit the stopping rule from a solver log
tools/genUduct.py             blockMeshDict generator for the U-duct case
tools/gci.py                  grid-convergence index (Celik et al. 2008)
tools/fftPeriod.py            offline amplitude spectrum of a probe record
doc/interface.md              every dictionary entry and every reported quantity
```

## Verification

`statConvCheck`, which executes the same code as the function object, is compared on identical
input with `tools/statConv.py`, a separate Python implementation by the same author that shares
no source with the C++ and takes its quantiles from `scipy.stats` and its periodogram from
`scipy.signal.welch`, and with `tools/verifyThirdParty.py`, which in addition takes the
autocorrelation from statsmodels. On the AR(1) record of `tutorials/arSignal` and on the
deposited U-duct probe record they agree on every reported quantity to about 3 parts in 10^9,
the precision to which `statConvCheck` prints. The MSER-5 truncation agrees with pyMSER
(Oliveira et al., J. Chem. Theory Comput. 20:8559, 2024) when its search is restricted to the
first half of the record.

Agreement between implementations does not show that the intervals cover at the nominal rate.
`tools/coverage.py` measures the coverage on stationary AR(1) records. With `T0 = 468` samples
and records of 1 to 4.5 `T0` the tool reports a median `Neff` of 5.5 to 8.7, and the 95%
interval of the mean covers 62 to 83% (42 to 70% after MSER truncation); the coverage reaches
93% at 50 `T0` and the nominal 95% only near 100 `T0`. Tabulated by the reported `Neff`
(`--mode calibration`), the coverage is lowest for records that report `Neff` between 5 and 25.
Treat a small `Neff` as a likely overestimate.

The U-duct case dictionaries, the probe records and the data behind the examples are deposited
separately on Zenodo (doi:10.5281/zenodo.22880129).

## Citation

If you use this software, please cite the Zenodo archive. The software and its application are
described in the manuscript "In-Situ Estimation of Sampling Uncertainty in Unsteady RANS
Simulations with OpenFOAM: Application to Separated Flow in a Strongly Curved Duct"
(L. Aydinbakar); this section will be updated when it is published.

```bibtex
@misc{aydinbakar26statconvcode,
    author       = {Ayd{\i}nbakar, Levent},
    title        = {{cosamStatisticalConvergence}: in-situ statistical-convergence
                    assessment for {OpenFOAM}},
    year         = {2026},
    howpublished = {Zenodo},
    note         = {Concept identifier, resolving to the latest version},
    doi          = {10.5281/zenodo.22880057},
}
```

## License

GNU General Public License v3.0; see `LICENSE`. This is the license of OpenFOAM itself, which
this library extends.

## Author

Levent Aydınbakar, Department of Mechanical Engineering, Bursa Technical University, Bursa,
Türkiye. ORCID [0000-0002-8820-9874](https://orcid.org/0000-0002-8820-9874).

This offering is not approved or endorsed by OpenCFD Limited, producer and distributor of the
OpenFOAM software via www.openfoam.com, and owner of the OPENFOAM® and OpenCFD® trademarks.
