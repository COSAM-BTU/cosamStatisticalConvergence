# Interface reference

Every dictionary entry the `statisticalConvergence` function object reads, and every quantity
it reports. Defaults are those compiled into the code (release 1.2).

## Top-level entries

| Entry | Type | Default | Meaning |
|---|---|---|---|
| `type` | word | — | `statisticalConvergence` |
| `libs` | list | — | `(cosamStatisticalConvergence)` |
| `writeControl`, `writeInterval` | — | — | Standard function-object entries; they set the evaluation interval. Use `runTime` or `adjustableRunTime` to evaluate at fixed intervals of simulated time, `timeStep` to evaluate every `N` time steps. |
| `sampleInterval` | label | `1` | Record each signal every `N` time steps. |
| `minSamples` | label | `100` | No statistics are formed below this many recorded samples. |
| `tolMean` | scalar | `0.01` | Target for the relative 95% half-width of the mean, used for the `samplingAdequate` flag of `statConvCheck` and as the default of `tolInterval`. |
| `tolRms` | scalar | `0.05` | Target for the nominal relative 95% half-width of the rms interval (flag of `statConvCheck` only). |
| `spectrum` | bool | `false` | Evaluate the dominant frequency of a Welch periodogram. Its direct transform costs O(N^2) per evaluation; on records that are short compared with the slowest motion it returns the first frequency bin. |
| `signals` | dict | — | Sub-dictionary; one entry per signal, keyed by the signal name. |

## Automatic stopping

| Entry | Type | Default | Meaning |
|---|---|---|---|
| `autoStop` | bool | `false` | Enable the write-and-stop. With `false` the stopping test is still evaluated and logged. |
| `stopCriterion` | word | `plateau` | `plateau`, `interval` or `both` (see below). Any other value is a fatal input error. |
| `compareWindow` | scalar | `10` | Length `w` of each averaging window of the plateau test, in time units. |
| `tolPlateau` | scalar | `0.05` | Two consecutive windows agree when their means differ by less than `tolPlateau * max(|mean|, refScale)`. |
| `tolInterval` | scalar | `tolMean` | Error target: the 95% half-width of the mean must be below `tolInterval * max(|mean|, refScale)`. |
| `transientMargin` | label | `0` | If positive, a signal counts as converged only when the minimum of the transient rule lies at least this many batches inside its half-record search limit (`limitGap >= transientMargin`). |
| `minNeff` | scalar | `0` | If positive, a signal counts as converged only when its effective sample size `Neff` reaches this value; can be overridden per signal. |
| `refScale` | scalar | `1` | Default reference scale of the relative tests; can be overridden per signal. |
| `writeFieldsAtCriterion` | wordList | `()` | With `autoStop false`, fields written when the stopping criterion is first met (for example `(UMean pMean)`); the run continues. |
| `assessAfter` | scalar | `0` | Simulated time before which no stop can be issued. It does not constrain the comparison windows, which depend only on the detected transient. |
| `stopConsecutive` | label | `2` | Number of successive evaluations at which all gated signals must pass before the run is stopped. |

`plateau`: a gated signal is ready when its retained record holds two windows; the two windows
are the last `2 w` of the record, converted to samples with the mean sampling interval of the
whole record, so a stop cannot come earlier than two windows after the detected transient end.
The plateau test is an averaging-range insensitivity check, not an error target.

`interval`: the signal passes when its 95% half-width of the mean, the quantity reported as
`hwMean`, is below `tolInterval * max(|mean|, refScale)`. This is an error target on the
reported uncertainty. Set `refScale` small (per signal) to judge the half-width relative to the
mean of the signal, or to a physical scale of the signal (a dynamic pressure for a pressure) for
an absolute target.

`both`: both tests.

A counter increases at every evaluation at which `t >= assessAfter` and all gated signals pass,
is reset otherwise, and the run is stopped when it reaches `stopConsecutive`.

When the minimum of the transient rule lies on its half-record search limit (`limitGap = 0`),
the rule has not found the end of the transient. Use `transientMargin` to require that it lies
inside the limit; an interior minimum is necessary but not sufficient, because the rule also
returns interior minima that remove large parts of strongly correlated stationary records. Use
more than one gated signal: a single signal whose transient is misjudged, or that is nearly
steady, can otherwise trigger an early stop. Use `minNeff` (for example 25) to withhold the stop
until each gated signal has enough effective samples: below about 25 the intervals undercover, and
a false plateau of the initial state, for example in a run started from a steady solution, can
pass the error target with an interior minimum.

With `autoStop false` the counter is kept and the line `statConv: CONVERGED (...) ... autoStop
false -> the run continues; criterion first met at t=...` is written the first time the criterion
holds (later passes omit the time); the fields of `writeFieldsAtCriterion` are written at that
time, so the result at the stop can be compared with that of the continued run. They are written
into the time directory of that time step; if it is also a regular write time and the case uses
`purgeWrite`, the directory is deleted with the other old write times, so set `purgeWrite 0` or an
evaluation interval that does not coincide with the write interval.

Every quantity that enters these tests is logged, so the decisions of a completed run can be
replayed offline for other tolerances, reference scales, margins and criteria:
`python3 tools/replayGate.py log.pimpleFoam --criterion interval --tolInterval 2 --margin 20
--gates vol_p --refScales 1e-3`. Logs of releases 1.0 and 1.1 can be replayed as well; the
number of samples at each evaluation, which they do not log, is recovered from the time-step
lines of the solver log.

## Per-signal entries

Each entry of `signals` is a dictionary whose keyword is the signal name.

| Entry | Type | Default | Meaning |
|---|---|---|---|
| `mode` | word | `point` | `point` for the value in the cell that contains a location, `patchAverage` for the area-weighted average over a boundary patch, `volAverage` for the volume-weighted average over the domain. Any other value is a fatal input error. |
| `field` | word | — | Name of a registered `volScalarField` or `volVectorField`. |
| `component` | label | `0` | Vector component; `-1` selects the magnitude (all modes). Ignored for scalar fields. |
| `location` | point | — | Probe position; required in `point` mode. The containing cell is found once, at construction. The value is not interpolated: where that cell is large compared with the length over which the mean varies, as on a centerline between two wide cells of a strongly graded grid, the signal is that of the cell center, which can differ from the interpolated value at the location (check with a `probes` function object using `interpolationScheme cellPoint`). |
| `patch` | word | — | Patch name; required in `patchAverage` mode (a missing patch is a fatal input error). The boundary values of the field on the patch are averaged, for example the pressure over an inlet to monitor a pressure drop. |
| `refScale` | scalar | top-level `refScale` | Reference scale of this signal in the relative tests, in the units of the signal. |
| `minNeff` | scalar | top-level `minNeff` | Minimum effective sample size of this signal for it to count as converged. |
| `autoStopGate` | bool | `true` | Whether this signal participates in the stop decision. Signals with `false` are still reported. |

A warning is issued when a probe location is found in no cell, when it is found on more than one
process (a location on a processor boundary, whose value would then be summed), and, once, when
the field of a signal is not registered; such signals are recorded as zero. Check the signals in
the log at the start of a run.

## Reported quantities

Written to the log at each evaluation, that is at the write interval of the function object, per
signal. The fields up to `converged` are those of releases 1.0 and 1.1; the fields after it were
added in release 1.2.

| Name | Meaning |
|---|---|
| `t` | Current time. |
| `nStat` | Samples retained after the transient is discarded. |
| `transientEnd` | Time at which the initial transient is judged to end. |
| `mean`, `rms` | Mean and fluctuation root mean square of the retained record. |
| `Neff` | Effective number of independent samples, `nStat / T0`. |
| `CImean` | Relative 95% half-width of the mean, from the Student-*t* quantile at `max(Neff - 1, 0.5)` degrees of freedom. |
| `CIrms` | Relative 95% interval of the rms, from the chi-squared distribution, as an asymmetric pair. |
| `period` | Reciprocal of the frequency of the largest Welch bin (with `spectrum true`), otherwise `0`. |
| `win`, `plateauRel` | Span of the two comparison windows in time units, `2 n_w dt` (zero while the retained record holds fewer than two windows), and the window-to-window difference as a fraction of `max(|mean|, refScale)`. |
| `converged` | Whether this signal currently passes the selected stopping test (including the margin). |
| `nTotal` | Number of recorded samples. |
| `limitGap` | Batches between the minimum of the transient rule and its search limit (`0` on the limit, `-1` below eight batches). |
| `hwMean` | Absolute 95% half-width of the mean. |
| `intervalRel` | `hwMean / max(|mean|, refScale)`, in percent. |

## Method

1. **Transient.** The record is grouped into non-overlapping batches of `m = 5` samples with
   batch means `b_j`. The truncation index minimises the biased variance of the retained
   batches divided by their number, searched over `d < n_b/2`; the first minimum is taken, and
   no truncation is attempted below eight batches. The tail variances are accumulated backwards
   with Welford's update, so the search costs O(N) operations (release 1.2; releases 1.0 and
   1.1 evaluated each tail directly, at O(N^2), with the same result on fluctuating signals; on
   an exactly constant signal the recursive form returns no truncation). The first `d* m`
   samples are discarded.
2. **Moments.** Mean and rms of the retained record, the rms with the unbiased normalisation.
3. **Integral time scale.** The autocorrelation, normalised by `nStat` times the unbiased
   variance, is summed from lag 1 to the last lag before it first becomes non-positive, with
   the lag capped at `min(nStat - 2, max(50, nStat/4))`. This gives the statistical
   inefficiency `T0 = 1 + 2 sum rho(k)`; the physical integral time is `tau = T0 dt / 2`, with
   `dt` the mean sampling interval of the whole record.
4. **Effective sample size.** `Neff = nStat / T0`.
5. **Intervals.** Student-*t* for the mean and chi-squared for the rms, both at
   `max(Neff - 1, 0.5)` degrees of freedom. The quantiles are evaluated by bisection on the
   incomplete beta and incomplete gamma functions, so non-integer degrees of freedom are handled.
6. **Spectrum (optional).** Welch periodogram with a symmetric Hann window, fifty per cent
   overlap and removal of each segment's mean. The segment length is
   `min(max(256, nStat/8), nStat/2)`.

## Limitations

- The full history of every monitored signal is retained and the statistics are recomputed at
  each evaluation, so memory grows linearly with the record and the autocorrelation costs
  O(N K), with K the lag of its first zero crossing. For 10^6 samples an evaluation takes about
  1 ms for the transient search and 0.7 s for the autocorrelation (K about 1300) on one laptop
  core; the optional spectrum is much more expensive.
- On records that span only a few integral time scales the truncation of the autocorrelation
  sum underestimates `T0`, so `Neff` is overstated and the intervals undercover: with
  `tools/coverage.py`, records of 1 to 4.5 `T0` report a median `Neff` of 5.5 to 8.7, the 95%
  interval of the mean covers 62 to 83% of them (42 to 70% after MSER truncation), and the
  coverage reaches 93% at 50 `T0` and the nominal level only near 100 `T0`. Records that report
  `Neff` between 5 and 25 have the lowest coverage (`coverage.py --mode calibration`). On long
  records the chi-squared interval of the rms is conservative, because the variance estimate
  has about `2 Neff` effective degrees of freedom.
- Relative tolerances are stringent for signals whose mean is close to zero; use `refScale`.
- `stopConsecutive` counts evaluations, and the evaluation interval follows the function
  object's `writeControl`: with `timeStep` their physical spans depend on the time step, with
  `runTime` or `adjustableRunTime` they are fixed in simulated time.
- The histories are held in memory. They are not saved across restarts, and they start afresh
  when the function-object dictionary is re-read during a run.
- The transient index returned by the marginal-standard-error rule is not invariant to the
  length of the record: on a longer record of the same signal the rule may select a later or an
  earlier truncation, and its minimum may sit on the search limit. Report the transient index
  together with the record it was obtained from.
- The effective sample size itself depends on the record length: until the record spans many
  multiples of the slowest time scale of the signal, the integral time scale is underestimated
  and `Neff` overstated. Do not project the averaging time needed for a target precision from a
  short record.
