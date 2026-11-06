# Changelog

## 1.2.0

Safeguards for the stopping rule, patch averages and a transient search whose cost is linear in
the record. The statistics of fluctuating signals are unchanged: the verifier output on the
verification records of 1.1.0 is identical, and the transient index agrees with the direct
evaluation of 1.1.0 on every length of every deposited probe record.

- Stopping rule: new `stopCriterion` (`plateau`, the only test of earlier releases and the
  default; `interval`, an error target on the 95% half-width of the mean with tolerance
  `tolInterval`, default `tolMean`; `both`), new `transientMargin` (the minimum of the transient
  rule must lie at least this many batches inside its half-record search limit), new `minNeff`
  (a signal counts as converged only if its effective sample size reaches this value; global and
  per signal, default 0 = off), and `refScale` per signal. An unknown criterion is a fatal input
  error.
- With `autoStop false` the decision is still evaluated and logged ("criterion first met at
  t=..."), and the fields named in `writeFieldsAtCriterion` (for example `UMean pMean`) are written
  when the criterion is first met, while the run continues, so that a stop can be tested against a
  longer run.
- Signals: new `patchAverage` mode (area-weighted average of a field over a boundary patch, for
  example the pressure over an inlet); `component -1` (magnitude) now works in every mode. An
  unknown mode or a missing patch is a fatal input error; a probe found on more than one process
  and a missing field now trigger warnings.
- Log: every signal line ends with `nTotal`, `limitGap`, `hwMean` and `intervalRel`; the fields
  of earlier releases are unchanged, so older parsers keep working.
- Kernel: the MSER-5 search accumulates the tail variances backwards with Welford's update,
  O(N) instead of O(N^2) (about 1 ms instead of 19 s for 10^6 samples on one laptop core). It
  returns the same index as the direct evaluation on fluctuating signals; on an exactly constant
  signal it returns 0, where the direct evaluation returned a rounding-dependent index. The
  Welch estimate is now optional (`spectrum`, default `false`, `period=0` in the log when off);
  `statConvCheck` still computes it.
- `tools/replayGate.py`: replays the new criteria, margins and per-signal reference scales on
  logs of any release (`--criterion`, `--tolInterval`, `--margin`, `--minNeff`, `--refScales`,
  `--loggedRefScale`); the number of samples is taken from the log of 1.2 or recovered from the
  time-step lines of older logs.
- `tools/coverage.py`: new modes `calibration` (coverage binned by the reported `Neff`),
  `paired` (difference of two correlated records), `twoscale` (two time scales) and `transient`
  (exponential start-up transient) and `estimators` (coverage with other estimators of T0: the
  autocorrelation about the true mean, Geyer's initial positive sequence, Sokal's window, an AR(1)
  fit and batch means); the default mode and its random stream are unchanged.
- `tools/statConv.py` uses the same recursive MSER-5 search as the kernel; the docstrings cite
  Bergmann et al. (2022) for the first-zero-crossing truncation.
- Tutorial `cavityProbe` shows a patch average, a point magnitude and the new stopping entries;
  `doc/interface.md` and the README describe the new entries and log fields.

## 1.1.0

The statistics computed by the function object and `statConvCheck` are unchanged; results
computed with 1.0.0 are reproduced exactly.

- Function object: the sample times are now reset together with the signal histories when the
  dictionary is re-read during a run (previously only the histories were cleared), and the stop
  message states the tolerance relative to `max(|mean|, refScale)`, which is what is tested.
- New `tools/coverage.py`: coverage of the intervals of the kernel on synthetic stationary
  AR(1) records, with and without MSER truncation, together with the median effective sample
  size that the tool reports and the frequency of large MSER truncations of stationary records
  (seeded, reproducible; `--T0 1` gives an uncorrelated control).
- `tools/gci.py` exposes the three-grid procedure as a function and also prints the index for a
  formal order of one; `tools/replayGate.py` keeps the logged mean, rms and `Neff`.

- `tools/statConv.py` now follows the kernel's conventions exactly: mean sampling interval of
  the whole record, no truncation below eight batches, autocorrelation normalised by the
  unbiased variance, and a symmetric Hann window in the Welch estimate. It agrees with the
  compiled kernel to the printed precision.
- New `tools/verifyThirdParty.py`: a check that takes the autocorrelation from statsmodels, in
  addition to the `scipy.stats` quantiles and `scipy.signal.welch` periodogram that
  `tools/statConv.py` already uses.
- New `tools/replayGate.py`: replays the stopping rule from a solver log, with options for the
  tolerance, the gated signals, the settling time, the number of successive checks and a
  requirement that the minimum of the transient rule be interior.
- New `tools/genUduct.py`: the parametric mesh generator of the U-duct case.
- Documentation: the description of the reported quantities and of the stopping rule now
  matches the code, including the role of `assessAfter`, the tolerance scale
  `max(|mean|, refScale)`, the time units of `win` and the search-limit caveat; the limitations
  now describe the undercoverage on short records, the restart behavior, the zero signal of a
  missing field, the role of `writeControl` and of `refScale` in the stopping rule; code comments attribute the truncation of the autocorrelation sum to the
  first-zero-crossing rule; the README cites the Zenodo concept record.

## 1.0.0

First public release.

- `statisticalConvergence` function object for OpenFOAM v2406: marginal-standard-error
  (MSER-5) transient detection, autocorrelation integral time scale, effective sample
  size, small-sample confidence intervals for the mean (Student-*t*) and for the root
  mean square (chi-squared), and a Welch periodogram, all evaluated in situ.
- Signals may be single-cell probes or volume-weighted spatial averages of a field
  component or magnitude.
- Optional plateau criterion that writes and stops the run through the solver time
  control, with a per-signal gate, a settling time and a configurable comparison window.
- `statConvCheck`, a standalone utility sharing one compiled kernel with the function
  object, so that the verified code path is the one the solver executes.
- Tutorials reproducing the synthetic verification case of the article and showing the
  function object attached to a small transient case.
