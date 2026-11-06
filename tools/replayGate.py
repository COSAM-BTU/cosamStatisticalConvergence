#!/usr/bin/env python3
"""
Replay the stopping rule of the statisticalConvergence function object from a solver log.

Every evaluation of the function object writes one line per signal, for example this line
of the production run on the medium grid of the accompanying paper, written by the
prerelease build:

  statConv[vol_Umag] t=32.390808 nStat=3255 transientEnd=14.612272 mean=1.0320192
      rms=0.0022574605 Neff=5.5818482 CImean=0.18146774% CIrms=58.661351%
      period=1.2758911 win=15.998478 plateauRel=0.11792219% converged=true

The prerelease build used the normal quantile and printed CIrms as a single value; releases
1.1 and later use the Student-t quantile and print CIrms as an asymmetric pair, here
CImean=0.24468% and CIrms=[-38.6%,+159.9%]. Release 1.2 appends nTotal, limitGap, hwMean and
intervalRel after "converged". All three formats are read.

The rule as run in the paper: a gating signal is ready when its retained record holds two
comparison windows (win > 0 in the log) and converged when, in addition, plateauRel is
below the tolerance; a counter increases at every evaluation at which t >= assessAfter and
all gating signals are converged, and is reset otherwise; the run stops when the counter
reaches stopConsecutive. The replay also evaluates the criteria of release 1.2 (an error
target on the 95% interval of the mean, a margin on the MSER search limit, a reference scale
per signal, a minimum effective sample size) on logs of any release, because every quantity they need is logged or follows
from the logged mean, rms and Neff. Variants in the window length, the batch size or the
search range cannot be replayed, because only the window difference at the configured window
is logged, and none is logged while a signal is not ready.

Options
  --gates a,b          gating signals (default: vol_Umag,vol_p)
  --criterion c        plateau (default), interval or both
  --tol x              plateau tolerance in percent (default 5)
  --tolInterval x      interval target in percent: 95% half-width of the mean relative to
                       max(|mean|, refScale) (default 1)
  --margin M           require the MSER minimum of every gating signal to lie at least M
                       batches inside its half-record search limit (default 0 = off). The
                       number of samples at each evaluation is logged by release 1.2 and is
                       otherwise recovered from the 'Time = ' lines of the log (one sample per
                       time step; use --sampleInterval if the function object sampled every
                       n-th step).
  --interior           same as --margin 1
  --minNeff n          require the logged effective sample size of every gating signal to
                       reach n (default 0 = off)
  --loggedRefScale u   reference scale used in the run (default 1)
  --refScales a,b      reference scale for each gating signal in the replay (default: the
                       logged one); the logged window differences are rescaled accordingly
  --assessAfter t      settling time before a stop may be issued (default 15)
  --consecutive n      consecutive converged evaluations required (default 2)
  --trace file.csv     write the per-evaluation trace

Usage:  python3 replayGate.py log.pimpleFoam [options]
"""
import argparse
import bisect
import math
import re
import sys

NUM = r"([-+0-9.eE]+)"
ROW = re.compile(
    r"statConv\[(\w+)\] t=" + NUM + " nStat=" + NUM + " transientEnd=" + NUM + " mean=" + NUM
    + " rms=" + NUM + " Neff=" + NUM + " CImean=" + NUM + r"% CIrms=(?:\[-)?" + NUM
    + r"%(?:,\+" + NUM + r"%\])? period=" + NUM + " win=" + NUM + " plateauRel=" + NUM
    + "% converged=(true|false)"
    + r"(?: nTotal=" + NUM + " limitGap=" + NUM + " hwMean=" + NUM + " intervalRel=" + NUM
    + "%)?")


def read_log(path):
    """Return (step_times, evaluations); each evaluation maps signal -> dict."""
    step_times, evals, cur = [], [], {}
    for line in open(path, errors="replace"):
        if line.startswith("Time = "):
            if cur:
                evals.append(cur)
                cur = {}
            step_times.append(float(line.split()[2]))
            continue
        m = ROW.search(line)
        if m:
            g = m.groups()
            cur[g[0]] = dict(t=float(g[1]), nStat=int(float(g[2])), ttr=float(g[3]),
                             mean=float(g[4]), rms=float(g[5]), Neff=float(g[6]),
                             ready=float(g[11]) > 0, plateau=float(g[12]),
                             nTotal=int(float(g[14])) if g[14] else None)
    if cur:
        evals.append(cur)
    return step_times, evals


def n_samples(step_times, t, sample_interval):
    """Number of samples taken up to the evaluation at time t."""
    k = bisect.bisect_left(step_times, t)
    k = min(range(max(k - 1, 0), min(k + 2, len(step_times))),
            key=lambda j: abs(step_times[j] - t))
    return (k + 1 + sample_interval - 1) // sample_interval


def on_limit(n_total, n_stat, batch=5):
    """True when the MSER minimum lies on the half-record search limit."""
    nb = n_total // batch
    return n_total - n_stat == (nb // 2 - 1) * batch


def limit_gap(n_total, n_stat, batch=5):
    """Batches between the MSER minimum and the half-record search limit."""
    nb = n_total // batch
    return (nb // 2 - 1) - (n_total - n_stat) // batch


def _betacf(a, b, x):
    """Continued fraction of the regularized incomplete beta function."""
    tiny, qab, qap, qam = 1e-300, a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    d = 1.0 / (d if abs(d) > tiny else tiny)
    h = d
    for m in range(1, 300):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        d = 1.0 / (d if abs(d) > tiny else tiny)
        c = 1.0 + aa / c if abs(c) > tiny else tiny
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        d = 1.0 / (d if abs(d) > tiny else tiny)
        c = 1.0 + aa / c if abs(c) > tiny else tiny
        de = d * c
        h *= de
        if abs(de - 1.0) < 1e-14:
            break
    return h


def _betainc(a, b, x):
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    lbt = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1 - x)
    if x < (a + 1.0) / (a + b + 2.0):
        return math.exp(lbt) * _betacf(a, b, x) / a
    return 1.0 - math.exp(lbt) * _betacf(b, a, 1.0 - x) / b


def t_quantile(p, nu):
    """Student-t quantile by bisection on the CDF (as in the compiled kernel)."""
    def cdf(t):
        x = nu / (nu + t * t)
        tail = 0.5 * _betainc(0.5 * nu, 0.5, x)
        return 1.0 - tail if t > 0 else tail
    lo, hi = 0.0, 1.0
    while cdf(hi) < p:
        hi *= 2.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if cdf(mid) < p:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def half_width(s):
    """95% half-width of the mean from the logged rms and Neff (release formula)."""
    neff = max(s["Neff"], 1e-300)
    return t_quantile(0.975, max(neff - 1.0, 0.5)) * s["rms"] / math.sqrt(neff)


def replay(step_times, evals, gates, tol, assess_after, consecutive, interior,
           sample_interval=1, trace=None, criterion="plateau", tol_interval=1.0,
           margin=None, ref_scales=None, logged_ref_scale=1.0, min_neff=0.0):
    """Replay the rule; tolerances in percent. Returns the stop time or None."""
    if margin is None:
        margin = 1 if interior else 0
    ref = {g: (ref_scales[i] if ref_scales else logged_ref_scale) for i, g in enumerate(gates)}
    count = 0
    rows = []
    for ev in evals:
        if not all(g in ev for g in gates):
            count = 0
            continue
        t = ev[gates[0]]["t"]
        ok = t >= assess_after
        flags = []
        for g in gates:
            s = ev[g]
            gap = None
            if margin > 0:
                n_total = s["nTotal"] or n_samples(step_times, s["t"], sample_interval)
                gap = limit_gap(n_total, s["nStat"])
            margin_ok = margin <= 0 or gap >= margin
            neff_ok = min_neff <= 0 or s["Neff"] >= min_neff
            denom = max(abs(s["mean"]), ref[g])
            plateau = (s["plateau"] * max(abs(s["mean"]), logged_ref_scale) / denom
                       if s["ready"] else float("inf"))
            interval = 100.0 * half_width(s) / denom if criterion != "plateau" else float("nan")
            plateau_ok = s["ready"] and plateau < tol
            interval_ok = criterion != "plateau" and interval < tol_interval
            if criterion == "interval":
                conv = interval_ok and margin_ok and neff_ok
            elif criterion == "both":
                conv = plateau_ok and interval_ok and margin_ok and neff_ok
            else:
                conv = plateau_ok and margin_ok and neff_ok
            flags.append((s["ttr"], s["ready"], plateau, interval, gap, conv))
            ok = ok and conv
        count = count + 1 if ok else 0
        rows.append((t, flags, count))
        if count >= consecutive:
            break
    if trace:
        with open(trace, "w") as f:
            hdr = ["t"] + [f"{g}_{k}" for g in gates
                           for k in ("ttr", "ready", "plateau", "interval", "limitGap",
                                     "converged")]
            f.write(",".join(hdr + ["counter"]) + "\n")
            for t, flags, c in rows:
                vals = [f"{t:.6g}"]
                for (ttr, rd, pl, iv, gap, cv) in flags:
                    vals += [f"{ttr:.6g}", str(int(rd)), f"{pl:.6g}" if rd else "nan",
                             f"{iv:.6g}", "" if gap is None else str(gap), str(int(cv))]
                f.write(",".join(vals + [str(c)]) + "\n")
    return rows[-1][0] if rows and rows[-1][2] >= consecutive else None


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("log")
    ap.add_argument("--gates", default="vol_Umag,vol_p")
    ap.add_argument("--criterion", default="plateau", choices=("plateau", "interval", "both"))
    ap.add_argument("--tol", type=float, default=5.0)
    ap.add_argument("--tolInterval", type=float, default=1.0)
    ap.add_argument("--margin", type=int, default=None)
    ap.add_argument("--interior", action="store_true")
    ap.add_argument("--minNeff", type=float, default=0.0)
    ap.add_argument("--loggedRefScale", type=float, default=1.0)
    ap.add_argument("--refScales", default=None)
    ap.add_argument("--assessAfter", type=float, default=15.0)
    ap.add_argument("--consecutive", type=int, default=2)
    ap.add_argument("--sampleInterval", type=int, default=1)
    ap.add_argument("--trace")
    a = ap.parse_args()
    gates = [g.strip() for g in a.gates.split(",") if g.strip()]
    refs = [float(x) for x in a.refScales.split(",")] if a.refScales else None
    if refs is not None and len(refs) != len(gates):
        sys.exit("--refScales needs one value per gating signal")
    step_times, evals = read_log(a.log)
    t_stop = replay(step_times, evals, gates, a.tol, a.assessAfter, a.consecutive,
                    a.interior, a.sampleInterval, a.trace, criterion=a.criterion,
                    tol_interval=a.tolInterval, margin=a.margin, ref_scales=refs,
                    logged_ref_scale=a.loggedRefScale, min_neff=a.minNeff)
    last = next((ev[gates[0]]["t"] for ev in reversed(evals) if gates[0] in ev), None)
    if t_stop is None:
        print(f"no stop within the logged record (last evaluation t = {last})")
        sys.exit(1)
    print(f"stop at t = {t_stop}")


if __name__ == "__main__":
    main()
