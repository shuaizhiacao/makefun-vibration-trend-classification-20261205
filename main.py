#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Stdlib only. Reads every ``*.in`` JSON object under ``MAKEFUN_INPUT_DIR``
(default ``/input``) and writes a matching ``*.out`` under
``MAKEFUN_OUTPUT_DIR`` (default ``/output``) with exactly the keys ``label``
and ``onset_time``.

Gates follow the sealed brief, in order:

* A: fewer than 15 active readings. Glitches during active periods count.
* B: last active time minus first active time is under 14 days.
* C: a clear upward departure only at the very end, a literal count of 2
  to 5 elevated clean active readings in that end elevation, and the last
  active time minus the midpoint of the last pre-departure active
  timestamp and the first elevated tail timestamp is under 7 days. One
  backward window counts those elevated samples. Zero dips and one brief
  sub-bar dip are that same count. After the left edge is known, a dip
  that is not clearly above the pre regime (at or below that level plus
  0.35 of the bar) rejects the window. Consecutive sub-bar samples abort
  a pending dip. A confirmed boundary needs a multi-sample quiet baseline
  and every notch sample at or below that floor; the right tip is then
  the zero-dip case of this same count. A shallow notch, or a prefix too
  short to prove that floor, rejects the end elevation. The shorter right
  tip is not kept. A second dip or six elevated readings is not C. A
  rejected window never falls back to a shorter trailing run. Both
  times come from the full active sequence, glitches kept. A restart transient
  does not trigger C: a noisy tail that peaks early and gives most of that
  elevation back toward the earlier level, a brief packed cold-start elevation after a quieter pre
  that is also already relaxing or unstable, or a tip that has already
  given most of that elevation back. Giveback is a finish at or below
  0.45 of the elevation, already present in more than the last sample
  when the tip is longer than two. The band (0.45, 0.55] does not exclude
  C through decay or relax; that gap is intentional. A mild settle that
  stays mostly elevated, including one near half or near 0.6 of the
  elevation, is still a short new elevation. Cadence and a long gap are clues, not
  proof: a stable elevated plateau after a packed burst or after days or
  weeks of silence still qualifies. A return to an earlier high regime is
  a sustained earlier plateau at the terminal level spanning days, not a
  few noisy hits. A lone glitch
  does not trigger C. Density does not change the count.
  A short cleaned series cannot confirm a change, but it still evaluates C.
  Classify any earlier confirmed change as such. An earlier departure
  candidate, sustained or spike, that sits before that terminal run is an
  ambiguous case between C and confirmation: it blocks C even when it
  failed the confirmation gates. Rule C fires only when no such earlier
  candidate exists.
* A confirmed change needs at least 15 active readings spanning 14 days, at
  least 6 active readings strictly before onset spanning 10 days, and at
  least 7 active readings at or after onset spanning 14 days. Glitches
  during active periods count in those gates. Candidates are tried in time
  order. For each one, a rising approach is backdated first, and the
  earliest onset that passes those gates is kept. Onset is the midpoint of
  the adjacent active readings that bracket that cleaned index, glitches
  kept. The earliest gate-pass whose shape is a change owns the decision.
  A gate-pass whose shape is ``no_change`` is not a confirmed change: later
  candidates still run, and Rule C still runs when no earlier departure
  candidate exists. A spike must show elevation and recovery in the
  post-onset group, and a recovering window still yields a candidate.
  Six post-onset active readings, or a post span from 7 days up to but not
  including 14, stays unconfirmed (``no_change``). That band is not C.
"""

from __future__ import annotations

import bisect
import json
import math
import os
from pathlib import Path

LABELS = (
    "sustained_rise",
    "step_stable",
    "spike_recovery",
    "no_change",
    "insufficient_data",
)
CHANGES = frozenset(("sustained_rise", "step_stable", "spike_recovery"))

# A low mode this many decades under a populated higher mode is the floor
# when that higher mode brackets the record.
FLOOR_GAP = 0.85
# Early-off floor. Bin edges can hide about one bin of a real decade gap,
# so this path accepts a slightly smaller split, and only for a low prefix
# that ends before a short late operating run.
EARLY_OFF_GAP = 0.75
# An isolated sample this far from its neighborhood, with both neighbors back,
# is a sensor glitch. A multi-reading spike is not.
GLITCH_DECADE = 0.45
# Smallest rise, in decades, that can be a departure from a quiet baseline.
MIN_BAR = 0.035
# A sample at or below pre_level + this share of the bar is not clearly
# above the pre regime. A one-dip window whose dip fails that floor is
# rejected. The same floor separates a regime boundary from a shallow
# aborted notch.
PRE_REGIME_CLEAR = 0.35
# Spec counts used by the early-off floor so it does not swallow rule C
# (2 to 5 elevated readings) or the unconfirmed band (6 readings, or a
# span of 7 days up to 14).
RULE_C_MAX = 5
AMBIGUOUS_SPAN_DAYS = 7.0


def _median(xs: list[float]) -> float:
    n = len(xs)
    if n == 0:
        return 0.0
    s = sorted(xs)
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def _mad(xs: list[float], center: float) -> float:
    if not xs:
        return 0.0
    return _median([abs(x - center) for x in xs])


def _log(v: float) -> float:
    return math.log10(v) if v > 0.0 else -12.0


def _sigma(xs: list[float], center: float | None = None) -> float:
    if len(xs) < 2:
        return 0.02
    c = _median(xs) if center is None else center
    return max(1.4826 * _mad(xs, c), 0.012)


def _slope(times: list[float], logs: list[float]) -> float:
    """Median of successive slopes, decades per day. Linear in the window."""
    n = len(times)
    if n < 2:
        return 0.0
    step = 1 if n <= 48 else max(1, n // 48)
    slopes = []
    prev = 0
    for j in range(step, n, step):
        dt = times[j] - times[prev]
        if dt > 1e-9:
            slopes.append((logs[j] - logs[prev]) / dt)
        prev = j
    return _median(slopes) if slopes else 0.0


def _floor_indices(times: list[float], values: list[float]) -> list[int]:
    """Inactive floor: a low mode about a decade under a higher operating mode.

    Two shapes count. A floor that brackets the record, with the operating
    level present in both halves, is dropped wherever it sits. An early low
    prefix that ends before a short late operating run is also a floor: the
    machine was off, then ran, and the run is too short for rule B. That
    late run is packed next to a sparse off prefix. A low prefix sampled
    on a similar interval is a real lower regime before a step, and it
    stays active. A rise that starts low and climbs into a high end has no
    empty decade between the two, so that early baseline stays active. A
    terminal departure of 2 to 5 readings, or six readings, or a post span
    of 7 days up to 14, is left in place so rule C and the ambiguous zone
    are not rewritten as a floor.
    """
    n = len(values)
    if n < 8:
        return []
    logs = [_log(v) for v in values]
    width = 0.05
    bins: dict[int, int] = {}
    for lv in logs:
        key = int(math.floor(lv / width))
        bins[key] = bins.get(key, 0) + 1
    keys = sorted(bins)
    best: tuple[float, int, int] | None = None
    for a, b in zip(keys, keys[1:]):
        gap = (b - a) * width
        if gap >= EARLY_OFF_GAP and bins[a] >= 1 and bins[b] >= 1:
            if best is None or gap > best[0]:
                best = (gap, a, b)
    if best is None:
        return []
    gap, low_key, high_key = best
    low = [i for i, lv in enumerate(logs) if int(math.floor(lv / width)) <= low_key]
    high = [i for i, lv in enumerate(logs) if int(math.floor(lv / width)) >= high_key]
    if len(low) < 2 or len(high) < 4:
        return []
    t0 = times[0]
    span = times[-1] - t0
    if span <= 0.0:
        return []
    early_cut = t0 + 0.45 * span
    late_cut = t0 + 0.55 * span
    high_early = any(times[i] <= early_cut for i in high)
    high_late = any(times[i] >= late_cut for i in high)
    if gap >= FLOOR_GAP and high_early and high_late:
        return low
    # Early-off floor: a low prefix that ends before one operating run, and
    # that run is only in the second half. Dropping it leaves rule B when
    # the remaining span is under 14 days. Leave the tail in place when it
    # is still rule C or the unconfirmed band:
    #   * at most RULE_C_MAX + 1 readings (2 to 5 is C, 6 is unconfirmed)
    #   * a span of AMBIGUOUS_SPAN_DAYS or more (7 to under 14 is
    #     unconfirmed; 14 or more can confirm a late step)
    # A rise that starts low and climbs has no empty decade, so it never
    # reaches this branch.
    if high_early or not high_late:
        return []
    if times[low[-1]] > times[high[0]]:
        return []
    if not any(times[i] <= early_cut for i in low):
        return []
    low_set = set(low)
    rest = [i for i in range(n) if i not in low_set]
    if len(rest) <= RULE_C_MAX + 1:
        return []
    if times[rest[-1]] - times[rest[0]] >= AMBIGUOUS_SPAN_DAYS - 1e-9:
        return []
    # A genuine lower regime before a later step is kept. The early-off
    # floor is a machine that was off, then ran a short late burst. That
    # burst is much denser than the low prefix. A low operating baseline
    # is sampled like the high plateau that follows it, so the two runs
    # have a comparable interval. Prefer keeping that prefix: under-deleting
    # a floor leaves rule B for a true short run only when the high mode is
    # the packed post-change tip, not when it is a same-cadence plateau.
    if _same_operating_cadence(times, low, rest):
        return []
    return low


def _interval_median(times: list[float], idxs: list[int]) -> float:
    """Median gap between successive timestamps in ``idxs``."""
    if len(idxs) < 2:
        return 0.0
    gaps = [times[idxs[j + 1]] - times[idxs[j]] for j in range(len(idxs) - 1)]
    gaps = [g for g in gaps if g > 1e-9]
    return _median(gaps) if gaps else 0.0


def _same_operating_cadence(times: list[float], low: list[int], rest: list[int]) -> bool:
    """True when the low prefix is sampled like the later high run.

    An off floor is sparse next to a packed late operating burst. A real
    lower regime before a step is logged on a similar interval, so the
    high mode is a plateau, not a short C-like tip. Comparable medians,
    within a small factor, keep the prefix active.
    """
    low_gap = _interval_median(times, low)
    high_gap = _interval_median(times, rest)
    if low_gap <= 1e-9 or high_gap <= 1e-9:
        return False
    ratio = low_gap / high_gap
    # A decade-off floor in the public short-run case is about twenty times
    # sparser than the burst. A same-regime step sits near 1. Keep the
    # prefix once the two intervals are within a factor of four.
    return 0.25 <= ratio <= 4.0


def _glitch_indices(times: list[float], values: list[float], active: list[int]) -> list[int]:
    """Isolated sensor glitches inside the active series.

    A point is a glitch when it alone sits far from both neighbors and those
    neighbors agree with each other. A run of elevated samples is a spike or
    a step, so it is kept. Neighbors only: a long series stays linear.
    """
    logs = [_log(values[i]) for i in active]
    found = []
    for k in range(1, len(active) - 1):
        left = logs[k - 1]
        right = logs[k + 1]
        here = logs[k]
        if abs(left - right) > 0.25:
            continue
        mid = 0.5 * (left + right)
        if abs(here - mid) >= GLITCH_DECADE and abs(here - left) >= 0.35 and abs(here - right) >= 0.35:
            found.append(active[k])
    return found


def _baseline(logs: list[float], times: list[float]) -> tuple[float, float]:
    """Early operating level and its robust sigma.

    Uses the first third of the cleaned series. When that window is bimodal
    (a cycle, or a floor the gap cut missed), the level is the upper half, so
    the quiet half of a cycle is not the baseline.
    """
    n = len(logs)
    end = max(8, n // 3)
    # Do not let the baseline window run past the first clear rise of the
    # whole series: stop once a later block sits well above the window.
    # One prefix median, refreshed on a stride. Recomputing it at every
    # sample is quadratic and blows the per-case time cap on a long series.
    window = logs[:end]
    level = _median(window)
    step = max(1, end // 24)
    k = 8
    while k < min(end, n - 6):
        if times[min(k, n - 1)] - times[0] < 10.0:
            k += step
            continue
        w = logs[:k]
        lv = _median(w)
        ahead = _median(logs[k : k + 6])
        if ahead > lv + max(0.10, 2.5 * _sigma(w, lv)):
            window = w
            level = lv
            break
        k += step
    srt = sorted(window)
    if not srt:
        return 0.0, 0.02
    spread = srt[min(len(srt) - 1, (9 * len(srt)) // 10)] - srt[len(srt) // 10]
    if spread > 0.35:
        # Upper mode of a cycle, not the midpoint of a spread that still
        # includes the trough. Take the top third.
        upper = srt[(2 * len(srt)) // 3 :]
        level = _median(upper)
        return level, _sigma(upper, level)
    level = _median(window)
    return level, _sigma(window, level)


def _end_level(logs: list[float], times: list[float], start: int) -> float:
    """Median of the last quarter of the post-onset span, in log amplitude."""
    if start >= len(logs):
        return 0.0
    span = times[-1] - times[start]
    cut = times[-1] - 0.25 * max(span, 1e-9)
    tail = [logs[j] for j in range(start, len(logs)) if times[j] >= cut]
    if len(tail) < 3:
        tail = logs[max(start, len(logs) - 4) :]
    return _median(tail)


def _refine_departure(logs: list[float], hit: int, base: float, bar: float) -> int:
    """Walk a window hit back to the first elevated sample of that run."""
    n = len(logs)
    k = hit
    while k > 1 and logs[k - 1] >= base + bar:
        k -= 1
    # A window median can clear while its first samples are still on the
    # old level. The departure is the first elevated sample, so a quiet
    # sample is not counted as post-onset.
    while k < n - 1 and logs[k] < base + bar:
        k += 1
    return k


def _smooth3(xs: list[float]) -> list[float]:
    """Three-point median. A single noisy dip does not reverse the walk."""
    n = len(xs)
    out = []
    for i in range(n):
        a = xs[i - 1] if i > 0 else xs[i]
        c = xs[i + 1] if i + 1 < n else xs[i]
        out.append(_median([a, xs[i], c]))
    return out


def _backdate_ramp(
    times: list[float],
    logs: list[float],
    dep: int,
    bar: float,
    smoothed: list[float],
) -> int:
    """Start of a finite slow ramp that the bar-crossing sample only finishes.

    ``smoothed`` is the three-point median of ``logs``, built once by the
    caller. A long departure train must not rebuild it per candidate.

    ``dep`` is the first cleaned sample at or above ``base + bar``. On a
    slow ramp that sample is late: earlier cleaned samples are already
    rising from the quiet level toward the departure. Walk back along that
    rise to the first sample of the sustained departure. A flat prefix, a
    jump with no preceding rise, or a crossing that falls back to the quiet
    level stays at the bar crossing. The caller tries this index and the
    bar-crossing index, and keeps the earliest onset whose active-bracket
    midpoint passes the confirmation gates. A crossing that fails those
    gates can still confirm through this earlier index.
    """
    n = len(logs)
    if dep < 2 or dep >= n - 2:
        return dep
    ahead = logs[dep : min(n, dep + 12)]
    if len(ahead) < 3:
        return dep
    dest = _median(ahead)
    # Quiet level from well before the crossing. A window that ends only
    # six samples back still sits on a slow ramp, and then the leave floor
    # is already partway up the rise.
    q1 = max(0, dep - 12)
    q0 = max(0, q1 - 12)
    if q1 - q0 < 3:
        return dep
    quiet = _median(logs[q0:q1])
    full = dest - quiet
    if full < max(0.045, 0.8 * bar):
        return dep
    # A jump off a flat prefix is the departure. The samples before it have
    # to already be part of the rise before a steep last step is walked.
    # A slow ramp that has already climbed most of the way, then lands on
    # a high plateau, is not that jump: the pre-level is already well
    # above the quiet level.
    pre_level = _median(logs[max(0, dep - 4) : dep])
    last_dt = times[dep] - times[dep - 1]
    if (
        logs[dep] - pre_level > 0.65 * full
        and last_dt < 2.0
        and pre_level < quiet + 0.30 * full
    ):
        return dep
    # The crossing must stick. A sample in the next few that is back on
    # the quiet level is a blip the window median cleared, not a ramp.
    nxt = logs[dep : min(n, dep + 5)]
    if any(x <= quiet + max(0.012, 0.15 * full) for x in nxt):
        return dep
    # ``smoothed`` is the one three-point median for this classify. A dense
    # candidate train must not rebuild it on every ramp. The walk uses
    # that series only.
    sm = smoothed
    # The approach itself has to be a rise, and that rise has to be the
    # same departure, not baseline drift before a jump. Compare the
    # approach with the slope once the series has settled after the
    # crossing, not with the single step onto a plateau. A finite ramp
    # that lands on a high plateau still has a rising approach. A jump
    # off a quiet level does not.
    a0 = max(0, dep - 6)
    pre_dt = times[dep] - times[a0]
    if pre_dt < 0.5:
        return dep
    pre_slope = (sm[dep] - sm[a0]) / pre_dt
    if pre_slope <= 1e-4:
        return dep
    # Settled slope starts a couple of samples after the crossing so one
    # landing step is not the whole post slope. A missing tail is not a
    # refusal: the rise before the bar is enough when it has already
    # climbed a substantial share of the full rise.
    s0 = min(n - 1, dep + 2)
    s1 = min(n - 1, dep + 6)
    settled = 0.0
    if times[s1] - times[s0] >= 0.5:
        settled = (sm[s1] - sm[s0]) / (times[s1] - times[s0])
    climbed_share = (pre_level - quiet) / full if full > 1e-9 else 0.0
    # A steep settled rise after a flat approach is a step. A plateau
    # (settled slope near zero) after a real climb is the end of the ramp.
    if settled > 1e-4 and settled > 4.0 * pre_slope and climbed_share < 0.45:
        return dep
    approach = sm[a0 : dep + 1]
    ups = sum(1 for a, b in zip(approach, approach[1:]) if b > a + 1e-4)
    if len(approach) >= 4 and ups < (len(approach) - 1) // 2:
        return dep
    # Leave the quiet level on the smoothed series. A single raw dip back
    # to the baseline is noise, not the start of the ramp. A smoothed dip
    # that large is a real break.
    floor = quiet + 0.08 * full
    k = dep
    while k > 1:
        if sm[k - 1] <= floor:
            break
        if sm[k - 1] < sm[k] - 0.40 * full:
            break
        if times[k] - times[k - 1] > 7.0:
            break
        k -= 1
        if times[dep] - times[k] > 28.0:
            break
    if k >= dep:
        return dep
    # The walked stretch must have climbed. Compare the end of the walk
    # with its start on the smoothed series, so one noisy sample at the
    # crossing does not hide a real rise, and one noisy sample at the
    # start does not invent one.
    climbed = sm[min(n - 1, dep + 1)] - sm[k]
    if climbed < 0.18 * full:
        return dep
    if _slope(times[k : dep + 1], sm[k : dep + 1]) <= 1e-5:
        return dep
    return k


def _window_levels(logs: list[float], i: int) -> tuple[float, list[float]]:
    """Median of this five-sample window, and the samples after it.

    The tail is the next window, at most five samples. It may be shorter
    when the series ends. An empty tail is not persistence and not a
    recovery.
    """
    return _median(logs[i : i + 5]), logs[i + 5 : i + 10]


def _window_departs(logs: list[float], i: int, base: float, bar: float) -> bool:
    """Sustained path: this window clears the bar and the next stays up.

    A step or a rise that is still climbing must persist into the next
    window. A short elevated tail still counts: a late step can have only
    one or two samples after the window and still be a candidate.
    Persistence is that tail staying up, not a minimum span in days.
    Confirmation still requires the post-onset group to span 14 days. A
    spike that recovers fails this test on purpose; ``_window_spike``
    accepts that shape instead.
    """
    window, tail = _window_levels(logs, i)
    if window < base + bar or not tail:
        return False
    return _median(tail) >= base + 0.65 * bar


def _window_spike(logs: list[float], i: int, base: float, bar: float) -> bool:
    """Spike path: an elevated window followed by a recovery window.

    The next window must fall back toward the baseline, and it must be a
    real window (at least three samples). That recovery is what a sustained
    test rejects, and it must still emit a candidate. One low sample after
    an elevated window is not a recovery. A single tip is a glitch and is
    already removed; this window is five samples, so the elevation itself
    is multi-reading.
    """
    window, tail = _window_levels(logs, i)
    if window < base + bar or len(tail) < 3:
        return False
    return _median(tail) < base + 0.65 * bar


def _departure_candidates(times: list[float], logs: list[float], base: float, bar: float) -> list[int]:
    """Candidate departure indices in time order.

    Two window tests share the same elevated-window requirement. The
    sustained path also needs the next window to stay up, which is a step
    or a rise. The spike path accepts that next window falling back, so a
    multi-reading spike that recovers inside the following window is still
    a candidate. A failed or unconfirmed candidate does not end the search.
    The next candidate is a later departure that follows a return toward
    the baseline, so a later index of the same elevated run is not a new
    event. The caller keeps the earliest candidate that passes the
    confirmation gates.
    """
    n = len(logs)
    found: list[int] = []
    i = 6
    # After a candidate, wait for a window back near the baseline before
    # accepting another. Sliding the index forward inside one run would
    # turn an unconfirmed onset into a false confirmation.
    awaiting_return = False
    quiet = base + 0.65 * bar
    while i <= n - 6:
        if times[i] - times[0] < 10.0:
            i += 1
            continue
        if awaiting_return:
            if _median(logs[i : i + 5]) < quiet:
                awaiting_return = False
            i += 1
            continue
        if not (_window_departs(logs, i, base, bar) or _window_spike(logs, i, base, bar)):
            i += 1
            continue
        k = _refine_departure(logs, i, base, bar)
        if k > 0 and (not found or k > found[-1]):
            found.append(k)
        awaiting_return = True
        i += 1
    return found


def _first_departure(times: list[float], logs: list[float], base: float, bar: float) -> int | None:
    """Index of the earliest sustained departure above ``base + bar``, or None."""
    cands = _departure_candidates(times, logs, base, bar)
    return cands[0] if cands else None


# Giveback gray band, shared by ``_restart_decay`` and ``_tip_relaxing``.
# Decay and relax fire only when the finish is at or below ``0.45 * elev``
# (and, for a tip longer than two, more than the last sample has already
# given that much back). The open-closed band ``(0.45, 0.55]`` therefore
# does not exclude rule C through either predicate. That is intentional:
# a mild settle, including one near half and one near ``0.6 * elev``, stays
# a short new elevation. Do not close the band by tightening the cutoff.
def _restart_decay(tail: list[float], pre_level: float, bar: float) -> bool:
    """True when a short elevated tail has given most of an early peak back.

    A restart raises briefly, then decays toward the earlier level. The
    peak sits in the first half, and the finish has already given most of
    that elevation back: it is clearly closer to the pre level than to the
    peak, and more than the last sample has made that giveback. A tip that
    stays mostly elevated is a short new elevation, including one that only
    settles partway (still nearer the peak than the pre level, such as
    about 0.6 of the elevation, and the gray band just above 0.45). That
    partial settle is not this shape.
    One later uptick does not hide a real fall. A two-sample tail has no
    post-peak sample, so it is not this shape; a relaxing tip, or a packed
    cold start that is also unstable, still excludes it through
    ``_restart_context``.
    """
    n = len(tail)
    if n < 3:
        return False
    peak_at = 0
    for j in range(1, n):
        if tail[j] > tail[peak_at]:
            peak_at = j
    # Peak in the first half of the run. A new step peaks at the end, or
    # holds a late plateau, and is kept.
    if peak_at > (n - 1) // 2:
        return False
    peak = tail[peak_at]
    end = tail[-1]
    elev = peak - pre_level
    if elev < max(bar, 0.02):
        return False
    # Most of the elevation given back. The finish is clearly closer to
    # the pre level than to the peak. A mild settle that still sits near
    # the peak (about 0.6 of the elevation, or any remainder above half)
    # is a short new elevation and stays eligible for C.
    if end - pre_level > 0.45 * elev:
        return False
    if peak - end < 0.55 * elev:
        return False
    later = tail[peak_at + 1 :]
    if len(later) < 2:
        return False
    # The giveback is already in the tail, not only the last sample. One
    # noisy dip at the end does not turn a held elevation into a decay.
    given = 0
    for x in later:
        if x - pre_level <= 0.45 * elev and peak - x >= 0.55 * elev:
            given += 1
    if given < 2:
        return False
    # Net fall from the peak. One noisy uptick is allowed; a finish that
    # is back above the first post-peak sample is still rising.
    if later[-1] > later[0] + 0.08 * elev and later[-1] > peak - 0.30 * elev:
        return False
    return True


def _tip_relaxing(tail: list[float], pre_level: float, bar: float) -> bool:
    """True when a short elevated tip has given most of its rise back.

    Same gray band as ``_restart_decay``: a finish in ``(0.45, 0.55]`` of
    the elevation is not this fall, on purpose, so a mild settle is not
    excluded from rule C.

    A restart can stay above the bar without a clean early-peak shape.
    What marks it is motion toward the pre level: the finish has given
    most of the elevation back, so it is clearly closer to the pre level
    than to the peak. A new elevation that stays up fails that test,
    including a mild settle that remains nearer the peak (about 0.6 of
    the elevation) and one that begins after a gap of days to weeks. A
    climb fails it too. Two samples count when the second has given most
    of that elevation back. A longer tip needs the fall in more than the
    last sample, so one noisy dip does not hide a stable new level.
    """
    n = len(tail)
    if n < 2:
        return False
    peak = max(tail)
    elev = peak - pre_level
    if elev < max(bar, 0.02):
        return False
    end = tail[-1]
    # Most of the elevation given back. A finish still above half the
    # elevation is mostly elevated, not a decay.
    if peak - end < 0.55 * elev or end - pre_level > 0.45 * elev:
        return False
    if n == 2:
        return True
    fallen = 0
    for x in tail:
        if peak - x >= 0.55 * elev and x - pre_level <= 0.45 * elev:
            fallen += 1
    return fallen >= 2


def _tip_unstable(tail: list[float], pre_level: float, bar: float) -> bool:
    """True when a short tip does not hold a new level.

    Used only as the amplitude half of a packed cold start. A held
    plateau, flat or high, fails this test even when the tip is packed.
    A giveback toward the pre level counts, as does a tip that wanders
    by a large share of its own elevation, or that is still climbing
    hard off the pre level. One tiny wiggle on a plateau does not.
    """
    n = len(tail)
    if n < 2:
        return False
    if _tip_relaxing(tail, pre_level, bar):
        return True
    lo = min(tail)
    hi = max(tail)
    elev = hi - pre_level
    if elev < max(bar, 0.02):
        return False
    # Still climbing hard: the finish is the high point and it sits well
    # above the start. A plateau's last sample can be the max by a wiggle;
    # that wiggle is a small share of the elevation.
    if tail[-1] >= hi - 1e-12 and tail[-1] - tail[0] >= 0.35 * elev:
        return True
    # Spread inside the tip, not a held level. The range has to be a
    # large share of the elevation above the pre level.
    return hi - lo >= 0.35 * elev


def _restart_context(
    times_clean: list[float],
    logs: list[float],
    start: int,
    pre_level: float,
    bar: float,
) -> bool:
    """True when the terminal 2 to 5 run is a brief restart elevation.

    RULES: a restart transient raises values briefly and does not trigger
    C. The shape need not be a peak-then-fall. A two-sample tip counts
    when the extra evidence is present.

    A long gap before the tip is a clue, not proof. Sampling may leave
    days to weeks of silence, onset may fall in that gap, and a baseline
    that stays higher after the silence can be a real step. The gap alone
    never excludes the tip.

    Extra evidence is amplitude, not cadence. A tip that is already
    relaxing has given most of its elevation back toward the pre level,
    and that fall is shared by more than the last sample when the tip is
    longer than two. A mild settle that stays mostly elevated is not that
    fall. A packed cold start (a long quiet
    pre, then a tip packed much faster than that cadence, lasting under
    a day, after a pause that breaks the cadence) is only a clue. It
    excludes the tip only together with amplitude evidence on that tip:
    the same giveback, or a tip that does not hold a level (it wanders
    by a large share of its elevation, or it is still climbing hard).
    A stable flat or high plateau after that packed burst stays
    eligible. A long gap alone never excludes. A decaying tail is
    ``_restart_decay``.
    """
    n_tail = len(logs) - start
    if start <= 0 or n_tail < 2 or n_tail > RULE_C_MAX:
        return False
    tail = logs[start:]
    # Still above the pre level. A tip that has already fallen through the
    # bar is not an elevated restart.
    if logs[-1] < pre_level + 0.5 * bar:
        return False
    if _median(tail) < pre_level + bar:
        return False
    gap = times_clean[start] - times_clean[start - 1]
    pre_gaps = [
        times_clean[j + 1] - times_clean[j]
        for j in range(start - 1)
        if times_clean[j + 1] - times_clean[j] > 1e-9
    ]
    typical = _median(pre_gaps) if pre_gaps else 0.0
    # Already relaxing toward the pre level. This does not need a gap and
    # does not need a packed tip. A stable new elevation, including one
    # that starts after a long gap, fails it.
    if _tip_relaxing(tail, pre_level, bar):
        return True
    # Cold start is a sampling clue, not a restart by itself. A long
    # quiet pre, then a packed tip much faster than that cadence and
    # lasting under a day, after a pause that breaks the cadence, still
    # needs amplitude evidence on the tip. A weekend gap on the same
    # cadence is uneven sampling. A same-cadence tip after a quiet pre
    # is a new elevation. A large gap is not required and is not enough
    # on its own. A stable plateau after the packed burst stays eligible.
    tip_gaps = [
        times_clean[start + j + 1] - times_clean[start + j]
        for j in range(n_tail - 1)
        if times_clean[start + j + 1] - times_clean[start + j] > 1e-9
    ]
    if not tip_gaps or typical <= 1e-9:
        return False
    tip_med = _median(tip_gaps)
    if tip_med <= 1e-9 or typical / tip_med < 5.0:
        return False
    recent = logs[max(0, start - 4) : start]
    if not recent or _median(recent) > pre_level + 0.35 * bar:
        return False
    pre_span = times_clean[start - 1] - times_clean[0]
    tip_span = times_clean[-1] - times_clean[start]
    if pre_span < 14.0 or tip_span >= 1.0 - 1e-9:
        return False
    if pre_span < 4.0 * max(tip_span, 0.25):
        return False
    # The pause before the burst has to break the cadence. A packed tip
    # that continues the recent interval is a new elevation logged faster,
    # not a cold start. A long gap without this packed evidence is not
    # enough, and the packed layout itself is not enough: the tip also
    # has to fail to hold its new level.
    if gap < max(1.0, 1.5 * typical):
        return False
    return _tip_unstable(tail, pre_level, bar)


def _earlier_high_regime(
    times_clean: list[float],
    logs: list[float],
    start: int,
    elev_level: float,
    bar: float,
) -> bool:
    """True when the terminal level is a return to an earlier plateau.

    A regime is a sustained run at the terminal level that spans days, not
    three noisy samples near ``elev_level - 0.5 * bar``. A cycle can clear
    that looser bar for a few hits and still be a new end elevation. The
    plateau must hold at least four readings across two days, and it must
    finish before the terminal run.
    """
    if start < 4:
        return False
    level = elev_level - 0.35 * bar
    run = 0
    run_start = 0
    for i, x in enumerate(logs[:start]):
        if x >= level:
            if run == 0:
                run_start = i
            run += 1
            if run >= 4 and times_clean[i] - times_clean[run_start] >= 2.0 - 1e-9:
                return True
        else:
            run = 0
    return False


def _pre_regime(logs: list[float], edge: int) -> float | None:
    """Median of the samples immediately before ``edge``, or None.

    The pre regime is that quiet baseline, not the elevated neighbors of
    a notch. Two samples are the minimum that can name a level.
    """
    if edge < 2:
        return None
    pre = logs[max(0, edge - 6) : edge]
    if len(pre) < 2:
        return None
    return _median(pre)


def _pre_floor(pre_level: float, bar: float) -> float:
    """Highest level that is still at or near the pre regime.

    A sample at or below this floor has returned to the pre regime. The
    floor is ``pre_level + 0.35 * bar``. Clearly above it is the only
    dip a one-dip window may keep.
    """
    return pre_level + PRE_REGIME_CLEAR * bar


def _clear_of_pre(level: float, pre_level: float, bar: float) -> bool:
    """True when ``level`` is clearly above the pre regime.

    At or below ``pre_level``, or only a small share of the bar above it,
    is a return to that regime. Equality with the floor fails the test.
    """
    return level > _pre_floor(pre_level, bar) + 1e-9


def _scan_end_elevation(
    times_clean: list[float],
    logs: list[float],
    base: float,
    bar: float,
) -> tuple[str, int, int]:
    """One backward window over the tip. One elevated count.

    Walk from the final sample toward the pre regime. Elevated means at
    or above ``base + bar``. The same counter covers a pure tip and a
    tip with one dip: each elevated sample increments it, and the walk
    rejects as soon as that count passes five. A pure tip is the zero-dip
    case, so its length is the elevated count. There is no second pass
    and no shorter recount of a rejected window.

    A sub-bar sample is the one allowed dip only when it is a single
    sample, elevated samples sit on both sides, and, once the left edge
    is known, the sample is clearly above the pre regime. That regime is
    the median of the samples before the left edge, not the elevated
    neighbors of the dip. Clearly above means above
    ``pre_level + 0.35 * bar``. A dip at or below that floor, including
    a dip at the pre level itself, rejects the whole window. The
    right-hand run is not a new tip.

    Consecutive sub-bar samples abort that one-sample dip before a left
    elevated close. The aborted notch is judged against the pre regime
    of the right tip, the lower half of the prefix before the abort
    pair. When a multi-sample quiet baseline exists and every sample of
    the notch sits at or near that floor, the quiet run is a real regime
    boundary and the right tip stands as the zero-dip case of this same
    counter. That is intentional. A sample still above that floor,
    including one further left than the pending sample, is a shallow
    incomplete notch: the end elevation is rejected and the shorter
    right tip is not accepted. A prefix too short to name that floor is
    the same rejection. "Cannot tell" is not a boundary.

    ``"ok"`` is an elevated count in 2 to 5. ``start`` is the first index
    of the window and ``n_elev`` is the elevated count, not the length.
    With one dip the window is at most six samples: five elevated plus
    that dip. ``"reject"`` is an elevated end that is not that count:
    more than five elevated samples, two dips, a return to the pre
    regime, a shallow aborted notch, an unproven quiet floor, or a
    window longer than six when a dip is present. The caller must not
    replace it with the trailing
    contiguous run. ``"miss"`` does not open a window: a quiet final
    point, or one elevated point with no dip joining an earlier
    elevated sample.
    """
    n = len(logs)
    if n < 2 or len(times_clean) != n:
        return "miss", 0, 0
    thresh = base + bar
    # A quiet final point is not an end elevation. Do not open a window.
    if logs[-1] < thresh:
        return "miss", 0, 0

    n_elev = 0
    n_dip = 0
    # Sub-bar index waiting for an elevated sample on its left. A dip
    # counts only after that sample arrives. A second sub-bar sample
    # aborts it; the abort is not by itself a new tip.
    pending: int | None = None
    start = n - 1
    i = n - 1
    while i >= 0:
        if logs[i] >= thresh:
            if pending is not None:
                # Elevated samples now sit on both sides. That is one dip.
                # A second one rejects. The pre-regime test uses the left
                # edge, which is not known until the walk stops, so the
                # floor is not taken from the elevated neighbors.
                n_dip += 1
                if n_dip > 1:
                    return "reject", 0, 0
                pending = None
            n_elev += 1
            start = i
            # Same cap for a pure tip and a one-dip tip. Stop here. Do
            # not keep walking, and do not recount the piece after a dip.
            if n_elev > RULE_C_MAX:
                return "reject", 0, 0
            i -= 1
            continue
        # Sub-bar. The right side is already elevated: the walk started
        # on an elevated final point. A one-sample dip needs an elevated
        # neighbor on its left, so this sample is only pending until that
        # neighbor is seen. Consecutive sub-bar samples never close it.
        # The whole aborted notch is a regime boundary only when a
        # multi-sample quiet baseline exists and every sample sits on
        # it. The right tip then stands as the zero-dip case of this
        # same counter. A shallow sample, or a prefix too short to
        # prove that floor, rejects the end elevation. Do not keep
        # the shorter right tip.
        if pending is not None or i == 0 or logs[i - 1] < thresh:
            if not _aborted_notch_is_regime_boundary(logs, i, start, thresh, bar):
                return "reject", 0, 0
            break
        pending = i
        i -= 1

    if n_dip > 1 or n_elev > RULE_C_MAX:
        return "reject", 0, 0
    if n_dip == 1:
        # The dip is the one sub-bar sample inside ``start .. n``.
        # After the left edge is known, a return to the pre regime
        # rejects the whole window. The right-hand run is not a new tip.
        if start <= 0 or n_elev < 2:
            return "reject", 0, 0
        dip_at = next(j for j in range(start, n) if logs[j] < thresh)
        pre_level = _pre_regime(logs, start)
        if pre_level is None or not _clear_of_pre(logs[dip_at], pre_level, bar):
            return "reject", 0, 0
        # Five elevated plus that one dip is six samples.
        if (n - start) > RULE_C_MAX + 1:
            return "reject", 0, 0
    elif n_elev < 2 or start <= 0:
        return "miss", 0, 0
    if times_clean[-1] - times_clean[start] >= 7.0:
        return "reject", 0, 0
    return "ok", start, n_elev


def _quiet_baseline_before(logs: list[float], edge: int) -> float | None:
    """Multi-sample quiet level strictly before ``edge``, or None.

    The lower half of that prefix names the level. The aborted notch is
    not part of the prefix, so it cannot set the floor it is judged
    against. An elevated run in the same prefix sits in the upper half
    and does not lift the level. Two samples are the minimum. Fewer
    than that is insufficient evidence, not a quiet floor.
    """
    if edge < 2:
        return None
    ordered = sorted(logs[:edge])
    half = ordered[: max(2, (len(ordered) + 1) // 2)]
    return _median(half)


def _aborted_notch_is_regime_boundary(
    logs: list[float],
    at: int,
    tip_start: int,
    thresh: float,
    bar: float,
) -> bool:
    """True only for a confirmed quiet boundary, never for missing evidence.

    Consecutive sub-bar samples never close a one-sample dip. Three states:

    * confirmed boundary: a multi-sample quiet baseline exists before the
      abort pair, and every sample of the aborted notch sits at or below
      ``pre_level + 0.35 * bar``. The right tip may stand as the zero-dip
      case of the same counter. That is a real regime boundary, not a
      recount of a rejected longer window.
    * shallow abort: that baseline exists and any notch sample is still
      above the floor. The caller rejects the whole end elevation.
    * insufficient evidence: the prefix before the abort pair is too
      short to name a quiet floor (``pre_level is None``). That is the
      same rejection. "Cannot tell" is not a boundary, and the shorter
      right tip is not accepted.

    The pre regime is the lower half of the prefix before the abort pair,
    not the median of the pair itself. The pending sample next to the tip
    is the one a reviewer sees first. A sample further left that is still
    above that floor is the same shallow incomplete notch, or a second
    notch without a clean left elevated close. A single sub-bar sample
    is not this abort.
    """
    n = len(logs)
    if at < 0 or tip_start <= 0 or tip_start > n:
        return False
    pending = tip_start - 1
    # A consecutive abort needs the pending sample and at least one
    # sub-bar sample on its left. One sub-bar sample at the edge is the
    # pre regime of a pure tip, not this abort. The caller still treats
    # a False here as reject, so a malformed call must not invent a
    # boundary. A genuine one-sample edge is not passed in: the walk
    # only calls this once a consecutive sub-bar run is already open.
    if pending < 1 or logs[pending] >= thresh or logs[pending - 1] >= thresh:
        return False
    # The aborted notch is the pending sample and the consecutive sub-bar
    # samples on its left. The baseline is the lower half of the prefix
    # before that pair, so the notch cannot name its own floor. No
    # baseline means the floor is unproven.
    pre_level = _quiet_baseline_before(logs, pending - 1)
    if pre_level is None:
        return False
    # Every sample of the abort has to sit on that baseline. The pending
    # sample next to the tip is the one the brief names. A sample further
    # left that is still above the floor is the same shallow notch: the
    # right tip is not a new window.
    notch_start = pending
    while notch_start > 0 and logs[notch_start - 1] < thresh:
        notch_start -= 1
    return all(
        not _clear_of_pre(logs[j], pre_level, bar)
        for j in range(notch_start, tip_start)
    )


def _active_bracket(
    times_active: list[float],
    t_first_elevated: float,
) -> tuple[float, float] | None:
    """Last pre-departure active time and first elevated tail time.

    ``t_first_elevated`` is the cleaned start of the elevated tail, mapped
    back onto the full active sequence. A glitch that sits in that bracket
    is the last pre-departure active timestamp. The first elevated tail
    timestamp is the active time of that cleaned start, not a later neighbor.
    Times are strictly increasing, so the neighbor is a binary search.
    """
    n = len(times_active)
    if n < 2:
        return None
    i = bisect.bisect_left(times_active, t_first_elevated - 1e-9)
    if i <= 0 or i >= n:
        return None
    if abs(times_active[i] - t_first_elevated) > 1e-9:
        return None
    return times_active[i - 1], times_active[i]


def _rule_c(
    times_active: list[float],
    times_clean: list[float],
    logs: list[float],
    base: float,
    bar: float,
) -> tuple[int, int] | None:
    """Strict rule C: a literal 2 to 5 elevated clean readings, only at the end.

    Returns the accepted window ``(start, n_elev)``, or None. The caller
    uses that start. It does not scan again and it does not recount a
    rejected window as a shorter trailing run.

    The count is elevated clean readings in one end-elevation window, at
    or above ``base + bar``. Zero dips and one brief sub-bar dip are the
    same count: the window length may include that one dip, and the
    elevated points inside it are what is counted. A pure tip is the
    zero-dip case of that window. After the left edge is known, a dip
    that is not clearly above the pre regime rejects the window. Clearly
    above means above ``pre_level + 0.35 * bar``. Consecutive sub-bar
    samples abort a pending dip. When a multi-sample quiet baseline
    exists and every notch sample sits on it, the boundary is real and
    the right tip is that zero-dip case. When any sample is still above
    that floor, or the prefix is too short to prove the floor, the end
    elevation is rejected and the shorter right tip is not kept. An
    invalid window (two dips, a return to the pre regime, a shallow
    aborted notch, an unproven quiet floor, a quiet final point, or more
    than five elevated points) is rejected.
    It is not recounted as the shorter piece after the dip. Density does
    not remap the count: six or more elevated
    readings never qualify, and one elevated reading never does.
    Both time calculations use the full active timestamps, glitches kept:
    ``t_last`` is the last active time, and the midpoint is between the
    last pre-departure active timestamp and the first elevated tail
    timestamp. A glitch inside that bracket is the pre-departure
    timestamp, not the cleaned neighbor alone. A restart that has given
    most of an early peak back, a packed cold start that is also relaxing
    or unstable, a tip already
    relaxing toward the pre level, a return to a sustained earlier
    plateau at this level, and a lone glitch do not qualify. Cadence and
    a long gap are not that restart: a short new elevation that stays up,
    including a stable plateau after a packed burst, still qualifies.
    Call this only when no earlier departure candidate exists before the
    terminal run. An earlier sustained or spike window is an ambiguous
    case between C and confirmation even when it failed the gates, and
    the caller returns ``no_change`` for that tip. A gate-pass whose
    shape is a change is classified as that change. A gate-pass whose
    shape is ``no_change`` does not occupy the level and does not by
    itself block C.
    """
    if len(times_active) < 2 or len(logs) < 2 or len(times_clean) != len(logs):
        return None
    # One window. A pure tip is the zero-dip case. A rejected window
    # (two dips, a return to the pre regime, a shallow aborted notch, a
    # quiet final point, an unproven quiet floor, or more than five
    # elevated points) is not replaced by a shorter trailing piece. A
    # miss is not an end elevation either. A confirmed quiet baseline
    # before a short right tip is a regime boundary of this same
    # counter, not that recount. A prefix too short to prove the floor
    # is a rejection.
    status, start, n_elev = _scan_end_elevation(times_clean, logs, base, bar)
    if status != "ok":
        return None
    if start <= 0 or n_elev < 2 or n_elev > RULE_C_MAX:
        return None
    pre = logs[max(0, start - 6) : start]
    if not pre:
        return None
    pre_level = _median(pre)
    elev_level = _median(logs[start:])
    # Same bar as the departure detector. No extra absolute floor.
    if elev_level < base + bar:
        return None
    if elev_level < pre_level + bar:
        return None
    # Return to an earlier high regime: a sustained plateau already at the
    # terminal level, spanning days, not three noisy hits near that level.
    # A cycle can sit near ``elev_level - 0.5 * bar`` for a few samples
    # without having occupied the new level. The plateau has to hold at
    # least four readings across two days, and it has to end before the
    # terminal run so a rising approach is not that plateau.
    if _earlier_high_regime(times_clean, logs, start, elev_level, bar):
        return None
    # Restart transient. A peak that has given most of its elevation back
    # is one shape. A mild settle that stays mostly elevated is not.
    # A tip already
    # relaxing toward the pre level is another. A packed cold start
    # excludes only when that tip is also relaxing or unstable: cadence
    # alone does not. A long gap alone does not either. A short new
    # elevation that stays up, including a stable plateau after a packed
    # burst, still qualifies.
    if logs[-1] < pre_level + 0.5 * bar:
        return None
    if _restart_decay(logs[start:], pre_level, bar):
        return None
    if _restart_context(times_clean, logs, start, pre_level, bar):
        return None
    bracket = _active_bracket(times_active, times_clean[start])
    if bracket is None:
        return None
    t_pre, t_first = bracket
    t_last = times_active[-1]
    mid = 0.5 * (t_pre + t_first)
    if t_last - mid >= 7.0 - 1e-9:
        return None
    return start, n_elev


def _spike_in_post(pre: float, bar: float, post_logs: list[float], post_times: list[float]) -> bool:
    """Elevation and recovery both sit in the post-onset cleaned group.

    A spike is a multi-reading run above the pre-onset level that later
    comes back toward that level, still inside the same post group. A single
    tip is not a spike. Recovery that only happens before onset, or that
    never arrives before the series ends, is not a spike either.
    """
    n = len(post_logs)
    if n < 5 or len(post_times) != n:
        return False
    elev = pre + bar
    peak_at = 0
    for j in range(1, n):
        if post_logs[j] > post_logs[peak_at]:
            peak_at = j
    peak = post_logs[peak_at]
    if peak < elev:
        return False
    # Multi-reading elevation, not a single tip. Multi-day: the elevated
    # samples themselves span at least a day, not merely the post group.
    above = [j for j in range(n) if post_logs[j] >= elev]
    if len(above) < 3:
        return False
    if post_times[above[-1]] - post_times[above[0]] < 1.0 - 1e-9:
        return False
    # Recovery follows the peak and comes back toward the earlier baseline.
    # Three readings, not one dip. The level is at least 45% of the peak
    # elevation given back.
    recovered = pre + 0.55 * (peak - pre)
    n_back = sum(1 for j in range(peak_at + 1, n) if post_logs[j] <= recovered)
    return n_back >= 3


def _morphology(
    pre: float,
    post: float,
    end: float,
    peak: float,
    post_logs: list[float],
    post_times: list[float],
    bar: float,
) -> str:
    """Label a confirmed departure.

    A spike peaks and then gives most of that elevation back, and both the
    peak and the recovery are in the post-onset group. Incomplete spike
    evidence is not labeled ``spike_recovery``. A rise is still gaining at
    the end, past the level it held just after onset. A step has moved to a
    higher plateau and stayed there, overshoot included.
    """
    rise = peak - pre
    end_rise = end - pre
    spike_ok = _spike_in_post(pre, bar, post_logs, post_times)
    if (
        spike_ok
        and rise >= MIN_BAR
        and end_rise <= 0.55 * rise
        and (peak - end) >= 0.40 * rise
        and end < post - 0.015
    ):
        return "spike_recovery"
    early_n = max(3, len(post_logs) // 4)
    early = _median(post_logs[:early_n]) if post_logs else post
    tail_slope = _slope(post_times[-max(4, len(post_times) // 4) :], post_logs[-max(4, len(post_logs) // 4) :])
    if end >= early + 0.05 and tail_slope > 0.0004:
        return "sustained_rise"
    if end_rise >= 0.025 and end >= post - 0.05:
        return "step_stable"
    if end_rise >= 0.025 and tail_slope > 0.001:
        return "sustained_rise"
    if spike_ok and rise >= MIN_BAR and end_rise <= 0.04:
        return "spike_recovery"
    return "no_change"


def _onset_at(active_times: list[float], t_sample: float) -> float | None:
    """Midpoint of the adjacent active readings that bracket ``t_sample``.

    Glitches stay in ``active_times``. A missing neighbor means the sample
    is not an interior departure.
    """
    bracket = _active_bracket(active_times, t_sample)
    if bracket is None:
        return None
    return 0.5 * (bracket[0] + bracket[1])


def _accepted_onset(
    active_times: list[float],
    times_clean: list[float],
    logs: list[float],
    dep: int,
    bar: float,
    smoothed: list[float],
) -> tuple[int, float] | None:
    """Earliest onset for this candidate that passes the confirmation gates.

    Try the bar-crossing index and a backdated index on a rising approach.
    Backdating does not wait for the crossing onset to pass: a slow ramp
    can cross the bar only a few days before the series ends, while the
    rise itself started early enough that the earlier onset still has 7
    post readings spanning 14 days. Accept the earlier of the two onsets
    that pass. Onset is still the midpoint of the adjacent active bracket.
    """
    if dep <= 0 or dep >= len(times_clean):
        return None
    options: list[tuple[float, int]] = []
    cross = _onset_at(active_times, times_clean[dep])
    if cross is not None and _gates_pass(active_times, cross):
        options.append((cross, dep))
    left = _backdate_ramp(times_clean, logs, dep, bar, smoothed)
    if 0 < left < dep:
        early = _onset_at(active_times, times_clean[left])
        if early is not None and _gates_pass(active_times, early):
            options.append((early, left))
    if not options:
        return None
    # Earliest onset. A tie keeps the earlier cleaned index.
    options.sort()
    onset, idx = options[0]
    return idx, onset


def _gates_pass(active_times: list[float], onset: float) -> bool:
    """Confirmation counts and spans on the full active sequence.

    Glitches during active periods count. ``onset`` may fall in a gap, so
    a reading strictly before it is pre and a reading at or after it is
    post. Overall length and span are the caller's A/B checks. Counts and
    endpoints come from one binary search: a candidate loop must not scan
    the active series again for each onset.
    """
    n = len(active_times)
    # First index with t >= onset. Strictly-before is everything left of it.
    i = bisect.bisect_left(active_times, onset - 1e-12)
    n_pre = i
    n_post = n - i
    if n_pre < 6 or n_post < 7:
        return False
    if active_times[n_pre - 1] - active_times[0] < 10.0 - 1e-9:
        return False
    if active_times[-1] - active_times[i] < 14.0 - 1e-9:
        return False
    return True


def classify(times: list[float], values: list[float]) -> dict:
    """Return ``{"label", "onset_time"}`` for one series."""
    none = {"label": "insufficient_data", "onset_time": None}
    unchanged = {"label": "no_change", "onset_time": None}
    floor = set(_floor_indices(times, values))
    active = [i for i in range(len(values)) if i not in floor]
    if len(active) < 15:
        return none
    active_times = [times[i] for i in active]
    if active_times[-1] - active_times[0] < 14.0 - 1e-9:
        return none
    glitch = set(_glitch_indices(times, values, active))
    clean = [i for i in active if i not in glitch]
    # A short cleaned series cannot run the morphology window, and Rule C
    # needs a cleaned baseline plus a pre-departure sample. Do not return
    # ``no_change`` here: fall through so C is still reachable when the
    # pre-departure point is an active glitch the cleaner dropped.
    logs = [_log(values[i]) for i in clean]
    ts = [times[i] for i in clean]
    if len(clean) >= 2:
        base, sigma = _baseline(logs, ts)
        bar = max(MIN_BAR, min(0.10, 2.2 * sigma))
    else:
        base, bar = 0.0, MIN_BAR

    # Candidates in time order. For each one, try the bar crossing and a
    # backdated rising approach, and keep the earliest onset that passes
    # the confirmation gates. That gate-pass owns the decision only when
    # morphology labels a change. A gate-pass that morphologies to
    # ``no_change`` is not a confirmed change: keep looking, so a false
    # early pass cannot swallow a later step, rise, or spike, and cannot
    # by itself kill a legitimate terminal C.
    # An earlier departure candidate before the terminal elevated run is
    # an ambiguous case between C and confirmation (RULES: classify any
    # earlier confirmed change as such; exclude ambiguous cases between C
    # and confirmation, with 6 post-onset readings or spans from 7 to
    # under 14 days). Finding that candidate is enough. It does not have
    # to pass the gates. Do not return C for the terminal tip; return
    # ``no_change`` unless some candidate gate-passed and received a
    # change label. Rule C stays available when the only elevated run is
    # the terminal 2 to 5.
    # Counts and spans are active timestamps relative to the onset. The
    # cleaned series chooses the departure and the shape. Onset is the
    # midpoint of the adjacent active readings that bracket that index.
    # A glitch between the cleaned neighbors is the pre-departure timestamp.
    # Morphology needs a window; a shorter cleaned series can still be C.
    # Rule C's elevated count is the clean elevated readings in one end
    # window, so six or more readings are never C. Zero dips and one
    # brief sub-bar dip are that same count. A dip that is not clearly
    # above the pre regime rejects that window. Consecutive sub-bar
    # samples abort a pending dip: a confirmed quiet baseline is a regime
    # boundary, and a shallow notch or an unproven floor rejects the end
    # elevation. A rejected window does not fall back to its trailing
    # contiguous piece.
    cands: list[int] = []
    if len(clean) >= 8:
        cands = _departure_candidates(ts, logs, base, bar)
        # One smoothed series for every ramp walk in this call. Rebuilding
        # it per candidate is quadratic on a long departure train, and the
        # median does not depend on which candidate is under test.
        smoothed = _smooth3(logs) if cands else []
        for dep in cands:
            accepted = _accepted_onset(active_times, ts, logs, dep, bar, smoothed)
            if accepted is None:
                continue
            idx, onset = accepted
            post_logs = logs[idx:]
            post_times = ts[idx:]
            pre_level = _median(logs[:idx])
            post_level = _median(post_logs)
            end = _end_level(logs, ts, idx)
            peak = max(post_logs) if post_logs else pre_level
            label = _morphology(pre_level, post_level, end, peak, post_logs, post_times, bar)
            if label not in CHANGES:
                continue
            lo = times[0]
            hi = times[-1]
            if onset < lo:
                onset = lo
            if onset > hi:
                onset = hi
            return {"label": label, "onset_time": onset}
    # No confirmed change. Block C when any departure candidate starts
    # before the end-elevation window ``_rule_c`` already accepted. That
    # start is the one window. A candidate inside it is the literal C
    # shape, not an earlier departure. A rejected window never reaches
    # here, and it is not recounted as a shorter trailing run.
    if len(clean) >= 2:
        window = _rule_c(active_times, ts, logs, base, bar)
        if window is not None:
            term = window[0]
            earlier = any(dep < term for dep in cands)
            if earlier:
                return unchanged
            return none
    return unchanged


def _dump(obj: dict) -> str:
    return json.dumps(obj, ensure_ascii=False, separators=(",", ":")) + "\n"


def main() -> None:
    in_dir = Path(os.environ.get("MAKEFUN_INPUT_DIR", "/input"))
    out_dir = Path(os.environ.get("MAKEFUN_OUTPUT_DIR", "/output"))
    out_dir.mkdir(parents=True, exist_ok=True)
    for src in sorted(in_dir.glob("*.in")):
        raw = json.loads(src.read_text(encoding="utf-8"))
        times = [float(x) for x in raw["timestamps"]]
        values = [float(x) for x in raw["values"]]
        answer = classify(times, values)
        label = answer["label"] if answer["label"] in LABELS else "no_change"
        onset = answer["onset_time"]
        if label not in CHANGES or onset is None or not math.isfinite(onset):
            if label in CHANGES:
                label = "no_change"
            onset = None
        (out_dir / f"{src.stem}.out").write_text(
            _dump({"label": label, "onset_time": onset}),
            encoding="utf-8",
        )


if __name__ == "__main__":
    main()
