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
  to 5 elevated clean active readings, and the last active time minus the
  midpoint of the last pre-departure active timestamp and the first
  elevated tail timestamp is under 7 days. Both times come from the full
  active sequence, glitches kept. A restart transient, a return to an
  earlier high regime, or a lone glitch does not trigger C. An earlier
  candidate that passes the confirmation gates owns the decision, even
  when morphology returns ``no_change``. An earlier candidate that failed
  those gates does not block C. Density does not change the count. A short
  cleaned series cannot confirm a change, but it still evaluates C.
* A confirmed change needs at least 15 active readings spanning 14 days, at
  least 6 active readings strictly before onset spanning 10 days, and at
  least 7 active readings at or after onset spanning 14 days. Glitches
  during active periods count in those gates. Candidates are tried in time
  order; the earliest one that passes those gates owns the decision. Onset
  is the midpoint of the adjacent active readings that bracket the cleaned
  departure, glitches kept. A spike must show elevation and recovery in
  the post-onset group, and a recovering window still yields a candidate.
  Six post-onset active readings, or a post span from 7 days up to but not
  including 14, stays unconfirmed (``no_change``), unless A, B, or the
  strict text of C applies.
"""

from __future__ import annotations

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
    machine was off, then ran, and the run is too short for rule B. A rise
    that starts low and climbs into a high end has no empty decade between
    the two, so that early baseline stays active. A terminal departure of
    2 to 5 readings, or six readings, or a post span of 7 days up to 14,
    is left in place so rule C and the ambiguous zone are not rewritten
    as a floor.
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
    return low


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


def _terminal_run(logs: list[float], thresh: float) -> tuple[int, int]:
    """Start index and length of the elevated run at the end of ``logs``."""
    n = len(logs)
    k = n - 1
    if n == 0 or logs[k] < thresh:
        return n, 0
    while k > 0 and logs[k - 1] >= thresh:
        k -= 1
    return k, n - k


def _active_bracket(
    times_active: list[float],
    t_first_elevated: float,
) -> tuple[float, float] | None:
    """Last pre-departure active time and first elevated tail time.

    ``t_first_elevated`` is the cleaned start of the elevated tail, mapped
    back onto the full active sequence. A glitch that sits in that bracket
    is the last pre-departure active timestamp. The first elevated tail
    timestamp is the active time of that cleaned start, not a later neighbor.
    """
    if not times_active:
        return None
    prev = None
    for t in times_active:
        if t + 1e-9 < t_first_elevated:
            prev = t
        elif abs(t - t_first_elevated) <= 1e-9:
            if prev is None:
                return None
            return prev, t
        else:
            break
    return None


def _rule_c(
    times_active: list[float],
    times_clean: list[float],
    logs: list[float],
    base: float,
    bar: float,
) -> bool:
    """Strict rule C: a literal 2 to 5 elevated clean readings, only at the end.

    The count is the length of the terminal run at or above ``base + bar``
    on the cleaned series. Every sample in that run is elevated, so the
    length is the elevated count. Density does not remap it: six or more
    elevated readings never qualify. Both time calculations use the full
    active timestamps, glitches kept: ``t_last`` is the last active time,
    and the midpoint is between the last pre-departure active timestamp and
    the first elevated tail timestamp. A glitch inside that bracket is the
    pre-departure timestamp, not the cleaned neighbor alone. A restart that
    decays, a return to an earlier high regime, and a lone glitch do not
    qualify. Call this only when no earlier candidate has passed the
    confirmation gates. An earlier elevation that failed those gates does
    not occupy the level: only a gate-pass blocks C, and that block is the
    caller's, not a count of unconfirmed samples.
    """
    if len(times_active) < 2 or len(logs) < 2 or len(times_clean) != len(logs):
        return False
    start, n_elev = _terminal_run(logs, base + bar)
    if start <= 0 or n_elev < 2 or n_elev > RULE_C_MAX:
        return False
    pre = logs[max(0, start - 6) : start]
    if not pre:
        return False
    pre_level = _median(pre)
    elev_level = _median(logs[start:])
    # Same bar as the departure detector. No extra absolute floor.
    if elev_level < base + bar:
        return False
    if elev_level < pre_level + bar:
        return False
    # Return to an earlier high regime: the terminal level was already the
    # occupied baseline, not a brief unconfirmed bump. One or two early
    # samples at the new level are noise. A regime is a run of at least
    # three at that level.
    occupied = 0
    run = 0
    for x in logs[:start]:
        if x >= elev_level - 0.5 * bar:
            run += 1
            if run > occupied:
                occupied = run
        else:
            run = 0
    if occupied >= 3:
        return False
    # Restart transient: the end has fallen back toward the old level.
    if logs[-1] < pre_level + 0.5 * bar:
        return False
    bracket = _active_bracket(times_active, times_clean[start])
    if bracket is None:
        return False
    t_pre, t_first = bracket
    t_last = times_active[-1]
    mid = 0.5 * (t_pre + t_first)
    return t_last - mid < 7.0 - 1e-9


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


def _gates_pass(active_times: list[float], onset: float) -> bool:
    """Confirmation counts and spans on the full active sequence.

    Glitches during active periods count. ``onset`` may fall in a gap, so
    a reading strictly before it is pre and a reading at or after it is
    post. Overall length and span are the caller's A/B checks.
    """
    pre = [t for t in active_times if t < onset - 1e-12]
    post = [t for t in active_times if t >= onset - 1e-12]
    if len(pre) < 6 or len(post) < 7:
        return False
    if pre[-1] - pre[0] < 10.0 - 1e-9:
        return False
    if post[-1] - post[0] < 14.0 - 1e-9:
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

    # Candidates in time order. The earliest index that meets the
    # confirmation gates owns the decision: a change label returns, and a
    # morphology ``no_change`` returns immediately. Later candidates and
    # Rule C do not run after that gate-pass. A candidate that fails the
    # gates does not hide a later confirmed one, and does not block C.
    # Counts and spans are active timestamps relative to the onset. The
    # cleaned series chooses the departure and the shape. Onset is the
    # midpoint of the adjacent active readings that bracket that departure:
    # the last active time strictly before the first elevated cleaned
    # sample, and that sample's own active time. A glitch between the
    # cleaned neighbors is the pre-departure timestamp.
    # Morphology needs a window; a shorter cleaned series can still be C.
    # Rule C's elevated count is the literal length of the terminal run,
    # so six or more readings are never C. A post count of 6, or a post
    # span of 7 days up to but not including 14, is an unconfirmed change
    # (``no_change``), unless the strict text of C applies.
    if len(clean) >= 8:
        for dep in _departure_candidates(ts, logs, base, bar):
            if dep <= 0:
                continue
            bracket = _active_bracket(active_times, ts[dep])
            if bracket is None:
                continue
            t_pre, t_first = bracket
            onset = 0.5 * (t_pre + t_first)
            if not _gates_pass(active_times, onset):
                continue
            post_logs = logs[dep:]
            post_times = ts[dep:]
            pre_level = _median(logs[:dep])
            post_level = _median(post_logs)
            end = _end_level(logs, ts, dep)
            peak = max(post_logs) if post_logs else pre_level
            label = _morphology(pre_level, post_level, end, peak, post_logs, post_times, bar)
            lo = times[0]
            hi = times[-1]
            if onset < lo:
                onset = lo
            if onset > hi:
                onset = hi
            if label in CHANGES:
                return {"label": label, "onset_time": onset}
            return unchanged
    if len(clean) >= 2 and _rule_c(active_times, ts, logs, base, bar):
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
