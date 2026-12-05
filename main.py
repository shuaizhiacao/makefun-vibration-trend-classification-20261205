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
  midpoint of the last pre-departure reading and the first elevated
  reading is under 7 days. A restart transient, a return to an earlier
  high regime, or a lone glitch does not trigger C. An earlier confirmed
  change is classified as that change. Density does not change the count.
* A confirmed change needs at least 15 active readings spanning 14 days, at
  least 6 strictly before onset spanning 10 days, and at least 7 at or after
  onset spanning 14 days. A spike must show elevation and recovery in the
  post-onset group. Six post-onset readings, or a post span from 7 days up
  to but not including 14, stays unconfirmed (``no_change``), unless A, B,
  or the strict text of C applies.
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
    # Early shutdown, then one short operating run. The low prefix ends
    # before that run, and the run itself is only in the second half.
    # Seven or more operating readings inside 7 days cannot be rule C
    # (that count is 2 to 5) and are not the six-reading or 7-day
    # ambiguous band, so dropping them is rule B rather than a label change.
    if high_early or not high_late:
        return []
    if times[low[-1]] > times[high[0]]:
        return []
    if not any(times[i] <= early_cut for i in low):
        return []
    low_set = set(low)
    rest = [i for i in range(n) if i not in low_set]
    if len(rest) < 7:
        return []
    if times[rest[-1]] - times[rest[0]] >= 7.0 - 1e-9:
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


def _first_departure(times: list[float], logs: list[float], base: float, bar: float) -> int | None:
    """Index of the first sustained departure above ``base + bar``, or None.

    A window of five samples must clear the bar, and the next window must
    stay up, so one noisy sample is not a departure. The index walks back to
    the first sample of that elevated run.
    """
    n = len(logs)
    hit = None
    for i in range(6, n - 5):
        if times[i] - times[0] < 10.0:
            continue
        window = _median(logs[i : i + 5])
        nxt = _median(logs[i + 5 : i + 10]) if i + 5 < n else window
        # Persistence is the next window staying up. A minimum span in days
        # would hide a real step on a densely sampled series, where five
        # samples cover a fraction of a day. Confirmation still requires the
        # post-onset group to span 14 days.
        if window >= base + bar and nxt >= base + 0.65 * bar:
            hit = i
            break
    if hit is None:
        return None
    k = hit
    while k > 1 and logs[k - 1] >= base + bar:
        k -= 1
    # A window median can clear while its first samples are still on the
    # old level. The departure is the first elevated sample, so a quiet
    # sample is not counted as post-onset.
    while k < n - 1 and logs[k] < base + bar:
        k += 1
    return k


def _terminal_jump(times: list[float], logs: list[float], base: float) -> int | None:
    """Index where a new level begins, when that level is only at the end.

    A slow drift can clear a noise bar weeks before the series actually
    leaves its old regime. The candidate onset is the start of the new level
    when most of the rise from the early baseline to the end happens in one
    late jump, and the samples before that jump are still near the old level.
    Returns None when the series has been climbing into the end level for a
    long time, which is a rise or a step rather than a terminal departure.
    """
    n = len(logs)
    if n < 12:
        return None
    end = _median(logs[-max(4, n // 8) :])
    rise = end - base
    if rise < 0.15:
        return None
    # Upper part of the rise. The first drift off baseline is not this level.
    thresh = base + 0.55 * rise
    start, n_elev = _terminal_run(logs, thresh)
    if n_elev < 2 or start < 6:
        return None
    if times[-1] - times[start] >= 7.0 - 1e-9:
        return None
    earlier = sum(1 for x in logs[:start] if x >= thresh)
    if earlier >= 2:
        return None
    pre = logs[max(0, start - 6) : start]
    if not pre or _median(pre) > base + 0.40 * rise:
        return None
    return start


def _terminal_run(logs: list[float], thresh: float) -> tuple[int, int]:
    """Start index and length of the elevated run at the end of ``logs``."""
    n = len(logs)
    k = n - 1
    if n == 0 or logs[k] < thresh:
        return n, 0
    while k > 0 and logs[k - 1] >= thresh:
        k -= 1
    return k, n - k


def _rule_c(
    times_active: list[float],
    times_clean: list[float],
    logs: list[float],
    base: float,
    bar: float,
) -> bool:
    """Strict rule C: a literal 2 to 5 elevated clean readings, only at the end.

    The count is the number of cleaned samples in the terminal elevated run.
    Density, packed days, and cadence do not change it: six or more elevated
    readings never qualify. Time uses the full active timestamps, glitches
    included. A restart that decays, a return to an earlier high regime, and
    a lone glitch do not qualify. Call this only after an earlier confirmed
    change has been classified.
    """
    if len(times_active) < 2 or len(logs) < 4 or len(times_clean) != len(logs):
        return False
    jump = _terminal_jump(times_clean, logs, base)
    if jump is not None:
        start = jump
    else:
        start, n_run = _terminal_run(logs, base + bar)
        if n_run < 2 or start == 0:
            return False
    if start <= 0 or start >= len(logs):
        return False
    n_elev = len(logs) - start
    if n_elev < 2 or n_elev > 5:
        return False
    pre = logs[max(0, start - 6) : start]
    if not pre:
        return False
    pre_level = _median(pre)
    elev_level = _median(logs[start:])
    if elev_level < base + max(bar, 0.15):
        return False
    if elev_level < pre_level + max(bar, MIN_BAR):
        return False
    # Only at the very end: the new level was not already occupied.
    if sum(1 for x in logs[:start] if x >= elev_level - 0.5 * max(bar, MIN_BAR)) >= 2:
        return False
    # Restart transient: the end has fallen back toward the old level.
    if logs[-1] < pre_level + 0.5 * max(bar, MIN_BAR):
        return False
    t_last = times_active[-1]
    mid = 0.5 * (times_clean[start - 1] + times_clean[start])
    return t_last - mid < 7.0 - 1e-9


def _morphology(pre: float, post: float, end: float, peak: float, post_logs: list[float], post_times: list[float]) -> str:
    """Label a confirmed departure.

    A spike peaks and then gives most of that elevation back. A rise is still
    gaining at the end, past the level it held just after onset. A step has
    moved to a higher plateau and stayed there, overshoot included.
    """
    rise = peak - pre
    end_rise = end - pre
    if rise >= MIN_BAR and end_rise <= 0.55 * rise and (peak - end) >= 0.40 * rise and end < post - 0.015:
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
    if rise >= MIN_BAR and end_rise <= 0.04:
        return "spike_recovery"
    return "no_change"


def classify(times: list[float], values: list[float]) -> dict:
    """Return ``{"label", "onset_time"}`` for one series."""
    none = {"label": "insufficient_data", "onset_time": None}
    floor = set(_floor_indices(times, values))
    active = [i for i in range(len(values)) if i not in floor]
    if len(active) < 15:
        return none
    if times[active[-1]] - times[active[0]] < 14.0 - 1e-9:
        return none
    glitch = set(_glitch_indices(times, values, active))
    clean = [i for i in active if i not in glitch]
    if len(clean) < 8:
        return {"label": "no_change", "onset_time": None}
    logs = [_log(values[i]) for i in clean]
    ts = [times[i] for i in clean]
    base, sigma = _baseline(logs, ts)
    bar = max(MIN_BAR, min(0.10, 2.2 * sigma))

    active_times = [times[i] for i in active]
    # Candidate first, then the confirmation gates. Rule C runs only when no
    # earlier change has been confirmed. The elevated count is literal, so a
    # tail of six or more readings is never C. A post count of 6, or a post
    # span of 7 to under 14 days, is an unconfirmed change (``no_change``).
    # A noise-bar crossing can sit on the slow approach to a late jump into
    # a new level. Confirmation is judged on that jump, so the approach is
    # not treated as an earlier confirmed change. The jump never widens
    # rule C: six or more elevated readings still fail the 2-to-5 count.
    noise_dep = _first_departure(ts, logs, base, bar)
    jump = _terminal_jump(ts, logs, base)
    dep = jump if jump is not None else noise_dep
    if dep is not None and dep > 0:
        onset = 0.5 * (ts[dep - 1] + ts[dep])
        pre_n = dep
        pre_span = ts[dep - 1] - ts[0]
        post_n = len(clean) - dep
        post_span = ts[-1] - ts[dep]
        confirmed = (
            len(active) >= 15
            and times[active[-1]] - times[active[0]] >= 14.0 - 1e-9
            and pre_n >= 6
            and pre_span >= 10.0 - 1e-9
            and post_n >= 7
            and post_span >= 14.0 - 1e-9
        )
        if confirmed:
            post_logs = logs[dep:]
            post_times = ts[dep:]
            pre_level = _median(logs[:dep])
            post_level = _median(post_logs)
            end = _end_level(logs, ts, dep)
            peak = max(post_logs) if post_logs else pre_level
            label = _morphology(pre_level, post_level, end, peak, post_logs, post_times)
            if label in CHANGES:
                lo = ts[0]
                hi = ts[-1]
                if onset < lo:
                    onset = lo
                if onset > hi:
                    onset = hi
                return {"label": label, "onset_time": onset}
    if _rule_c(active_times, ts, logs, base, bar):
        return none
    return {"label": "no_change", "onset_time": None}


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
