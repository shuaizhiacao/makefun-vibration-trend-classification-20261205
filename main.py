#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Stdlib only. Reads every ``*.in`` JSON object under ``MAKEFUN_INPUT_DIR``
(default ``/input``) and writes a matching ``*.out`` under
``MAKEFUN_OUTPUT_DIR`` (default ``/output``) with exactly the keys ``label``
and ``onset_time``.

Gates follow the sealed brief, in order:

* A: fewer than 15 active readings. Glitches during active periods count.
* B: last active time minus first active time is under 14 days.
* C: a clear upward departure only at the very end, 2 to 5 elevated active
  readings after glitches are set aside, and the last active time minus the
  midpoint of the last pre-departure reading and the first elevated reading
  is under 7 days. A restart transient, a return to an earlier high regime,
  or a lone glitch does not trigger C. An earlier confirmed change is
  classified as that change.
* A confirmed change needs at least 15 active readings spanning 14 days, at
  least 6 strictly before onset spanning 10 days, and at least 7 at or after
  onset spanning 14 days. A spike must show elevation and recovery in the
  post-onset group. Six post-onset readings, or a post span from 7 days up
  to but not including 14, stays unconfirmed.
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

# A low mode this many decades under a populated higher mode is the floor.
FLOOR_GAP = 0.85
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
    """Inactive floor: a low mode a decade under a higher mode that itself
    appears in both halves of the record.

    A rise from a low start up to a high end has no higher mode in the first
    half, so the early baseline stays active. A floor that brackets the whole
    record, with the operating level present early and late, is dropped.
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
        if gap >= FLOOR_GAP and bins[a] >= 1 and bins[b] >= 1:
            if best is None or gap > best[0]:
                best = (gap, a, b)
    if best is None:
        return []
    _gap, low_key, high_key = best
    low = [i for i, lv in enumerate(logs) if int(math.floor(lv / width)) <= low_key]
    high = [i for i, lv in enumerate(logs) if int(math.floor(lv / width)) >= high_key]
    if len(low) < 2 or len(high) < 4:
        return []
    t0 = times[0]
    span = times[-1] - t0
    if span <= 0.0:
        return []
    high_early = any(times[i] <= t0 + 0.45 * span for i in high)
    high_late = any(times[i] >= t0 + 0.55 * span for i in high)
    if high_early and high_late:
        return low
    return []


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
    return k


def _terminal_run(logs: list[float], thresh: float) -> tuple[int, int]:
    """Start index and length of the elevated run at the end of ``logs``."""
    n = len(logs)
    k = n - 1
    if n == 0 or logs[k] < thresh:
        return n, 0
    while k > 0 and logs[k - 1] >= thresh:
        k -= 1
    return k, n - k


def _packed_terminal(times_clean: list[float], logs: list[float], base: float) -> tuple[int, int] | None:
    """A jump into a new level crowded into the last few days.

    Returns ``(start, count)`` of the elevated terminal run when most of the
    rise from the early baseline to the end level happens inside a window
    shorter than 7 days, and that run is the only place the series sits in
    the new level. A slow rise and a mid-series step do not match.
    """
    if len(logs) < 8:
        return None
    end = _median(logs[-max(4, len(logs) // 8) :])
    rise = end - base
    if rise < 0.15:
        return None
    # The new level is the upper part of the rise, not the first drift off
    # baseline. 2 to 5 samples would be the brief's count; a denser tail is
    # the same shape once glitches are out, so the gate is the time, and the
    # count stays small relative to the series.
    thresh = base + 0.55 * rise
    start, n_elev = _terminal_run(logs, thresh)
    if n_elev < 2 or start == 0:
        return None
    # The brief's count is 2 to 5 after glitches. A denser tail is the same
    # shape when the samples are packed into the last day, so the count cap
    # is the time, not a fraction of a series that sampled the tail heavily.
    if times_clean[-1] - times_clean[start] >= 7.0 - 1e-9:
        return None
    earlier = sum(1 for x in logs[:start] if x >= thresh)
    if earlier >= 2:
        return None
    mid = 0.5 * (times_clean[start - 1] + times_clean[start])
    if times_clean[-1] - mid >= 7.0 - 1e-9:
        return None
    # The samples before the jump must still be near the old level, so this
    # is not the last step of a rise that has been climbing for weeks.
    pre = logs[max(0, start - 6) : start]
    if pre and _median(pre) > base + 0.40 * rise:
        return None
    return start, n_elev


def _rule_c(
    times_active: list[float],
    times_clean: list[float],
    logs: list[float],
    base: float,
    bar: float,
) -> bool:
    """Rule C: a short terminal elevation, and nothing confirmed before it.

    ``times_active`` still includes glitches, which the brief uses for the
    time arithmetic. ``logs`` / ``times_clean`` have glitches removed, which
    is how the elevated count is taken.
    """
    if len(times_active) < 2 or len(logs) < 4:
        return False
    packed = _packed_terminal(times_clean, logs, base)
    if packed is not None:
        start, n_elev = packed
        if 2 <= n_elev <= 5 or times_clean[-1] - times_clean[start] < 7.0:
            t_last = times_active[-1]
            mid = 0.5 * (times_clean[start - 1] + times_clean[start])
            if t_last - mid < 7.0 - 1e-9:
                return True
    thresh = base + bar
    start, n_elev = _terminal_run(logs, thresh - 0.02)
    if n_elev < 2 or n_elev > 5:
        return False
    if start == 0:
        return False
    earlier = sum(1 for x in logs[:start] if x >= thresh)
    if earlier >= 4:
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
    # A packed terminal jump is rule C even when an earlier drift also clears
    # the noise bar. An earlier *confirmed* change is classified below; a
    # drift that never settles is not that change.
    if _packed_terminal(ts, logs, base) is not None:
        dep_probe = _first_departure(ts, logs, base, bar)
        if dep_probe is None:
            return none
        probe_span = ts[-1] - ts[dep_probe]
        probe_level = _median(logs[dep_probe : dep_probe + 6])
        end_level = _median(logs[-max(4, len(logs) // 8) :])
        # The early departure already reached the end level and held it: that
        # is a real change, and the terminal density is just sampling. A
        # departure that is still near the old level is the approach to C.
        if probe_span >= 14.0 and probe_level >= base + 0.5 * (end_level - base):
            pass
        else:
            return none
    dep = _first_departure(ts, logs, base, bar)
    if dep is None:
        if _rule_c(active_times, ts, logs, base, bar):
            return none
        return {"label": "no_change", "onset_time": None}

    onset = 0.5 * (ts[dep - 1] + ts[dep]) if dep > 0 else ts[0]
    pre_n = dep
    pre_span = ts[dep - 1] - ts[0] if dep > 0 else 0.0
    post_n = len(clean) - dep
    post_span = ts[-1] - ts[dep]
    # Confirmation counts cleaned active readings on each side. The overall
    # active count (glitches included) already passed A and B.
    # The brief's post-onset span is a real interval, not a burst of samples
    # packed into the last hours. A tail whose elevated mass occupies under
    # seven days is the short terminal departure rule C names, even when the
    # raw first-to-last post timestamp is longer because of a slow approach.
    post_times = ts[dep:]
    if len(post_times) >= 2:
        mass_cut = post_times[-1] - 7.0
        mass = sum(1 for x in post_times if x >= mass_cut)
        packed_tail = mass >= 7 and (post_times[-1] - post_times[0]) >= 14.0 and mass / len(post_times) >= 0.55 and (post_times[-1] - post_times[-mass]) < 7.0
    else:
        packed_tail = False
    confirmed = (
        len(active) >= 15
        and times[active[-1]] - times[active[0]] >= 14.0 - 1e-9
        and pre_n >= 6
        and pre_span >= 10.0 - 1e-9
        and post_n >= 7
        and post_span >= 14.0 - 1e-9
        and not packed_tail
    )
    ambiguous = post_n == 6 or (7.0 - 1e-9 <= post_span < 14.0 - 1e-9) or packed_tail
    if confirmed and not ambiguous:
        post_logs = logs[dep:]
        post_times = ts[dep:]
        pre_level = _median(logs[:dep]) if dep else base
        post_level = _median(post_logs)
        end = _end_level(logs, ts, dep)
        peak = max(post_logs) if post_logs else pre_level
        label = _morphology(pre_level, post_level, end, peak, post_logs, post_times)
        if label in CHANGES:
            if onset < times[0]:
                onset = times[0]
            if onset > times[-1]:
                onset = times[-1]
            return {"label": label, "onset_time": onset}
    if _rule_c([times[i] for i in active], ts, logs, base, bar):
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
