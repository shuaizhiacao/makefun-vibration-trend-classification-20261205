# Vibration trend classifier

Python 3.13 standard library only. `main.py` reads every `*.in` JSON object in `MAKEFUN_INPUT_DIR` (default `/input`) and writes a matching `*.out` in `MAKEFUN_OUTPUT_DIR` (default `/output`).

Each input object has `timestamps` and `values`. Each output object has exactly `label` and `onset_time`.

Labels: `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`, `insufficient_data`.

## Gates

Active readings drop an inactive floor: a low mode about a decade under an operating mode that is present in both halves of the record, or an early low prefix that ends before a short late operating run. Isolated sensor glitches are ignored for shape and still count toward the active time base.

- **A.** Fewer than 15 active readings → `insufficient_data`.
- **B.** Last active time minus first active time under 14 days → `insufficient_data`.
- **C.** A clear upward departure only at the end, with a literal count of 2 to 5 elevated clean active readings, whose tail from the midpoint of the last pre-departure active timestamp and the first elevated tail timestamp is under 7 days → `insufficient_data`. Both of those times come from the full active sequence, glitches kept. The count is one backward window over the tip: elevated clean readings, with at most one sub-bar dip that stays clearly above the pre regime and has elevated samples on both sides. That regime is the median of the samples before the left edge. A dip at or below that level, or not clearly above it (at or below the level plus 0.35 times the bar), rejects the window. A pure tip is the zero-dip case of that same count. Consecutive sub-bar samples abort a one-sample dip. A confirmed regime boundary needs a multi-sample quiet baseline and every sample of that aborted notch at or below the floor; the right tip then stands as that zero-dip case. A shallow notch, or a prefix too short to prove that floor, rejects the whole end elevation. The shorter right tip is not accepted. A rejected window (more than five elevated readings, two dips, a return to the pre regime, a shallow aborted notch, or a quiet final point) is not replaced by a shorter trailing run. Density does not change that count. A restart transient does not trigger C: a noisy tail that peaks early and gives most of that elevation back toward the earlier level, or a tip that has already given most of that elevation back. Giveback means the finish is at or below `0.45` times the elevation, and a tip longer than two has already made that giveback in more than the last sample. The band `(0.45, 0.55]` is intentional: it does not exclude C through decay or relax. A tip that stays mostly elevated, including a mild settle near half or near `0.6` of the elevation, is still that short new elevation. A packed cold start is only a clue, and it excludes C only together with that amplitude evidence (giveback, or a tip that does not hold a level). A long gap alone is not that transient, and cadence alone is not either. A stable new elevation that stays up, including a flat or high plateau after a packed burst or after a gap of days to weeks, still does. A return to an earlier high regime is a sustained earlier plateau at the terminal level spanning days, not a few noisy hits. A lone glitch does not trigger C. Any earlier departure candidate before that terminal run blocks C, whether or not it passed the confirmation gates: the tip is `no_change` unless that earlier candidate gate-passes and receives a change label. A short cleaned series cannot confirm a change, but it still evaluates C. An early inactive floor that leaves the remaining active span under 14 days is rule B, not C. A low prefix sampled like the later run is a lower operating regime, not that floor.

A confirmed change needs 15 active readings spanning 14 days, 6 active readings strictly before onset spanning 10 days, and 7 active readings at or after onset spanning 14 days. Glitches during active periods count in those gates. Candidates are tried in time order. For each one the bar crossing and a backdated rising approach are both tried, and the earliest onset that passes those gates is kept. Onset is the midpoint of the adjacent active readings that bracket that cleaned index, glitches kept. A sustained departure needs the next window to stay elevated. A spike candidate is an elevated window followed by recovery, and it still has to pass those gates. Six post-onset active readings, or a post span of 7 days up to but not including 14, stays unconfirmed and is not rule C.

After a gate-pass the shape is a rise that is still gaining, a step onto a higher plateau, or a spike. A spike is labeled only when the post-onset group itself holds a multi-reading elevation and a later multi-reading recovery toward the earlier baseline. A gate-pass whose shape is a change owns the decision. A gate-pass whose shape is `no_change` does not: later candidates still run, then the earlier-departure block, then rule C.

## Run

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```

Two runs on the same input write identical bytes. No network, no third-party packages, no example lookup table.

## Wall time at n=30000

Each hidden case is capped at 1.2 seconds, interpreter start included. The classify path is single-pass over the series: floor, glitch, and departure windows are linear, and each candidate onset uses a binary search on the active timestamps instead of scanning them again. The three-point median used to backdate a ramp is built once per `classify` and reused for every candidate, so a long departure train does not rebuild it.

The check is deterministic. It builds 30000 points, calls `classify` once to warm up, then times one call. Times are evenly spaced over 3650 days. Flat holds amplitude 1. Rise climbs 0.8 decades across the span. Oscillate is a 0.15-decade sine. The dense shapes force many separated departure and ramp candidates: alternating bumps (elevated 8, quiet 12), a step train (quiet, ramp, plateau, period 40), and a rise with pulses. On this machine one warmed `classify` was flat 37.9 ms, rise 39.0 ms, oscillate 65.9 ms, dense bumps 38.5 ms, step train 51.5 ms, rise plus pulses 30.8 ms. The bump train held 1496 candidates and still smoothed the series once. All six stayed under 70 ms, well under 600 ms. A later run of the same six, after the gray-band note, was flat 44.3 ms, rise 39.1 ms, oscillate 71.0 ms, dense bumps 39.6 ms, step train 49.5 ms, rise plus pulses 32.5 ms. Max 71.0 ms. Re-measured in session `01a2496b` on Python 3.13.5 (`grok-bot-vm-478388571`), same construction, warmed `classify`: flat 37.118 ms, rise 38.431 ms, oscillate 69.599 ms, dense bumps 39.900 ms, steps 51.187 ms, rise plus pulses 31.322 ms. Max 69.599 ms. Raw rows are in `notes/REGRESSION-FIX19-EVIDENCE-CLOSURE.md`.

## Giveback gray band

`_restart_decay` and `_tip_relaxing` exclude a tip only when the finish is at or below `0.45` times the elevation (and, past two samples, that giveback is already in more than the last sample). The band `(0.45, 0.55]` is not a decay and not a relax. That is intentional: a mild settle, including one near half and one near `0.6` of the elevation, stays eligible for C. A packed cold start still excludes only together with amplitude evidence that the tip does not hold a level. A flat or high plateau after that burst stays eligible. The measured matrix is in `notes/REGRESSION-FIX18-GRAYBAND.md`. The fix19 closure (full §3 7/7 table, predicate diff vs `e747df6`, dual-run hashes, 30k environment) is in `notes/REGRESSION-FIX19-EVIDENCE-CLOSURE.md`.

```sh
python3 - << 'PY'
import math, time
from main import classify

def once(name, values):
    n = 30000
    times = [i * (3650.0 / (n - 1)) for i in range(n)]
    classify(times, values)
    t0 = time.perf_counter()
    out = classify(times, values)
    ms = (time.perf_counter() - t0) * 1000.0
    print(f"{name} {ms:.1f} ms {out['label']}")

n = 30000
once("flat", [1.0] * n)
once("rise", [10 ** (0.8 * i / (n - 1)) for i in range(n)])
once("oscillate", [10 ** (0.15 * math.sin(2 * math.pi * i / 40.0)) for i in range(n)])
once("dense_bumps", [10 ** (0.25 if (i % 20) < 8 else 0.0) for i in range(n)])
steps = []
for i in range(n):
    phase = i % 40
    if phase < 16:
        steps.append(1.0)
    elif phase < 28:
        steps.append(10 ** (0.2 * (phase - 16) / 12.0))
    else:
        steps.append(10 ** 0.2)
once("alt_steps", steps)
once("rise_pulses", [10 ** (0.4 * i / (n - 1) + (0.18 if (i % 30) < 8 else 0.0)) for i in range(n)])
PY
```
